import pandas as pd
import yaml
import subprocess
import os   
from typing import Dict, List, Tuple
import asyncio
from concurrent.futures import ProcessPoolExecutor 
from functools import partial
import polars as pl
import json
from pathlib import Path
from os.path import join
import logging
import shutil
import hashlib
import time
from datetime import datetime, timedelta
import threading

logger = logging.getLogger(__name__)

# Configuration constants
MAX_SEQ_LEN = 650       # Maximum sequence length per chunk (safe for 16GB VRAM)
CHUNK_OVERLAP = 200     # Overlap between chunks to avoid cutting binding sites
BATCH_SIZE = 13         # Number of YAML files per batch directory
MAX_GROUP_SIZE = 32     # Maximum tasks per protein group before splitting (avoid huge batches)
NUM_GPUS = 4           # Default number of GPUs to use

# Boltz prediction parameters
SAMPLING_STEPS = 50          # Number of sampling steps for structure prediction
DIFFUSION_SAMPLES_AFFINITY = 5  # Number of diffusion samples for affinity prediction (higher = better averaging)
RECYCLING_STEPS = 5              # Number of structure refinement iterations (higher = more accurate)
SAMPLING_STEPS_AFFINITY = 200     # Number of sampling steps for affinity prediction

# Optional: override Boltz default step_scale. Set to None to use Boltz defaults.
STEP_SCALE = None


def get_sequence_hash(sequence: str) -> str:
    """Generate a short hash for a protein sequence (for MSA caching)."""
    return hashlib.md5(sequence.encode()).hexdigest()[:12]


def chunk_sequence(sequence: str, max_len: int = MAX_SEQ_LEN, overlap: int = CHUNK_OVERLAP) -> List[Tuple[str, int, int]]:
    """Split a long protein sequence into overlapping chunks.
    
    Parameters
    ----------
    sequence : str
        The full protein sequence
    max_len : int
        Maximum length of each chunk
    overlap : int
        Number of residues to overlap between chunks
        
    Returns
    -------
    List[Tuple[str, int, int]]
        List of (chunk_sequence, start_pos, end_pos) tuples
    """
    seq_len = len(sequence)
    
    # If sequence fits in one chunk, return as-is
    if seq_len <= max_len:
        return [(sequence, 0, seq_len)]
    
    chunks = []
    start = 0
    step = max_len - overlap
    
    while start < seq_len:
        end = min(start + max_len, seq_len)
        chunk_seq = sequence[start:end]
        chunks.append((chunk_seq, start, end))
        
        # If we've reached the end, stop
        if end == seq_len:
            break
            
        start += step
    
    return chunks


def subp_batch(batch_id: int, batch_dir: str, gpu_index: int, project_dir: str, json_dir: str, 
               task_mapping: List[Dict]):
    """Process a batch of YAML files on a single GPU.
    
    Parameters
    ----------
    batch_id : int
        Batch identifier
    batch_dir : str
        Directory containing YAML files for this batch
    gpu_index : int
        GPU index to use
    project_dir : str
        Project output directory
    json_dir : str
        Directory to store JSON results
    task_mapping : List[Dict]
        List of dicts mapping yaml_name to (original_index, chunk_id)
    """
    batch_start_time = time.time()
    print(f'Batch {batch_id} starting on GPU {gpu_index}...')
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_index)

    cache_dir = os.path.abspath('./cache/')
    out_dir = os.path.abspath(project_dir)
    
    # Run boltz on the entire batch directory (using pre-computed MSAs)
    cmd = [
        'boltz', 'predict', batch_dir,
        '--override',
        '--cache', cache_dir,
        '--out_dir', out_dir,
        '--diffusion_samples_affinity', str(DIFFUSION_SAMPLES_AFFINITY),
        '--sampling_steps_affinity', str(SAMPLING_STEPS_AFFINITY),
        '--recycling_steps', str(RECYCLING_STEPS),
        '--sampling_steps', str(SAMPLING_STEPS)
    ]

    if STEP_SCALE is not None:
        cmd.extend(['--step_scale', str(STEP_SCALE)])

    try:
        completed = subprocess.run(cmd, env=env, timeout=1800)  # 30 min timeout per batch
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"Batch {batch_id} (GPU {gpu_index}) timed out after 30 minutes")
    
    if completed.returncode != 0:
        raise RuntimeError(
            f"boltz predict failed for batch {batch_id} (GPU {gpu_index}) with exit code {completed.returncode}"
        )
    
    # Collect results from the batch
    results_base = join(project_dir, f'boltz_results_{os.path.basename(batch_dir)}', 'predictions')
    if not os.path.exists(results_base):
        raise RuntimeError(f"Batch {batch_id} (GPU {gpu_index}) failed: results directory not created")
    
    missing_files = []
    for task in task_mapping:
        yaml_name = task['yaml_name']
        original_idx = task['original_idx']
        chunk_id = task['chunk_id']
        
        # Construct result file path
        result_file = join(results_base, yaml_name, f'affinity_{yaml_name}.json')
        
        if os.path.exists(result_file):
            # Save with naming convention: {original_idx}_{chunk_id}.json
            output_name = f'{original_idx}_{chunk_id}.json' if chunk_id is not None else f'{original_idx}.json'
            shutil.copy(result_file, join(json_dir, output_name))
        else:
            missing_files.append(yaml_name)
    
    # Raise error if any affinity files are missing
    if missing_files:
        raise RuntimeError(
            f"Batch {batch_id} (GPU {gpu_index}) missing {len(missing_files)} affinity files: {missing_files}"
        )
    
    batch_elapsed = time.time() - batch_start_time
    print(f'Batch {batch_id} (GPU {gpu_index}) completed in {batch_elapsed/60:.1f} minutes')

    
def get_config(smiles: str, sequence: str, msa_path: str = None):
    """Define the config structure for the YAML file.
    
    Parameters
    ----------
    smiles : str
        Ligand SMILES string
    sequence : str
        Protein sequence (can be a chunk)
    msa_path : str, optional
        Path to pre-computed MSA file (if available)
    """
    protein_config = {'id': 'A', 'sequence': sequence}
    
    # Add MSA path if provided
    if msa_path:
        protein_config['msa'] = msa_path
    
    config = {
        'version': 1,
        'sequences': [
            {'protein': protein_config},
            {'ligand': {'id': 'B', 'smiles': smiles}}
        ],
        'properties': [
            {'affinity': {'binder': 'B'}}
        ]
    }
    return config


def canonicalize(smiles: str):
    """Canonicalize SMILES string using RDKit."""
    try:
        from rdkit.Chem import CanonSmiles
        return CanonSmiles(smiles)
    except:
        return smiles
        
async def batch_run(filepath: str, json_dir: str, max_seq_len: int = MAX_SEQ_LEN, 
                    batch_size: int = BATCH_SIZE, num_gpus: int = 4,
                    keep_protein_groups: bool = True,
                    max_group_size: int = MAX_GROUP_SIZE,
                    top_n_rows: int = None,
                    msa_cache_dir: str = './cache/msa',
                    specific_batches: List[int] = None) -> None:
    """Run boltz predictions using directory-based batching across multiple GPUs.
    
    Features:
    - Uses pre-computed MSAs from cache (no MSA server calls)
    - Dynamic work distribution: GPUs pick up next batch as soon as they finish
    - Groups tasks by protein sequence to maximize MSA cache hits
    - Chunks long sequences to fit in GPU memory
    
    Parameters
    ----------
    filepath : str
        Path to CSV file with columns 'sequence' and 'smiles'
    json_dir : str
        Directory to store JSON results
    max_seq_len : int
        Maximum sequence length before chunking
    batch_size : int
        Soft limit for batch size (may be exceeded to keep same-protein tasks together)
    num_gpus : int
        Number of GPUs to use
    keep_protein_groups : bool
        If True, keeps all tasks for the same protein in the same batch for MSA reuse
    max_group_size : int
        Maximum tasks per protein group before splitting into multiple batches
    top_n_rows : int, optional
        Process only the first N rows from the CSV file (useful for testing)
    msa_cache_dir : str
        Directory containing pre-computed MSA files (default: ./cache/msa)
    """
    project_dir = os.path.dirname(json_dir)
    msa_cache_path = Path(msa_cache_dir)

    if not msa_cache_path.exists():
        raise FileNotFoundError(
            f"MSA cache directory not found: {msa_cache_path}. "
            f"Run: python scripts/generate_msa.py {filepath} --cache-dir {msa_cache_path.parent}"
        )
    
    # Read the CSV file
    df = pd.read_csv(filepath)
    
    # Limit to top N rows if specified
    if top_n_rows is not None and top_n_rows > 0:
        original_count = len(df)
        df = df.head(top_n_rows)
        print(f"Processing top {len(df)} rows out of {original_count} total rows")
    
    loop = asyncio.get_running_loop()

    # Create directories
    os.makedirs(project_dir, exist_ok=True)
    os.makedirs(json_dir, exist_ok=True)
    
    # Prepare all tasks with chunking
    all_tasks = []
    
    for index, row in df.iterrows():
        sequence = row['sequence']
        smiles = row['smiles']
        
        # Validate inputs
        if pd.isna(sequence) or pd.isna(smiles):
            logger.warning(f"Row {index}: skipping due to missing sequence or smiles")
            continue
        
        sequence = str(sequence).strip()
        smiles = canonicalize(str(smiles).strip())
        
        if not sequence or not smiles:
            logger.warning(f"Row {index}: skipping due to empty sequence or smiles")
            continue
        
        seq_hash = get_sequence_hash(sequence)
        
        # Chunk the sequence if needed
        chunks = chunk_sequence(sequence, max_len=max_seq_len, overlap=CHUNK_OVERLAP)
        
        if len(chunks) == 1:
            # No chunking needed
            chunk_hash = get_sequence_hash(sequence)  # Hash of actual sequence
            msa_file = msa_cache_path / f"{chunk_hash}.csv"
            
            all_tasks.append({
                'original_idx': index,
                'chunk_id': None,
                'smiles': smiles,
                'sequence': sequence,
                'seq_hash': seq_hash,
                'chunk_hash': chunk_hash,
                'msa_path': str(msa_file) if msa_file.exists() else None
            })
        else:
            # Multiple chunks - hash each chunk individually for MSA lookup
            print(f"Row {index}: Sequence length {len(sequence)} split into {len(chunks)} chunks")
            for chunk_idx, (chunk_seq, start, end) in enumerate(chunks):
                chunk_hash = get_sequence_hash(chunk_seq)  # Hash of chunk sequence
                msa_file = msa_cache_path / f"{chunk_hash}.csv"
                
                all_tasks.append({
                    'original_idx': index,
                    'chunk_id': chunk_idx,
                    'smiles': smiles,
                    'sequence': chunk_seq,
                    'seq_hash': seq_hash,  # Original protein hash (for grouping)
                    'chunk_hash': chunk_hash,  # Chunk-specific hash (for MSA)
                    'msa_path': str(msa_file) if msa_file.exists() else None
                })

    if keep_protein_groups:
        # Ensure grouping actually works: sort tasks so identical proteins are adjacent.
        all_tasks.sort(
            key=lambda t: (
                t['seq_hash'],
                t['original_idx'],
                -1 if t['chunk_id'] is None else t['chunk_id'],
            )
        )
    
    # Validate MSA availability
    tasks_with_msa = sum(1 for task in all_tasks if task['msa_path'])
    tasks_without_msa = len(all_tasks) - tasks_with_msa
    
    print(f"Total tasks (including chunks): {len(all_tasks)}")
    print(f"Tasks with pre-computed MSA: {tasks_with_msa}/{len(all_tasks)}")
    
    if tasks_without_msa > 0:
        logger.error(f"⚠ WARNING: {tasks_without_msa} tasks are missing pre-computed MSAs!")
        logger.error(f"Please run: python scripts/generate_msa.py {filepath} --cache-dir {os.path.dirname(msa_cache_dir)}")
        
        # List some missing MSA hashes for debugging
        missing_hashes = [task['chunk_hash'] for task in all_tasks if not task['msa_path']][:5]
        logger.error(f"Missing MSA hashes (first 5): {missing_hashes}")
        
        raise ValueError(f"{tasks_without_msa} tasks missing pre-computed MSAs. Run generate_msa.py first.")
    
    unique_sequences = len(set(task['seq_hash'] for task in all_tasks))
    print(f"Unique protein sequences: {unique_sequences}")
    
    # Group tasks into batches
    # When keep_protein_groups=True: keep same-protein tasks together for MSA reuse
    # max_group_size caps how many tasks per protein go into one batch (avoids huge batches)
    batches = []
    
    if keep_protein_groups:
        current_batch = []
        current_seq_hash = None
        current_protein_count = 0  # Track tasks for current protein in this batch
        
        for task in all_tasks:
            is_new_protein = (task['seq_hash'] != current_seq_hash)
            batch_full = (len(current_batch) >= batch_size)
            protein_group_full = (current_protein_count >= max_group_size)
            
            # Start new batch when:
            # 1. New protein AND current batch is full, OR
            # 2. Current protein group exceeds max_group_size (split large groups)
            if (is_new_protein and current_batch and batch_full) or protein_group_full:
                batches.append(current_batch)
                current_batch = []
                current_protein_count = 0
            
            if is_new_protein:
                current_protein_count = 0
            
            current_batch.append(task)
            current_seq_hash = task['seq_hash']
            current_protein_count += 1
        
        # Don't forget the last batch
        if current_batch:
            batches.append(current_batch)
    else:
        # Simple fixed-size batching
        for i in range(0, len(all_tasks), batch_size):
            batches.append(all_tasks[i:i + batch_size])
    
    # Print batch statistics
    print(f"\nBatch grouping (optimized for MSA reuse):")
    for i, batch in enumerate(batches):
        seq_hashes = set(task['seq_hash'] for task in batch)
        print(f"  Batch {i}: {len(batch)} tasks, {len(seq_hashes)} unique protein(s)")
    print()
    
    print(f"Total batches: {len(batches)}")

    
    overall_start_time = time.time()
    
    # Prepare all batch directories and YAML files upfront
    batch_configs = []
    for batch_id, batch_tasks in enumerate(batches):
        if specific_batches is not None and batch_id not in specific_batches:
            continue

        batch_dir = join(project_dir, f'batch_{batch_id}')
        os.makedirs(batch_dir, exist_ok=True)
        
        # Create YAML files for this batch
        task_mapping = []
        for task_idx, task in enumerate(batch_tasks):
            # Create unique name for this prediction
            if task['chunk_id'] is not None:
                yaml_name = f"pred_{task['original_idx']}_chunk_{task['chunk_id']}"
            else:
                yaml_name = f"pred_{task['original_idx']}"
            
            # Write YAML file with MSA path
            config = get_config(task['smiles'], task['sequence'], task['msa_path'])
            yaml_path = join(batch_dir, f'{yaml_name}.yaml')
            with open(yaml_path, 'w') as f:
                yaml.safe_dump(config, f, default_flow_style=False)
            
            task_mapping.append({
                'yaml_name': yaml_name,
                'original_idx': task['original_idx'],
                'chunk_id': task['chunk_id']
            })
        
        batch_configs.append({
            'batch_id': batch_id,
            'batch_dir': batch_dir,
            'task_mapping': task_mapping
        })
    
    # Process batches dynamically across GPUs.
    # IMPORTANT: We must guarantee that at most one job runs per GPU at a time.
    # We do that by creating one async worker per GPU that pulls the next batch from a queue.
    print(f"\nStarting dynamic batch processing across {num_gpus} GPUs...")
    print(f"Each GPU will continuously pick up batches until all {len(batches)} are complete.\n")

    queue: asyncio.Queue = asyncio.Queue()
    for cfg in batch_configs:
        queue.put_nowait(cfg)
    for _ in range(num_gpus):
        queue.put_nowait(None)

    # Track failed batches (thread-safe list for use across workers)
    failed_batches: List[Tuple[int, str]] = []  # (batch_id, error_message)
    failed_batches_lock = threading.Lock()

    async def gpu_worker(gpu_index: int) -> None:
        while True:
            cfg = await queue.get()
            try:
                if cfg is None:
                    return
                func = partial(
                    subp_batch,
                    cfg['batch_id'],
                    cfg['batch_dir'],
                    gpu_index,
                    project_dir,
                    json_dir,
                    cfg['task_mapping'],
                )
                await loop.run_in_executor(pool, func)
            except Exception as e:
                # Log error and track failed batch, but continue processing
                error_msg = str(e)
                print(f"⚠ Batch {cfg['batch_id']} FAILED on GPU {gpu_index}: {error_msg}")
                with failed_batches_lock:
                    failed_batches.append((cfg['batch_id'], error_msg))
            finally:
                queue.task_done()

    with ProcessPoolExecutor(max_workers=num_gpus) as pool:
        workers = [asyncio.create_task(gpu_worker(gpu_index)) for gpu_index in range(num_gpus)]
        await queue.join()
        await asyncio.gather(*workers)
    
    # Print actual runtime
    total_elapsed = time.time() - overall_start_time
    print(f"\n{'='*60}")
    print(f"Total runtime: {total_elapsed/60:.1f} minutes ({total_elapsed/3600:.2f} hours)")
    print(f"Average time per task: {total_elapsed/len(all_tasks)/60:.2f} minutes")
    print(f"Completed at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    
    # Report failed batches
    if failed_batches:
        print(f"\n⚠ WARNING: {len(failed_batches)} batch(es) FAILED:")
        for batch_id, error_msg in sorted(failed_batches):
            print(f"  - Batch {batch_id}: {error_msg}")
        print(f"\nTo re-run failed batches, check the batch directories that still exist.")
    else:
        print(f"\n✓ All {len(batches)} batches completed successfully!")
    print(f"{'='*60}\n")
    
    # Cleanup batch directories only if all batches succeeded
    if not failed_batches:
        for batch_id in range(len(batches)):
            # Removed: deletion of batch_dir to keep YAML folders
            # batch_dir = join(project_dir, f'batch_{batch_id}')
            # if os.path.exists(batch_dir):
            #     shutil.rmtree(batch_dir)
            # Also cleanup boltz results directories
            results_dir = join(project_dir, f'boltz_results_batch_{batch_id}')
            if os.path.exists(results_dir):
                shutil.rmtree(results_dir)
    else:
        print(f"Intermediate results kept for debugging failed batches.")
        
def combine_result(filepath: str, json_dir: str):
    """Combine the boltz json results, handling chunked proteins by taking max affinity.
    
    Parameters
    ----------
    filepath : str
        The path to the input CSV file
    json_dir : str
        The directory storing boltz JSON results
    """
    assert os.path.exists(json_dir), f"JSON directory does not exist: {json_dir}"
    
    filename = Path(filepath).stem
    project_dir = os.path.dirname(json_dir)
    smi_df = pl.read_csv(filepath, encoding='utf-8')
    
    # Collect all results, grouping by original index
    results_by_idx = {}  # {original_idx: [list of result dicts]}

    def extract_affinity_score(result: Dict):
        # Boltz affinity JSONs commonly include keys like affinity_pred_value{,1,2}.
        for key in (
            'affinity_pred_value',
            'affinity',
            'pIC50',
            'score',
        ):
            value = result.get(key)
            if value is None:
                continue
            try:
                return float(value)
            except (TypeError, ValueError):
                continue
        return None
    
    for json_file in os.listdir(json_dir):
        if not json_file.endswith('.json'):
            continue
            
        # Parse filename: either "{idx}.json" or "{idx}_{chunk_id}.json"
        base_name = json_file.replace('.json', '')
        parts = base_name.split('_')
        
        try:
            original_idx = int(parts[0])
            chunk_id = int(parts[1]) if len(parts) > 1 else None
        except (ValueError, IndexError):
            logger.warning(f"Could not parse filename: {json_file}")
            continue
        
        try:
            with open(join(json_dir, json_file)) as f:
                data = json.load(f)
                data['_chunk_id'] = chunk_id  # Track chunk for debugging
        except Exception as e:
            logger.warning(f"Failed to load {json_file}: {e}")
            data = {'_chunk_id': chunk_id}
        
        if original_idx not in results_by_idx:
            results_by_idx[original_idx] = []
        results_by_idx[original_idx].append(data)
    
    # Aggregate results: for chunked proteins, take the best (max) affinity score
    data_l = []
    for i in range(smi_df.shape[0]):
        if i not in results_by_idx or len(results_by_idx[i]) == 0:
            data_l.append({})
            continue
        
        chunk_results = results_by_idx[i]
        
        if len(chunk_results) == 1:
            # Single result (no chunking)
            result = chunk_results[0].copy()
            result.pop('_chunk_id', None)
            result['num_chunks'] = 1
            result['best_chunk'] = 0
            data_l.append(result)
        else:
            # Multiple chunks: aggregate by taking max affinity
            best_result = None
            best_affinity = float('-inf')
            
            for result in chunk_results:
                affinity = extract_affinity_score(result)
                if affinity is not None and affinity > best_affinity:
                    best_affinity = affinity
                    best_result = result
            
            if best_result:
                final_result = best_result.copy()
                final_result.pop('_chunk_id', None)
                final_result['num_chunks'] = len(chunk_results)
                final_result['best_chunk'] = best_result.get('_chunk_id', 'unknown')
                data_l.append(final_result)
            else:
                # Fallback: just use first result
                result = chunk_results[0].copy()
                result.pop('_chunk_id', None)
                result['num_chunks'] = len(chunk_results)
                data_l.append(result)
    
    # Convert to DataFrame
    df = pl.from_dicts(data_l)
    
    # Concat with original data
    df = pl.concat([smi_df, df], how='horizontal')
    
    try:
        finalFilePath = join(project_dir, f'{filename}_boltz_result.csv')
        df.write_csv(finalFilePath)
        print(f"Result file is saved at {finalFilePath}")
    except Exception as e:
        logger.warning(f'Failed to output CSV file: {e}')

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(
        description='Run Boltz affinity predictions with batching and sequence chunking'
    )
    
    parser.add_argument('filepath',
                        type=str,
                        help='CSV file path with columns "smiles" and "sequence"')
    parser.add_argument('--output-csv-only', '-o',
                        action='store_true',
                        help='Skip prediction and only combine existing JSON results to CSV')
    parser.add_argument('--max-seq-len', '-m',
                        type=int,
                        default=MAX_SEQ_LEN,
                        help=f'Maximum sequence length before chunking (default: {MAX_SEQ_LEN})')
    parser.add_argument('--batch-size', '-b',
                        type=int,
                        default=BATCH_SIZE,
                        help=f'Number of predictions per batch (default: {BATCH_SIZE})')
    parser.add_argument('--num-gpus', '-g',
                        type=int,
                        default=NUM_GPUS,
                        help=f'Number of GPUs to use (default: {NUM_GPUS})')
    parser.add_argument('--no-protein-grouping',
                        action='store_true',
                        help='Disable grouping same-protein tasks together (reduces MSA cache efficiency)')
    parser.add_argument('--max-group-size', '-G',
                        type=int,
                        default=MAX_GROUP_SIZE,
                        help=f'Maximum tasks per protein group before splitting (default: {MAX_GROUP_SIZE})')
    parser.add_argument('--top-n', '-n',
                        type=int,
                        default=None,
                        help='Process only the first N rows from the CSV file (useful for testing)')
    parser.add_argument('--rerun-batches',
                        type=str,
                        default=None,
                        help='Comma-separated list of batch IDs to rerun (e.g., "12,286,287,380")')
            
    args = parser.parse_args()
    filepath = args.filepath
    filename = Path(filepath).stem
    outputcsv_only = args.output_csv_only
    project_dir = f'{filename}_boltz_result'
    json_dir = join(project_dir, 'json_result')
    
    # Parse rerun batches if provided
    specific_batches = None
    if args.rerun_batches:
        try:
            specific_batches = [int(b.strip()) for b in args.rerun_batches.split(',')]
            print(f"Rerunning specific batches: {specific_batches}")
        except ValueError:
            print("Error: --rerun-batches must be a comma-separated list of integers")
            exit(1)

    try:
        # Run boltz predictions
        if not outputcsv_only:
            asyncio.run(batch_run(
                filepath, 
                json_dir,
                max_seq_len=args.max_seq_len,
                batch_size=args.batch_size,
                num_gpus=args.num_gpus,
                keep_protein_groups=not args.no_protein_grouping,
                max_group_size=args.max_group_size,
                top_n_rows=args.top_n,
                msa_cache_dir='./cache/msa',
                specific_batches=specific_batches
            ))
            
        # Combine results and save as CSV
        combine_result(filepath, json_dir)
        
    except KeyboardInterrupt as e:
        print(f"\nInterrupted: {e}")
    # Removed: finally block that deleted YAML files, as they are now kept in batch folders
        
