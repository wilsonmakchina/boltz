#!/usr/bin/env python3
"""
Sequential MSA Generation Script

This script pre-generates MSAs for all unique protein sequences in a CSV file
to avoid MSA server rate limiting during parallel Boltz predictions.

The MSAs are stored in cache/msa/ indexed by sequence hash, allowing the main
run_affinity.py script to load them without hitting the MSA server.

Usage:
    python scripts/generate_msa.py input.csv --cache-dir ./cache
    python scripts/generate_msa.py input.csv --max-seq-len 800 --delay 3.0
"""

import pandas as pd
import yaml
import subprocess
import os
import hashlib
import time
from pathlib import Path
from typing import List, Tuple, Set
import logging
import argparse
import shutil

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# Configuration constants (should match run_affinity.py)
MAX_SEQ_LEN = 800
CHUNK_OVERLAP = 200
REQUEST_DELAY = 2.0  # Seconds between MSA requests (conservative)


def get_sequence_hash(sequence: str) -> str:
    """Generate a short hash for a protein sequence (for MSA caching).
    
    Must match the hashing function in run_affinity.py exactly.
    """
    return hashlib.md5(sequence.encode()).hexdigest()[:12]


def chunk_sequence(sequence: str, max_len: int = MAX_SEQ_LEN, 
                   overlap: int = CHUNK_OVERLAP) -> List[Tuple[str, int, int]]:
    """Split a long protein sequence into overlapping chunks.
    
    Must match the chunking logic in run_affinity.py exactly.
    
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
    
    if seq_len <= max_len:
        return [(sequence, 0, seq_len)]
    
    chunks = []
    start = 0
    step = max_len - overlap
    
    while start < seq_len:
        end = min(start + max_len, seq_len)
        chunk_seq = sequence[start:end]
        chunks.append((chunk_seq, start, end))
        
        if end == seq_len:
            break
            
        start += step
    
    return chunks


def generate_msa_for_sequence(sequence: str, seq_hash: str, msa_cache_dir: Path,
                               temp_dir: Path, msa_server_url: str = "https://api.colabfold.com") -> bool:
    """Generate MSA for a single protein sequence using boltz.
    
    Parameters
    ----------
    sequence : str
        Protein sequence to generate MSA for
    seq_hash : str
        Hash of the sequence (used for cache filename)
    msa_cache_dir : Path
        Directory to store generated MSA files
    temp_dir : Path
        Temporary directory for YAML and boltz outputs
    msa_server_url : str
        MSA server URL to use
        
    Returns
    -------
    bool
        True if MSA was successfully generated, False otherwise
    """
    # Check if MSA already exists in cache
    cached_msa = msa_cache_dir / f"{seq_hash}.csv"
    if cached_msa.exists():
        logger.info(f"MSA already exists in cache: {seq_hash}.csv (length {len(sequence)})")
        return True
    
    # Create temporary YAML file with just the protein
    yaml_content = {
        'version': 1,
        'sequences': [
            {'protein': {'id': 'A', 'sequence': sequence}}
        ]
    }
    
    yaml_path = temp_dir / f"temp_{seq_hash}.yaml"
    with open(yaml_path, 'w') as f:
        yaml.dump(yaml_content, f, default_flow_style=False)
    
    # Run boltz predict to generate MSA
    boltz_out_dir = temp_dir / f"out_{seq_hash}"
    logger.info(f"Generating MSA for sequence hash {seq_hash} (length {len(sequence)})...")
    
    try:
        result = subprocess.run([
            'boltz', 'predict', str(yaml_path),
            '--use_msa_server',
            '--msa_server_url', msa_server_url,
            '--out_dir', str(boltz_out_dir),
            '--cache', './cache/',
        ], capture_output=True, text=True, timeout=600)
        
        # Check if MSA was generated
        msa_dir = boltz_out_dir / f"boltz_results_temp_{seq_hash}" / "msa"
        generated_msa = msa_dir / f"temp_{seq_hash}_0.csv"
        
        if generated_msa.exists():
            # Copy MSA to cache with hash-based name
            shutil.copy(generated_msa, cached_msa)
            logger.info(f"✓ MSA saved to cache: {seq_hash}.csv")
            
            # Clean up temporary files
            shutil.rmtree(boltz_out_dir, ignore_errors=True)
            yaml_path.unlink(missing_ok=True)
            
            return True
        else:
            logger.error(f"✗ MSA generation failed for {seq_hash}: output file not found")
            logger.error(f"  stdout: {result.stdout[-500:]}")
            logger.error(f"  stderr: {result.stderr[-500:]}")
            return False
            
    except subprocess.TimeoutExpired:
        logger.error(f"✗ MSA generation timed out for {seq_hash}")
        return False
    except Exception as e:
        logger.error(f"✗ MSA generation failed for {seq_hash}: {e}")
        return False


def generate_all_msas(csv_path: str, cache_dir: Path, max_seq_len: int = MAX_SEQ_LEN,
                      request_delay: float = REQUEST_DELAY, 
                      msa_server_url: str = "https://api.colabfold.com",
                      top_n_rows: int = None) -> None:
    """Generate MSAs for all unique sequences in the CSV file.
    
    Parameters
    ----------
    csv_path : str
        Path to CSV file with 'sequence' and 'smiles' columns
    cache_dir : Path
        Cache directory (MSAs will be stored in cache_dir/msa/)
    max_seq_len : int
        Maximum sequence length before chunking
    request_delay : float
        Seconds to wait between MSA requests (to avoid rate limiting)
    msa_server_url : str
        MSA server URL to use
    top_n_rows : int, optional
        Process only the first N rows from the CSV file (useful for testing)
    """
    # Create directories
    msa_cache_dir = cache_dir / "msa"
    msa_cache_dir.mkdir(parents=True, exist_ok=True)
    
    temp_dir = cache_dir / "temp_msa_generation"
    temp_dir.mkdir(parents=True, exist_ok=True)
    
    # Read CSV
    df = pd.read_csv(csv_path)
    
    # Limit to top N rows if specified
    if top_n_rows is not None and top_n_rows > 0:
        original_count = len(df)
        df = df.head(top_n_rows)
        logger.info(f"Processing top {len(df)} rows out of {original_count} total rows")
    
    # Collect all unique sequences (including chunks)
    unique_sequences = {}  # {seq_hash: sequence}
    total_chunks = 0
    
    for index, row in df.iterrows():
        sequence = row.get('sequence')
        
        if pd.isna(sequence):
            logger.warning(f"Row {index}: skipping due to missing sequence")
            continue
        
        sequence = str(sequence).strip()
        if not sequence:
            logger.warning(f"Row {index}: skipping due to empty sequence")
            continue
        
        # Chunk the sequence if needed
        chunks = chunk_sequence(sequence, max_len=max_seq_len, overlap=CHUNK_OVERLAP)
        
        for chunk_seq, start, end in chunks:
            seq_hash = get_sequence_hash(chunk_seq)
            if seq_hash not in unique_sequences:
                unique_sequences[seq_hash] = chunk_seq
                total_chunks += 1
    
    logger.info(f"Found {len(unique_sequences)} unique sequence chunks to process")
    logger.info(f"Total chunks (including duplicates): {total_chunks}")
    logger.info(f"MSA cache directory: {msa_cache_dir}")
    logger.info(f"Request delay: {request_delay}s between requests")
    
    # Check how many already exist
    existing_count = sum(1 for seq_hash in unique_sequences.keys() 
                         if (msa_cache_dir / f"{seq_hash}.csv").exists())
    logger.info(f"Already cached: {existing_count}/{len(unique_sequences)} MSAs")
    
    # Generate MSAs sequentially
    success_count = 0
    failure_count = 0
    start_time = time.time()
    
    for idx, (seq_hash, sequence) in enumerate(unique_sequences.items(), 1):
        logger.info(f"\n[{idx}/{len(unique_sequences)}] Processing sequence {seq_hash}...")
        
        success = generate_msa_for_sequence(
            sequence, seq_hash, msa_cache_dir, temp_dir, msa_server_url
        )
        
        if success:
            success_count += 1
        else:
            failure_count += 1
        
        # Rate limiting: wait between requests (skip delay for last item)
        if idx < len(unique_sequences):
            logger.info(f"Waiting {request_delay}s before next request...")
            time.sleep(request_delay)
    
    # Clean up temp directory
    shutil.rmtree(temp_dir, ignore_errors=True)
    
    # Summary
    elapsed_time = time.time() - start_time
    logger.info(f"\n{'='*60}")
    logger.info(f"MSA Generation Complete!")
    logger.info(f"  Successful: {success_count}/{len(unique_sequences)}")
    logger.info(f"  Failed: {failure_count}/{len(unique_sequences)}")
    logger.info(f"  Total time: {elapsed_time/60:.1f} minutes")
    logger.info(f"  Average time per MSA: {elapsed_time/len(unique_sequences):.1f} seconds")
    logger.info(f"\nMSAs stored in: {msa_cache_dir}")
    logger.info(f"{'='*60}\n")
    
    if failure_count > 0:
        logger.warning(f"⚠ {failure_count} MSAs failed to generate. "
                      f"Predictions for these sequences will be skipped.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='Pre-generate MSAs for protein sequences to avoid rate limiting'
    )
    
    parser.add_argument('csv_path',
                        type=str,
                        help='CSV file path with columns "smiles" and "sequence"')
    parser.add_argument('--cache-dir', '-c',
                        type=str,
                        default='./cache',
                        help='Cache directory (MSAs stored in cache/msa/). Default: ./cache')
    parser.add_argument('--max-seq-len', '-m',
                        type=int,
                        default=MAX_SEQ_LEN,
                        help=f'Maximum sequence length before chunking (default: {MAX_SEQ_LEN})')
    parser.add_argument('--delay', '-d',
                        type=float,
                        default=REQUEST_DELAY,
                        help=f'Seconds to wait between MSA requests (default: {REQUEST_DELAY})')
    parser.add_argument('--msa-server-url',
                        type=str,
                        default='https://api.colabfold.com',
                        help='MSA server URL (default: https://api.colabfold.com)')
    parser.add_argument('--top-n', '-n',
                        type=int,
                        default=None,
                        help='Process only the first N rows from the CSV file (useful for testing)')
    
    args = parser.parse_args()
    
    cache_dir = Path(args.cache_dir)
    
    try:
        generate_all_msas(
            args.csv_path,
            cache_dir,
            max_seq_len=args.max_seq_len,
            request_delay=args.delay,
            msa_server_url=args.msa_server_url,
            top_n_rows=args.top_n
        )
    except KeyboardInterrupt:
        logger.info("\n\nInterrupted by user")
    except Exception as e:
        logger.error(f"\n\nFatal error: {e}", exc_info=True)
