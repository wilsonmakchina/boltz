Parallelized Boltz Affinity Prediction
=======================================

This pipeline accelerates Boltz protein-ligand affinity predictions by:
- **Sequential MSA generation** to avoid API rate limiting
- **Parallel GPU inference** using pre-computed MSAs
- **Automatic sequence chunking** for long proteins (>800 residues)
- **Batch optimization** to maximize MSA cache reuse

---

## Two-Phase Workflow

### Phase 1: MSA Pre-Generation (Sequential)

Generate MSAs for all unique protein sequences sequentially to avoid rate limiting:

```bash
python scripts/generate_msa.py INPUT.csv --cache-dir ./cache --delay 2.0
```

**Options:**
- `--cache-dir`: Cache directory (MSAs stored in `cache/msa/`). Default: `./cache`
- `--delay`: Seconds between MSA requests to avoid rate limiting. Default: `2.0`
- `--max-seq-len`: Maximum sequence length before chunking. Default: `800`
- `--top-n N`: Process only first N rows (for testing)

**Output:**
- MSAs saved to `cache/msa/{sequence_hash}.csv`
- Automatically handles sequence chunking for long proteins
- Skips already-cached MSAs (supports resuming)

### Phase 2: Parallel Prediction (Multi-GPU)

Run affinity predictions using pre-computed MSAs across 4 GPUs:

```bash
bash /mnt/public/wilsonmak/projects/boltz/boltz_run.sh -f INPUT.csv
```

Or directly with Python:

```bash
python run_affinity.py INPUT.csv --num-gpus 4
```

**Options:**
- `-f INPUT.csv`: Input file with columns `sequence` and `smiles` (required)
- `-o`: Output CSV only (skip prediction, combine existing JSON results)
- `-n N`: Process only first N rows (for testing)
- `--num-gpus`: Number of GPUs to use. Default: `4`
- `--batch-size`: Tasks per batch. Default: `32`
- `--stagger-delay`: Seconds between batch starts. Default: `10`

**Input Requirements:**
- CSV file with columns: `sequence` (protein), `smiles` (ligand)
- MSAs must be pre-generated with `generate_msa.py`

---

## Output

**Main Result File:** `{INPUT}_boltz_result.csv`
- Contains original data + affinity predictions
- For chunked sequences: includes `num_chunks`, `best_chunk` columns
- Located in `{INPUT}_boltz_result/` directory

**Raw JSON Results:** `{INPUT}_boltz_result/json_result/`
- Individual prediction files: `{row_index}.json` or `{row_index}_{chunk_id}.json`
- Contains full Boltz output (affinity, confidence metrics, etc.)

---

## How It Works

### Sequence Chunking Strategy

Long proteins (>800 residues) are split into overlapping chunks to fit in GPU memory:

```
Original sequence (2000 residues)
├─ Chunk 0: residues 0-800
├─ Chunk 1: residues 600-1400  (200 residue overlap)
└─ Chunk 2: residues 1200-2000 (200 residue overlap)
```

**Why chunk?**
- GPU memory limit: ~16GB VRAM can handle ~800 residues safely
- Each chunk gets its own MSA tailored to that subsequence
- Overlap prevents splitting potential binding sites

**Result aggregation:**
- Each chunk produces an independent affinity score
- Final score = **maximum affinity across all chunks**
- Rationale: Binding site likely in one chunk; take strongest signal

### MSA Caching & Deduplication

**Sequence hashing:**
```python
seq_hash = md5(sequence)[:12]  # e.g., "a3f8e2b9c1d4"
```

**MSA file naming:**
```
cache/msa/{seq_hash}.csv
```

**Benefits:**
- Identical sequences (across rows or chunks) share the same MSA
- No redundant MSA generation
- Chunks are hashed individually (each gets chunk-specific MSA)

### Batch Optimization

Tasks are grouped to maximize MSA cache efficiency:

1. **Group by protein:** Tasks with same full-protein sequence stay together
2. **Chunk awareness:** Chunks of the same protein processed consecutively
3. **Parallel execution:** Batches distributed across 4 GPUs
4. **Staggered starts:** Batches start with delays to smooth resource usage

**Example batch:**
```
Batch 0 (GPU 0):
  - Row 5, chunk 0  }
  - Row 5, chunk 1  } Same protein - shared MSA lookup
  - Row 5, chunk 2  }
  - Row 12 (no chunk)
  
Batch 1 (GPU 1):
  - Row 8, chunk 0
  - Row 8, chunk 1
  ...
```

### Rate Limiting Protection

**Problem:** MSA server (ColabFold API) has rate limits
**Solution:** Two-phase workflow
1. **Phase 1:** Sequential MSA generation with configurable delays
2. **Phase 2:** Parallel prediction uses local MSAs only (no server calls)

**Before (old approach):**
```
4 GPUs × 32 tasks/batch = 128 concurrent MSA requests → Rate limit errors
```

**After (new approach):**
```
Phase 1: 1 MSA request every 2s → Safe sequential generation
Phase 2: 0 MSA requests → Pure inference using cache
```

---

## Example Usage

### Full Workflow (Small Dataset)

```bash
# Step 1: Generate MSAs (one-time setup)
python scripts/generate_msa.py my_data.csv --cache-dir ./cache

# Step 2: Run predictions (can repeat with different parameters)
bash boltz_run.sh -f my_data.csv
```

### Testing with Sample Data

```bash
# Test with first 10 rows
python scripts/generate_msa.py test_input.csv --top-n 10
python run_affinity.py test_input.csv --top-n 10
```

### Re-run with Cached MSAs

```bash
# MSAs already exist - just run predictions again
python run_affinity.py my_data.csv --batch-size 16
```

### Output CSV Only (Combine Existing Results)

```bash
# Skip prediction, just aggregate existing JSON files
bash boltz_run.sh -f my_data.csv -o
```

---

## Technical Details

**MSA Format:** CSV with columns `key` (chain pairing index) and `msa` (aligned sequence)
- Query sequence: key = `-1`
- Homologs: key = `0, 1, 2, ...`

**Boltz Prediction Parameters:**
- `diffusion_samples_affinity`: 10 (ensemble predictions)
- `step_scale`: 1.2 (sampling temperature)
- `recycling_steps`: 5 (refinement iterations)

**GPU Memory Usage:**
- ~800 residue chunks: ~14-15GB VRAM
- Adjust `--max-seq-len` if using GPUs with different memory

**File Structure:**
```
project/
├── cache/
│   └── msa/
│       ├── a3f8e2b9c1d4.csv  (sequence hash → MSA)
│       └── ...
├── test_input_boltz_result/
│   ├── test_input_boltz_result.csv  (final output)
│   └── json_result/
│       ├── 0.json
│       ├── 1_0.json  (row 1, chunk 0)
│       ├── 1_1.json  (row 1, chunk 1)
│       └── ...
└── run_affinity.py
```

---

## Notes

- **First run:** Always run `generate_msa.py` before `run_affinity.py`
- **Resume:** If MSA generation is interrupted, re-run `generate_msa.py` (skips existing)
- **Validation:** `run_affinity.py` validates all MSAs exist before starting
- **Chunking:** Automatic for sequences >800 residues (configurable)
- **Parallelization:** Best with 4 GPUs; adjust `--num-gpus` for your hardware

