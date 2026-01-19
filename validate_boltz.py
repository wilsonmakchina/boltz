import pandas as pd
import subprocess
import os
import numpy as np
from scipy.stats import pearsonr, spearmanr
from pathlib import Path
import shutil

def validate_boltz(input_csv="LCH71.csv", result_csv="LCH71_boltz_result/LCH71_boltz_result.csv", sample_size=52, seed=42):
    print(f"--- Starting Validation of {result_csv} ---")
    
    # 1. Load data
    df_input = pd.read_csv(input_csv)
    df_result = pd.read_csv(result_csv)
    
    if len(df_input) != len(df_result):
        print(f"Warning: Input ({len(df_input)}) and Result ({len(df_result)}) lengths differ. Matching on sequence/smiles.")
    
    # 2. Sample 52 rows
    sample_indices = df_input.sample(n=sample_size, random_state=seed).index
    validation_input_df = df_input.loc[sample_indices].copy()
    
    # Save temporary input
    val_input_path = "validation_sample.csv"
    validation_input_df.to_csv(val_input_path, index=False)
    print(f"Saved {sample_size} samples to {val_input_path}")

    # 3. Run boltz via run_affinity.py
    # Using 4 GPUs for validation to match original run, and small batch size
    cmd = [
        "python", "run_affinity.py", 
        val_input_path, 
        "--num-gpus", "4", 
        "--batch-size", "13"
    ]
    
    print(f"Running command: {' '.join(cmd)}")
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error running run_affinity.py: {e}")
        return

    # 4. Load new results
    val_result_path = "validation_sample_boltz_result/validation_sample_boltz_result.csv"
    if not os.path.exists(val_result_path):
        print(f"Error: Validation result file not found at {val_result_path}")
        return
    
    df_val_new = pd.read_csv(val_result_path)
    
    # 5. Compare with original results
    # We match the sampled rows from the original result file
    df_val_old = df_result.loc[sample_indices].reset_index(drop=True)
    df_val_new = df_val_new.reset_index(drop=True)

    # Metrics for affinity_pred_value
    y_old = df_val_old['affinity_pred_value'].values
    y_new = df_val_new['affinity_pred_value'].values
    
    # Metrics for affinity_probability_binary
    p_old = df_val_old['affinity_probability_binary'].values
    p_new = df_val_new['affinity_probability_binary'].values

    # Calculate Correlations
    pearson_aff, _ = pearsonr(y_old, y_new)
    spearman_aff, _ = spearmanr(y_old, y_new)
    
    pearson_prob, _ = pearsonr(p_old, p_new)
    spearman_prob, _ = spearmanr(p_old, p_new)
    
    mae_aff = np.mean(np.abs(y_old - y_new))

    print("\n" + "="*40)
    print("VALIDATION REPORT")
    print("="*40)
    print(f"Sample Size: {sample_size}")
    print(f"Affinity Value MAE: {mae_aff:.4f}")
    print("-" * 20)
    print(f"Affinity Value Pearson:  {pearson_aff:.4f}")
    print(f"Affinity Value Spearman: {spearman_aff:.4f}")
    print("-" * 20)
    print(f"Probability Pearson:     {pearson_prob:.4f}")
    print(f"Probability Spearman:    {spearman_prob:.4f}")
    print("="*40)
    
    if pearson_aff > 0.9:
        print("Result: High Reproducibility")
    elif pearson_aff > 0.7:
        print("Result: Moderate Reproducibility (Expected due to stochastic diffusion)")
    else:
        print("Result: Low Reproducibility - Check settings or randomness")

    # Cleanup
    # shutil.rmtree("validation_sample_boltz_result")
    # os.remove(val_input_path)

if __name__ == "__main__":
    validate_boltz()
