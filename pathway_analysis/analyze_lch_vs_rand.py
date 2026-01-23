import pandas as pd
import numpy as np
from scipy import stats
import argparse
import os

def parse_args():
    parser = argparse.ArgumentParser(description='Analyze test ligands vs random controls')
    parser.add_argument('--scores', type=str, required=True,
                        help='Path to pathway_risk_scores.csv')
    parser.add_argument('--output-dir', type=str, default="results",
                        help='Directory for output files')
    parser.add_argument('--test-prefix', type=str, default="TEST",
                        help='Prefix to identify test ligands (default: TEST)')
    parser.add_argument('--rand-prefix', type=str, default="rand",
                        help='Prefix to identify random control ligands (default: rand)')
    return parser.parse_args()

def perform_pathway_analysis(csv_path, test_prefix="TEST", rand_prefix="rand"):
    df = pd.read_csv(csv_path)
    
    # Identify LB columns
    lb_cols = [col for col in df.columns if col.endswith('_LB')]
    
    # Separate test ligands and random controls using configurable prefixes
    test_df = df[df['Ligand'].str.startswith(test_prefix)].copy()
    rand_df = df[df['Ligand'].str.startswith(rand_prefix)].copy()
    
    results = []
    
    for col in lb_cols:
        pathway_name = col.replace('_LB', '')
        
        # Get random distribution for this pathway
        rand_vals = rand_df[col].dropna().values
        if len(rand_vals) < 2:
            continue
            
        rand_mean = np.mean(rand_vals)
        rand_std = np.std(rand_vals, ddof=1)
        n_rand = len(rand_vals)
        
        for idx, row in test_df.iterrows():
            test_val = row[col]
            test_id = row['Ligand']
            
            if pd.isna(test_val):
                continue
            
            # Handle negative LB: label as NaN and mark status
            if test_val < 0:
                results.append({
                    'Ligand': test_id,
                    'Pathway': pathway_name,
                    'TEST_LB': np.nan,
                    'Rand_Mean': rand_mean,
                    'T_Stat': np.nan,
                    'P_Val': np.nan,
                    'Status': 'negative_lb'
                })
                continue
            
            # t-test for a single point vs a distribution
            # t = (x - mean) / (std * sqrt(1 + 1/n))
            t_stat = (test_val - rand_mean) / (rand_std * np.sqrt(1 + 1/n_rand))
            p_val_upper = stats.t.sf(t_stat, n_rand - 1)
            p_val_lower = stats.t.cdf(t_stat, n_rand - 1)
            
            status = "neutral"
            if p_val_upper < 0.05:
                status = "better"
            elif p_val_lower < 0.05:
                status = "worse"
                
            results.append({
                'Ligand': test_id,
                'Pathway': pathway_name,
                'TEST_LB': test_val,
                'Rand_Mean': rand_mean,
                'T_Stat': t_stat,
                'P_Val': p_val_upper if status == 'better' else (p_val_lower if status == 'worse' else min(p_val_upper, p_val_lower)),
                'Status': status
            })

    results_df = pd.DataFrame(results)
    return results_df

if __name__ == "__main__":
    args = parse_args()
    csv_path = args.scores
    output_dir = args.output_dir
    
    # Ensure output directory exists
    os.makedirs(output_dir, exist_ok=True)
    
    res_df = perform_pathway_analysis(csv_path, test_prefix=args.test_prefix, rand_prefix=args.rand_prefix)
    
    # Define custom sort order for Status
    status_order = ['better', 'worse', 'neutral', 'negative_lb']
    res_df['Status'] = pd.Categorical(res_df['Status'], categories=status_order, ordered=True)
    
    # Sort the full results: Status first, then Ligand, then Pathway
    res_df = res_df.sort_values(['Status', 'Ligand', 'Pathway'])
    
    print(f"\n--- {args.test_prefix} vs {args.rand_prefix} Pathway Analysis (LB) ---")
    
    # Filter for significant/notable results for easier reading
    # Including 'negative_lb' as it's a noteworthy "failed" state
    notable = res_df[res_df['Status'].isin(['better', 'worse', 'negative_lb'])].copy()
    
    if notable.empty:
        print(f"No {args.test_prefix} ligands were significantly different from random distribution or had negative LB.")
    else:
        print(notable[['Ligand', 'Pathway', 'TEST_LB', 'Rand_Mean', 'Status', 'P_Val']].to_string(index=False))
    
    # Save the full results
    output_path = os.path.join(output_dir, "individual_test_vs_rand_pathways.csv")
    res_df.to_csv(output_path, index=False)
    print(f"\nFull results saved to {output_path}")
    
    # Summary of "Better" pathways for each test ligand
    print(f"\n--- Summary of Pathways where {args.test_prefix} is BETTER than random ---")
    summary = res_df[res_df['Status'] == 'better'].groupby('Ligand')['Pathway'].apply(list)
    for ligand, pathways in summary.items():
        print(f"{ligand}: {', '.join(pathways)}")
