import pandas as pd
import numpy as np
import os
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description='Calculate pathway risk scores for ligands')
    parser.add_argument('--metadata', type=str, required=True,
                        help='Path to metadata CSV file with pathway target information')
    parser.add_argument('--boltz', type=str, required=True,
                        help='Path to Boltz prediction results CSV')
    parser.add_argument('--output-dir', type=str, default="results",
                        help='Directory for output files')
    return parser.parse_args()

def calculate_risk_score(on_targets, off_targets, alpha=12.0):
    """
    Inputs: 
    on/off_targets = list of dicts {'affinity': val, 'prob': val}
    alpha = Penalty scaling factor (default 12.0)
    """
    
    # --- Helper: Get Mean Potency (pIC50) ---
    def get_potency(target_list):
        if not target_list:
            return 0
        all_vals = []
        for t in target_list:
            # Convert log10(uM) to Molar pIC50: -val + 6
            pIC50 = -t['affinity'] + 6
            all_vals.append(pIC50)
        return np.mean(all_vals)

    # --- Helper: Get Mean Risk (Probability) ---
    def get_risk(target_list, is_on_target):
        if not target_list:
            return 0
        all_probs = []
        for t in target_list:
            prob = t['prob']
            if is_on_target:
                # Risk = Probability of NOT binding (1 - P)
                risk_val = 1 - prob
            else:
                # Risk = Probability of BINDING (P)
                risk_val = prob
            all_probs.append(risk_val)
        return np.mean(all_probs)

    # 1. Calculate Score Components (Potency)
    A_on = get_potency(on_targets)
    A_off = get_potency(off_targets)
    
    # 2. Calculate Error Components (Risk)
    E_on = get_risk(on_targets, is_on_target=True)   # Risk of Missing
    E_off = get_risk(off_targets, is_on_target=False) # Risk of Hitting

    # If there are no off-targets provided, treat safety as "unknown" (neutral) rather than
    # "perfect". Otherwise an empty off-target list would give a free boost via (12 - A_off).
    # - Potency scale is ~0-12 (pIC50), so 6 is a reasonable midpoint.
    # - Risk scale is 0-1, so 0.5 is a reasonable midpoint.
    if not off_targets:
        A_off = 6.0
        E_off = 0.5

    # If there are no on-targets, the score and metrics should be NaN as there is no therapeutic benefit defined.
    if not on_targets:
        return {
            "Score": np.nan,
            "A_on": np.nan,
            "A_off": np.nan,
            "Total_Error": np.nan,
            "E_on": np.nan,
            "E_off": np.nan,
            "LB": np.nan,
            "Confidence": np.nan
        }

    # Updated Formula: 0.5 * (Avg On + (12 - Avg Off))
    # This keeps the score on a 0-12 scale and balances efficacy and safety.
    Score = 0.5 * (A_on + (12 - A_off))
    
    # Average Risk across efficacy and safety (range 0-1)
    Total_Error = 0.5 * (E_on + E_off)

    # 3. Final Metrics
    # LB: Lower Bound Score (Potency penalized by Risk)
    # alpha=12 normalizes the 0-1 Risk scale to match the 0-12 Potency scale
    LB = Score - (alpha * Total_Error)
    
    # Confidence: Overall probability of success (1 - Risk)
    Confidence = 1 - Total_Error

    return {
        "Score": Score,
        "A_on": A_on,
        "A_off": A_off,
        "Total_Error": Total_Error,
        "E_on": E_on,
        "E_off": E_off,
        "LB": LB,
        "Confidence": Confidence
    }

def main():
    args = parse_args()
    metadata_path = args.metadata
    boltz_results_path = args.boltz
    output_dir = args.output_dir
    
    # Ensure output directory exists
    os.makedirs(output_dir, exist_ok=True)
    output_path = os.path.join(output_dir, "pathway_risk_scores.csv")
    lb_output_path = os.path.join(output_dir, "pathway_lb_summary.csv")

    print(f"Loading metadata from {metadata_path}...")
    metadata = pd.read_csv(metadata_path)
    # Normalize 'Hair Growth' to 'Target' or 'Off-Target'
    metadata['Target_Status'] = metadata['Hair Growth'].str.lower().apply(lambda x: 'Target' if x == 'target' else 'Off-Target')
    
    print(f"Loading Boltz results from {boltz_results_path}...")
    # The file has some weird whitespace/extra commas based on the head output, let's use skipinitialspace
    boltz_results = pd.read_csv(boltz_results_path, skipinitialspace=True)
    
    # Ensure uniprot is treated as string and stripped
    metadata['uniprot'] = metadata['uniprot'].astype(str).str.strip()
    boltz_results['uniprot'] = boltz_results['uniprot'].astype(str).str.strip()
    
    # Pre-filter Boltz results to only include columns we need
    # Columns: sequence, smiles, uniprot, chem_id, affinity_pred_value, affinity_probability_binary
    needed_cols = ['chem_id', 'uniprot', 'affinity_pred_value', 'affinity_probability_binary']
    boltz_df = boltz_results[needed_cols].copy()
    
    # Group metadata by pathway
    pathway_groups = metadata.groupby('Pathway')
    
    results = []
    
    ligands = boltz_df['chem_id'].unique()
    print(f"Processing {len(ligands)} ligands across {len(pathway_groups)} pathways...")
    
    # Create a mapping for quick lookup: chem_id -> uniprot -> (affinity, prob)
    # This is more efficient than filtering the dataframe 1000s of times
    prediction_map = {}
    for _, row in boltz_df.iterrows():
        cid = row['chem_id']
        uid = row['uniprot']
        if cid not in prediction_map:
            prediction_map[cid] = {}
        prediction_map[cid][uid] = {
            'affinity': row['affinity_pred_value'],
            'prob': row['affinity_probability_binary']
        }

    for cid in ligands:
        all_on_targets_global = []
        all_off_targets_global = []
        
        for pathway_name, group in pathway_groups:
            on_target_uniprots = group[group['Target_Status'] == 'Target']['uniprot'].tolist()
            off_target_uniprots = group[group['Target_Status'] == 'Off-Target']['uniprot'].tolist()
            
            on_targets_data = []
            for uid in on_target_uniprots:
                if uid in prediction_map[cid]:
                    target_info = prediction_map[cid][uid]
                else:
                    # Missing predicted target = Failed to Bind (Risk=1, Potency=0)
                    target_info = {'affinity': 6.0, 'prob': 0.0}
                on_targets_data.append(target_info)
                all_on_targets_global.append(target_info)
            
            off_targets_data = []
            for uid in off_target_uniprots:
                if uid in prediction_map[cid]:
                    target_info = prediction_map[cid][uid]
                else:
                    # Missing off-target = Safety Success (Risk=0, Potency=0)
                    target_info = {'affinity': 6.0, 'prob': 0.0}
                off_targets_data.append(target_info)
                all_off_targets_global.append(target_info)
            
            # If the pathway defined in metadata is empty for some reason, skip
            if not on_targets_data and not off_targets_data:
                continue
                
            metrics = calculate_risk_score(on_targets_data, off_targets_data, alpha=12.0)
            
            res = {
                "Ligand": cid,
                "Pathway": pathway_name,
                "Num_On_Targets": len(on_targets_data),
                "Num_Off_Targets": len(off_targets_data)
            }
            res.update(metrics)
            results.append(res)
        
        # Calculate Overall Across All Pathways
        if all_on_targets_global or all_off_targets_global:
            overall_metrics = calculate_risk_score(all_on_targets_global, all_off_targets_global, alpha=12.0)
            overall_res = {
                "Ligand": cid,
                "Pathway": "Overall",
                "Num_On_Targets": len(all_on_targets_global),
                "Num_Off_Targets": len(all_off_targets_global)
            }
            overall_res.update(overall_metrics)
            results.append(overall_res)
            
    final_df = pd.DataFrame(results)
    
    # Pivot the results to have one row per ligand
    # Values include all key metrics in specific order
    metrics_to_pivot = ['Score', 'Confidence', 'LB', 'Total_Error']
    pivot_df = final_df.pivot(index='Ligand', columns='Pathway', values=metrics_to_pivot)
    
    # Swap levels and reorder to group metrics by Pathway with specific order: Score, Sharpe, LB, Total_Error
    pivot_df = pivot_df.swaplevel(0, 1, axis=1)
    
    # Define pathway order: Overall first, then alphabetical
    pathways = sorted([p for p in final_df['Pathway'].unique() if p != "Overall"])
    ordered_pathways = ["Overall"] + pathways
    
    new_cols = pd.MultiIndex.from_product([ordered_pathways, metrics_to_pivot])
    pivot_df = pivot_df.reindex(columns=new_cols)
    
    pivot_df.columns = [f"{col[0]}_{col[1]}" for col in pivot_df.columns]
    pivot_df.reset_index(inplace=True)
    
    # Also create a simplified 'LB-only' dataframe for easier chemical comparison
    lb_only = final_df.pivot(index='Ligand', columns='Pathway', values='LB')
    lb_only.reset_index(inplace=True)
    lb_output_path = os.path.join(output_dir, "pathway_lb_summary.csv")
    
    # Save the organized results
    pivot_df.to_csv(output_path, index=False)
    lb_only.to_csv(lb_output_path, index=False)
    
    print(f"Detailed organized results saved to {output_path}")
    print(f"LB-only summary saved to {lb_output_path}")

if __name__ == "__main__":
    main()
