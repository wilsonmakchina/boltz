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
    parser.add_argument('--method', type=str, default='legacy',
                        choices=['legacy', 'new'],
                        help='Risk calculation method: legacy (simple means) or new (Option A+B weighted)')
    parser.add_argument('--pIC50_null', type=float, default=6.0,
                        help='Null pIC50 baseline for expected potency mixture (default: 6.0)')
    parser.add_argument('--gamma', type=float, default=1.0,
                        help='Weight exponent for probability weighting (default: 1.0)')
    parser.add_argument('--alpha', type=float, default=12.0,
                        help='Risk penalty scaling factor (default: 12.0)')
    parser.add_argument('--eps', type=float, default=1e-6,
                        help='Small value to avoid divide-by-zero in weights (default: 1e-6)')
    return parser.parse_args()

def calculate_risk_score(on_targets, off_targets, method='legacy', pIC50_null=6.0, gamma=1.0, alpha=12.0, eps=1e-6):
    """
    Calculate pathway risk score using either legacy or new (Option A+B) methodology.
    
    Inputs:
    on/off_targets = list of dicts {'affinity': val, 'prob': val}
    method = 'legacy' or 'new'
    pIC50_null = Null pIC50 baseline for expected potency mixture (default: 6.0)
    gamma = Weight exponent for probability weighting (default: 1.0)
    alpha = Risk penalty scaling factor (default: 12.0)
    eps = Small value to avoid divide-by-zero (default: 1e-6)
    """
    
    if method == 'legacy':
        # --- Legacy method: simple means for A_on/A_off, Risk as before ---
        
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

        # If there are no off-targets provided, treat safety as "unknown" (neutral)
        if not off_targets:
            A_off = 6.0
            E_off = 0.5

        # If there are no on-targets, the score and metrics should be NaN
        if not on_targets:
            return {
                "Score": np.nan,
                "A_on": np.nan,
                "A_off": np.nan,
                "Total_Error": np.nan,
                "E_on": np.nan,
                "E_off": np.nan,
                "LB": np.nan,
                "Confidence": np.nan,
                "RA_Score": np.nan,
                "Risk": np.nan,
                "R_on": np.nan,
                "R_off": np.nan
            }

        # Updated Formula: 0.5 * (Avg On + (12 - Avg Off))
        Score = 0.5 * (A_on + (12 - A_off))
        
        # Average Risk across efficacy and safety (range 0-1)
        Total_Error = 0.5 * (E_on + E_off)

        # 3. Final Metrics
        LB = Score - (alpha * Total_Error)
        Confidence = 1 - Total_Error
        
        # For legacy, map E_on/E_off to R_on/R_off naming
        R_on = E_on
        R_off = E_off
        Risk = Total_Error
        RA_Score = LB  # Legacy LB maps to new RA_Score

        return {
            "Score": Score,
            "A_on": A_on,
            "A_off": A_off,
            "Total_Error": Total_Error,
            "E_on": E_on,
            "E_off": E_off,
            "LB": LB,
            "Confidence": Confidence,
            "RA_Score": RA_Score,
            "Risk": Risk,
            "R_on": R_on,
            "R_off": R_off
        }
    
    else:
        # --- New method: Combined Option A+B (weighted expected potency) ---
        
        eps = max(eps, 1e-12)  # Ensure eps is not too small
        
        # Handle case with no on_targets
        if not on_targets:
            return {
                "Score": np.nan,
                "A_on": np.nan,
                "A_off": np.nan,
                "Total_Error": np.nan,
                "LB": np.nan,
                "Confidence": np.nan,
                "RA_Score": np.nan,
                "Risk": np.nan,
                "R_on": np.nan,
                "R_off": np.nan
            }
        
        # Process on-targets: compute pIC50, expected pIC50, and weights
        on_pIC50 = []
        on_pIC50_exp = []
        on_weights = []
        on_probs = []
        
        for t in on_targets:
            # Convert log10(uM) to Molar pIC50: -val + 6
            pIC50 = -t['affinity'] + 6
            prob = t['prob']
            
            # Option B: Expected potency mixture
            pIC50_exp = prob * pIC50 + (1 - prob) * pIC50_null
            
            # Option A: Weight based on probability (with gamma exponent)
            w = max(prob, eps) ** gamma
            
            on_pIC50.append(pIC50)
            on_pIC50_exp.append(pIC50_exp)
            on_weights.append(w)
            on_probs.append(prob)
        
        # Process off-targets (handle empty case)
        off_pIC50 = []
        off_pIC50_exp = []
        off_weights = []
        off_probs = []
        
        if off_targets:
            for t in off_targets:
                pIC50 = -t['affinity'] + 6
                prob = t['prob']
                
                pIC50_exp = prob * pIC50 + (1 - prob) * pIC50_null
                w = max(prob, eps) ** gamma
                
                off_pIC50.append(pIC50)
                off_pIC50_exp.append(pIC50_exp)
                off_weights.append(w)
                off_probs.append(prob)
        
        # Weighted aggregates for A_on and A_off
        sum_w_on = sum(on_weights)
        sum_wpIC50_on = sum(w * p for w, p in zip(on_weights, on_pIC50_exp))
        A_on = sum_wpIC50_on / sum_w_on if sum_w_on > 0 else np.nan
        
        if off_targets and sum(off_weights) > 0:
            sum_w_off = sum(off_weights)
            sum_wpIC50_off = sum(w * p for w, p in zip(off_weights, off_pIC50_exp))
            A_off = sum_wpIC50_off / sum_w_off
        else:
            # No off-targets: use neutral baseline
            A_off = 6.0
        
        # Compute Score
        Score = 0.5 * (A_on + (12 - A_off))
        
        # Risk components
        R_on = np.mean([1 - p for p in on_probs]) if on_probs else np.nan
        R_off = np.mean(off_probs) if off_probs else 0.5
        Risk = 0.5 * (R_on + R_off)
        
        # Risk-Adjusted Score
        RA_Score = Score - alpha * Risk
        
        # Legacy-compatible metrics
        Total_Error = Risk
        E_on = R_on
        E_off = R_off
        LB = RA_Score  # For backward compatibility
        Confidence = 1 - Risk
        
        return {
            "Score": Score,
            "A_on": A_on,
            "A_off": A_off,
            "Total_Error": Total_Error,
            "E_on": E_on,
            "E_off": E_off,
            "LB": LB,
            "Confidence": Confidence,
            "RA_Score": RA_Score,
            "Risk": Risk,
            "R_on": R_on,
            "R_off": R_off
        }

def main():
    args = parse_args()
    metadata_path = args.metadata
    boltz_results_path = args.boltz
    output_dir = args.output_dir
    method = args.method
    pIC50_null = args.pIC50_null
    gamma = args.gamma
    alpha = args.alpha
    eps = args.eps
    
    # Ensure output directory exists
    os.makedirs(output_dir, exist_ok=True)
    output_path = os.path.join(output_dir, "pathway_risk_scores.csv")
    lb_output_path = os.path.join(output_dir, "pathway_lb_summary.csv")
    ra_output_path = os.path.join(output_dir, "pathway_ra_summary.csv")
    
    print(f"Using method: {method}")
    if method == 'new':
        print(f"  pIC50_null: {pIC50_null}, gamma: {gamma}, alpha: {alpha}, eps: {eps}")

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
                
            metrics = calculate_risk_score(
                on_targets_data, off_targets_data,
                method=method,
                pIC50_null=pIC50_null,
                gamma=gamma,
                alpha=alpha,
                eps=eps
            )
            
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
            overall_metrics = calculate_risk_score(
                all_on_targets_global, all_off_targets_global,
                method=method,
                pIC50_null=pIC50_null,
                gamma=gamma,
                alpha=alpha,
                eps=eps
            )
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
    # Add new metrics: RA_Score, Risk, A_on, A_off
    metrics_to_pivot = ['Score', 'RA_Score', 'Risk', 'A_on', 'A_off', 'Confidence', 'LB', 'Total_Error']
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
    
    # Create RA_Score summary (primary ranking metric) - focus on top metrics
    ra_only = final_df.pivot(index='Ligand', columns='Pathway', values='RA_Score')
    ra_only.reset_index(inplace=True)
    ra_output_path = os.path.join(output_dir, "pathway_ra_summary.csv")
    
    # Save the organized results
    pivot_df.to_csv(output_path, index=False)
    lb_only.to_csv(lb_output_path, index=False)
    ra_only.to_csv(ra_output_path, index=False)
    
    print(f"Detailed organized results saved to {output_path}")
    print(f"LB-only summary saved to {lb_output_path}")
    print(f"RA_Score summary saved to {ra_output_path}")

if __name__ == "__main__":
    main()
