#!/usr/bin/env python3
"""Script for ADMET filtering of chemical compounds using ADMETICA"""

import pandas as pd
import subprocess
import os


def run_admetica_predict(input_file, models):
    """Run ADMETICA prediction command and return results."""
    temp_output = 'temp_admet_predictions.csv'
    
    command = [
        'admetica_predict',
        '--dataset-path', input_file,
        '--smiles-column', 'SMILES',
        '--properties', models,
        '--save-path', temp_output
    ]
    
    print(f"Running admetica_predict for models: {models}")
    
    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        print("admetica_predict completed successfully")
        return pd.read_csv(temp_output)
    except FileNotFoundError:
        print("Error: 'admetica_predict' command not found.")
    except subprocess.CalledProcessError as e:
        print(f"Error running admetica_predict: {e.stderr}")
    return None

def apply_admet_filters(df):
    """Apply ADMET filters (Caco2 + hERG + ≤1 CYP inhibited)."""
    # Define column names
    CCOLS = {
        'caco2': 'caco2',
        'herg': 'herg',
        'cyp1a2': 'cyp1a2-inhibitor',
        'cyp2c9': 'cyp2c9-inhibitor',
        'cyp2c19': 'cyp2c19-inhibitor',
        'cyp2d6': 'cyp2d6-inhibitor'
    }
    
    # Thresholds
    THRESHOLDS = {
        'caco2': -6.0,      # logPapp > -6.0 means good permeability
        'herg': 0.1,        # Probability < 0.1 means low toxicity risk
        'cyp': 0.1,         # Probability < 0.1 = low inhibition
    }
    
    # Check if required columns exist
    required_cols = [CCOLS['caco2'], CCOLS['herg']]
    missing_cols = [col for col in required_cols if col not in df.columns]
    
    if missing_cols:
        print(f"Error: Missing required columns: {missing_cols}")
        print(f"Available columns: {df.columns.tolist()}")
        return pd.DataFrame()
    
    # Caco2 filter (better permeability = higher values)
    caco2_mask = df[CCOLS['caco2']] > THRESHOLDS['caco2']
    
    # hERG filter (lower probability = better)
    herg_mask = df[CCOLS['herg']] < THRESHOLDS['herg']
    
    # Count CYP inhibitions above threshold
    cyp_cols = [CCOLS['cyp1a2'], CCOLS['cyp2c9'], 
                CCOLS['cyp2c19'], CCOLS['cyp2d6']]
    
    # Check which CYP columns actually exist
    existing_cyp_cols = [col for col in cyp_cols if col in df.columns]
    
    cyp_inhibition_counts = pd.Series(0, index=df.index)
    for cyp_col in existing_cyp_cols:
        cyp_inhibition_counts += (df[cyp_col] >= THRESHOLDS['cyp'])
    
    # Apply combined filter (Caco2 + hERG + ≤1 CYP inhibited)
    combined_mask = caco2_mask & herg_mask & (cyp_inhibition_counts <= 1)
    
    # Print statistics
    total = len(df)
    filtered = combined_mask.sum()
    
    print(f"ADMET FILTERING STATISTICS")
    print(f"Total compounds processed: {total}")
    print(f"\nIndividual filters:")
    print(f"Caco2 > {THRESHOLDS['caco2']}: {caco2_mask.sum()} ({caco2_mask.sum()/total*100:.1f}%)")
    print(f"hERG < {THRESHOLDS['herg']}: {herg_mask.sum()} ({herg_mask.sum()/total*100:.1f}%)")
    
    if existing_cyp_cols:
        print(f"\nCYP inhibition (threshold: {THRESHOLDS['cyp']}):")
        print(f"No CYP inhibited: {(cyp_inhibition_counts == 0).sum()} compounds")
        print(f"1 CYP inhibited: {(cyp_inhibition_counts == 1).sum()} compounds")
        print(f"2+ CYP inhibited: {(cyp_inhibition_counts >= 2).sum()} compounds")
    
    print(f"FINAL RESULT: {filtered} compounds passed all filters")

    return df[combined_mask].copy()

def save_results(df_filtered, output_base):
    """Save filtered results and statistics."""
    if len(df_filtered) == 0:
        print("\nNo compounds to save.")
        return
    
    # Save filtered SMILES
    smiles_file = f"{output_base}.csv"
    df_filtered[['SMILES']].to_csv(smiles_file, index=False)
    print(f"\nFiltered SMILES saved to: {smiles_file}")
    
    # Save full results with predictions
    full_file = f"{output_base}_full_predictions.csv"
    df_filtered.to_csv(full_file, index=False)
    print(f"Full predictions saved to: {full_file}")
    
    # Save statistics
    stats_file = f"{output_base}_statistics.txt"
    with open(stats_file, 'w') as f:
        f.write("ADMET Filtering Results\n")
        f.write(f"Total compounds after filtering: {len(df_filtered)}\n\n")
        
        f.write("Property thresholds applied:\n")
        f.write(f"Caco2 (permeability): > -6.0 logPapp\n")
        f.write(f"hERG (cardiotoxicity): < 0.1 probability\n")
        f.write(f"CYP inhibition: maximum 1 isoform with probability ≥ 0.1\n\n")
        
        f.write("Average property values:\n")
        for col in ['caco2', 'herg', 'cyp1a2-inhibitor', 'cyp2c9-inhibitor', 
                    'cyp2c19-inhibitor', 'cyp2d6-inhibitor']:
            if col in df_filtered.columns:
                mean_val = df_filtered[col].mean()
                min_val = df_filtered[col].min()
                max_val = df_filtered[col].max()
                f.write(f"{col}: mean = {mean_val:.4f}, range = [{min_val:.4f}, {max_val:.4f}]\n")
    
    print(f"Statistics saved to: {stats_file}")

def comprehensive_admet_filter(
    input_file='filtered_drugs_smiles.csv',
    output_file='admet_filtered_smiles.csv'
):
    """Main ADMET filtering function."""
    
    # Load input data
    print(f"\nLoading input data from: {input_file}")
    try:
        df_input = pd.read_csv(input_file)
        original_smiles = df_input['SMILES'].tolist()
        print(f"Loaded {len(original_smiles)} compounds")
    except Exception as e:
        print(f"Error loading {input_file}: {e}")
        return []
    
    if not original_smiles:
        print("No compounds to process.")
        return []
    
    # Prepare temporary input for ADMETICA
    temp_input = 'temp_admet_input.csv'
    df_input[['SMILES']].to_csv(temp_input, index=False)
    
    # Run ADMETICA predictions
    models = "Caco2,hERG,CYP1A2-Inhibitor,CYP2C9-Inhibitor,CYP2C19-Inhibitor,CYP2D6-Inhibitor"
    df_predictions = run_admetica_predict(temp_input, models)
    
    if df_predictions is None or df_predictions.empty:
        print("Failed to get ADMETICA predictions.")
        os.remove(temp_input)
        return []
    
    # Add original SMILES to predictions
    df_predictions['SMILES'] = original_smiles[:len(df_predictions)]
    
    # Apply ADMET filters
    print("\nApplying ADMET filters...")
    df_filtered = apply_admet_filters(df_predictions)
    
    # Save results
    output_base = output_file.replace('.csv', '')
    save_results(df_filtered, output_base)
    
    # Save empty file if no compounds passed
    if len(df_filtered) == 0:
        pd.DataFrame({'SMILES': []}).to_csv(output_file, index=False)
        print(f"\nCreated empty output file: {output_file}")
    
    # 8. Cleanup temporary files
    for temp_file in [temp_input, 'temp_admet_predictions.csv']:
        try:
            os.remove(temp_file)
        except OSError:
            pass
    
    return df_filtered['SMILES'].tolist() if 'SMILES' in df_filtered.columns else []

def main():
    """Main function."""
    input_file = 'filtered_drugs_smiles.csv'
    
    if not os.path.exists(input_file):
        print(f"Error: Input file '{input_file}' not found.")
        return
    
    if os.path.getsize(input_file) == 0:
        print("Error: Input file is empty.")
        return
    
    filtered_compounds = comprehensive_admet_filter(input_file=input_file)
    print(f"Final count: {len(filtered_compounds)} compounds")

if __name__ == "__main__":
    main()