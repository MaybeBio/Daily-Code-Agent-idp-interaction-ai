#!/usr/bin/env python3
"""
ELM motif table of the most disordered proteins (the motif counts of Table 7 of the paper).
The output keeps its working name: Table_1_ELM_Enrichment.xlsx, sheet "Table 1".
Reads the ELM summary, takes the gene names from the master table,
merges disorder percentages, and outputs an Excel table.
"""

import os
import sys
import pandas as pd

def fetch_gene_names(uniprot_ids):
    """Primary gene names from the master table of this folder (11_build_master_table.py)"""
    master = pd.read_csv('tables_results/master_integration_table.tsv', sep='\t', low_memory=False)
    names = dict(zip(master['UniProt_ID'], master['Gene_Name_Primary']))
    return {uid: names.get(uid, 'Unknown') for uid in uniprot_ids}

def main():
    elm_file = 'elm_results/elm_summary_counts.tsv'
    extremes_file = 'tnt_disorder_extremes.csv'
    output_excel = 'Table_1_ELM_Enrichment.xlsx'
    
    if not os.path.exists(elm_file) or not os.path.exists(extremes_file):
        print("Error: Missing input files. Ensure elm_results/elm_summary_counts.tsv and tnt_disorder_extremes.csv exist.")
        sys.exit(1)
        
    print("Loading ELM and Disorder data...")
    elm_df = pd.read_csv(elm_file, sep='\t')
    extremes_df = pd.read_csv(extremes_file)
    
    # Standardize column name just in case
    id_col = 'Protein_ID' if 'Protein_ID' in extremes_df.columns else 'UniProt_ID'
    
    # 1. Fetch Gene Names
    uniprot_ids = elm_df['UniProt_ID'].tolist()
    gene_map = fetch_gene_names(uniprot_ids)
    
    # 2. Build the final formatted dataframe
    table_data = []
    
    for _, row in elm_df.iterrows():
        uid = row['UniProt_ID']
        
        # Get disorder percentage
        disorder_match = extremes_df[extremes_df[id_col] == uid]
        disorder_pct = disorder_match['Percent_Disordered'].values[0] if not disorder_match.empty else "N/A"
        
        # Get gene name
        gene_name = gene_map.get(uid, "Unknown")
        
        table_data.append({
            'UniProt ID': uid,
            'Gene Name': gene_name,
            'Disorder (%)': round(float(disorder_pct), 1) if isinstance(disorder_pct, float) else disorder_pct,
            'Total ELM Motifs': row['Total_Motifs'],
            'Ligand Binding (LIG)': row.get('Ligand_Binding (LIG)', row.get('Ligand_Binding_Sites (LIG)', 0)),
            'Modification (MOD)': row.get('Modification (MOD)', row.get('Modification_Sites (MOD)', 0)),
            'Targeting (TRG)': row.get('Targeting (TRG)', row.get('Targeting_Sites (TRG)', 0)),
            'Docking (DOC)': row.get('Docking (DOC)', row.get('Docking_Sites (DOC)', 0))
        })
        
    final_df = pd.DataFrame(table_data)
    
    # Sort by Disorder % (Highest to lowest)
    final_df = final_df.sort_values(by='Disorder (%)', ascending=False)
    
    # 3. Export to Excel
    print(f"\nGenerating publication-ready Excel file: {output_excel}...")
    try:
        # Use pandas ExcelWriter to make it look nice
        with pd.ExcelWriter(output_excel, engine='openpyxl') as writer:
            final_df.to_excel(writer, sheet_name='Table 1', index=False)
            
            # Auto-adjust column widths
            worksheet = writer.sheets['Table 1']
            for idx, col in enumerate(final_df.columns):
                max_length = max(
                    final_df[col].astype(str).map(len).max(),
                    len(col)
                ) + 2
                worksheet.column_dimensions[chr(65 + idx)].width = max_length
                
        print("✓ Success! Table 1 has been generated.")
    except ImportError:
        # Fallback to CSV if openpyxl is missing
        fallback = 'Table_1_ELM_Enrichment.csv'
        final_df.to_csv(fallback, index=False)
        print(f"✓ Success! Saved as CSV (install 'openpyxl' for Excel format): {fallback}")

if __name__ == "__main__":
    main()
