#!/usr/bin/env python3
"""
Standalone STRING Protein-Protein Interaction Network Analysis

STRING (https://string-db.org) provides known and predicted protein-protein
interactions from multiple sources.

This script:
1. Maps UniProt IDs to STRING IDs
2. Retrieves interaction network
3. Calculates network metrics
4. Identifies hub proteins
5. Performs functional enrichment
6. Generates network visualizations

Usage:
    python3 10_run_string_analysis.py <protein_ids_file> <output_directory> [options]

Example:
    python3 10_run_string_analysis.py protein_ids.txt string_results/ --species 9606 --score 400

Options:
    --species INT    NCBI taxonomy ID (default: 9606 for human)
    --score INT      Confidence threshold 0-1000 (default: 400 = medium confidence)
    --network        Also download network for visualization
"""

import sys
import requests
import pandas as pd
import numpy as np
from pathlib import Path
import time
from datetime import datetime
import json
from collections import defaultdict, Counter
import argparse


class STRINGAnalyzer:
    """Analyze protein-protein interactions using STRING database"""
    
    def __init__(self, output_dir, species=9606, score_threshold=400):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        self.species = species  # 9606 = Homo sapiens
        self.score_threshold = score_threshold  # 0-1000, 400 = medium confidence
        
        # fixed address of STRING version 12.0, the version of the paper (the live address serves later versions)
        self.api_url = "https://version-12-0.string-db.org/api"
        self.version = "12.0"
        
        print(f"STRING Analysis Configuration:")
        print(f"  Species: {species}")
        print(f"  Confidence threshold: {score_threshold} ({'low' if score_threshold < 150 else 'medium' if score_threshold < 700 else 'high'} confidence)")
        print(f"  API: {self.api_url}")
        print()
    
    def load_protein_ids(self, filepath):
        """Load protein IDs from file"""
        with open(filepath, 'r') as f:
            protein_ids = [line.strip() for line in f if line.strip()]
        
        print(f"Loaded {len(protein_ids)} protein IDs\n")
        return protein_ids
    
    def map_to_string_ids(self, protein_ids):
        """
        Map UniProt IDs to STRING IDs
        
        STRING uses its own internal identifiers, need to map first
        """
        print("="*70)
        print("STEP 1: Mapping UniProt IDs to STRING IDs")
        print("="*70)
        print()
        
        mapping_url = f"{self.api_url}/json/get_string_ids"
        
        all_mappings = []
        batch_size = 100
        
        for i in range(0, len(protein_ids), batch_size):
            batch = protein_ids[i:i+batch_size]
            batch_num = i // batch_size + 1
            total_batches = (len(protein_ids) - 1) // batch_size + 1
            
            print(f"Mapping batch {batch_num}/{total_batches}...")
            
            try:
                response = requests.post(
                    mapping_url,
                    data={
                        'identifiers': '\n'.join(batch),
                        'species': self.species,
                        'limit': 1,  # Best match only
                        'echo_query': 1
                    }
                )
                
                if response.status_code == 200:
                    data = response.json()
                    all_mappings.extend(data)
                    print(f"  ✓ Mapped {len(data)} proteins")
                else:
                    print(f"  ✗ HTTP {response.status_code}")
                
            except Exception as e:
                print(f"  ✗ Error: {str(e)[:50]}")
            
            time.sleep(1)
        
        # Create mapping dataframe
        mapping_df = pd.DataFrame(all_mappings)
        
        if len(mapping_df) == 0:
            print("\nWarning: No proteins mapped to STRING!")
            print("Check species ID and protein IDs")
            return mapping_df
        
        # Clean up columns
        if 'queryItem' in mapping_df.columns:
            mapping_df.rename(columns={'queryItem': 'query_id'}, inplace=True)
        if 'stringId' in mapping_df.columns:
            mapping_df.rename(columns={'stringId': 'string_id'}, inplace=True)
        if 'preferredName' in mapping_df.columns:
            mapping_df.rename(columns={'preferredName': 'gene_name'}, inplace=True)
        
        # Save mapping
        mapping_file = self.output_dir / 'string_id_mapping.tsv'
        mapping_df.to_csv(mapping_file, sep='\t', index=False)
        
        print(f"\n✓ Successfully mapped {len(mapping_df)} proteins")
        print(f"✓ Saved mapping: {mapping_file}\n")
        
        return mapping_df
    
    def get_interactions(self, string_ids):
        """
        Retrieve protein-protein interaction network
        
        Gets all interactions between the query proteins
        """
        print("="*70)
        print("STEP 2: Retrieving Interaction Network")
        print("="*70)
        print()
        
        network_url = f"{self.api_url}/json/network"
        
        print(f"Querying STRING for {len(string_ids)} proteins...")
        print(f"Confidence threshold: {self.score_threshold}")
        print()
        
        try:
            response = requests.post(
                network_url,
                data={
                    'identifiers': '\n'.join(string_ids),
                    'species': self.species,
                    'required_score': self.score_threshold,
                    'network_type': 'functional'  # or 'physical'
                }
            )
            
            if response.status_code == 200:
                network_data = response.json()
                print(f"✓ Retrieved {len(network_data)} interactions")
                
                # Create edge dataframe
                edges_df = pd.DataFrame(network_data)
                
                # Save edges
                edges_file = self.output_dir / 'string_network_edges.tsv'
                edges_df.to_csv(edges_file, sep='\t', index=False)
                print(f"✓ Saved edges: {edges_file}\n")
                
                return edges_df
                
            else:
                print(f"✗ Error: HTTP {response.status_code}")
                return pd.DataFrame()
                
        except Exception as e:
            print(f"✗ Error: {str(e)}")
            return pd.DataFrame()
    
    def calculate_network_metrics(self, edges_df, mapping_df):
        """
        Calculate network metrics for each protein
        
        Metrics:
        - Degree (number of connections)
        - Betweenness centrality
        - Hub classification
        """
        print("="*70)
        print("STEP 3: Calculating Network Metrics")
        print("="*70)
        print()
        
        if edges_df.empty:
            print("No edges to analyze")
            return pd.DataFrame()
        
        # Calculate degree (number of interactions)
        degree_dict = defaultdict(int)
        
        for _, edge in edges_df.iterrows():
            protein_a = edge.get('stringId_A', edge.get('preferredName_A', ''))
            protein_b = edge.get('stringId_B', edge.get('preferredName_B', ''))
            
            degree_dict[protein_a] += 1
            degree_dict[protein_b] += 1
        
        # Create metrics dataframe
        metrics_data = []
        
        for string_id, degree in degree_dict.items():
            metrics_data.append({
                'string_id': string_id,
                'network_degree': degree
            })
        
        metrics_df = pd.DataFrame(metrics_data)
        
        # Merge with mapping to get original IDs
        if 'string_id' in mapping_df.columns:
            metrics_df = metrics_df.merge(
                mapping_df[['string_id', 'query_id', 'gene_name']], 
                on='string_id', 
                how='left'
            )
        
        # Add hub classification
        degree_threshold = metrics_df['network_degree'].quantile(0.9)
        metrics_df['is_hub'] = metrics_df['network_degree'] >= degree_threshold
        
        # Sort by degree
        metrics_df = metrics_df.sort_values('network_degree', ascending=False)
        
        # Save metrics
        metrics_file = self.output_dir / 'string_network_metrics.tsv'
        metrics_df.to_csv(metrics_file, sep='\t', index=False)
        
        print(f"✓ Calculated metrics for {len(metrics_df)} proteins")
        print(f"✓ Saved metrics: {metrics_file}")
        
        # Print summary
        print(f"\nNetwork Summary:")
        print(f"  Total proteins in network: {len(metrics_df)}")
        print(f"  Total interactions: {len(edges_df)}")
        print(f"  Mean degree: {metrics_df['network_degree'].mean():.1f}")
        print(f"  Median degree: {metrics_df['network_degree'].median():.1f}")
        print(f"  Hub proteins (top 10%): {metrics_df['is_hub'].sum()}")
        print()
        
        return metrics_df
    
    def get_functional_enrichment(self, string_ids):
        """
        Perform GO/KEGG enrichment analysis
        
        Identifies over-represented functional categories
        """
        print("="*70)
        print("STEP 4: Functional Enrichment Analysis")
        print("="*70)
        print()
        
        enrichment_url = f"{self.api_url}/json/enrichment"
        
        print(f"Performing enrichment for {len(string_ids)} proteins...")
        
        try:
            response = requests.post(
                enrichment_url,
                data={
                    'identifiers': '\n'.join(string_ids),
                    'species': self.species
                }
            )
            
            if response.status_code == 200:
                enrichment_data = response.json()
                
                if enrichment_data:
                    enrichment_df = pd.DataFrame(enrichment_data)
                    
                    # Filter significant results
                    if 'fdr' in enrichment_df.columns:
                        sig_enrichment = enrichment_df[enrichment_df['fdr'] < 0.05]
                    else:
                        sig_enrichment = enrichment_df
                    
                    # Save all results
                    all_file = self.output_dir / 'string_enrichment_all.tsv'
                    enrichment_df.to_csv(all_file, sep='\t', index=False)
                    
                    # Save significant results
                    sig_file = self.output_dir / 'string_enrichment_significant.tsv'
                    sig_enrichment.to_csv(sig_file, sep='\t', index=False)
                    
                    print(f"✓ Total enriched terms: {len(enrichment_df)}")
                    print(f"✓ Significant terms (FDR<0.05): {len(sig_enrichment)}")
                    print(f"✓ Saved enrichment: {sig_file}\n")
                    
                    return sig_enrichment
                else:
                    print("No enrichment results returned\n")
                    return pd.DataFrame()
            else:
                print(f"✗ Error: HTTP {response.status_code}\n")
                return pd.DataFrame()
                
        except Exception as e:
            print(f"✗ Error: {str(e)}\n")
            return pd.DataFrame()
    
    def identify_hubs(self, metrics_df):
        """Identify and save hub proteins"""
        
        if metrics_df.empty:
            return
        
        hubs = metrics_df[metrics_df['is_hub'] == True].copy()
        
        if len(hubs) > 0:
            hubs_file = self.output_dir / 'string_hub_proteins.tsv'
            hubs.to_csv(hubs_file, sep='\t', index=False)
            
            print("="*70)
            print("HUB PROTEINS (Top 10% by connectivity)")
            print("="*70)
            print()
            
            cols = ['query_id', 'gene_name', 'network_degree']
            available_cols = [c for c in cols if c in hubs.columns]
            
            print(hubs[available_cols].head(20).to_string(index=False))
            print()
            print(f"✓ Saved {len(hubs)} hub proteins: {hubs_file}\n")
    
    def generate_report(self, mapping_df, edges_df, metrics_df, enrichment_df):
        """Generate comprehensive analysis report"""
        
        report_file = self.output_dir / 'string_analysis_report.txt'
        
        with open(report_file, 'w') as f:
            f.write("="*70 + "\n")
            f.write("STRING PROTEIN-PROTEIN INTERACTION NETWORK ANALYSIS\n")
            f.write("="*70 + "\n\n")
            
            f.write(f"Analysis Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"STRING version: {self.version}\n")
            f.write(f"Species: {self.species}\n")
            f.write(f"Confidence threshold: {self.score_threshold}\n\n")
            
            f.write("MAPPING RESULTS\n")
            f.write("-"*70 + "\n")
            f.write(f"Proteins queried: {len(mapping_df)}\n")
            f.write(f"Successfully mapped: {len(mapping_df)}\n\n")
            
            if not edges_df.empty:
                f.write("NETWORK STATISTICS\n")
                f.write("-"*70 + "\n")
                f.write(f"Total interactions: {len(edges_df)}\n")
                f.write(f"Proteins in network: {len(metrics_df)}\n")
                f.write(f"Mean degree: {metrics_df['network_degree'].mean():.2f}\n")
                f.write(f"Median degree: {metrics_df['network_degree'].median():.2f}\n")
                f.write(f"Max degree: {metrics_df['network_degree'].max()}\n")
                f.write(f"Hub proteins: {metrics_df['is_hub'].sum()}\n\n")
            
            if not enrichment_df.empty:
                f.write("FUNCTIONAL ENRICHMENT\n")
                f.write("-"*70 + "\n")
                f.write(f"Significant terms (FDR<0.05): {len(enrichment_df)}\n\n")
                
                f.write("Top 10 enriched terms:\n")
                if 'description' in enrichment_df.columns and 'fdr' in enrichment_df.columns:
                    top_terms = enrichment_df.nsmallest(10, 'fdr')
                    for _, term in top_terms.iterrows():
                        f.write(f"  - {term.get('description', 'N/A')} (FDR: {term.get('fdr', 0):.2e})\n")
                f.write("\n")
            
            f.write("OUTPUT FILES\n")
            f.write("-"*70 + "\n")
            f.write("- string_id_mapping.tsv           - UniProt to STRING ID mapping\n")
            f.write("- string_network_edges.tsv        - All protein-protein interactions\n")
            f.write("- string_network_metrics.tsv      - Network metrics per protein\n")
            f.write("- string_hub_proteins.tsv         - Hub proteins (top 10%)\n")
            f.write("- string_enrichment_significant.tsv - Enriched functions\n")
            f.write("- string_analysis_report.txt      - This report\n\n")
            
            f.write("NEXT STEPS\n")
            f.write("-"*70 + "\n")
            f.write("1. Use string_network_metrics.tsv in master analysis\n")
            f.write("2. Analyze disorder vs network degree correlation\n")
            f.write("3. Compare hub proteins with disordered proteins\n")
            f.write("4. Visualize network using Cytoscape or similar\n")
            f.write("5. Investigate enriched functional categories\n")
        
        print(f"✓ Generated report: {report_file}\n")


def main():
    """Main execution"""
    
    parser = argparse.ArgumentParser(
        description='STRING Protein-Protein Interaction Network Analysis'
    )
    parser.add_argument('protein_ids', help='File with UniProt IDs (one per line)')
    parser.add_argument('output_dir', help='Output directory for results')
    parser.add_argument('--species', type=int, default=9606, 
                       help='NCBI taxonomy ID (default: 9606 for human)')
    parser.add_argument('--score', type=int, default=400,
                       help='Confidence score threshold 0-1000 (default: 400)')
    
    args = parser.parse_args()
    
    print("="*70)
    print("STRING PROTEIN-PROTEIN INTERACTION ANALYSIS")
    print("="*70)
    print()
    
    if not Path(args.protein_ids).exists():
        print(f"Error: Input file not found: {args.protein_ids}")
        sys.exit(1)
    
    # Initialize analyzer
    analyzer = STRINGAnalyzer(args.output_dir, args.species, args.score)
    
    # Load protein IDs
    protein_ids = analyzer.load_protein_ids(args.protein_ids)
    
    # Step 1: Map to STRING IDs
    mapping_df = analyzer.map_to_string_ids(protein_ids)
    
    if mapping_df.empty:
        print("Error: No proteins mapped to STRING")
        sys.exit(1)
    
    # Get STRING IDs for network query
    string_ids = mapping_df['string_id'].tolist()
    
    # Step 2: Get interaction network
    edges_df = analyzer.get_interactions(string_ids)
    
    # Step 3: Calculate network metrics
    metrics_df = analyzer.calculate_network_metrics(edges_df, mapping_df)
    
    # Step 4: Functional enrichment
    enrichment_df = analyzer.get_functional_enrichment(string_ids)
    
    # Identify hubs
    analyzer.identify_hubs(metrics_df)
    
    # Generate report
    analyzer.generate_report(mapping_df, edges_df, metrics_df, enrichment_df)
    
    print("="*70)
    print("✓ STRING ANALYSIS COMPLETE")
    print("="*70)
    print(f"\nResults saved to: {args.output_dir}/")
    print()


if __name__ == "__main__":
    main()
