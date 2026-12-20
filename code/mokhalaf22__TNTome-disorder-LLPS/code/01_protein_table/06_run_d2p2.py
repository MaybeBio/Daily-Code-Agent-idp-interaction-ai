#!/usr/bin/env python3
"""
Resilient D2P2 Analysis Script

Handles ConnectionResetError and Timeouts by:
1. Reducing batch size
2. Adding exponential backoff retries
3. Increasing wait time between requests
"""

import sys
import requests
import json
import pandas as pd
import numpy as np
from pathlib import Path
import time
from datetime import datetime
import logging
import urllib.parse

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

class D2P2Analyzer:
    """Query and analyze D2P2 database using GET requests with retries"""
    
    def __init__(self, output_dir):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.api_url = "https://d2p2.pro/api/seqid"  # BUG FIX: server redirects http→https
        
        # Setup log file
        log_file = self.output_dir / 'd2p2_analysis_log.txt'
        file_handler = logging.FileHandler(log_file)
        file_handler.setFormatter(logging.Formatter('%(asctime)s - %(levelname)s - %(message)s'))
        logger.addHandler(file_handler)

    def load_protein_ids(self, file_path):
        with open(file_path, 'r') as f:
            ids = [line.strip() for line in f if line.strip()]
        logger.info(f"Loaded {len(ids)} protein IDs from {file_path}")
        return ids

    def fetch_d2p2_batch(self, batch_ids, max_retries=3):
        """Fetch a batch of IDs using GET with retry logic"""
        
        # Construct the URL parameters
        json_array_str = json.dumps(batch_ids)
        encoded_ids = urllib.parse.quote(json_array_str)
        url = f"{self.api_url}?seqids={encoded_ids}"
        
        for attempt in range(1, max_retries + 1):
            try:
                # Use a long timeout (120s)
                response = requests.get(url, timeout=120)
                
                if response.status_code == 200:
                    try:
                        data = response.json()
                        return data
                    except json.JSONDecodeError:
                        logger.error(f"    ✗ Attempt {attempt}: Invalid JSON response")
                        if attempt == max_retries: return None
                else:
                    logger.error(f"    ✗ Attempt {attempt}: HTTP {response.status_code}")
                    if attempt == max_retries: return None
                    
            except requests.exceptions.Timeout:
                logger.warning(f"    ⚠ Attempt {attempt}: Timeout. Retrying...")
            except requests.exceptions.ConnectionError as e:
                logger.warning(f"    ⚠ Attempt {attempt}: Connection Error ({e}). Retrying...")
            except Exception as e:
                logger.warning(f"    ⚠ Attempt {attempt}: Unexpected Error ({e}). Retrying...")
            
            # If we reach here, the attempt failed. Wait before retrying.
            time.sleep(10 * attempt) # Wait 10s, then 20s, then 30s
            
        return None # Failed after all retries

    def calculate_disorder_metrics(self, data):
        """Calculate disorder metrics from D2P2 response"""
        metrics = {}
        
        for seq_id, records in data.items():
            if not records:
                continue
                
            record = records[0]
            if len(record) < 3:
                continue
                
            assignment = record[2]
            if 'disorder' not in assignment:
                continue
                
            disorder = assignment['disorder']
            if 'consensus' not in disorder:
                continue
                
            consensus = disorder['consensus']
            length = len(consensus)
            
            if length == 0:
                continue
                
            # Calculate % of residues where at least 5 predictors agree
            disordered_residues = sum(1 for score in consensus if score >= 5)
            pct_disorder = (disordered_residues / length) * 100
            
            # Find longest disordered region (score >= 5)
            max_idr = 0
            current_idr = 0
            for score in consensus:
                if score >= 5:
                    current_idr += 1
                    max_idr = max(max_idr, current_idr)
                else:
                    current_idr = 0
            
            metrics[seq_id] = {
                'UniProt_ID': seq_id,
                'Protein_Length': length,
                'Consensus_Disorder_Pct': pct_disorder,
                'Longest_IDR_Length': max_idr,
                'Found_in_D2P2': True
            }
            
        return metrics

    def run_analysis(self, protein_ids, batch_size=15):
        """Run the full analysis pipeline"""
        all_metrics = []
        found_ids = set()
        
        total_batches = (len(protein_ids) + batch_size - 1) // batch_size
        logger.info(f"Querying D2P2 in {total_batches} batches of {batch_size}")
        
        for i in range(0, len(protein_ids), batch_size):
            batch = protein_ids[i:i + batch_size]
            batch_num = (i // batch_size) + 1
            
            logger.info(f"Processing batch {batch_num}/{total_batches} ({len(batch)} proteins)")
            
            data = self.fetch_d2p2_batch(batch)
            
            if data:
                metrics = self.calculate_disorder_metrics(data)
                
                # Count successfully processed proteins
                success_count = len(metrics)
                logger.info(f"  ✓ Batch {batch_num}: Retrieved {success_count} proteins")
                
                for seq_id, item in metrics.items():
                    all_metrics.append(item)
                    found_ids.add(seq_id)
            else:
                logger.error(f"  ✗ Batch {batch_num} FAILED after all retries.")
            
            # Politeness delay to prevent server overload
            time.sleep(5)
            
        # Add missing proteins to the results
        for pid in protein_ids:
            if pid not in found_ids:
                all_metrics.append({
                    'UniProt_ID': pid,
                    'Protein_Length': np.nan,
                    'Consensus_Disorder_Pct': np.nan,
                    'Longest_IDR_Length': np.nan,
                    'Found_in_D2P2': False
                })
                
        # Create DataFrame and save
        df = pd.DataFrame(all_metrics)
        
        # Sort so found ones are at the top
        df = df.sort_values(['Found_in_D2P2', 'Consensus_Disorder_Pct'], ascending=[False, False])
        
        output_file = self.output_dir / 'd2p2_summary.tsv'
        df.to_csv(output_file, sep='\t', index=False)
        
        print("\n" + "="*70)
        print("ANALYSIS COMPLETE")
        print("="*70)
        print(f"Total queried:     {len(protein_ids)}")
        print(f"Found in D2P2:     {df['Found_in_D2P2'].sum()} ({(df['Found_in_D2P2'].sum()/len(df)*100):.1f}%)")
        print(f"Not in D2P2:       {(~df['Found_in_D2P2']).sum()}")
        print(f"\nResults saved to: {self.output_dir}/d2p2_summary.tsv")
        print("="*70 + "\n")


def check_server():
    """Stop before anything is written if the D2P2 server does not answer."""
    try:
        ok = requests.get('http://d2p2.pro/api/seqid?seqids=%5B%22P06454%22%5D', timeout=60).status_code == 200
    except requests.exceptions.RequestException:
        ok = False
    if not ok:
        raise SystemExit("The D2P2 server (d2p2.pro) did not answer. Nothing was written: an unanswered request\n"
                         "would otherwise be recorded as 'protein not in D2P2'. Try again later.")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python3 06_run_d2p2.py <protein_ids_file> <output_directory>")
        sys.exit(1)
        
    ids_file = sys.argv[1]
    output_dir = sys.argv[2]
    check_server()
    
    analyzer = D2P2Analyzer(output_dir)
    protein_ids = analyzer.load_protein_ids(ids_file)
    analyzer.run_analysis(protein_ids)
