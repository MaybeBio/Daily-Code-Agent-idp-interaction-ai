#!/usr/bin/env python3
"""
FuzDrop Batch Driver with ETA Timer
Target: https://fuzdrop.bio.unipd.it/predictor
Features:
- Extracts pLLPS score (Threshold >= 0.60)
- Live Progress Bar with Estimated Time Remaining (ETA)
- Dedicated Error Log
"""

from selenium.webdriver.chrome.service import Service
from webdriver_manager.chrome import ChromeDriverManager
import csv
import time
import re
import sys
import datetime
from pathlib import Path
from selenium import webdriver
from selenium.webdriver.common.by import By
from selenium.webdriver.support.ui import WebDriverWait
from selenium.webdriver.support import expected_conditions as EC
from Bio import SeqIO
import logging

# Setup Logging (File only)
logging.basicConfig(
    filename='fuzdrop_debug.log', 
    level=logging.INFO, 
    format='%(asctime)s - %(message)s', 
    datefmt='%H:%M:%S'
)
logger = logging.getLogger(__name__)

class FuzDropLLPS:
    def __init__(self, output_file, error_file):
        self.output_file = Path(output_file)
        self.error_file = Path(error_file)
        self.target_url = "https://fuzdrop.bio.unipd.it/predictor"
        
        self.success_count = 0
        self.fail_count = 0
        
        options = webdriver.ChromeOptions()
        # options.add_argument("--headless") 
        self.driver = webdriver.Chrome(service=Service(ChromeDriverManager().install()), options=options)
        self.driver.set_window_size(1280, 1024)
        
        # Initialize Output CSV
        if not self.output_file.exists():
            with open(self.output_file, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerow(['UniProt_ID', 'pLLPS_Score', 'is_LLPS_driver', 'Status'])

        # Initialize Error CSV
        if not self.error_file.exists():
            with open(self.error_file, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerow(['UniProt_ID', 'Error_Reason', 'Sequence_Length'])

    def extract_pllps(self):
        try:
            body_text = self.driver.find_element(By.TAG_NAME, "body").text
            match = re.search(r"pLLPS\s*[:=]?\s*(\d+\.\d+)", body_text)
            if match:
                return float(match.group(1))
            return None
        except:
            return None

    def process_protein(self, uniprot_id, sequence):
        logger.info(f"Processing {uniprot_id}")
        self.driver.get(self.target_url)
        
        try:
            wait = WebDriverWait(self.driver, 20)
            
            box = wait.until(EC.presence_of_element_located((By.TAG_NAME, "textarea")))
            box.clear()
            box.send_keys(f">{uniprot_id}\n{sequence}")
            
            submit_btn = self.driver.find_element(By.XPATH, "//button[@type='submit' or contains(., 'Submit')]")
            self.driver.execute_script("arguments[0].scrollIntoView();", submit_btn)
            time.sleep(0.5)
            submit_btn.click()
            
            for _ in range(60): 
                score = self.extract_pllps()
                if score is not None:
                    is_driver = score >= 0.60
                    return score, is_driver, "Success"
                
                body = self.driver.find_element(By.TAG_NAME, "body").text
                if "Internal Server Error" in body:
                    return None, None, "Server Error"
                if "Recaptcha" in body and "verify" in body:
                     time.sleep(2)
                     continue
                time.sleep(1)
            
            return None, None, "Timeout"

        except Exception as e:
            logger.error(f"Error {uniprot_id}: {e}")
            return None, None, f"Error: {str(e)[:30]}"

    def save_data(self, uid, score, is_driver, status):
        with open(self.output_file, 'a', newline='') as f:
            writer = csv.writer(f)
            writer.writerow([uid, score, is_driver, status])

    def save_error(self, uid, reason, length):
        with open(self.error_file, 'a', newline='') as f:
            writer = csv.writer(f)
            writer.writerow([uid, reason, length])

    def run(self, fasta_file, max_count=None):
        sequences = list(SeqIO.parse(fasta_file, "fasta"))
        if max_count: sequences = sequences[:max_count]
        
        total = len(sequences)
        print(f"\n--- Starting FuzDrop Batch for {total} proteins ---")
        print(f"Output: {self.output_file}")
        print(f"Errors: {self.error_file}\n")

        start_time = time.time() # Start global timer

        for i, record in enumerate(sequences):
            uid = record.id.split("|")[1] if "|" in record.id else record.id
            
            score, is_driver, status = self.process_protein(uid, str(record.seq))
            
            if status == "Success":
                self.success_count += 1
                self.save_data(uid, score, is_driver, status)
            else:
                self.fail_count += 1
                self.save_data(uid, "N/A", "N/A", status)
                self.save_error(uid, status, len(record.seq))

            # --- TIMER LOGIC ---
            elapsed = time.time() - start_time
            avg_time = elapsed / (i + 1)
            remaining_items = total - (i + 1)
            est_seconds = int(avg_time * remaining_items)
            est_time_str = str(datetime.timedelta(seconds=est_seconds))

            # Print Status Line with ETA
            sys.stdout.write(f"\rProgress: {i+1}/{total} | Success: {self.success_count} | Fail: {self.fail_count} | ETA: {est_time_str} | Last: {uid}   ")
            sys.stdout.flush()
            
            time.sleep(2)
            
        print("\n\n" + "="*50)
        print("BATCH COMPLETE")
        print(f"Total Duration: {str(datetime.timedelta(seconds=int(time.time() - start_time)))}")
        print(f"Successful: {self.success_count}")
        print(f"Failed: {self.fail_count}")
        print("="*50)
        self.driver.quit()

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('fasta_file', help='Input FASTA file')
    parser.add_argument('--out', default='fuzdrop_drivers.csv', help='Output CSV')
    parser.add_argument('--err', default='fuzdrop_errors.csv', help='Error Log CSV')
    parser.add_argument('--max', type=int, help='Limit number of proteins')
    args = parser.parse_args()
    
    app = FuzDropLLPS(args.out, args.err)
    app.run(args.fasta_file, args.max)
