"""Download the sequences and basic annotations of the TNTome proteins from UniProt.

Run from inside 01_protein_table/:   python3 02_fetch_sequences.py [file with one UniProt accession per line]
Reads:   protein_ids.txt (default; written by 01_extract_ids.py)
Writes:  sequences/tnt_proteins.fasta, results/uniprot/annotations.tsv
Needs network access (UniProt ID-mapping service). If the download fails, nothing is written.
"""
import requests
import time
import sys
import os

# 1. Accept input file from the terminal (defaults to 'protein_ids.txt')
input_file = sys.argv[1] if len(sys.argv) > 1 else 'protein_ids.txt'

print(f"Fetching sequences from {input_file}...")

# Read protein IDs
try:
    with open(input_file, 'r') as f:
        protein_ids = [line.strip() for line in f if line.strip()]
except FileNotFoundError:
    print(f"Error: Could not find the input file '{input_file}'.")
    sys.exit(1)

print(f"Fetching sequences for {len(protein_ids)} proteins...")

# UniProt REST API - batch fetch
url = 'https://rest.uniprot.org/idmapping/run'

# Submit job
response = requests.post(
    url,
    data={
        'ids': ','.join(protein_ids),
        'from': 'UniProtKB_AC-ID',
        'to': 'UniProtKB'
    }
)

job_id = response.json().get('jobId')
if not job_id:
    print(f"Error submitting job: {response.text}")
    sys.exit(1)
    
print(f"Job submitted: {job_id}")

# Poll for results
status_url = f'https://rest.uniprot.org/idmapping/status/{job_id}'
while True:
    status_response = requests.get(status_url)
    status = status_response.json()
    
    if status.get('jobStatus') in ('NEW', 'RUNNING'):      # not finished yet
        print("Job running... waiting...")
        time.sleep(3)
    else:
        break

# Get FASTA results
results_url = f'https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{job_id}'
fasta_response = requests.get(results_url, params={'format': 'fasta'})
n_seq = fasta_response.text.count('>') if fasta_response.status_code == 200 else 0
if n_seq == 0:
    print(f"Error: UniProt returned no sequences (HTTP {fasta_response.status_code}): {fasta_response.text[:200]}")
    print("Nothing was written.")
    sys.exit(1)

# --- FIX 1: Create the 'sequences' folder if it doesn't exist ---
os.makedirs('sequences', exist_ok=True)

# Save FASTA
with open('sequences/tnt_proteins.fasta', 'w') as f:
    f.write(fasta_response.text)

print(f"✓ Saved {n_seq} sequences to: sequences/tnt_proteins.fasta")

# Get annotations
print("\nFetching annotations...")
annot_response = requests.get(
    results_url,
    params={
        'format': 'tsv',
        # Adding standard helpful fields in case they were truncated in the original
        'fields': 'accession,id,gene_names,protein_name,length' 
    }
)

if annot_response.status_code != 200 or annot_response.text.count('\n') < 2:
    print(f"Error: UniProt returned no annotations (HTTP {annot_response.status_code}): {annot_response.text[:200]}")
    print("The annotation file was not written.")
    sys.exit(1)

# --- FIX 2: Create the 'results/uniprot' folders if they don't exist ---
os.makedirs('results/uniprot', exist_ok=True)

# Save Annotations
with open('results/uniprot/annotations.tsv', 'w') as f:
    f.write(annot_response.text)

print(f"✓ Saved annotations to: results/uniprot/annotations.tsv")
print("\nProcess Complete!")
