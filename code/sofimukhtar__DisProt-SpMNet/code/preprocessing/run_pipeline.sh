#!/usr/bin/env bash
# Rebuild the IDR2505 dataset from the DisProt FASTA, end to end.
# Needs network access (DisProt API, SIFTS, RCSB, UniProt), mkdssp on PATH.
set -euo pipefail

FASTA=${1:-data/raw/DisProt_2025_12_IDPO-GO.fasta}
WORK=data/intermediate
RESULTS=$WORK/pdb_match_results
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WORK"

# 1. DisProt regions -> UniProt accessions -> PDB entries (SIFTS)
(cd "$WORK" && python "$HERE/disprot_to_pdb.py" "$(realpath --relative-to="$WORK" "$FASTA")")

# 2. one row per protein + start-end, with the PDB entries of the protein
python "$HERE/build_unique_regions.py" "$FASTA" "$WORK/disprot_proteins_pdb.tsv" \
       --out "$WORK/DisProt_unique_regions_PDB.xlsx"

# 3. best chain per region (>=95%), then the 75-95% tier
python "$HERE/match_regions_to_pdb.py" "$WORK/DisProt_unique_regions_PDB.xlsx" --out "$RESULTS"
python "$HERE/match_regions_75_95.py" "$WORK/DisProt_unique_regions_PDB.xlsx" --results "$RESULTS"

# 4. DSSP on every matched entry; fix the ones the plain run could not handle
python "$HERE/run_dssp_all.py" --results "$RESULTS"
if [ -s "$RESULTS/dssp_files/dssp_failed.tsv" ]; then
  cut -f1 "$RESULTS/dssp_files/dssp_failed.tsv" | sort -u > "$RESULTS/dssp_files/dssp_failed_ids.txt"
  python "$HERE/fix_dssp.py" --results "$RESULTS" --ids-file "$RESULTS/dssp_files/dssp_failed_ids.txt"
else
  python "$HERE/fix_dssp.py" --results "$RESULTS"     # converts any .dssp.cif output
fi

# 5. per-residue labels, then the fixed-length arrays
python "$HERE/region_ss_final.py" "$WORK/DisProt_unique_regions_PDB.xlsx" --results "$RESULTS"
python "$HERE/build_numpy_dataset.py" --results "$RESULTS" --out data/processed/idp_dataset_L200

# 6. embeddings and splits
python "$HERE/compute_embeddings.py"
python "$HERE/make_splits.py" accession
python "$HERE/make_splits.py" fasta
until python preprocessing/all_pairs_alignment.py 3600 | grep -q '38/38'; do :; done
python preprocessing/homology_split.py
python "$HERE/make_splits.py" cluster

# 7. identity audit and supplementary manifests
python "$HERE/identity_audit.py" --level protein
python "$HERE/identity_audit.py" --level region
python "$HERE/make_manifests.py"
