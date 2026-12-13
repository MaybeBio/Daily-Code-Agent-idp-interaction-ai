#!/bin/bash
# Re-creates picked.txt's structures: RCSB query (X-ray <= 2.0 A, one protein entity, 60-300 residues,
# released 2012-2016, one representative per 30% sequence-identity cluster), then mmCIF downloads.
# picked.txt (320 entities, random.seed(0) sample of the first 2000 representatives) is already saved,
# so only the download step is needed to rerun.
cd "$(dirname "$0")"
mkdir -p cif
cut -d_ -f1 picked.txt | sort -u | xargs -P 8 -I{} curl -s -f -m 60 -o cif/{}.cif.gz https://files.rcsb.org/download/{}.cif.gz
ls cif | wc -l
