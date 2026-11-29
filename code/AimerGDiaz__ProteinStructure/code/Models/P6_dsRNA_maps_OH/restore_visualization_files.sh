#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
shopt -s nullglob
for file in *.pdb.gz *.pqr.gz *.dx.gz; do
    if [[ ! -e "${file%.gz}" ]]; then gzip -dk -- "$file"; fi
done
