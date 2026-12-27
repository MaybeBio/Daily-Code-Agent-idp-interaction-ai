#!/bin/sh
# The interface CAID's harness is given.
#
#   opendna-caid <input.fasta> <output-dir>
#
# Writes, under <output-dir>:
#
#   disorder/<accession>.caid   one file per target, their four-column format
#   timings.csv                 sequence,milliseconds, one row per target
#   provenance.txt              what produced the above
#
# Nothing else is written and nothing is read from the network. Both paths are
# arguments, because their guidelines ask for no hard-coded paths and because a
# harness that cannot choose where output lands cannot run two methods at once.
#
# The embedding model is NOT in this image. CAID asks that protein language
# models be kept out and mounted or precomputed, so the directory holding it is
# named by OPENDNA_EMBEDDER and must be mounted read-only at run time:
#
#   docker run --rm --network none \
#       -v "$PWD/in:/in:ro" -v "$PWD/out:/out" \
#       -v /srv/esm2_t30_150M_UR50D:/embedder:ro \
#       opendna-caid /in/targets.fasta /out
#
# That directory needs exactly the two files `opendna stage --to <dir>` writes:
# config.json and model.safetensors, for facebook/esm2_t30_150M_UR50D.
set -eu

fail() {
    echo "opendna-caid: $1" >&2
    exit "${2:-2}"
}

[ "$#" -eq 2 ] || fail "usage: opendna-caid <input.fasta> <output-dir>"

input=$1
outdir=$2
embedder=${OPENDNA_EMBEDDER:-/embedder}
heads=${OPENDNA_HEADS:-/opt/opendna/heads}
threads=${OPENDNA_THREADS:-4}

[ -r "$input" ] || fail "cannot read the input FASTA at $input" 4
[ -d "$embedder" ] || fail "no embedding model directory at $embedder. CAID's guidelines keep
protein language models out of the container, so this must be mounted. It needs the two files
\`opendna stage --to <dir>\` writes for facebook/esm2_t30_150M_UR50D: config.json and
model.safetensors. Set OPENDNA_EMBEDDER to mount it elsewhere." 3
for f in config.json model.safetensors; do
    [ -r "$embedder/$f" ] || fail "$embedder is mounted but has no readable $f" 3
done

# One directory holding both halves, assembled from read-only mounts rather
# than written into either of them. The heads are baked in -- they are 3.4 MB
# of our own trained weights, not a public database -- and the embedder is
# linked in from wherever it was mounted.
models=${TMPDIR:-/tmp}/opendna-models
rm -rf "$models"
mkdir -p "$models"
for f in disorder.safetensors disorder.metadata.json; do
    [ -r "$heads/$f" ] || fail "no $f in $heads. This image was built without the trained
weights: caid/Dockerfile takes a HEADS build argument and CI builds it with a placeholder,
because the weights are published separately and are not in git. Rebuild with the default
--build-arg HEADS=models on a machine that has them." 3
done
# `if`, not `&&`: under `set -e` a trailing false test ends the script, and an
# unmatched glob here would exit 1 with nothing said.
for f in "$heads"/*; do
    if [ -e "$f" ]; then
        ln -s "$f" "$models/$(basename "$f")"
    fi
done
ln -s "$embedder" "$models/embedder"

mkdir -p "$outdir"

# --offline so a missing mount is an error here rather than a download
# attempt; --threads because `nproc` in a container reports the host's cores
# and not the share a scheduler granted.
exec opendna \
    --models "$models" \
    --offline \
    --threads "$threads" \
    --no-manifest \
    predict \
    --task disorder \
    --input "$input" \
    --format caid \
    --caid-dir "$outdir" \
    --timings "$outdir/timings.csv"
