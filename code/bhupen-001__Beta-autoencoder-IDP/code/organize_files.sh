#!/usr/bin/env bash
# Sort the files of your working folder into the folders of the beta-autoencoder-idp repository.
#
# Usage:  bash organize_files.sh <working-folder> <repository-folder> [--dry-run] [--move]
#   e.g.  bash organize_files.sh ~/bhupi ~/beta-autoencoder-idp --dry-run
#
#   --dry-run  only show what would be done
#   --move     move instead of copy (default: copy, your working folder stays untouched)
#
# Existing files in the repository are never overwritten.
# The code (get_distances.py, betaAE2.py) is already in the repository under scripts/;
# only normalize.py is copied (to scripts/02_normalize.py).
# Everything that is not part of the repository is listed at the end.

set -euo pipefail

SRC="${1:?usage: bash organize_files.sh <working-folder> <repository-folder> [--dry-run] [--move]}"
DEST="${2:?usage: bash organize_files.sh <working-folder> <repository-folder> [--dry-run] [--move]}"
shift 2

MODE="cp"; DRY=0
for opt in "$@"; do
    case "$opt" in
        --move)    MODE="mv" ;;
        --dry-run) DRY=1 ;;
        *) echo "Unknown option: $opt"; exit 1 ;;
    esac
done

[[ -d "$SRC" ]]  || { echo "Working folder not found: $SRC"; exit 1; }
[[ -d "$DEST" ]] || { echo "Repository folder not found: $DEST"; exit 1; }

shopt -s nullglob
declare -A HANDLED=()

# place <file-or-glob> <sub-folder> [new-name]
place() {
    local pattern="$1" subdir="$2" newname="${3:-}" found=0 f name target
    for f in "$SRC"/$pattern; do
        found=1
        name="$(basename "$f")"
        HANDLED["$name"]=1
        target="$DEST/$subdir/${newname:-$name}"
        if [[ -e "$target" ]]; then
            echo "  exists, skipped : $subdir/$(basename "$target")"
        elif [[ $DRY -eq 1 ]]; then
            echo "  would $MODE  $name  ->  $subdir/$(basename "$target")"
        else
            mkdir -p "$DEST/$subdir"
            "$MODE" "$f" "$target"
            echo "  $MODE  $name  ->  $subdir/$(basename "$target")"
        fi
    done
    [[ $found -eq 1 ]] || echo "  not found       : $pattern"
}

echo "== GROMACS input -> data/raw"
for f in prot.gro prodrun.xtc prodrun_nopbc.xtc prodrun.gro prodrun.tpr index.ndx; do
    place "$f" data/raw
done

echo "== Features -> data/features"
for f in idp_distances2nd.npy idp_distances3nd.npy X_scaled.npy scaler.save; do
    place "$f" data/features
done

echo "== Normalisation script -> scripts/02_normalize.py"
place normalize.py scripts 02_normalize.py

echo "== Results"
place "latent_coordinates*.npy"    results/latent_coordinates
place "latent_scatter*.png"        results/latent_scatter
place "free_energy_landscape*.png" results/free_energy
place "training_loss*.png"         results/training_loss

# already contained in the repository (as scripts/01_get_distances.py and scripts/03_train_beta_vae.py)
HANDLED["get_distances.py"]=1
HANDLED["betaAE2.py"]=1

echo
echo "== Not part of the repository (left where they are):"
left=0
for f in "$SRC"/*; do
    [[ -f "$f" ]] || continue
    [[ -n "${HANDLED[$(basename "$f")]:-}" ]] && continue
    echo "  $(basename "$f")"; left=1
done
[[ $left -eq 1 ]] || echo "  (none)"

echo
echo "Next:"
echo "  1. Open scripts/02_normalize.py and change its input/output paths to data/features/"
echo "     (input: idp_distances*.npy, output: X_scaled.npy and scaler.save)."
echo "  2. Check the file sizes before 'git add'  (GitHub limit: 100 MB per file)."
