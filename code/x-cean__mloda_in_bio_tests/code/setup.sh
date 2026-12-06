#!/usr/bin/env bash
# One-shot setup for a fresh clone. Idempotent: safe to re-run.
#
# Prerequisites you must install yourself:
#   Linux (Debian/Ubuntu): sudo apt install python3.12-venv default-jre
#   macOS (Homebrew):      brew install python@3.12 openjdk
set -euo pipefail

cd "$(dirname "$0")"

PSCORE_TGZ_URL="https://cdn.elifesciences.org/articles/31486/elife-31486-code2-v2.tgz"

step() { printf '\n=== %s ===\n' "$1"; }

if [ "$(uname)" = "Darwin" ]; then
  py_hint="brew install python@3.12"; java_hint="brew install openjdk"
else
  py_hint="sudo apt install python3.12-venv"; java_hint="sudo apt install default-jre"
fi

step "Checking prerequisites"
# The dependency pins target 3.12; a bare python3 may be newer (3.13 on many
# Macs), so prefer the exact version when it is installed.
PYTHON=$(command -v python3.12 || command -v python3 || true)
[ -n "$PYTHON" ] || { echo "ERROR: no python3 found. Run: $py_hint" >&2; exit 1; }
"$PYTHON" -m ensurepip --version >/dev/null 2>&1 || {
  echo "ERROR: $PYTHON has no venv support. Run: $py_hint" >&2
  exit 1
}
command -v java >/dev/null 2>&1 && java -version >/dev/null 2>&1 || {
  echo "ERROR: no Java runtime (PLAAC needs one). Run: $java_hint" >&2
  exit 1
}
echo "$("$PYTHON" --version 2>&1) at $PYTHON, java present"

step "Creating .venv and installing pinned dependencies"
[ -d .venv ] || "$PYTHON" -m venv .venv
.venv/bin/pip install --quiet --upgrade pip
.venv/bin/pip install --quiet -r requirements.txt
echo "installed"

step "Fetching the PScore database (135 MB unpacked, not in git)"
if [ -d vendor/pscore/DBS ]; then
  echo "already present, skipping"
else
  tmp=$(mktemp -d)
  trap 'rm -rf "$tmp"' EXIT
  echo "downloading the eLife 31486 supplement (~26 MB)..."
  # progress bar only on a terminal; it renders as line noise in logs
  if [ -t 1 ]; then curl_progress=(--progress-bar); else curl_progress=(-sS); fi
  curl -fL "${curl_progress[@]}" -o "$tmp/pscore.tgz" "$PSCORE_TGZ_URL"
  tar -xzf "$tmp/pscore.tgz" -C "$tmp"
  src=$(find "$tmp" -maxdepth 3 -type d -name DBS | head -1)
  [ -n "$src" ] || { echo "ERROR: no DBS directory inside the archive" >&2; exit 1; }
  mkdir -p vendor/pscore
  mv "$src" vendor/pscore/DBS
  echo "unpacked to vendor/pscore/DBS"
fi

step "Verifying"
.venv/bin/python -m pytest tests/ -q

cat <<'DONE'

Setup complete. Generate the FUS figure with:

    .venv/bin/python main.py --uniprot P35637

A bare symbol can match many species, so pass an accession or an organism:

    .venv/bin/python main.py FUS --organism 9606
    .venv/bin/python cli.py            # interactive, prompts for organism
DONE
