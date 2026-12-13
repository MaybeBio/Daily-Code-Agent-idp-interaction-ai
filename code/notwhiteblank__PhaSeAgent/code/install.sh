#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd -P "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PHASEAGENT_HOME="${PHASEAGENT_HOME:-$HOME/.local/share/phaseagent}"
BIN_DIR="${PHASEAGENT_BIN_DIR:-$HOME/.local/bin}"
DEV_MODE=false

for arg in "$@"; do
  case "$arg" in
    --dev)
      DEV_MODE=true
      ;;
    --help|-h)
      echo "Usage: ./install.sh [--dev]"
      echo "  --dev    Symlink $BIN_DIR/phaseagent -> $REPO_ROOT/bin/phaseagent"
      echo "  default  Install wrapper to $BIN_DIR/phaseagent and initialize $PHASEAGENT_HOME layout"
      exit 0
      ;;
    *)
      echo "Unknown option: $arg" >&2
      exit 1
      ;;
  esac
done

mkdir -p "$BIN_DIR"
mkdir -p \
  "$PHASEAGENT_HOME/envs" \
  "$PHASEAGENT_HOME/project-envs" \
  "$PHASEAGENT_HOME/scratch-envs" \
  "$PHASEAGENT_HOME/pkgs" \
  "$PHASEAGENT_HOME/resources" \
  "$PHASEAGENT_HOME/data"

if [ "$DEV_MODE" = true ]; then
  ln -sfn "$REPO_ROOT/bin/phaseagent" "$BIN_DIR/phaseagent"
  echo "Linked dev entrypoint: $BIN_DIR/phaseagent -> $REPO_ROOT/bin/phaseagent"
else
  cat > "$BIN_DIR/phaseagent" <<EOF
#!/usr/bin/env bash
set -euo pipefail
export PHASEAGENT_APP_DIR="\${PHASEAGENT_APP_DIR:-$REPO_ROOT}"
export PHASEAGENT_HOME="\${PHASEAGENT_HOME:-$PHASEAGENT_HOME}"
exec "$REPO_ROOT/bin/phaseagent" "\$@"
EOF
  chmod +x "$BIN_DIR/phaseagent"
  echo "Installed entrypoint: $BIN_DIR/phaseagent"
fi

echo "Initialized PHASEAGENT_HOME layout at: $PHASEAGENT_HOME"
