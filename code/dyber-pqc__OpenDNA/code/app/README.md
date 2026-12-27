# OpenDNA desktop app

Tauri 2 shell with a Leptos (WebAssembly) frontend. The UI calls the Rust
library crates in `../crates` through typed Tauri commands. There is no
HTTP server and no open port.

```
app/
  protocol/   IPC message types shared by backend and UI
  desktop/    Tauri backend: commands, file import, report building
  ui/         Leptos UI, built with Trunk
  xtask/      developer tasks (fetching the Mol* viewer bundle)
```

## Prerequisites

- Rust 1.95+ with the `wasm32-unknown-unknown` target
- `cargo install trunk --locked` and `cargo install tauri-cli --version "^2" --locked`
- Linux only: WebKitGTK 4.1 and its build dependencies (see the Tauri prerequisites guide)

## Run

```bash
cargo run -p xtask -- fetch-molstar   # once: downloads Mol* 5.8.0, verifies its npm sha512
cd desktop && cargo tauri dev
```

`cargo tauri build` (from `desktop/`) produces platform installers.

`cargo tauri dev` runs `cargo run -p xtask -- dev-ui`, which starts
`trunk watch` and serves `ui/dist` on port 1420 itself, rather than using
`trunk serve`. The reason is a slowness nobody has got to the bottom of:
handing the 12.8 MB development wasm bundle to the webview took tens of
seconds from `trunk serve` and from the Tauri CLI's own dev server on at
least one Windows machine, while `python -m http.server` served the same file
from the same directory in under a fifth of a second. The server in
`xtask/src/serve.rs` carries the figures. It is an improvement on the median
and not a cure: if the window is still blank for a while after it opens, the
bundle is still arriving. A UI change needs the window reloaded by hand,
since nothing injects an auto-reload script any more.

## What works

- Import PDB, mmCIF and FASTA files. Each polymer chain becomes one entry in a local SQLite database under the OS app-data directory.
- Mol* 3D view. Hovering a residue in the sequence ruler highlights it; clicking focuses the camera on it.
- Sequence properties: ProtParam-compatible values and a Kyte–Doolittle profile.
- Structure analysis per chain: DSSP, relative solvent accessibility, φ/ψ, radius of gyration, total SASA, disulfide bonds and salt bridges.
- Predictions, when trained heads are installed: solubility, disorder, solvent
  accessibility, and a stability scan that scores substitutions at one position.
  Each head reports the version that produced the number, and the panel carries
  the same caveats as the model card. With no heads installed the panel says so
  and offers nothing, rather than estimating.

The heads are looked for in the app-data directory, or wherever `OPENDNA_MODELS`
points. Design tools are not in the UI.
