# ThermoIDP Web Scorer

Static, browser-only web app for **ThermoIDP**, built with Vite, React, and TypeScript. It runs the exact amino-acid chemistry scorer and AlphaFold2 confidence-gated AI fusion right on your device (`< 2 ms` for mutation lists, `< 6 ms` for full `19 × L` scans).

Deploys directly to Cloudflare Pages (`Build command: npm run build`, `Build output directory: dist`).

## Local Setup & Checks

```bash
npm install
npm run test:parity   # Checks < 1e-12 match with Python thermoidp across 167 mutations x 3 modes + fusion
npm run build         # Type-checks (tsc -b) and builds the static app in dist/
npm run dev           # Starts the local dev server
```

## Links

- **Paper (Zenodo):** https://doi.org/10.5281/zenodo.24708774
- **GitHub:** https://github.com/ChimdinduDenalexOrakwue/thermoidp
- **Author:** Chimdindu Denalex Orakwue ([ORCID: 0009-0003-9851-042X](https://orcid.org/0009-0003-9851-042X)) · MIT
