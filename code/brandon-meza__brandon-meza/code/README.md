# Brandon Meza-González

Computational scientist in Kyoto, Japan. I build machine-learning models, LLM and vision-language systems, and molecular simulations, and I test each result against a control that could prove it wrong.

Program-Specific Assistant Professor, Kyoto University. PhD in Chemical Sciences (UNAM). Ten peer-reviewed papers.

## Projects

<!-- BEGIN PROJECTS -->
### Language models: training, evaluation and serving

| Project | What it shows |
|---|---|
| [chem-rl](https://github.com/brandon-meza/chem-rl) | GRPO versus rejection-sampling SFT on Qwen3-1.7B, with rewards a program checks (RDKit), plus random- and format-only-reward controls. A negative result: the 14.8-point test gain was answer-format repair; with the format ignored, no trained arm beats the base model. |
| [ja-rag-service](https://github.com/brandon-meza/ja-rag-service) | The Japanese RAG pipeline as a tested FastAPI service that cites a source or says “not found”: 63% correct on 300 questions through the API, −2.3 points against the offline evaluation on the same questions [−5.0, +0.0]. Prometheus metrics, a container, a load test and a CI retrieval-regression gate. |
| [ja-rag-cite-or-abstain](https://github.com/brandon-meza/ja-rag-cite-or-abstain) | Local Japanese retrieval-augmented generation that cites a source or answers “not found”: 65% correct on 300 questions and “not found” on 93% of unanswerable ones. Retrieval ablations with bootstrap intervals and an LLM judge calibrated against reference grades. |

### Models for video, molecules and materials

| Project | What it shows |
|---|---|
| [robot-vlm-generalization](https://github.com/brandon-meza/robot-vlm-generalization) | Fine-tunes Qwen3-VL (LoRA) on real robot video from AIRoA MoMa to recognise 17 skills: 77% accuracy versus 15% before fine-tuning, falling to 61% for unseen operators and 54% for unseen robots. Shuffled-label and text-only controls, conformal prediction sets, 4-bit inference. |
| [molgen](https://github.com/brandon-meza/molgen) | A small SELFIES transformer that generates drug-like molecules, scored with the MOSES benchmark against its published baselines (FCD/Test 0.85, several times worse than CharRNN and VAE). The metric code is checked against MOSES's published values first; two controls that must fail; property conditioning checked with RDKit. |
| [membrane-screen](https://github.com/brandon-meza/membrane-screen) | Ranks polymer membranes by CO2 permeability on the public Bath dataset, evaluated by held-out polymer (0.62 log10 Barrer, Spearman 0.72) and by held-out chemical family. A data audit found errors in the public structure column; split-conformal intervals and a shuffled-label control. |

### Molecular simulation and property modelling

| Project | What it shows |
|---|---|
| [PolyPhaseMD](https://github.com/brandon-meza/polyphasemd-release) | Unified workflow for peptide liquid–liquid phase separation: simulation, analysis and cross-force-field benchmarking across Martini 3-IDP, HPS-SS and mPiPi. GROMACS and LAMMPS back ends, with CI. |
| [pepml](https://github.com/brandon-meza/pepml-release) | Configuration-driven framework for peptide-reactivity modelling. Descriptor families must earn their place in a pre-registered ablation, with nested cross-validation and permutation-null controls. |
| [fes2xyz](https://github.com/brandon-meza/fes2xyz-release) | Turns metadynamics free-energy surfaces into minima, transition barriers and minimum-energy pathways, then maps them back to atomic structures. Reads PLUMED output. |

Also: [claude-kit](https://github.com/brandon-meza/claude-kit-release) (a toolkit for LLM coding agents: planning, validation and review skills, hooks and a status line), [j-lens](https://github.com/brandon-meza/j-lens-release) (Android, Kotlin, ML Kit) and [termtheme](https://github.com/brandon-meza/termtheme-release) (terminal theming).
<!-- END PROJECTS -->

## Tools

Python, PyTorch, Hugging Face Transformers, PEFT and TRL, scikit-learn, RDKit · GROMACS, LAMMPS, PLUMED, CP2K, ORCA · Git, CI, containers, FastAPI, HPC (SLURM, PBS).

## Links

[Website](https://brandon-meza.github.io) · [ORCID](https://orcid.org/0000-0003-4500-5721) · [Google Scholar](https://scholar.google.com/citations?user=EG8Rm0YAAAAJ&hl=en) · [researchmap](https://researchmap.jp/brandonmeza?lang=en)
