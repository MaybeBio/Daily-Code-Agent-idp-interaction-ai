

This page is your deep-dive gateway into the **AlphaFold-based** family of conformational sampling methods within the *awesome-AI4MolConformation-MD* curated repository. Rather than re-explaining how AlphaFold predicts structure, we dissect the cataloged body of work that **repurposes AlphaFold-family models (AF2, AF3, OpenFold3, Boltz-2) as conformational ensemble generators** — covering 58 paper entries spanning 2022–2026 plus one standalone tool, all indexed in a single section of the repository's README. If you are an intermediate developer deciding which technique to adopt or which codebase to fork, this page gives you the taxonomy, the era boundaries, the domain coverage, and the runnable entry points.

Sources: [README.md](/README.md#L3-L4), [README.md](/README.md#L2885-L3134)

## Where This Page Sits in the Repository

The repository is deliberately minimal: a single 5,078-line `README.md` serving as the entire knowledge base, a GPL license, and one figure directory. The catalog page you are reading corresponds to the `### AlphaFold-based` subsection (lines 2885–3133), which is nested under the `## Deep Learning-molecular conformations` super-section (line 2851) — the README region that the catalog maps to the *Generative Conformation Modeling* category. It sits between the `### AI-QuantumChem` section (line 2668) and the `### Autoregressive-Based` section (line 3134), and is reachable from the master menu via the `[AlphaFold-based](#alphaFold-based)` link (line 24).

```
项目结构（.）
├── LICENSE                  # GPL
├── README.md                # 5,078 lines — the entire curated list
│   └── ### AlphaFold-based  # L2885–L3133 ← this documentation page
└── figure/
    ├── README               # "AlphaFold reveals the structure of the protein universe"
    └── afpro.png            # hero figure, referenced at README line 7
```

The repository's hero figure frames the conceptual backdrop for this entire section — AlphaFold as the key that unlocked the protein universe, and the cataloged methods as the push to unlock its *dynamics*:

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Note that the list is explicitly marked **"Updating ..."** (line 10), so entry counts cited here are a verified snapshot of the current revision.

Sources: [README.md](/README.md#L1-L10), [README.md](/README.md#L24), [README.md](/README.md#L2851), [README.md](/README.md#L2668), [README.md](/README.md#L3134), [figure/README](/figure/README#L1-L2)

## The Problem Space: From Static Prediction to Ensemble Generation

The section's intellectual center of gravity is visible in its own entries: AlphaFold2's predictions of fold-switched conformations are documented as being **driven by structure memorization** (training-set contamination, cataloged with benchmark code at `ncbi/AF2_benchmark` and `porterll/CFold_AF2`), and companion work explains how mutations shift AlphaFold's predictions. This is the motivating failure mode the entire section responds to — a model that returns one dominant structure per sequence cannot, by default, represent allosteric states, fold-switching, or disordered ensembles. The cataloged methods all attack this limitation by intervening at a specific point in the predict-generate pipeline.

Sources: [README.md](/README.md#L3042-L3044), [README.md](/README.md#L3066-L3068), [README.md](/README.md#L2970-L2972)

The 59 entries decompose cleanly into four intervention points, forming the conceptual architecture of this page:

```mermaid
flowchart TB
    SEQ["amino-acid sequence"] --> IN["1 · Input-space perturbation<br/>MSA clustering · subsampling · masking<br/>template bias · DEER / NMR / SAXS restraints"]
    IN --> MODEL[("AF2 · AF3 · OpenFold3 · Boltz-2")]
    MODEL --> REP["2 · Representation manipulation<br/>pair-representation scaling · latent control"]
    MODEL --> GEN["3 · Generative-process biasing<br/>repulsive diffusion bias · metadynamics-style bias<br/>GNM-guided annealed sampling"]
    REP --> ENS{{"conformational ensemble"}}
    GEN --> ENS
    MODEL --> ENS
    ENS --> POST["4 · Physics-based reranking<br/>Boltzmann ranking · MD relaxation<br/>flow-matching decoding"]
    POST --> ENS
```

Sources: [README.md](/README.md#L2885-L3133)

## Method Family Atlas

The table below is the operational core of this page — every cataloged technique is an instance of one of these families, and knowing the family tells you the integration cost: input-space methods wrap the standard inference pipeline, while representation and generative-process methods require access to model internals.

| Family | Intervention Point | Representative Cataloged Entries | Code Available |
|---|---|---|---|
| Sequence-space perturbation | MSA construction & depth | AF_Cluster, subsampled AF2, sequence masking, AF_ClaSeq, MSA-perturbation for AF3 | ✅ `HWaymentSteele/AF_Cluster`, `GMdSilva/...`, `iamysk/AFsample2`, `enmingxing244/AF_ClaSeq` |
| Experiment-guided sampling | Input restraints / templates | DEERFold, AlphaFold-NMR, BilboMD (SAXS), LIT-AlphaFold, experiment-guided AF3 | ✅ `CAAIPD/DEERFold`, `RPIBioinformatics/AlphaFold-NMR`, `bl1231/bilbomd`, `LIT-CCM-lab/LIT-AlphaFold` |
| Representation manipulation | Network internals | Pair-representation scaling (AF3 & Boltz-2), ConforNets (OpenFold3 latents) | ✅ `suzuki-2001/pair-representation-scaling` |
| Generative-process biasing | Diffusion / sampler stage | AF3-RED (repulsive bias), OF3-metadynamics, GNMCADS | ✅ `OkazakiLab/af3_red`, `sbhakat/OF3-metadynamics`, `ahmedselim2017/af3_gnmcads` |
| Physics hybrids & reranking | Post-prediction reweighting | AF2-RAVE, af2rave, AlphaFlow, AF+MD for NarK | ✅ `tiwarylab/af2rave`, `bjing2016/alphaflow`, `tiwarylab/alphafold2rave` |

Sources: [README.md](/README.md#L2885-L3133)

**Sequence-space perturbation** is the section's most densely populated family, anchored by the landmark *Predicting multiple conformations via sequence clustering and AlphaFold2* (Nature 2024, `AF_Cluster`) and its companion comparison resource for benchmarking all AF2 sampling methods side by side. The family's shared mechanic is deliberately varying the multiple-sequence-alignment input — clustering homologs, sub-sampling depth, masking sequences, or exploiting "sequence purification" (AF_ClaSeq) — so that shallow-MSA alternative states escape the dominant-structure attractor. The AF3 era extends the same lever with systematic studies of MSA-perturbing methods for AlphaFold3.

> [!TIP]
> MSA manipulation is inference-time only — it requires no retraining or model weights access, which is why it is the most replicated technique in the section and the lowest-friction starting point for a developer with only public AF2 parameters.

Sources: [README.md](/README.md#L3106-L3108), [README.md](/README.md#L3078-L3080), [README.md](/README.md#L3098-L3100), [README.md](/README.md#L3086-L3088), [README.md](/README.md#L2910-L2912), [README.md](/README.md#L2918-L2920)

**Experiment-guided sampling** redirects AlphaFold toward measurement-consistent ensembles by injecting experimental information as inputs: DEER distance distributions guide ensemble generation (DEERFold), NMR chemical-shift data exposes hidden structural states (AlphaFold-NMR), SAXS drives the BilboMD web pipeline, and template bias with explicit constraints steers AF2 toward GPCR active states (LIT-AlphaFold). The family's ceiling is set by a cataloged critical assessment — NMR-measured gradations in protein dynamics are reported as not well represented by AF2 models — which is precisely why reweighting hybrids (below) exist.

Sources: [README.md](/README.md#L2998-L3000), [README.md](/README.md#L3014-L3016), [README.md](/README.md#L2950-L2952), [README.md](/README.md#L3006-L3008), [README.md](/README.md#L3026-L3028)

**Physics hybrids and reranking** treat AlphaFold output as proposal samples rather than final answers: AlphaFold2-RAVE and its successor af2rave apply Boltzmann ranking to AF2-generated ensembles, transporter NarK studies integrate AlphaFold directly with molecular dynamics for efficient sampling, and energetic-frustration analysis (a structure-based physics lens) predicts conformational motions from AF2 predictions. AlphaFlow occupies a special position here — it is the section's bridge to the flow-matching family, retraining the AF2 module as a flow-matching decoder for full ensemble generation.

Sources: [README.md](/README.md#L3110-L3112), [README.md](/README.md#L2994-L2996), [README.md](/README.md#L3082-L3084), [README.md](/README.md#L3070-L3072), [README.md](/README.md#L3102-L3104)

## AF2 Era vs. AF3 Era: The Intervention Surface Migrates Inward

Reading the section chronologically reveals a structural shift in *where* methods intervene. The 2022–2024 wave (24 entries) works almost exclusively on the input side; the 2025–2026 wave (34 entries) increasingly opens up model internals — a direct consequence of AF3's diffusion-based generative architecture replacing AF2's recycling-dominated structure module.

| Dimension | AF2 Era (2022–2024) | AF3 Era (2025–2026) |
|---|---|---|
| Primary lever | MSA depth, templates, input restraints | Diffusion module bias, pair representations, latent control |
| Canonical techniques | AF_Cluster clustering, subsampled AF2, AFsample2, DEER/NMR guidance | AF3-RED repulsive bias, pair-representation scaling, ConforNets latents |
| Representative outputs | Alternative transporter/receptor states, kinase landscapes | Multi-state generation for complexes, guided measurement-consistent ensembles |
| Ecosystem artifacts | af2_conformations, AF_Cluster, AFsample2 code | AFsample3, OF3-metadynamics, AlphaConformers.jl, GNMCADS |
| Cataloged anchors | af2_conformations (2022, first entry) | AFsample3, enhanced-sampling AF3, experiment-guided AF3 (2026 frontier) |

> [!TIP]
> When porting an AF2-era sampling technique to AF3, check whether its mechanism lives in the MSA/embedding stage or the generative stage — cataloged AF3-era work shows the successful ports bias the diffusion sampler directly (repulsive bias, pair-representation scaling) rather than replicating MSA tricks verbatim.

Sources: [README.md](/README.md#L3122-L3124), [README.md](/README.md#L2906-L2908), [README.md](/README.md#L2946-L2948), [README.md](/README.md#L2962-L2964), [README.md](/README.md#L2898-L2900), [README.md](/README.md#L2888)

## Application Domains Captured in the Section

The section is not purely methodological — it documents where AlphaFold-based sampling has demonstrably landed. GPCR state modeling (active-state GPCRs, GPCR conformational states) and kinase conformational landscapes form the largest pharmacological cluster; intrinsically disordered proteins get a dedicated sub-lineage including AlphaFold-Multimer for disordered regions and atomic-resolution IDP ensembles; and antibody work appears as VHH discovery with AF3-guided structural prioritization and TCR-pMHC modeling.

| Domain | Cataloged Focus | Anchor Entries |
|---|---|---|
| GPCRs | Active/inactive state generation, druggable state space | LIT-AlphaFold, GPCR_AlphaFold |
| Kinases | State-specific inhibitor discovery, kinase landscape mapping | AF2 kinase landscape, kinome state-specific screening, masking/subsampling kinases |
| IDPs & IDRs | Disordered ensembles, multimer-scale IDR dynamics | AlphaFold-IDP, AFM-IDR, atomic-resolution IDP ensembles |
| Antibodies & immune | VHH prioritization, TCR-pMHC modeling | AF3-guided VHH discovery, NetTCRfold |
| Fold-switching & allostery | Alternative folds, memorization limits | Cfold, CFold_AF2, allosteric-transition challenge benchmark |
| Folding pathways | Path prediction from sequence alone | PathFold, AlphaFolding |

Sources: [README.md](/README.md#L3006-L3008), [README.md](/README.md#L3022-L3024), [README.md](/README.md#L3114-L3116), [README.md](/README.md#L3034-L3036), [README.md](/README.md#L2966-L2968), [README.md](/README.md#L2914-L2916), [README.md](/README.md#L3062-L3064), [README.md](/README.md#L2926-L2928), [README.md](/README.md#L2986-L2988)

## Developer Onramp: Runnable Entry Points

For immediate hands-on work, these cataloged repositories offer the shortest path from clone to conformational ensemble, ordered roughly by setup friction:

| Tool / Repo | Technique Family | What You Get |
|---|---|---|
| `HWaymentSteele/AF_Cluster` | MSA clustering | Ensemble generation by sequence-cluster MSA perturbation |
| `iamysk/AFsample2` | MSA masking/subsampling | Multiple conformational states via AF2 input variation (AFsample3 extends this to AF3) |
| `delalamo/af2_conformations` | Input perturbation | Sampling alternative transporter/receptor states — the section's earliest entry (2022) |
| `tiwarylab/af2rave` | Physics reranking | AF2 ensemble generation with physics-based (Boltzmann) reweighting |
| `bjing2016/alphaflow` | Flow-matching hybrid | AF retrained as flow-matching ensemble generator |
| `LIT-CCM-lab/LIT-AlphaFold` | Template bias + constraints | GPCR active-state modeling with explicit protein constraints |
| `suzuki-2001/pair-representation-scaling` | Representation manipulation | Conformational bias in AF3 and Boltz-2 via pair representation scaling |
| `OkazakiLab/af3_red` | Diffusion biasing | Repulsive-bias enhanced sampling inside AF3's diffusion module |
| AFflecto (web, `moma.laas.fr/applications/AFflecto`) | Ensemble generation | Zero-install web server for AF-model-derived flexible-protein ensembles |

Sources: [README.md](/README.md#L3106-L3108), [README.md](/README.md#L3086-L3088), [README.md](/README.md#L3122-L3124), [README.md](/README.md#L2994-L2996), [README.md](/README.md#L3102-L3104), [README.md](/README.md#L3006-L3008), [README.md](/README.md#L2946-L2948), [README.md](/README.md#L2906-L2908), [README.md](/README.md#L3018-L3020)

One curation caveat for anyone bibliometrically mining this section: a handful of entries appear twice in variants — the AF3 repulsive-bias work is listed both as a 2026 JACS Au paper and its bioRxiv preprint, and the DEER-guided work appears as both the 2025 *Nature Communications* DEERFold paper and its 2024 preprint. Deduplicate by code repository, not by title, when building a reading list.

Sources: [README.md](/README.md#L2906-L2908), [README.md](/README.md#L2934-L2936), [README.md](/README.md#L2978-L2980), [README.md](/README.md#L2998-L3000), [README.md](/README.md#L3030-L3032)

## Navigating Further

This page is one node in the *Generative Conformation Modeling* cluster, and its boundaries are intentional: pure generative-architecture papers belong to sibling pages, while AlphaFold-applied-as-sampler work lives here. Continue your path with these catalog links:

- **Recap foundations first**: [Reviews & Survey Literature](4-reviews-and-survey-literature) — the cataloged *From static structures to conformational ensembles* survey frames everything on this page.
- **The architectures behind the samplers**: [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) for the AF3 diffusion-module mechanics, and [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models) to go deeper on AlphaFlow's home territory.
- **Adjacent generative families**: [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models) and [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) for non-AlphaFold ensemble generators.
- **Apply what you build**: [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics), [Antibody Conformational Dynamics](26-antibody-conformational-dynamics), and [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) — where the GPCR, kinase, VHH, and complex-assembly entries on this page are contextualized by application domain.
- **Benchmark before you trust**: [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) for ensemble repositories to validate your generated states against.
