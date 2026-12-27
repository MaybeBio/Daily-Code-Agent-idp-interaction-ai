---
license: other
license_name: opendna-community-1.0
license_link: https://github.com/dyber-pqc/OpenDNA/blob/main/LICENSE-MODELS.md
library_name: opendna
tags:
  - protein
  - biology
  - protein-language-model
  - solvent-accessibility
  - burial
  - rsa
  - per-residue
  - regression
datasets:
  - dyber-pqc/opendna-burial
base_model: facebook/esm2_t30_150M_UR50D
---

# OpenDNA burial head

Predicts, for each residue, how solvent-exposed it is.

This is a small head trained on **frozen** [facebook/esm2_t30_150M_UR50D](https://huggingface.co/facebook/esm2_t30_150M_UR50D) embeddings. It is not a fine-tuned language model: the embedding model is unchanged, and only the head below was trained.

## Using it

These are not transformers weights and no `AutoModel` will load them. They are read by [OpenDNA](https://github.com/dyber-pqc/OpenDNA), which is a single binary with no runtime to install — take it from the [releases page](https://github.com/dyber-pqc/OpenDNA/releases) or build it with `cargo build --release -p opendna-cli`.

```bash
hf download dyber-pqc/opendna-burial --local-dir models
export OPENDNA_MODELS=$PWD/models

# confirm the download is intact: the weights are hashed against the
# digest recorded in their metadata
opendna models

opendna predict --task burial -i candidates.fasta -o burial.csv
```

The output carries the head version, the embedding model, the device and the limitations below as `#` comments, and a `burial.manifest.json` beside it records the digests of what went in and what came out. The first run downloads the embedding model; after that `opendna stage` makes a directory that works with no network at all.

`opendna models` checks that the file is the one it claims to be. `opendna selftest` goes further and re-runs the heads over a known sequence to check they reproduce recorded values — worth doing, and it tests whichever heads are installed, so this one on its own is enough. It reports the checks it could not make and why.

## Inputs and outputs

**Input.** Per-residue ESM-2 embeddings. Sequences longer than the embedding model's limit are covered by overlapping windows.

**Output.** Relative solvent accessibility per residue: the residue's accessible area over the theoretical maximum for that amino acid, so roughly 0 in the core and roughly 1 fully exposed. The output is squashed into [0, 1.25], because a negative area is not a thing and the theoretical maxima are occasionally exceeded.

## Results

| Metric | Validation | Test | Baseline (test) |
|---|---|---|---|
| MAE | 0.095 | 0.106 | 0.191 |
| Pearson r | 0.790 | 0.755 | — |
| RMSE | 0.136 | 0.147 | 0.223 |
| Spearman ρ | 0.808 | 0.770 | — |

A — in the baseline column means the metric is undefined for that baseline, not unmeasured. This baseline predicts the same value for every input, so it has no correlation with the truth.

Baseline: Predicting the training-set mean accessibility for every residue.

Validation chose the epoch that was kept (epoch 2 of 12 run). The test split was evaluated once, afterwards. Splits come from the dataset builder, which clusters by sequence identity so near-identical proteins cannot appear on both sides.

Train 7,363 domains over 547 independent groups; validation 970 over 91; test 909 over 126.

**The row count is not the sample size, and neither is the domain count.** The unit that matters is the connected component over CATH topology and sequence cluster that the splits are built on, and these 7,363 domains cover **547 of the 1,006** such components available — 181 before the head was retrained. That is thin coverage of fold space, and the external figures above are what it costs. Raising the sample tenfold, which tripled component coverage, moved those figures by 0.01 to 0.02 Pearson; the working is under [Training](#training).

### Against published benchmarks

Three sets, scored against NetSurfP's own accessibility values, Pearson because that is what their Table 2 reports:

| Set | Targets | Residues | This head | NetSurfP-2.0 | NetSurfP-3.0 |
|---|---|---|---|---|---|
| CB513 | 511 | 84,336 | **0.749** | 0.791 | 0.793 |
| TS115 | 115 | 29,704 | **0.583** | 0.771 | 0.776 |
| CASP12 | 21 | 7,256 | **0.439** | 0.728 | 0.707 |

**Read the spread before the numbers.** The gap to NetSurfP widens from 0.04 on CB513 to 0.19 on TS115 to 0.29 on CASP12, while their own figures barely move across the same three sets. Whatever makes the later sets harder costs this head about five times what it costs them. Reporting CB513 alone would have been flattering and wrong.

Length does not explain it: TS115 is the shorter set and scores 0.17 worse. Nor does windowing past the embedder's 1024-residue limit, which touches one target in TS115, one in CASP12 and none in CB513. Nor does chain context: CB513 has more non-A chains than either. Nor the normalisation convention, which moves the three figures by 0.0007, 0.0002 and 0.012.

**Relatedness to the training data does not explain the spread, and this was measured rather than assumed or bounded.** Each set was searched with `mmseqs` against the 7,363 sequences this head actually trained on, at the same 30% identity and 80% coverage the build clustered with. That is a direct count, not an upper bound inferred from the whole of CATH. The share of targets with a training relative is **25.4% for CB513 (130 of 511), 6.1% for TS115 (7 of 115), and 0% for CASP12 (0 of 21)**, which tracks the scores. Scoring CB513 over only the 381 targets with *no* training relative gives **0.7407, against 0.7492 for the full set**: relatedness is worth about 0.009 Pearson here, so it inflates the easy set slightly and cannot account for a 0.29 gap. CASP12 has no training relative at all, so the hardest figure on this page is uncontaminated by construction, and it is the lowest one.

An earlier head trained on 751 domains showed *no* such effect — removing related CB513 targets slightly raised its score. Growing the training pool tenfold is what turned a null result into a small positive one, which is the direction to expect and worth stating plainly rather than reporting only the flattering earlier version.

**What does explain it, measured against a baseline with nothing to hide.** A trivial Kyte-Doolittle hydrophobicity lookup — no training, no parameters — scores 0.410, 0.388 and 0.293 on the three sets. So part of the spread is intrinsic: accessibility on the later sets is simply less predictable from sequence composition, for anything. Set beside that baseline:

| | CB513 | TS115 | CASP12 | Retained |
|---|---|---|---|---|
| Trivial hydrophobicity | 0.410 | 0.388 | 0.293 | 71.5% |
| This head | 0.749 | 0.583 | 0.439 | **58.7%** |
| NetSurfP-2.0 | 0.791 | 0.771 | 0.728 | 92.0% |

As lift over that baseline, this head falls from 1.83x to 1.50x while NetSurfP rises from 1.93x to 2.48x. **This head adds least where it is needed most**: close to the state of the art on the easy set, closer to a lookup table than to NetSurfP on the hard one.

Two candidate remedies have now been tested and both are ruled out. Adding alignment profiles: giving the same trivial model a profile instead of a single sequence helps *less* on the harder sets (gain 0.057, 0.048, 0.037), and CASP12's alignment depth is slightly higher than CB513's, not lower. Adding training data: the pool was raised from 751 to 7,363 domains, 9.9x the labelled residues, and the external figures moved 0.010, 0.009 and 0.023 — real, but about a fifteenth of the CASP12 gap for ten times the data. What remains is a small network on *frozen* embeddings, against NetSurfP-2.0 trained end to end on 10,337 proteins. On this evidence the limit is the frozen representation and the head's capacity, not the breadth of what it has been shown.

**So treat the held-out figures above with suspicion.** The held-out Spearman on this page is 0.770. On CASP12 the pooled Spearman is 0.380. The held-out split was drawn from the same pool as the training data, which bounds sequence identity without removing shared ancestry at the fold level, and on this evidence it overstates generalisation by roughly a factor of two. Retraining did not change that ratio: the head kept 57.8% of its held-out Pearson on CASP12 before and 58.2% after, so ten times the data bought accuracy without buying generalisation. **0.439 Pearson on CASP12 is the most defensible estimate of what this head does on a protein nobody has seen before.**

**Shared ancestry at the fold level does not explain it either, and that is now measured rather than listed as a gap.** Each evaluation chain was given a CATH 4.4 classification where CATH holds an identical copy of part of it, and each set was split by whether that topology also appears among the 7,363 training domains. If fold overlap were inflating the headline figure, the shared stratum would score better than the rest. It does not.

| Set | Classified | Share a training topology | Pearson, shared | Pearson, classified but not shared |
|---|---:|---:|---:|---:|
| CB513 | 459 of 511 | 375 | 0.7479 | 0.7536 (84 targets) |
| TS115 | 35 of 115 | 27 | 0.6334 | 0.6196 (8 targets) |
| CASP12 | 1 of 21 | 1 | 0.5321 (1 target) | no such target |

On CB513, where the comparison rests on enough targets to mean anything, sharing a training topology scores **0.7479** against **0.7536** for the chains CATH classifies into a topology training never saw — the shared group is *slightly worse*. TS115 points the other way by a similar margin (0.6334 against 0.6196) on 8 targets rather than 84. Neither difference is big enough to carry an argument, and that is the result: the ordering of these three figures is not fold memorisation, any more than it was sequence identity.

**What this cannot settle.** A chain goes unclassified unless CATH 4.4 holds an identical copy of part of it, and CATH 4.4 predates most of TS115 and all but one target of CASP12: 35 of 115 TS115 chains and 1 of 21 CASP12 chains carry a classification at all. Unclassified means CATH has not reached the structure, not that the fold is new, so the third stratum this check prints is not a control group and the CASP12 row rests on a single protein. The claim supported here is the narrow one: among chains whose fold is known, knowing it was in training does not predict a better answer.

Reproduce it with `scripts/bench_burial.py`; the method is in [BENCHMARKS.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/docs/BENCHMARKS.md).

## Training

| | |
|---|---|
| Embedding model | `facebook/esm2_t30_150M_UR50D` (640 dimensions, frozen) |
| Optimiser | AdamW, learning rate 0.001 |
| Batch size | 256 |
| Seed | 20260101 |
| Dataset | [`dyber-pqc/opendna-burial`](https://huggingface.co/datasets/dyber-pqc/opendna-burial) |
| Data licence | CC BY 4.0 (CATH v4.4.0); the coordinates it is computed from are CC0 1.0 (wwPDB) |
| Training set | 7,363 CATH domains over 547 independent split components, 1,023,468 labelled residues |

### What a tenfold increase in training data bought

The head was first trained on 751 domains. The external figures were poor enough to raise an obvious question — whether the head was simply starved of data — so the sample was raised tenfold and the head retrained with every other setting held fixed: same embedder, same optimiser, learning rate, batch size and seed. The old 939 domains are a strict subset of the new 9,242, so this is more of the same population and not a different one; the buried fraction held at 52.7% against 52.8%.

Count the breadth properly before reading the result. Domains are not independent units: the 751 covered **181** independent split components and the 7,363 cover **547**, so the domains grew 9.8x while independent fold coverage grew **3.0x**. Only 1,006 components exist in the pool, so 1.84x more is all that remains.

| | 751 domains | 7,363 domains |
|---|---|---|
| Labelled residues, training split | ~111,000 | 1,023,468 |
| Independent split components | 181 | **547** |
| Held-out Pearson | 0.721 | **0.755** |
| Held-out Spearman | 0.737 | **0.770** |
| Held-out MAE | 0.115 | **0.106** |
| CB513 | 0.739 | **0.749** |
| TS115 | 0.574 | **0.583** |
| CASP12 | 0.416 | **0.439** |
| CASP12, 90% interval coverage | 0.654 | 0.644 |
| Held-out Pearson retained on CASP12 | 57.8% | 58.2% |

**The answer is no, and it is worth being precise about why.** Held-out accuracy improved by 0.034 Pearson. The external sets moved by 0.010, 0.009 and 0.023 — real improvements, kept because they are improvements, but roughly a fifteenth of the CASP12 gap in exchange for 9.9x the labelled residues and 3x the independent components. The fraction of held-out performance that survives the move to CASP12 did not change at all. Interval coverage out of domain did not improve, and on CASP12 it fell slightly.

Two further facts bound what more of the same data could do. The head still peaked at epoch 2 and overfitted steadily after, exactly as the 751-domain head peaked at epoch 4: ten times the data did not buy it more epochs before it began memorising. And the pool is nearly exhausted in the dimension that matters — 1,006 independent components exist in the `structures` train split and 547 are already covered, so sampling all of CATH would add at most 1.84x more folds. Since 3x more folds bought 0.023 on CASP12, 1.84x is not going to close a gap of 0.29. The untested part of the data hypothesis is also the unreachable part.

So this experiment is reported as a negative result with a small positive residue. It cost a few hours of compute and it closed off the cheapest hypothesis, which is worth more than leaving it open.

### Licence of these weights

CATH is CC BY 4.0 and wwPDB coordinates are CC0, neither of which places a condition on the licence of derived work. **So the data did not decide this, and the licence below is a choice rather than an inheritance.**

These weights are under the [OpenDNA Community Model Licence 1.0](https://github.com/dyber-pqc/OpenDNA/blob/main/LICENSE-MODELS.md): research, evaluation and internal use are free and need no permission; shipping them to a third party in a product, or serving predictions from them over a network to anyone outside your own organisation, needs a commercial agreement. The earlier releases of this head were Apache-2.0 and that grant cannot be withdrawn from the files it was given with.

Worth knowing what the restriction does not buy. This head is under 1 MB and trains in minutes on CATH v4.4.0, which anybody can download, with the recipe in [training/README.md](https://github.com/dyber-pqc/OpenDNA/blob/main/training/README.md) and a fixed seed. Anyone determined to have these numbers can retrain them without this file. The licence asks the people who would rather not to talk to us first; it is not a moat, and the dataset work and the measurements beside it are the part that is actually hard to reproduce.

Cite the dataset. That is the dataset licence's requirement and is not ours to waive.

### Reproducing this run

Download the dataset from [`dyber-pqc/opendna-burial`](https://huggingface.co/datasets/dyber-pqc/opendna-burial) into `datasets/out/burial/`, or rebuild it from its upstream sources with the `datasets/` workspace of the [OpenDNA repository](https://github.com/dyber-pqc/OpenDNA) — the dataset card lists every source file with its SHA-256. Then, from `training/`:

```bash
cargo run --release -p opendna-train -- embed --task burial
cargo run --release -p opendna-train -- train --task burial \
    --batch-size 256 --learning-rate 0.001 --seed 20260101
```

The hyperparameters are spelled out above even where they match the current defaults, so the command reproduces *this* run rather than whatever the defaults happen to be later.

Both commands take `--datasets <dir>` if the dataset is not at the default `../datasets/out`. Embedding is cached, so the second run of either command is cheap.

## Limitations

- Labels come from a single chain of a crystal or NMR model, so a residue that forms an inter-chain interface in an obligate oligomer is labelled exposed. The head learns that convention and will do the same.
- Trained on single-segment CATH domains whose sequence could be located in current coordinates, which excludes discontinuous domains — about one in eight of CATH — and entries substantially revised since CATH v4.4.0. The training distribution is biased toward simple, stable structures.
- Accessibility is a property of a fold. For a sequence with no stable structure the number is still produced and still means nothing; read it alongside the disorder head rather than alone.
- The metrics are pooled over residues, and residues within a domain are strongly correlated because neighbours share a local environment. The effective sample size is nearer the number of domains than the number of residues, so small differences between splits are noise.
- Trained on frozen embeddings, so accuracy is bounded by what ESM-2 already encodes about the position.

## Intended use

Ranking and triage during protein engineering: comparing candidate mutations or constructs against each other. It is not a substitute for measurement, and it should not be used to make claims about a specific protein without experimental confirmation.

## Citation

The training data comes from:

> Sillitoe, I. et al. CATH: increased structural coverage of functional space. Nucleic Acids Research 49, D266-D273 (2021).
>
> The labels are computed from wwPDB coordinates and normalised by the theoretical maxima of: Tien, M. Z. et al. Maximum allowed solvent accessibilites of residues in proteins. PLOS ONE 8, e80635 (2013).

Please cite that work as well as this model.

## How wrong the number is likely to be

A point estimate invites being read as a measurement. These intervals say how wide the range around it has to be, fitted by split conformal prediction on the validation split: the half-width is whatever the residuals require, with no assumption about the shape of the error.

| Confidence | Interval | Coverage achieved on held-out data |
|---|---|---|
| 50% | ±0.064 RSA | 44.4% |
| 80% | ±0.159 RSA | 76.5% |
| 90% | ±0.227 RSA | 87.7% |

Mean absolute error on the same split is 0.106 RSA.

**Out of domain these intervals do not hold.** Measured against the three NetSurfP sets, the 90% band covers 0.769 on CB513, 0.701 on TS115 and **0.644** on CASP12, where this page claims 0.877. Mean absolute error goes from 0.1062 held out to 0.1940 on CASP12, 83% worse. Reaching 90% coverage on CASP12 would need a half-width of **±0.447** rather than ±0.227 — most of a 0 to 1 scale. Read every number in this section as holding for proteins resembling the training pool, and as optimistic by roughly a quarter of its nominal coverage otherwise. `scripts/bench_burial.py coverage` reproduces it.

Training on ten times the data did not improve this, and on the hardest set made it marginally worse: the 90% band covered 0.654 of CASP12 before and 0.644 after, and the half-width CASP12 would have needed barely moved, from ±0.4473 to ±0.4466. Because held-out error fell while out-of-domain error did not, the inflation grew from 72% to 83%. Accuracy and calibration came apart here, and only one of them improved.

The achieved column is there because it differs from the nominal one, and it can differ either way. A conformal guarantee assumes the calibration and held-out sets are exchangeable, and this project's splits are deliberately not: the dataset builder clusters by sequence identity so that near-identical proteins cannot straddle a split, which makes the held-out set systematically more distant than a random sample. That is the right way to build the splits, and the cost is that the guarantee is approximate. The measured column is the one to believe, in whichever direction it points. On this head it points the same way at every level: the intervals cover less than they say, so read each one as the lower bound of a range that ought to be wider.

It rests on fewer observations than the residual count suggests. Residuals from one domain are correlated — neighbouring residues share a local environment and whatever the head has got wrong about that fold — so the effective number of independent observations behind each quantile is nearer the number of domains in the split than the number of residues. The dataset card records both.

The half-width is constant, which is the method's main limitation: the interval is wider than it needs to be where the head is reliable and narrower than it should be where it is not.
