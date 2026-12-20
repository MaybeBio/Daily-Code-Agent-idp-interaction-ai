# Scientific computing samples

I use molecular simulations to study protein conformations, binding sites and polymer condensates. These three code samples show how I check what I can infer from the data.

| Example | Start with | Check |
| --- | --- | --- |
| [Binding sites](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/README.md) | [GrASP preprocessing](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/mapping.py) and [the pocket encoder interface](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/inference.py) | [Which residues contact GDP in 1AS3?](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/demo.py) |
| [Protein conformations](#how-much-separation-survives-the-projection) | [Cluster evaluation](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/ensemble/evaluation.py) and [pairwise distances](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/ensemble/distances.py) | [A four-point counterexample](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/ensemble/demo.py) |
| [Polymer condensates](#what-stabilises-during-equilibration) | [GROMACS diagnostics](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/martini/plot_xvg.py) and [simulation parameters](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/martini/equil.mdp) | [Synthetic time series](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/tests/test_diagnostics.py) |

## Run locally

From the repository root in a fresh Python environment (tested with Python 3.10), run

```sh
python -m pip install -r requirements.txt
python -m pocket_sample.demo
python -m ensemble.demo
python -m unittest discover -s tests -v
```

Both demos and the tests run on CPU using the included data. No trajectory downloads, trained models or GROMACS installation are needed.

## Which residues line the GDP pocket?

[<img src="https://github.com/MaximeTheisen/scientific-computing-samples/raw/HEAD/figures/grasp-1as3.png" width="950" alt="Protein structure, GrASP scores and crystallographic GDP in 1AS3. The predicted pocket and GDP contact set share 23 residues.">](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/figures/grasp-1as3.png)

In collaboration with Alex Howarth at Transition Bio, I adapted TETHER to encode pockets from ligand-free simulation frames. The first challenge was deciding which residues to pass to the model. The [preprocessing code](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/mapping.py) groups high-scoring surface atoms and maps them back to residues in the original frame.

The [walkthrough](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/README.md) uses a crystal structure where we can check the answer. Starting from saved GrASP scores for the protein alone, the code finds a pocket containing 26 residues. Counting residues within 5 Å of the crystallographic GDP also gives 26. Only 23 appear in both sets.

The demo stops at residue selection. The [standalone version of `forward_p_only()`](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/inference.py) shows how I pass pockets to an encoder and keep track of their source frames. The [tests](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/tests/test_pocket_inference.py) check which atoms reach the encoder.

## How much separation survives the projection?

Each point on the map represents a protein conformation from a molecular dynamics trajectory. Two frames with backbone angles of +179° and -179° differ by only 2° around the circle. [Encoding each angle as sine and cosine](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/ensemble/features.py) preserves that proximity. The optional trajectory reader uses MDTraj.

For each projection, k-means assigned frames to eight groups in 2D. [The evaluation code](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/ensemble/evaluation.py) holds those labels fixed and changes only how it measures distance. First it uses the 2D map. Then it uses the original backbone features. This comparison follows the approach of [Appadurai et al. (2023)](https://doi.org/10.1021/acs.jctc.3c00224).

A frame has a high silhouette score when it is closer, on average, to its own group than to the nearest competing group. A score near zero suggests overlap. A negative score means another group is closer on average. The table reports the mean across frames.

| Partition of 1,610 frames | Silhouette in 2D | Silhouette in backbone feature space |
| --- | ---: | ---: |
| t-SNE followed by k-means, k = 8 | 0.725 | 0.318 |
| UMAP followed by k-means, k = 8 | 0.567 | 0.163 |

Both partitions look more distinct in the maps where they were fitted. The t-SNE partition also has the higher silhouette in the original space for this run. These scores were recomputed from saved labels, embeddings and a common distance matrix. They do not establish that the groups are kinetically stable states.

### A four-point example

[<img src="https://github.com/MaximeTheisen/scientific-computing-samples/raw/HEAD/figures/projection.png" width="800" alt="With both coordinates, point A is closer to C in the other group than to B in its own group. Keeping only x collapses A and B into a single point.">](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/figures/projection.png)

The [demo](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/ensemble/demo.py) groups the corners by column. Point A is 6 units from its partner B but only 2 from C. Hide the vertical coordinate and each group collapses to a point. The labels stay the same, yet the mean silhouette rises from -0.306 to 1.000. The [test](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/tests/test_projection.py) checks these values against distances calculated by hand. This example isolates the effect of discarding information. The real projections use nonlinear transformations.

### Conformations in the simulation

[<img src="https://github.com/MaximeTheisen/scientific-computing-samples/raw/HEAD/figures/backbone-dihedrals.png" width="460" alt="Seven views of backbone conformations grouped by k-means, HDBSCAN, k-medoids or VAMPnet">](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/figures/backbone-dihedrals.png)

**Reading the figure.** The table corresponds to the top row. Each central scatter plot links clusters to representative conformations around the edge. Lower rows show alternative assignments on the same layouts. Colours identify clusters within a panel. Click the image to inspect the full figure.

## What stabilises during equilibration?

[<img src="https://github.com/MaximeTheisen/scientific-computing-samples/raw/HEAD/figures/vesicle.png" width="280" alt="Cutaway of a POPC vesicle enclosing red polyaspartate and yellow polylysine chains">](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/figures/vesicle.png)

The [VMD rendering script](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/martini/render_movie_prod.tcl) cuts away part of the POPC membrane to reveal 100 polyaspartate chains in red and 100 polylysine chains in yellow. Each chain has 100 residues.

During the last quarter of a 50 ns equilibration run, the mean temperature was 298.1 K, close to the [298.15 K set point](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/martini/equil.mdp). Stable temperature and density alone cannot establish that polymer rearrangement has stopped.

The [diagnostic plotter](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/martini/plot_xvg.py) reads GROMACS XVG traces, converts time units, centres moving averages and reports the mean and standard deviation of the final quarter of raw samples. With matching `equil_*.xvg` files in the working directory, run

```sh
python martini/plot_xvg.py --prefix equil --temperature-target 298.15 --pressure-target 1
```

[<img src="https://github.com/MaximeTheisen/scientific-computing-samples/raw/HEAD/figures/uncoated.png" width="650" alt="Six panels showing structural and thermodynamic measurements for an uncoated polymer condensate">](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/figures/uncoated.png)

**Separate system without a membrane.** The radius of gyration decreases from about 15 to 12 nm over the displayed interval. This illustrates a structural measurement that complements bulk thermodynamic diagnostics. The panels span different time windows.

The polymer setup draws on the Marrink Lab’s [Polyply tutorial on liquid–liquid phase separation](https://github.com/marrink-lab/polyply_regression_tests/blob/main/examples/liquid_liquid_phase_separation/PolyplyTutorial.ipynb).
