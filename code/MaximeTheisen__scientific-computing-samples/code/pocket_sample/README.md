# Which residues line the GDP pocket?

In my work with Alex Howarth at Transition Bio, I adapted [TETHER](https://openreview.net/forum?id=y0XrjhWUCv) to embed pockets from molecular dynamics frames without a bound ligand. In an apo simulation there is no ligand to tell us where to look. I used [GrASP](https://doi.org/10.1021/acs.jcim.3c01698) to score surface atoms, then grouped them into pockets and recovered the residue identifiers in the original frame.

Here I use a structure where we know where the ligand sits. [PDB 1AS3](https://www.rcsb.org/structure/1AS3) contains a G protein bound to GDP. The detector used the protein coordinates with GDP removed. The protein retains its bound conformation, so this example tests the processing of the scores on a known site. It cannot establish how well the detector works on apo trajectories.

[![Chain A of 1AS3, its surface atom scores and a close-up of the predicted pocket with GDP in gold.](https://github.com/MaximeTheisen/scientific-computing-samples/raw/HEAD/figures/grasp-1as3.png)](../figures/grasp-1as3.png)

## Reproduce the comparison

Install the [dependencies](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/requirements.txt) and run these commands from the repository root.

```sh
python -m pocket_sample.demo
python -m pocket_sample.plot_demo
python -m unittest discover -s tests
```

The [demo](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/demo.py) starts from the saved scores. It finds one cluster of 92 atoms spanning 26 residues. Only after pocket detection does it read GDP. A residue counts as a contact if any of its heavy atoms lies within 5 Å of any GDP heavy atom in three dimensions.

| Residues on chain A | Count | Colour in figure | Residue numbers |
| --- | ---: | --- | --- |
| In both sets | 23 | Teal | 42–48, 150, 151, 175–179, 181, 200, 269, 270, 272, 273, 325–327 |
| Predicted pocket only | 3 | Pink | 202, 203, 204 |
| GDP contact only | 3 | Blue | 41, 271, 324 |

Both sets contain 26 residues. Checking the count alone would miss all six differences. The two definitions need not agree exactly. An atom can sit in a dense patch of high scores yet fall outside the distance cutoff. The [figure](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/plot_demo.py) marks each residue at its Cα for readability, even when a side chain makes the contact.

## From surface scores to the original residues

1. **Find the scored atoms.** The [mapping code](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/mapping.py) uses `atom_indices[surf_mask]` to locate 1,398 scored atoms in the MOL2 coordinates. The protein PDB contains 2,640 heavy atoms.
2. **Recover the original residue IDs.** A KD-tree matches each selected coordinate to a PDB atom in the same coordinate system. The files happen to agree in atom order here. The [regression test](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/tests/test_grasp.py) reverses the PDB records to check that the result is independent of that order. The example requires unique matches within 0.01 Å.
3. **Group the atoms.** I used DBSCAN on atoms scoring above 0.3, with a neighbourhood radius of 5 Å and a minimum of five atoms including the centre. This radius measures distances between protein atoms. The separate GDP comparison measures distances from protein to ligand. The original GrASP paper uses average-linkage clustering.
4. **Select the pocket.** Each cluster indexes a filtered array. `pos_idx[cl]` recovers the original score rows, which identify the residues. Selecting all atoms of those 26 residues gives 189 protein atoms.

## Where TETHER comes in

I added a `forward_p_only()` path to call the pocket encoder without a ligand. The [standalone interface](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/inference.py) shows how I keep each pocket associated with its source frame when batching inputs. It accepts a caller-supplied encoder operating on coordinates. The research model uses pocket graphs. The [interface tests](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/tests/test_pocket_inference.py) check which coordinates reach the encoder. The GDP comparison runs entirely upstream of this step.

## Data

The [protein](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/data/1as3_protein.pdb) and [GDP](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/data/1as3_gdp.pdb) files contain coordinate subsets from [1AS3](https://doi.org/10.2210/pdb1AS3/pdb), provided under the [wwPDB CC0 policy](https://www.wwpdb.org/about/usage-policies). The [saved GrASP output](https://github.com/MaximeTheisen/scientific-computing-samples/blob/HEAD/pocket_sample/data/1as3_grasp.npz) contains the class probabilities (positive class in column 1), zero-based atom indices, surface mask and MOL2 coordinates in angstroms. No model downloads are required.
