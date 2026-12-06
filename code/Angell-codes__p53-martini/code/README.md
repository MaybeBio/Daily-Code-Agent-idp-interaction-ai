# Does the K120R mutation change how p53 moves? Coarse-grained simulations of full-length p53 (Martini 3)


> **Disclaimer:** I did this project with step-by-step guidance from **Claude**, an AI assistant made by Anthropic. Claude helped me choose the method, wrote the commands, settings files and analysis scripts, explained each step, and helped me fix errors and interpret the results. I ran everything myself on my laptop and wrote this README myself. This is a learning project, not peer-reviewed research.

**Related project:** [TP53 ChIP-seq and RNA-seq analysis](https://github.com/Angell-codes/TP53-ChIPseq-RNAseq-analysis-)

![p53 coloured by flexibility](https://github.com/Angell-codes/p53-martini/raw/HEAD/results/figures/p53_flexibility.png)

---

## About this project
I previously carried out a project on p53 using genomic data from next-generation sequencing (ChIP-seq and RNA-seq) [link](https://github.com/Angell-codes/TP53-ChIPseq-RNAseq-analysis-). In that project, the K120R mutant switched on the gene CDKN1A (p21) more weakly than normal p53. Here I wanted to look at the protein itself, to understand whether this mutation changes p53's structure physically, or whether its effect is more likely to come from something else, such as losing the acetylation site at lysine 120.

From my Biomolecules and Drug Design class, I learned about Martini, a coarse-grained model that groups about four atoms into one bead, and about simulating a protein inside a box of water. Salt ions (Na⁺ and Cl⁻) are added to mimic the salt concentration inside the body and to neutralise the protein's charge, and the box is repeated infinitely in all directions so that there are no walls or edges. Using Martini 3 and the GROMACS simulation software, I simulated full-length human p53 on my own laptop.

In total, I ran four separate 100 ns simulations: two of normal p53 and two of the K120R mutant. In the first pair, the mutant looked very different from normal p53: it was larger and much floppier. To test whether this was real, I repeated both simulations with different random starting conditions, and also compared the two normal p53 runs with each other as a control. The repeats showed that the big difference was due to chance: each protein ended up compact in one run and stretched out in the other, and the region around residue 120 looked the same in all four runs. So in this model, K120R did not detectably change p53's structure or movement.

## Background

### What is p53?
p53 acts like the cell's guardian, or safety manager, and is often called the "guardian of the genome". When the cell's DNA is damaged, p53 switches on genes that either stop the cell from dividing, giving it time to repair the damage, or, if the damage is too severe, make the cell self-destruct (apoptosis). This prevents a damaged cell from becoming cancerous.

p53 is the most frequently mutated gene in human cancer. If p53 is broken, damaged cells are no longer stopped: they can survive and keep dividing, collecting more mutations along the way.

The p53 protein has two folded parts: a DNA-binding domain that grips DNA, and a tetramerization domain that joins four p53 chains together. The rest of the protein, about 40% of it, consists of floppy regions with no fixed shape. These are called intrinsically disordered regions. They make p53 difficult to study with lab techniques like X-ray crystallography, which needs a rigid, ordered protein: the floppy regions don't show up. Because of this, only the separate folded domains have experimental structures, and the full-length p53 structure has never been solved. In this project, I simulated the whole protein, including these floppy regions.

### Why simulation, and why coarse-grained (Martini 3)?
The idea of a simulation is to compute the forces between all the particles and then move them forward in tiny steps of 20 femtoseconds. In my simulations, this was repeated 5 million times (100 ns in total), and a snapshot was saved every 5,000 steps. Joining these 1,001 snapshots together makes a movie of one molecule moving.

This matters for p53 because lab experiments struggle to see the floppy regions, and they usually measure an average over billions of molecules. A simulation instead shows one molecule, frame by frame, including the floppy parts.

Simulating every atom of p53 and all the water around it would be far too slow on a laptop. So I used Martini 3, which groups about 4 atoms into 1 "bead". With fewer particles, and larger time steps, the simulation runs roughly 100–1,000 times faster: each 100 ns run took about 3 hours on my laptop. The cost is that the fine details of individual atoms and their bonds are lost. However, my focus was on the overall shape and movement of the protein, which the bead model captures well.

### Why K120R?
K120R is a mutation in which the amino acid at position 120 is changed from lysine (K) to arginine (R). Lysine 120 sits on a loop of the DNA-binding domain that touches DNA. In normal p53, an enzyme can add a small chemical tag, an acetyl group, to lysine 120 after DNA damage. This acetylation helps decide which genes p53 switches on. Arginine has the same positive charge as lysine, but it cannot be acetylated. So the K120R mutation lets us ask: what happens when p53 cannot receive this tag?


In my previous project, I found that K120R weakened the response of CDKN1A (p21), a gene that p53 switches on to stop cell division: in cells with K120R, CDKN1A was expressed more weakly than with normal p53. This led to my question: is the weaker response caused by a physical change in the protein, because arginine has a different shape, or by losing the acetylation signal?


| Region | Residues | How it was treated |
|---|---|---|
| Transactivation domain (TAD) | 1–61 | Disordered (free) |
| Proline-rich region (PRR) | 64–92 | Disordered (free) |
| DNA-binding domain (DBD) | 94–292 | Folded (held by springs / elastic network) |
| Linker | 293–324 | Disordered (free) |
| Tetramerization domain (TET) | 325–356 | Folded (held by springs) |
| C-terminal domain (CTD) | 357–393 | Disordered (free) |

---

## Methods

| | |
|---|---|
| Starting structure | AlphaFold model `AF-P04637-F1-model_v6` (UniProt P04637) |
| Force field | Martini 3 (martini3001); elastic network on DBD and TET only; Martini 3 IDP settings + water bias (0.5 kJ/mol) on disordered regions |
| Mutant | K120R, made with `martinize2 -mutate A-LYS120:ARG` |
| Box | Cube ~16 nm, ~33,700 water beads, 150 mM NaCl |
| Conditions | 310 K, 1 bar |
| Runs | 4 × 100 ns (WT ×2, K120R ×2), 20 fs time step, one frame every 100 ps |
| Software | GROMACS 2026.3, vermouth/martinize2 0.15.0, insane 1.2.0, MDAnalysis, PyMOL (open source), Python 3.11, Ubuntu on Windows (WSL) |
| Speed on my laptop | ~870 ns/day (all CPU cores), ~3 hours per run |

To begin with, I downloaded the predicted structure of full-length human p53 from the AlphaFold Protein Structure Database (entry P04637), because no experimental structure of the full-length protein exists. AlphaFold isn't confident about the floppy regions, but that's fine here: the structure is only a starting point, and the simulation lets those regions move.

I then used martinize2 to turn the atoms into beads, which makes the simulation much faster. There are two important choices in this step. First, the two folded domains are held in shape by springs (an "elastic network"). Second, the floppy regions have no springs. Instead, they get special settings for disordered proteins and a small extra attraction to water, to stop them from sticking together and collapsing into a ball. For the mutant, martinize2 also changed residue 120 from lysine to arginine.

The protein was then placed in a cube about 16 nm wide, filled with water and 150 mM salt to mimic the environment inside a cell. The box is repeated infinitely in all directions, so there are no walls.

When the box is built, some beads end up squashed too close together. A step called energy minimisation pushes these beads apart. Next, in a step called equilibration, the system was warmed to body temperature (310 K) and brought to normal pressure (1 bar) over 1 ns, while the protein's backbone was held in place so the water could settle around it. Then the protein was released and simulated for 100 ns, in steps of 20 femtoseconds.

Most importantly, I ran each system twice, starting from the same structure but with different random starting speeds. A floppy protein can end up in different states purely by chance, so repeats are needed to tell whether a difference is real.


### Quality checks

| Check | WT run 1 | K120R run 1 | WT run 2 | K120R run 2 | Target |
|---|---|---|---|---|---|
| Average temperature | 309.99 K | 309.99 K | – | – | 310 K |
| Average pressure | 0.98 bar | 1.00 bar | – | – | 1 bar |
| Closest distance to own periodic image | 3.97 nm | 1.80 nm | 2.98 nm | 5.36 nm | > 1.1 nm |
| DBD RMSD (mean) | 0.15 nm | 0.13 nm | 0.13 nm | 0.13 nm | small = stable |

To make sure the simulations were trustworthy, I checked several things in every run. The average temperature was 309.99 K and the average pressure was about 1 bar, matching the body-like conditions I set (310 K and 1 bar). Because the box repeats in all directions, the protein must never come close enough to "feel" its own copy in the neighbouring box: the distance had to stay above 1.1 nm, the range at which beads interact. The closest any run came was 1.80 nm (K120R run 1, the most stretched-out run), so this never happened. Finally, the RMSD of the DNA-binding domain was small (about 0.13–0.15 nm), showing that the folded core stayed stable and didn't fall apart.


## Results

### 1. Flexibility
![Flexibility per residue](https://github.com/Angell-codes/p53-martini/raw/HEAD/results/figures/rmsf_WT1.png)
To measure flexibility, I used RMSF, which measures how much each amino acid moves around its average position during the simulation. A small value means that part is rigid; a large value means it is floppy.

The plot shows the following. As expected, the DNA-binding domain barely moves, with an RMSF of about 0.07 nm, which is less than the size of one bead. In contrast, the floppy regions move much more: about 1.5–2 nm in WT run 1, and even more in the stretched-out runs (WT run 2 and K120R run 1). The two ends of the chain, the TAD and the CTD, move the most, because they are only attached on one side, like the free end of a rope. This matches what is known about p53: these are the regions known to be disordered, and they are also the regions where AlphaFold has low confidence.

### 2. Movies of all four runs

| WT run 1 | WT run 2 |
|---|---|
| ![WT run 1](https://github.com/Angell-codes/p53-martini/raw/HEAD/results/movies/WT_run1.gif) | ![WT run 2](https://github.com/Angell-codes/p53-martini/raw/HEAD/results/movies/WT_run2.gif) |
| **K120R run 1** | **K120R run 2** |
| ![K120R run 1](https://github.com/Angell-codes/p53-martini/raw/HEAD/results/movies/K120R_run1.gif) | ![K120R run 2](https://github.com/Angell-codes/p53-martini/raw/HEAD/results/movies/K120R_run2.gif) |

*Drawn with PyMOL (scripts/render_movie.py). Blue = DNA-binding domain, green = tetramerization domain, orange = disordered regions, red = K120. 100 ns per movie, aligned on the DNA-binding domain.*

In these movies, compare WT run 1 and K120R run 2 together: the green tetramerization domain sticks to the blue core and stays there, so the protein remains compact. In WT run 2 and K120R run 1, the green domain drifts far away on its linker and the tails stretch out. The point to remember is that each protein appears once in each behaviour: it is not "normal p53 is compact and the mutant is stretched". In every run, the blue core and the red K120 look the same.

### 3. First comparison: one run each

| | WT run 1 | K120R run 1 |
|---|---|---|
| Radius of gyration | 2.74 nm | 4.27 nm |
| TET flexibility (RMSF) | 0.30 nm | 3.45 nm |
| TET touching DBD | 54% of frames | 6% |

After the first run of each, K120R looked 56% bigger: its radius of gyration increased from 2.74 nm (WT) to 4.27 nm (K120R). The radius of gyration describes how spread out the protein is; the bigger it is, the more stretched out the protein. K120R also had a much floppier tetramerization domain, suggesting a major mutation effect.

By looking at which residues were in contact, I found where the difference came from. In WT run 1, the helix of the tetramerization domain (residues about 339–353) stuck to the DNA-binding domain at residues 165–166 and 288, and stayed there for the whole run. In K120R run 1, this never happened. This one event explains everything: the compact size and the rigid tetramerization domain in WT.

I didn't trust this result, for three reasons. K120R is a very small change, swapping one positively charged amino acid for another, yet the whole protein seemed to change. The docking spot is far from residue 120. And right around residue 120, nothing changed. This made me suspect the difference was due to chance, so I ran a second round.

### 4. Repeats

| Run | Radius of gyration | TET docked on DBD? | Overall state |
|---|---|---|---|
| WT run 1 | 2.74 nm | Yes (54%) | Compact |
| WT run 2 | 3.78 nm | No (0%) | Extended |
| K120R run 1 | 4.27 nm | No (6%) | Extended |
| K120R run 2 | 2.64 nm | Yes (12%); CTD also stuck to DBD (33%) | Compact |

Contacts made by residues 110–130 (around K120): 291.4, 293.9, 291.0, 294.2. Residue 120 RMSF: 0.073–0.076 nm in all four runs.

![WT run 1 vs WT run 2](https://github.com/Angell-codes/p53-martini/raw/HEAD/results/figures/rg_compare_WT1_WT2.png)

Hence, I repeated both simulations, and the repeats showed the opposite: WT run 2 was extended (3.78 nm), while K120R run 2 was compact (2.64 nm), with the tetramerization domain and the CTD tail stuck to the core. The roles reversed, so each protein was compact once and extended once.

The key control was comparing WT run 1 with WT run 2. These two runs of the same protein showed a big difference. If two runs of the same protein can differ that much, the WT vs K120R difference can't be credited to the mutation.

Locally, the mutation had no effect: the contacts made by residues 110–130 (around position 120) were almost identical in all four runs (about 291–294), and the flexibility at residue 120 stayed at 0.073–0.076 nm.

A few more observations, each seen in only one or two runs: residue 288, at the end of the DNA-binding domain right next to the linker, was part of the docking site in both compact runs, so it may be a sticky spot in this model. In K120R run 2, the end of the CTD tail (residues 391–392) stuck to residue 241 in the L3 loop, a loop that binds DNA.

## Conclusion

To answer the question: in this model, K120R did not detectably change p53's structure or movement. The differences between runs came from random docking and collapse events that happened in both the normal and the mutant protein. This suggests that the weaker CDKN1A response of K120R cannot be explained by a change in the structure of p53 on its own. This points to the other possibilities: the loss of acetylation, or a change in how p53 grips DNA, which I plan to test in a further project.

What I learned is that a single simulation run is unreliable, because big differences can appear purely by chance. Repeats, and comparing a protein with itself, helped me avoid a wrong conclusion.

## Limitations
This project has some limitations that come from the method. Martini is a coarse-grained model, so atoms are merged into beads, and there are no individual atoms or hydrogen bonds. This means I can study the overall shape and movement of p53, but not detailed chemistry, such as exactly how lysine or arginine touches other residues. The folded domains are also held in shape by springs, so they cannot unfold or change shape, and the helices and strands are fixed for the whole simulation. Hence, for example, the TAD cannot form the helix it makes when it binds MDM2. The real DNA-binding domain also holds a zinc ion, which was not included; the springs keep the shape instead.

Another limitation is that I simulated only one p53 chain, while in cells p53 works as a tetramer of four chains. The tetramerization domain has an oily surface (residues such as F341, L344 and L348) that normally sticks to the other chains. In my simulation, this surface had nothing to pair with, so it probably stuck to the DNA-binding domain instead. This means the docking I saw is likely an artefact of simulating one chain alone. In addition, Martini 3 is known to make disordered proteins too compact; the extra attraction to water reduces this, but may not fully fix it.

Finally, there was no DNA in my simulations, even though K120 touches DNA directly, so any effect of K120R on DNA binding could not be seen. The mutant was also built from the normal p53 shape, which is reasonable for a small change like lysine to arginine. I only ran two 100 ns simulations per system, which is not enough to measure how often the docking happens; more and longer runs would be needed. Also, molecules move faster in Martini than in reality, so 100 ns in the simulation is not exactly 100 ns of real time.

## Next steps

The first continuation of this project is to add DNA, to see how p53 binds to it and whether K120R changes this. For this, I will use all-atom simulations of the DNA-binding domain, since the question is about how a single amino acid touches DNA, and the coarse-grained beads are too simple to show that. I will simulate the DNA-binding domain on two kinds of DNA: a p21-like site, which is rich in A and T bases and which p53 binds tightly, and a BAX-like site, which is rich in G and C bases and which p53 binds more weakly. Each will be simulated with normal p53 and with K120R. A study by Farkas et al. (2021) found that K120R loses binding to the weaker, BAX-like sites but keeps binding to the stronger, p21-like ones. My simulations will test whether this can be seen at the molecular level, and whether K120R changes how p53 grips the p21 (CDKN1A) site, which links back to the weaker CDKN1A response I found in my genomics project.

Second, additional repeats will be added, so that the results are not driven by pure chance. With three to five runs of each system, instead of two, I can measure how often events like the docking of the tetramerization domain actually happen, for example "in 2 out of 5 runs", and compare normal p53 and K120R more reliably.

Finally, a possible later step is to study a different mutation, Y220C, together with the drug rezatapopt. Y220C makes the DNA-binding domain unstable, and rezatapopt is designed to bind to the mutant protein and restore its normal shape. This would connect my work to a real approach for restoring p53 function in cancer.

---

## How to reproduce

Detailed explanations: [`docs/explained.md`](https://github.com/Angell-codes/p53-martini/blob/HEAD/docs/explained.md), [`docs/commands_explained.md`](https://github.com/Angell-codes/p53-martini/blob/HEAD/docs/commands_explained.md), [`docs/troubleshooting.md`](https://github.com/Angell-codes/p53-martini/blob/HEAD/docs/troubleshooting.md), [`docs/pymol.md`](https://github.com/Angell-codes/p53-martini/blob/HEAD/docs/pymol.md).

**1. Install**
```bash
conda create -n martini -c conda-forge python=3.11 gromacs -y
conda activate martini
pip install vermouth insane mdtraj MDAnalysis matplotlib "setuptools<81"
conda install -c conda-forge pymol-open-source -y
```

**2. Structure:** download the PDB file from https://alphafold.ebi.ac.uk/entry/P04637 as `p53_af.pdb` and check `grep " CA " p53_af.pdb | wc -l` prints 393.

**3. Martini 3 force field**
```bash
wget https://cgmartini-library.s3.ca-central-1.amazonaws.com/1_Downloads/ff_parameters/martini3/martini_v300.zip
wget https://cgmartini-library.s3.ca-central-1.amazonaws.com/1_Downloads/ff_parameters/martini3/martini_v3.0.0_ions_v1.itp
wget https://cgmartini-library.s3.ca-central-1.amazonaws.com/1_Downloads/ff_parameters/martini3/martini_v3.0.0_solvents_v1.itp
unzip martini_v300.zip && cp martini_v300/martini_v3.0.0.itp .
```

**4. Coarse-grain** (add `-mutate A-LYS120:ARG` for the mutant)
```bash
martinize2 -f p53_af.pdb -x p53_cg.pdb -o topol.top -name p53 \
  -ff martini3001 -dssp -p backbone \
  -elastic -ef 700 -el 0.5 -eu 0.9 -eunit 94:292,325:356 \
  -id-regions 1:93 293:324 357:393 \
  -water-bias -water-bias-eps idr:0.5
```

**5. Water and salt**
```bash
insane -f p53_cg.pdb -o system.gro -p insane.top -pbc cubic -d 3 -sol W -salt 0.15
sed -i 's/NA+/NA /g; s/CL-/CL /g' system.gro
```
Then write `system.top` (see [`topology/system.top`](https://github.com/Angell-codes/p53-martini/blob/HEAD/topology/system.top)).

**6. Minimise, equilibrate, run**
```bash
gmx grompp -f mdp/em.mdp -c system.gro -p system.top -o em.tpr && gmx mdrun -deffnm em -v
gmx grompp -f mdp/eq.mdp -c em.gro -r em.gro -p system.top -o eq.tpr && gmx mdrun -deffnm eq -v
gmx grompp -f mdp/md.mdp -c eq.gro -t eq.cpt -p system.top -o md.tpr
nohup gmx mdrun -deffnm md > md_run.out 2>&1 &
```
Repeats: [`scripts/run_reps.sh`](https://github.com/Angell-codes/p53-martini/blob/HEAD/scripts/run_reps.sh). Restart after an interruption: `gmx mdrun -deffnm md -cpi md.cpt`.

**7. Checks**
```bash
printf "Temperature\nPressure\n\n" | gmx energy -f md.edr -o energy.xvg
echo "Protein" | gmx mindist -s md.tpr -f md.xtc -pi -od mindist.xvg
```

**8. Analysis**
```bash
printf "Protein\nProtein\n" | gmx trjconv -s md.tpr -f md.xtc -o p53_protein.xtc -pbc mol -center
printf "Protein\nProtein\n" | gmx trjconv -s md.tpr -f md.xtc -o p53_protein.gro -pbc mol -center -dump 0
python scripts/analyze.py p53_protein.gro p53_protein.xtc --label WT --out results_WT
python scripts/compare.py results_WT results_K120R --labels WT K120R --out compare_WT_K120R
```

## Repository contents

```
├── README.md
├── environment.yml           software versions
├── mdp/                      GROMACS settings (em, eq, md)
├── topology/system.top       example topology
├── scripts/                  run_all.sh, run_reps.sh, analyze.py, compare.py, make_movie.py, render_movie.py
├── docs/                     explanations, every command explained, PyMOL notes, troubleshooting
└── results/
    ├── summaries/            text output for every run and comparison
    └── figures/              plots and images
```
Trajectories, the Martini force-field files and the AlphaFold model are not included.

## References

- Souza, P.C.T. et al. Martini 3: a general purpose force field for coarse-grained molecular dynamics. *Nature Methods* 18, 382–388 (2021). doi:10.1038/s41592-021-01098-3
- Souza, P.C.T. et al. *Nature Communications* (2025). doi:10.1038/s41467-025-58719-0
- Kroon, P.C. et al. Martinize2 and Vermouth. *eLife* (2024). doi:10.7554/eLife.90627
- Thomasen, F.E. et al. Improving Martini 3 for disordered and multidomain proteins. *J. Chem. Theory Comput.* (2022).
- Wassenaar, T.A. et al. *J. Chem. Theory Comput.* 11, 2144–2155 (2015). (insane)
- McGibbon, R.T. et al. *Biophys. J.* 109, 1528–1532 (2015). (mdtraj)
- Abraham, M.J. et al. *SoftwareX* 1–2, 19–25 (2015). (GROMACS)
- Michaud-Agrawal, N. et al. *J. Comput. Chem.* 32, 2319–2327 (2011). (MDAnalysis)
- Jumper, J. et al. *Nature* 596, 583–589 (2021); Varadi, M. et al. *Nucleic Acids Res.* (2024). (AlphaFold)
- Wells, M. et al. *PNAS* 105, 5762–5767 (2008). (p53 structure and disordered TAD)
- Farkas, M. et al. *Nature Communications* 12, 484 (2021). doi:10.1038/s41467-020-20783-z (K120R and DNA binding)

## License

Scripts and settings files: MIT License (see `LICENSE`). The Martini force field, the AlphaFold model and all software belong to their respective authors.
