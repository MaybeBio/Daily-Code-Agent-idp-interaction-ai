# Evidence: Biased Free-Energy Support Assessment

Engine fields, version-dependent commands, and source passages behind the main decision. For the decision route see [SKILL.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-biased-estimate/SKILL.md); for the executable case see [scripts/check_case.py](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-biased-estimate/scripts/check_case.py).

## Umbrella support

PLUMED 21.3, Exercise 4 ¶67 (https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html):

Plan enough windows to span the target CV range and check overlap in the sampled distributions before combining them. [PLUMED umbrella sampling, Exercise 4](https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html)

This defines support as consecutive overlap plus region coverage. It does not fix an overlap magnitude.

PLUMED 21.3, Objectives ¶4:

Use a multisimulation estimator such as WHAM with the actual window biases and sampled records. [PLUMED umbrella sampling](https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html)

WHAM combines windows; it does not generate evidence that hidden states were visited.

Enhanced sampling review, PDF page 20 ¶159 (https://arxiv.org/pdf/2202.04164):

A static restraint changes Boltzmann weights. At fixed temperature its CV marginal is proportional to the unbiased marginal times `exp(−β U_i(s))`. [PLUMED umbrella sampling](https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html)

Conditions: harmonic restraint, Gaussian kernel. Flat-bottom or other restraint forms change the kernel and must be reported (¶159 also notes flat-bottom/indicator-function variants).

### WHAM estimator inputs

PLUMED 21.3, Exercise 2 ¶35 lists `REWEIGHT_BIAS`/`LOGWEIGHTS` alongside `DUMPGRID` outputs for biased and reweighted grids (`fes_phi_biased1.dat`, `fes_phi_biased1r.dat`). Treat the action names, keyword names, and defaults as data from that archived exercise; verify against the installed PLUMED version before use.

Resources ¶18: "wham.py: a python script that can be used to perform binless WHAM analysis." Exercise 3 ¶54: binless WHAM computes weights for a concatenated trajectory. Both are version-dependent; record the tooling version.

## Metadynamics fields and reweighting

PLUMED METAD ¶4 (https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html):

The HILLS record contains information about deposited kernels for reconstruction and restart. [PLUMED METAD, ¶4](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)

¶5: "During post processing the free energy can be calculated in this way using the sum_hills utility."

¶10: well-tempered metadynamics scales the Gaussian heights at each step.

In the documented well-tempered format, the printed heights are rescaled using the bias factor, and HILLS represents a negative free-energy estimate rather than the applied bias. [PLUMED METAD, ¶12](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)

¶8: restart from HILLS, or from a GRID written by `GRID_WFILE`/`GRID_WSTRIDE` and read by `GRID_RFILE`.

¶13: adaptive Gaussians (`ADAPTIVE=GEOM` or `ADAPTIVE=DIFF`) change widths; `sum_hills` requires a matching integration technique.

¶18, ¶30: multiple walkers use a walker count, walker id, a directory for the hills of other walkers, and a read frequency. Verify fields against the installed version.

¶19, ¶32: on-the-fly `c(t)` reweighting requires `CALC_RCT`, needs the bias defined on a grid, and produces `rct` with `rbias = bias − rct` for reweighted histograms. A reweighted histogram of another observable depends on these components.

## Correlation and errors

Sampling ¶23 (https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595):

Zero linear correlation cannot exclude nonlinear dependence. [Sampling and uncertainty best practices](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

Sampling ¶28: empirical testing for full independence is impractical; the standard deviation of the mean s(x̄)=s(x)/√n is reported but does not replace support checks.

## Diagnostic case

`scripts/check_case.py` is synthetic and hand-written. Functions:

- `connected_windows(occupied_bins)` — reachability over sets of occupied bins starting from window 0; returns reached indices. No overlap magnitude, no cutoff.
- `duplicates(records)` — returns `(walker, time)` keys repeated per walker.

Exact supplied outputs:

```
Disconnected observed support: windows [0, 1] reachable from 0; window 2 unsupported relative to 0
Bridged support: all three windows reachable; strength of overlap still needs assessment
Toy one-record-per-walker schedule: duplicate (w0, 2); distinct walkers at time 1 are expected
```

Synthetic claims from the case (labelled synthetic): the connectivity labels for `[{0,1},{1,2},{3,4}]` (reachable `{0,1}`) and `[{0,1},{1,2,3},{3,4}]` (reachable `{0,1,2}`), and the duplicate identification `(w0, 2)` for the toy `(walker, time)` schedule. Not tested by the case: any profile, cutoff, temperature, bias factor, or walker field beyond `(walker, time)`.

## Related sibling skills

- Sampling adequacy: `md-assess-sampling`
- Run continuity and restarts: `md-verify-run-continuity`
- Model and input checks: `md-verify-model-inputs`
- Study-level reporting: `md-audit-study`
- Alchemical estimate analogue: `md-assess-alchemical-estimate`
