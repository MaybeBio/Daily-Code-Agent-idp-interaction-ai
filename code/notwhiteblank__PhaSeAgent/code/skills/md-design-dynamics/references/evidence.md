# Engine Fields, Version Caveats, and Diagnostic Procedure

This reference supports [md-design-dynamics](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-dynamics/SKILL.md). Treat every field name and default as version-specific: check it against the engine manual for the version you run. The scientific decisions stay in `SKILL.md`.

## Field checks

The supplied diagnostic [scripts/check_case.py](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-dynamics/scripts/check_case.py) encodes a synthetic model-liquid record and asserts its own expected outputs. It maps inputs and tests field coverage; it does not advance dynamics, call a thermostat, or compute an estimator. The requirements it encodes are:

| Estimator | Required fields |
| --- | --- |
| Einstein (MSD) | continuous_positions, particle_ids, times |
| VACF | velocities, particle_ids, times |
| shear viscosity | pressure_shear, times |

The script reports the set difference `requirements - recorded`. These names describe the toy inventory. An empty difference only establishes field presence. For real MSD data, check whether the positions represent the intended objects and establish continuous displacement, time units, and usable lag windows before estimating diffusion.

## Sample intervals

Output frequency derives from the estimator, not the integrator. The physical interval is `Δt_save = dt × stride`, where `dt` is the integration timestep and `stride` is the number of steps between saves. Both must be recorded to reconstruct the interval; either alone is insufficient. The case uses `0.002 ps × 500 = 1.0 ps`.

An Einstein MSD estimate can often use a coarser positional series than a VACF can use for velocities. Choose the velocity interval to resolve the short-time VACF and verify its effect on the integral. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

Einstein self-diffusion uses continuous displacement. VACF uses velocities. For molecular data, record whether averaging is over atoms or molecular centers of mass and use the matching count. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

## Pressure tensor

Shear viscosity by Green-Kubo integrates the time correlation of off-diagonal stress tensor elements. Averaging over more tensor components (three off-diagonal or all six) improves precision. Whether an engine exposes the six components or only three, and under which key, is version-specific; confirm from the manual of the version run. [Maginn et al., Checklist for computing viscosity, §6.1.4](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

## Engine controls (version-specific)

Names and defaults below come from the cited manuals and cookbook; treat them as illustrative of the version cited and re-check on the installed engine.

### OpenMM

- Integrator step size is the primary accuracy control; the working rule is approximately one tenth to one fifth of the fastest motion period. [Integrator Step Size ¶5, ¶7](https://openmm.github.io/openmm-cookbook/dev/notebooks/tutorials/simulation_parameters.html)
- `constraints=HBonds` is a common choice and constrains bonds to hydrogen, often permitting a doubled step. `constraints=AllBonds` and `constraints=HAngles` constrain further and trade accuracy for speed. [¶8, ¶9](https://openmm.github.io/openmm-cookbook/dev/notebooks/tutorials/simulation_parameters.html)

### GROMACS MDP

- Total time at step i is `t = tinit + dt * (init-step + i)`; exact restarts may require `init-step` to be set to the restart step number, and `gmx convert-tpr` does this automatically. [Run control ¶32](https://manual.gromacs.org/current/user-guide/mdp-options.html)
- The Verlet buffer tolerance sets `rlist` indirectly and controls the size of rare energy jumps during dynamics. For NVE runs, the tolerance usually needs to be lowered to obtain proper energy conservation on the nanosecond scale. [Neighbor searching ¶67](https://manual.gromacs.org/current/user-guide/mdp-options.html)
- If `nstxout-compressed > 0`, the whole system is written by default; a group can be selected otherwise. [Output control ¶58](https://manual.gromacs.org/current/user-guide/mdp-options.html)

### AMBER

The AMBER manual gives examples of temperature controls `ntt`, `temp0`, `gamma_ln`, pressure controls `ntp`, `taup`, boundary control `ntb`, constraints `ntc`, `ntf`, and scheduling through `nstlim`, `ntwx`, and `ntpr`. Inspect what the installed engine actually applied. [AMBER 2024 Reference Manual, p. 386](https://ambermd.org/doc12/Amber24.pdf)

Confirm which keys map to which integrator and which ensemble for the specific Amber release used; the manual passage shows the usage, not a guarantee across versions.

## Conserving energy

- Use a conservative NVE test to inspect total-energy drift. Interpret temperature fluctuations under a thermostat as a separate diagnostic.
- Total-energy conservation under NVE is sensitive to the neighbor-list tolerance (see GROMACS note above). This is a property of the simulation protocol, not of the estimator.
- Compare timesteps under otherwise matched conditions. Check whether the relevant unconstrained motion and target observable are stable under refinement.

## When to run each check

1. Encode the target observable and its estimator, and list required fields.
2. Confirm the recorded fields cover the estimator; if not, withhold that estimator.
3. Confirm the saved interval resolves the estimator's correlation.
4. Confirm the production ensemble matches the observable's tolerance; if not, run the matched NVE control.
5. Compare total-energy drift under stated NVE conditions and report production averages relevant to the state point.
