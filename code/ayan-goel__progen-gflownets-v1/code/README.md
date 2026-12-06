# Property-guided IDR generation with ProGen2 and GFlowNets

Train a GFlowNet to guide ProGen2 toward specified properties of intrinsically
disordered regions (IDRs). The working method jointly adapts ProGen's final
transformer block and a guidance head. The original
ProGen remains fixed as the reward reference.

**The matched supervised baseline had higher success on the earlier charge task.**
With the ninefold success bonus and 1,600 updates, GFN achieves 38.87% joint
charge/predicted-disorder success versus 44.43% for weighted supervision.
Excluding exact training copies gives 38.87% versus 38.83%, with 1,194 versus
1,193 distinct successful noncopy tails. GFN preserves more predicted disorder
and overall unique outputs; a substantial GFN advantage remains unestablished.
See the [completed results](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/idr_success_bonus_2026-11-19.md#completed-results--19-november-2026).
New-prompt/property generalization and experimental biology remain untested.

**The activation-scorer audit is complete.** On 17,549 measured peptides, PADDLE
selects more active candidates, with a modest pooled benefit over a composition
baseline. The [results and next decision](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/activation_scorer_audit_2026-11-19.md#completed-results--19-november-2026)
support preparing a bounded biological-generation pilot. Reliability on arbitrary
new sequences and biological function of our generated IDRs remain unestablished.

**The activation-generation comparison is complete.** With PADDLE as reward,
GFN scores lower on withheld ADhunter than weighted supervision in all three
repeats (mean −0.774 versus −0.691; higher is better). GFN improves predicted
disorder, but no activation-strength advantage is established. The
[results and diagnosis](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/activation_generation_2026-11-24.md#completed-results--24-november-2026)
show that accurately matching the fixed target would likely approach supervised
activation performance, without a convincing substantial advantage. The next
design question was objective alignment, not just improving the TB fit.

**The constrained activation comparison is also complete.** GFN again trails
supervision in all three repeats: mean raw ADhunter −0.688 versus −0.645.
GFN reaches 86.5% predicted disorder eligibility, below the declared 95% target.
All three repeats fail the prospective development screen. See the
[audited results](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/activation_constrained_2026-11-24.md#completed-results--25-november-2026).
The [uncertainty-aware calibration study](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/activation_uncertainty_calibration_2026-11-28.md#results-reviewed--29-november-2026)
is complete: all eight prompts pass independent validation of the frozen reward
target. The [matched retention comparison is also complete](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/activation_retention_2026-11-29.md#completed-results--30-november-2026):
archive replay improves supervised raw predicted strength much more than GFN,
and neither trained method meets the 95% disorder-quality requirement. No
GFN-specific score or diversity advantage is established. No further experiment
is selected; [current status](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/status.md#current-step) owns the next decision.
No wet-lab study is planned.

Completed stability experiments established accurate local reward-target sampling
and showed how reward errors limit biological utility. They remain the foundation
for this pivot; a general cross-protein stability predictor is no longer the
immediate objective.

- [Current status](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/status.md)
- [Scientific specification](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/spec.md)
- [Pivot rationale](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/decisions.md#2026-11-12--pivot-from-stability-to-idpidr-property-guidance)
- [Research documentation](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/README.md)
- [Completed experiment records](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/README.md)
- [Existing commands](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/runbook.md)

## Completed constrained activation comparison

`runs/activation-constrained-v1` contains all three paired 1,600-update fits and
both evaluation reports. The training-only calibration passed its sampled
quality/prior/support checks, but those constraints did not ensure that the
trained generator met the desired quality. Both methods received the same
revised reward and scored examples; supervision retained its practical advantage.

The [protocol and results](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/activation_constrained_2026-11-24.md)
retain the design, per-repeat outcome and limitations. The
[runbook](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/runbook.md#constrained-activation-comparison) keeps commands for
deliberate reproduction in a new directory and evaluation recovery. No restart
is needed. The separate retention result is linked above. Earlier inspected ADhunter
outcomes make this development evidence, not independent biological confirmation.

## Completed experiment: stronger success reward

Three fresh paired repeats gave both methods a ninefold multiplier for meeting
charge and predicted-disorder requirements. All three miss the declared GFN
advantage screen. The [protocol and results](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/idr_success_bonus_2026-11-19.md)
preserve the design and outcome. The [runbook](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/runbook.md#matched-training-with-a-success-bonus)
provides optional reproduction and scoring recovery.

## Completed comparison: GFlowNet versus supervised training

The experiment compared GFlowNet against reward-weighted supervised learning, with the
same adaptable ProGen block/head, initialization and scored training examples.
Two fresh repeats trained each method for 1,600 updates and evaluated fresh IDRs.
See the [protocol](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/experiments/idr_objective_2026-11-18.md) for the comparison
and its limits.

Keep 1,600 as the working budget and weighted supervision as a comparator.
The [runbook](https://github.com/ayan-goel/progen-gflownets-v1/blob/HEAD/docs/runbook.md#matched-gfn-versus-supervised-training)
provides optional reproduction and saved-generation scoring recovery.

Real experiments and all GPU execution are user initiated. Development checks
are CPU-only:

~~~bash
scripts/test_cpu.sh
~~~
