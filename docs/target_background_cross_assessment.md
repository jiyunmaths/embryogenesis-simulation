# Target/background crossing closes the imposed-split maintenance series

11 November 2026. The previously interrupted `target-background-cross-v1`
report is finalized from saved results; no additional integration is performed.

The four-way crossing shows that late profile class follows the selected pair's
starting G/N/R/E state in both native and challenge-remodeled backgrounds:

| Target starting state | Native background | Remodeled background |
|---|---|---|
| Native | Both original profiles | Both original profiles |
| Switched | Both reversed profiles | Both reversed profiles |

All methods and rotations agree over 350–370 after natural full ligand dynamics
from time 280. Sixteen hybrid continuations took 27.72 seconds; sixteen accepted
native/withdrawn trajectories were reused exactly. All 181 targeted tests,
608 numerical gates and 2,973 independent saved-array checks pass. Source copies,
controls and original parent artifacts are preserved.

In tighter BDF/Radau-independent comparisons, maximum normalized path difference
is 8.36e-9, positive-log difference 4.70e-8, internal budget residual 6.19e-15
and rotation discrepancy 1.66e-9. The primary remains tighter Radau. Initial
composition copies only the two selected intracellular GNRE profiles; all other
cells and every ligand pool/budget follow the background donor. This is not a
physical cell transplant or a ligand reset.

For the plus-orientation primary, final target-state effects are 0.47424/0.75635
normalized GNRE RMS in the native background and 0.45142/0.75651 in the remodeled
background. Background effects with native targets are 0.025018/0.000259; only
the first exceeds 0.01 throughout the late window. Background effects with
switched targets end at 2.79e-9/4.11e-8, with late maxima 2.27e-8/3.93e-7,
all below the same effect threshold. Thus background-dependent plasticity can
coexist with unchanged profile classes.

The switched target state is sufficient for finite-window persistence in an
initially native background; a pre-remodeled background is not required in this
preparation. Background alone does not reverse the native targets. These are
initial-condition interventions in a dynamic network. They do not isolate
single-cell memory, prove asymptotic attractors or map model profiles to embryo
lineages. New surroundings can still respond after the crossing.

![Factorial result and background effects](images/target-background-cross.png)

This series begins with an imposed alternating +/-3% reception cue and a selected
equal-group split. The 11 November review and exploratory checks identify strong
finite-amplitude and spatial-profile dependence: a 2% alternating shared-pool
cue remains below the formation criterion at time 100, whereas 2.5% produces a
large split. Those exploratory values are not a registered threshold estimate.
The numerical validity of this maintenance result does not establish emergence
of an unbiased pattern or proportion. The maintenance series is closed here.

The next study is the separately registered
[random-heterogeneity formation matrix](random_formation.md), with fixed
kinetics, prospective saved draws, paired transport and full cell-state
readouts. No further exchange, withdrawal, duration or mechanics test follows
from this result.

[Crossing method](target_background_cross.md),
[protocol](target_background_cross_protocol.json).

Artifacts: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/target-background-cross-v1/`.
