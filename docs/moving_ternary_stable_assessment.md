# Moving ternary junction: completed, not qualified

All eight registered paths reached t=6 without operational failures. The study
finished on 2026-11-08 at 14:39:48 UTC (09:39:48 EST), after 32 minutes 4 seconds.
**Numerical panel acceptance, physical acceptance and the combined precision/sign
screen all fail.** Do not promote this material candidate to multicell mechanics.

## Evidence and reproducibility

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-ternary-stable-20261108`.
The [protocol](moving_ternary.md) and [stable-arithmetic addendum](moving_ternary_stable.md)
remain unchanged. The failed first preflight is preserved; its algebraically
identical arithmetic repair is not a constitutive change.

The [read-only reproduction](../archive/study-reviews/2026-11-08-moving-ternary-stable/reproduce.py)
verifies all 81 source/evidence pins and saved history/field hashes, recomputes
80 saved-field observations, all eight refinement comparisons and all 20
high-precision local checks, and reproduces `review.json` exactly except for its
review timestamp. See [verification](../archive/study-reviews/2026-11-08-moving-ternary-stable/verification.json).
All 70 focused tests pass again. Per-step extrema are recorded runner evidence;
the sparse saved fields cannot independently reconstruct every intermediate step.

These are eight numerical paths of one synthetic four-phase material setup,
not eight embryos or independent developmental histories. There is no chemistry,
division, volume-constrained cell packing or biological identity assay here.
Zero developmental histories are added.

## What passes and what fails

| Check | Result | Interpretation |
|---|---|---|
| Individual numerical paths | 8/8 pass | Bounds, simplex, energy decrease, reference and restart checks pass. |
| Timestep pairs | 2/4 pass | Both fine-grid pairs fail the field tolerance. |
| Mesh pairs | 4/4 pass | Bounded two-grid agreement; not proof of convergence. |
| Position and tangent geometry | 8/8 pass | Junction moves toward the sharp target and required angles are within 5 degrees. |
| Stationarity | 0/8 pass | Late-window maximum rates are 0.0422–0.106, versus a 0.001 limit. |
| Initially seeded extra phase | 4/4 pass | Peak never exceeds its initial value; recorded integral never grows above its initial value; final decay exceeds 90%. |
| Exact absence | 4/4 pass | A phase initialized exactly at zero stays zero under this mobility. |
| Late local energy and growth, unseeded | 2/4 paths pass | Coarse-grid paths pass; fine-grid paths fail at both timesteps. |
| High-precision local sign screen | 10/20 pass | All ten fine-grid probes confirm negative slopes. This is a physical sign failure, not disagreement between arithmetic implementations. |

The maximum recorded simplex error is 7.44e-13 and maximum recorded energy
increase is zero. Endpoint force disagreement between the two implementations is
at most 2.85e-14, with exact split restarts. These successes do not override the
refinement failure: the fine-grid timestep-pair maximum field discrepancies are
0.00461938 (unseeded) and 0.00461917 (seeded), above the fixed 0.002 limit.
Position and angle discrepancies in those pairs pass their separate tolerances.
All four mesh comparisons pass, with maximum field discrepancy 0.02318 below 0.03.

All paths reduce the initial position error by about 83–85%, ending 0.0225–0.0247
model lengths from the sharp target. Required late tangent errors are
3.82–4.15 degrees; fine-grid band disagreement is at most 0.172 degrees.
These are finite-time geometric successes, not accepted equilibrium angles,
because stationarity fails.

## Why seed decay does not establish local stability

The initial Gaussian fourth-phase seed decays extremely strongly: final peak
ratios are about 1.0e-119–1.5e-117 and integral ratios about 8.0e-122–7.6e-120.
Yet the evolved fine-grid unseeded states contain 8–10 voxels per late observation
where a local fourth-phase insertion lowers energy. The minimum slope densities
range from -5.80 to -1.85; maximum instantaneous growth coefficients are positive,
36.23–43.45. All growth readouts are resolved, with no singular-voxel exclusion.

Independent high-precision local-energy differentiation and the two smallest
registered finite differences agree with the analytic slopes and confirm their
negative signs at both timesteps. Thus `precision_passed=false` means that the
combined agreement-and-nonnegative-sign requirement fails on sign. The stable
force arithmetic itself agrees with the independent calculation.

The two observations probe different questions. The initial Gaussian tests one
perturbation placed on the initial geometry. The local screen asks whether a new
perturbation can grow on a later geometry. Exact zero also remains invariant
under the mobility, so an unseeded phase cannot spontaneously reveal this weakness.
Positive local instantaneous growth is not a complete coupled stability spectrum
or evidence that a finite-sized new phase necessarily survives a moving challenge.

## What the saved fields say about the failure

An additive [diagnostic script](../archive/study-reviews/2026-11-08-moving-ternary-stable/diagnose.py)
separates the baseline and correction contributions at the registered worst
locations; [results](../archive/study-reviews/2026-11-08-moving-ternary-stable/diagnostics.json)
do not alter any acceptance gate.

At t=6 on the fine grid and smaller timestep, the worst voxel is near
(-0.105, -0.145), inside the moving region. Its fractions are approximately
(0.57385, 5.35e-18, 0.42615, 0): it is locally an almost binary interface,
not a four-phase mixture. The baseline insertion slope density is -38.91;
the correction adds +34.24, leaving -4.67. The simplex residual there is only
1.61e-14, and high precision confirms the negative total. The correction
therefore does not dominate the destabilizing baseline contribution on this
newly evolved state, despite passing the earlier frozen-state screen.

This is a diagnosis at sampled evolving states. It does not establish which
part of the baseline energy causes the problem, a continuum instability, or
that a larger correction coefficient would preserve acceptable junction motion.
The two tested clocks reproduce the sign failure, but their full-field
refinement failure still limits dynamical conclusions.

## Next decision

Keep developmental integration, packing and transport-contact calibration gated.
Before another long panel or coefficient sweep, use these saved fine-grid states
for a bounded interface diagnostic: separate baseline potential/gradient and
correction terms, then place small local extra-phase perturbations at the failing
locations, with unperturbed controls and a further-refined timestep. This can
separate the confirmed energy weakness from its finite-time dynamical consequence
and determine whether it persists under clock refinement. Keep the existing
failed thresholds and outcomes intact.

Only after a candidate clears local suppression, timestep agreement and
stationarity should width/boundary checks proceed. Simply extending t=6 cannot
by itself resolve the demonstrated local energy or timestep failures. No new
simulation was launched during this review, and production mechanics is unchanged.
