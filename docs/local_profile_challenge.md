# Local instruction and withdrawal with an intact signaling neighborhood

This experiment asks whether a newly formed regulatory profile returns
after an effective, localized opposing instruction is removed. The cell
remains inside its original communicating population: unchallenged neighbors
and the full endogenous ligand dynamics remain present. This differs from
the earlier population-wide challenge, which instructed every cell and
could remove the neighboring profiles that might support restoration.
That earlier assay used different 16-cell shared-pool endpoints. It is
motivation rather than a matched localization control: a different response
here cannot be attributed to localized delivery alone.

The [registration](local_profile_challenge_protocol.json) fixes the target
rule, doses, clocks and observation model before new outcomes. A return
would demonstrate **restoration under an intact local network**. It would
not distinguish intracellular memory from support supplied by neighboring
cells, establish autonomous identity or validate an embryonic lineage.

## Source preparations and common target selection

All 24 reused chemical preparations come from the qualified
`growing-local-formation-v1` geometric, capacity-scaled-noise arm after
its prescribed 16-to-32 division. The source time is 200, after fluctuations
have stopped at 100. Source arrays, qualification records and manifest are
pinned by hashes, with the completed division-mechanism study recorded as
provenance. No preparation is selected for successful opposing-profile
formation.

Both inherited source integration clocks are retained: h=0.000625 and
2h=0.00125. Each keeps its own raw G/N/R/E/F state, secretion and loss
counters and original time-zero ligand-budget origin. **States are not
averaged across clocks.** The source clocks inherit somewhat different
stochastic trajectories; neither is treated as uniquely true.

For each preparation, classify the two source 190–200 G/N means using
the original activity bands. Normalize g=G/2.202 and n=N/1.856:

| Profile tag | Fixed rule |
|---|---|
| N | n≥0.8 and g≤0.1 |
| G | g≥0.8 and n≤0.1 |
| Coexpressing | g≥0.25 and n≥0.25 |
| Other | Complement of the preceding bands |

For the low instruction, choose the lowest-index cell tagged strict G in
**both** source clocks. For the high instruction, choose the lowest-index
cell tagged strict N in both. This gives one common cell target per
eligible preparation and direction, shared by both solvers and the
withdrawal/hold pair. Tags determine only the observation and intervention
location; they do not select a fate-specific reaction equation.

If no common target exists, its index is -1 and that direction is
ineligible. The preparation remains in the all24 denominator, and the arm
receives no receptor intervention. It cannot count as an effective switch
or restoration. All eligible IDs and target capacities are reported. Cells,
solvers, arms and source-clock copies are nested measurements, not extra
independent preparations.

The [source-only preflight receipt](local_profile_challenge_preflight.json),
reproduced by [local_challenge_preflight.py](../benchmarks/stage_response/local_challenge_preflight.py),
finds a common target in all 24 preparations for both directions. One
unselected source cell differs in band across clocks: preparation 11,
cell 8. The selected targets remain common strict profiles, but their full
states and the surrounding network are not assumed equal. This is why
both source-clock continuations are retained.

## Five fixed arms

The challenge clock starts at source time 200. There is no further noise,
division, tissue growth, mechanics or transport remeshing. All five arms
retain the same fixed 32 compartments and intracellular kinetics.

| Arm | Selected target during elapsed 0–50 | Selected target during 50–150 |
|---|---|---|
| Sham | S=F | S=F |
| Low withdrawal | S=0.25F, at the common G target | S=F |
| High withdrawal | S=F+0.12, at the common N target | S=F |
| Low hold | S=0.25F, at the same G target | S=0.25F |
| High hold | S=F+0.12, at the same N target | S=F+0.12 |

Every unchallenged cell always reads its own endogenous S_i=F_i. The
offset 0.12 is an imposed receptor stimulus in model signal units; it is
not ligand secretly added to the endogenous amount budget. The inputs are
uncalibrated mathematical instructions, not measured drug doses. Known
fixed-signal folds motivate the unchanged candidate cues but do not prove
that a cell in this coupled local network will switch. The maintained-cue
arms and actual target signals therefore provide necessary efficacy
checks. A failed instruction is reported rather than strengthened.

The same preflight gives a maximum-principle ligand bound of 0.13550677
from the unchanged production/turnover law and source concentrations.
Consequently, low target reception is at most 0.03387669 and high reception
is at least 0.12. These lie beyond the previously measured fixed-signal
cell-circuit folds, but do not guarantee switching within the pulse or
describe a bifurcation of the full coupled network.

The signal enters the existing intracellular receptor/ERK equations. All
four cell coordinates remain dynamic. Changing receptor perception does
not overwrite the chemical state, ligand source, ligand concentration or
reaction coefficients.

## Full local ligand dynamics and amount accounting

Compartments retain capacities alternating 0.45/0.55, total capacity 16,
on the qualified periodic length-16 ring of unit cross-section. With
diffusivity D=0.0825, every daughter face conductance is 0.165. Only ligand
F diffuses; G/N/R/E remain cell-local. The law is

$$
\frac{dF_i}{dt}=q(N_i)-k_FF_i+(\Delta_VF)_i,
\qquad \Delta_V=-M^{-1}K,\quad M=\operatorname{diag}(V_i).
$$

Here q(N) is the unchanged N-dependent source, K is the symmetric graph
stiffness matrix and k_F=0.0825. There is no bath, free-surface exchange,
gap handling or ligand clamp. Source changes caused by the challenged cell
can spread through the endogenous network and influence its neighbors.

The amount balance is

$$
Q=\sum_iV_iF_i,\qquad
\dot P=\sum_iV_iq(N_i),\qquad
\dot D_{\rm loss}=k_FQ,
\qquad Q-Q_{\rm initial}-P+D_{\rm loss}=0.
$$

P and D_loss inherit their source values; the original budget origin is
preserved. Challenge G/N concentration-time quadratures start at zero so
the new observation windows have an unambiguous origin. The intervention
can change secretion indirectly through N, but adds no direct endogenous
ligand production or removal term.

## Continuous observations and effective instruction

Use exact 10-unit G/N concentration-time means in windows ending at
elapsed 50, 100 and 150. Every target is compared with its own matched
sham: the same preparation, source clock, cell index and ODE solver.
The initial source tag always refers to its 190–200 source mean.

At elapsed 50, a withdrawal target is **effectively switched** only if:

1. It reaches the strict opposite band: G-to-N for the low cue, or N-to-G
   for the high cue.
2. Both directed normalized G/N changes exceed 0.1 against matched sham.
   The low direction is (-G,+N); the high direction is (+G,-N).

Leaving the original band, becoming coexpressing or changing just one
marker is insufficient. Held-cue efficacy at 50 is checked independently.
Sustained held instruction requires the strict opposite band and both
directed changes above 0.1 at all three readouts. Pulse and hold prefixes
through 50 must match exactly for a given preparation, direction, source
clock and solver.

Restoration is evaluated only after a demonstrated switch. Per source
clock, the matched sham must retain the target's original strict source
band at **all three** readouts. A restored target must then occupy its
original band at both 100 and 150 and have normalized G/N RMS distance
at most 0.05 from matched sham at both readouts:

$$
d_{\rm sham}(t)=
\sqrt{\frac{[g_{\rm cue}(t)-g_{\rm sham}(t)]^2+
[n_{\rm cue}(t)-n_{\rm sham}(t)]^2}{2}}.
$$

Opposite-band persistence means an effective target remains in the
opposite strict band at both 100 and 150; its sham-stability flag remains
visible. The remaining effective responses are mixed or unresolved.
An effective target coexpressing at both later windows is additionally
marked persistently coexpressing; one in Other at both is marked persistent
Other. Both are subcategories of mixed/unresolved, not restoration or
strict opposite persistence. Differing later bands are also mixed/unresolved.
Ineffective, ineligible and sham-unstable cases are explicitly reported
and cannot be used to claim restoration. Continuous distances from the
original source profile, matched sham and held-cue profile are separate
readouts. Nearness to sham is not automatically nearness to the original
profile if the unchallenged system itself drifts.

All-cell capacity-weighted and raw N/G/coexpressing/Other fractions and
continuous profiles remain visible. Target and unchallenged-neighbor G/N
and endogenous ligand responses are kept separate. Unchallenged cells
are indirect participants in the network, not guaranteed unaffected
controls. The windows show registered observations, not exact switching
times or proof of persistence between samples.

## Two source clocks and robust preparation-level outcomes

BDF and Radau continue **each** inherited source clock. Primary response
tables display Radau for both source clocks; BDF supplies an independent
numerical check. The primary robust preparation flags are intersections
across the two source clocks: effective in both, sham stable in both,
restored in both, opposite-persistent in both and maintained-cue efficacy
or sustained instruction in both. No clock is selected after observing
its response.

All 24 preparations are the primary denominator. Conditional eligibility,
effectiveness and stable-sham denominators are reported explicitly.
Every categorical source-clock mismatch and paired continuous difference
is retained. A source-sensitive response means a registered response flag
differs between inherited clocks; it is a scientific limitation rather
than an adaptive-ODE solver failure. There is no permissive source-clock
mismatch-fraction gate and no claim of individual memory from cohort
agreement alone.

## Numerical qualification and stopping rule

Every case uses two integration segments, 0–50 and 50–150, including sham
and hold controls. The second starts from exactly the first segment's
augmented endpoint. Receptor input is right-continuous at the withdrawal
boundary when sampled signal or RHS values are recorded. Chemical state,
quadratures and amount counters do not jump. The pulse-ending 40–50 mean
belongs to the instructed first segment.

There are 24 preparations × two source clocks × five arms × two solvers:
480 case trajectories and 960 segments. Four workers each use one CPU
thread. Both adaptive solvers use relative tolerance 10^-9 and absolute
tolerance 10^-11, with analytic Jacobians including receptor gain and the
conservative local transport block.

Numerical gates compare BDF and Radau **within each source clock**:
normalized sampled paths and G/N windows must agree to 10^-6, with zero
solver categorical decision disagreements. Additional gates check exact
source copies and pulse prefixes, boundary continuity, physical ranges,
ligand budgets, independent RHS/Jacobian evaluations and saved-window
reconstruction. These gates do not erase inherited source sensitivity.

This one fixed battery ends after elapsed 150. No extra cue strengths,
targets, spatial patches, source subsets, horizons, kinetic fits or seeds
are added to rescue ineffective instruction or ambiguous recovery. The
next interpretation must follow the measured efficacy, sham stability,
two-clock response and the intact-network scope of the assay.
