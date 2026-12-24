# Finite instructive ligand cue and withdrawal

## Question and locked decision

Does an extracellular cue that leaves the intracellular coexistence interval
switch the N/G profile, and does that change last after the cue is removed?
The completed [state-exchange assay](daughter_context_assessment.md) tested
permissive inputs only. This experiment changes ligand input, not N/G states.

Use all cells in the same four audited t=24 frozen snapshots: 32 undivided
counterparts and 64 daughters, each at both source clocks, history 1203,
material feedback, chi=0. Snapshots preserve effective amounts, raw amounts,
corrections, inherited secretion/uptake, geometry and original budgets. They
are chemical-assay inputs, not mechanics restarts. A new incremental budget
starts at elapsed zero. No geometry, division or intracellular kinetics change.
This is one reused history, not 96 independent histories.

Four tissue-wide conditions: native, literal sham, high ligand, low ligand.
The native and sham have identical disconnected reservoirs. No endogenous
ligand, intracellular state, production or uptake is reset in any condition.
All cells evolve. Every initially N-high cell is a high-cue target; every
initially G-high cell is a low-cue target. Include all targets without outcome
selection. This is a controlled global instruction, not a physiological local
ligand source or a measurement of a biological dose.

## Finite cue model

Let Q_i be extracellular ligand amount, E_i=eta V_i its compartment capacity,
and F_i=Q_i/E_i the concentration. R is the reservoir amount, C its capacity,
and R/C its evolving concentration. While connected, the additional flux is

$$
J_i=k_i\left(\frac{R}{C}-F_i\right),\qquad
\dot Q_i=\dot Q_i^{\mathrm{native}}+J_i,\qquad
\dot R=-\sum_i J_i.
$$

Here k_i=200 E_i per model time unit and C=1000 sum_i E_i. The initial reservoir
concentration is 8 for the high cue, 0.1 for the low cue, and 4.5 for the
identical disconnected native/sham stock. The reservoir is large to deliver a
sustained instruction despite endogenous production and clearance; it is finite,
never clamped or replenished, and can both supply and absorb ligand. These are
assay parameters, not estimated embryo values. They remain fixed regardless
of the outcome. A linear cooperative comparison system using
0 <= N_i <= max(alpha, initial N) checks the planned exposure before any full
nonlinear science integration; final delivery is checked from actual states.

Connect at elapsed 0; disconnect exactly at 12; follow unchanged tissue
chemistry to 24. Each phase uses a separate adaptive solve with the same state
at the boundary. R then stays disconnected and constant; withdrawing it does
not remove Q_i or reset any cell. Reservoir loading is recorded explicitly.

Let P, B, U be integrated endogenous production, bulk degradation and uptake,
and T the signed integrated transfer from reservoir into tissue. Check

$$
\sum_i Q_i(t)-\sum_i Q_i(0)=P-B-U+T,\qquad
R(t)-R(0)=-T.
$$

Their sum gives the global ligand budget. Reservoir loading is external initial
mass, not hidden endogenous production. Secretion/clearance continue throughout.

## Registered readouts

For alpha=10 and K=0.9, the held-input local N/G folds are approximately
S_low=2.08812 and S_high=5.17455. They follow from
4N^3-3alpha N^2+alpha=0 and
(S/K)^4=(alpha/N-1)(1+N^2)^2. This local diagnostic is not full-network stability.

A delivered low cue requires each target's actual F below S_low-0.1 from
elapsed 1 through 12; a high cue requires F above S_high+0.1 throughout that
window. Check both sampled and every accepted internal state, both source
clocks and every solver/formulation. Failure is recorded as cue not delivered,
not resistance or an invitation to increase the dose/duration.

At all strict/primary/loose thresholds (0.15/0.85, 0.2/0.8, 0.25/0.75), count
opposite-profile switches at elapsed 12, and assess every sample of the final
unit 23–24 after withdrawal. Distinguish persistent opposite profile, return
to original profile, mixed/intermediate behavior and no cue-endpoint switch.
Continuous directional response against each matched native cell is

$$
z_i(t)=\frac{s}{\sqrt{2}}\left[
\log\frac{N_i^{\mathrm{cue}}}{N_i^{\mathrm{native}}}
-\log\frac{G_i^{\mathrm{cue}}}{G_i^{\mathrm{native}}}\right],
$$

where s=+1 for low cue (instruction toward N-high) and s=-1 for high cue.
Positive means movement toward the instructed profile. Report cue-endpoint,
final endpoint and final-unit mean; retain continuous measurements even when
categories are intermediate. A resolved response exceeds both 0.01 and five
times the largest solver/source-clock discrepancy in the same score, with
positive sign at both clocks. A persistent-switch claim also requires
unanimous opposite-profile labels and resolved positive final/late responses.
Native profiles must remain stable over the full window at every threshold.

## Numerical gates and execution

Use amount Radau/BDF at rtol/atol 1e-10/1e-12 and 1e-12/1e-14, plus an independent
concentration-form Radau at tighter tolerances: five variants, four conditions,
four snapshots, 80 integrations. Sample every 0.05; maximum step 0.025.
Amount-scaled absolute tolerances make the two formulations comparable.

Require finite strictly positive tissue/reservoir states without clipping;
relative tissue, reservoir and total budget errors <1e-8; native/sham arrays
bitwise identical; all variant-pair sampled log concentration differences
<1e-5; source-clock sampled differences <0.01. Endpoint classes at 12 and 24
must agree across variants and clocks. Save all internal steps, exact boundary
states, initial loads, reservoir trajectories and cumulative signed transfers.
A separate saved-array audit reconstructs the budgets, delivered input,
thresholds and response scores. Computational/provenance failures stop execution;
scientific numerical exclusions are retained, never silently averaged away.
No dose, duration, gate or solver is retuned after observing nonlinear outcomes.

Use eight single-thread CPU workers under 48 GiB/no-swap service limits and
12 GiB address-space limits per worker. Pin exact parent review, snapshots,
source code, protocol/configuration, tests and tests log before execution.
Store new data on data4 under `output/studies/whole-generation-sustained-cue-h1203`.
The prior moving whole-trajectory exclusion remains failed. Frozen cue response
cannot establish irreversible commitment, autonomous identity, division-created
memory, population robustness or a mechanics/shape mechanism. No further sweep
or moving run is queued automatically.
