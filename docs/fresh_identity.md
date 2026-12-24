# From unselected progenitors to inherited regulatory choices

This fixed test asks whether differently formed intracellular states can retain
their choices under **the same receptor-input environment**, then regenerate them
through two conservative divisions. It connects formation, state-dependent
behavior and inheritance without choosing already successful G/N targets.
[Registration](fresh_identity_protocol.json).

## What autonomy means here

The tested property is autonomy of **state choice**: two cells can retain
different internally regenerated profiles while receiving the same signal,
even when that signal sends a naive cell toward one of those profiles.
Permissive environmental support is still present. This is distinct from
independence from every external signal, which the unchanged circuit cannot
provide for a stationary strict G profile in closed isolation. Positive results
would support an operational component of cell identity, not experimentally
validated lineages, biological function or complete tissue differentiation.

## New formation cohort

Start 24 new random chemical preparations with sixteen identical coexpressing
progenitors each. Their common initial state and all kinetic coefficients are
unchanged from the qualified formation model. No identities, receptor biases
or expression motifs are assigned. These are new **chemical preparations**,
not independent zygote-derived developmental histories.

Use the fixed existing expression-noise scale $\Omega=100$ during 0–100, then
turn noise off and continue to 200. Ligand is a finite shared pool with its
own production and loss throughout formation:

$$
\dot F=\frac1{16}\sum_i q(N_i)-k_FF.
$$

The intracellular G/N/R noise is the same chemical-Langevin approximation as
before, with Wiener-increment coefficient
$\sqrt{(P_j+D_j)/(\Omega V_i)}$ and $V_i=1$. A timestep $\Delta t$ therefore
multiplies a unit normal draw by $\sqrt{\Delta t(P_j+D_j)/(\Omega V_i)}$.
Its magnitude is uncalibrated. Record negative-state and ERK-bound corrections;
do not impose upper G/N/R clipping. Matched noise-off preparations remain in
the comparison. Four new batch seeds and their independent Brownian-bridge
seeds are fixed in the registration.

Couple the two timesteps $h=0.000625$ and $2h$ through identical Brownian paths.
The coarse normal draw is $\xi$; the two fine draws are
$(\xi+\zeta)/\sqrt2$ and $(\xi-\zeta)/\sqrt2$.
No initial cell lies in a strict opposing band. Retained opposing formation
requires at least two G-band and two N-band cells in each ten-unit observation
window ending at 100, 150 and 200. Report coexpressing and Other cells, late
formation and all source-clock discrepancies. Every preparation and cell
remains in the output, including formation failures.

## Cross every cell with every common environment

At formation time 200, preserve every cell's intracellular state and ligand
concentration. Transfer all sixteen cells individually to identical reception
conditions within each arm. No G/N target selection or profile-dependent input
is used. The three supplied inputs are

$$
S\in\{S_0,\;0.056,\;0.100\},\qquad
S_0=0.05854575468468396.
$$

The earlier qualified state map supports strict G and N equilibria at both
new inputs. These values challenge G at the low input and N at the high input
while retaining the alternative branches. Their selection precedes new cohort
outcomes. Actual cue efficacy must still be measured; root existence alone
does not guarantee retention after a finite perturbation.

Hold the input for 100 further time units, then restore $S_0$ through elapsed
200 of this stage. Own endogenous ligand continues to evolve with secretion
and loss, but is unperceived. This is an **idealized common receptor-input
override**, not a physical perfusion model or a hidden ligand mass source.
There is no post-transfer transport, spatially patterned input or ligand wash.

Cross each environment with undivided and divided lineages. Every mother in
the divided arm splits at elapsed 50 and again at 125, producing 16→32→64
cells. There is no physical movement, growth, contractile ring or 3D mechanics.
Source ancestry is used only to measure descendant outcomes.

Each birth uses capacities $V_d=f_dV$, $f=(0.45,0.55)$, but equal inherited
G/N/R amounts:

$$
x_{d,j}=\frac{0.5}{f_d}x_j\quad(j=G,N,R),\qquad E_d=E,\quad F_d=F.
$$

Thus each maternal G/N/R amount and ligand amount is conserved. E is an
activity fraction, not a protein amount. Use valid enlarged invariant bounds
after partition, rather than clipping daughters to old production normalizers.

## Controls and accounting

Run twelve canonical naive controls: the original unprimed progenitor crossed
with all three environments, both division schedules and both solvers. These
are deterministic controls, not 24 additional independent preparations.
The low and high environments count as opposing instruction only if naive
undivided controls actually become strict N and strict G, respectively, at
the end of the exposure. Failure of this forecast remains unresolved efficacy;
no input is changed afterward.

At transfer, start a declared G/N/R production/loss measurement epoch with
current $V_ix_i$ as origin. At each birth, split the allocated origin and
cumulative gene production/loss amounts equally between daughters. Their
individual amount budgets then continue without resets. Ligand origin and
new production/loss counters split in proportion to daughter capacity.
Preserve the original formation ligand origin and cumulative source/loss as
metadata, so the combined formation-to-lineage budget can be checked. No
physical state is reset when an accounting epoch starts.

## Decision criteria

Use the unchanged strict G/N bands and full normalized G/N/R/E coordinates.
Record every source cell and descendant, including coexpressing and Other
profiles. Stable strict source origins are all cells retaining the same strict
band at formation times 100, 150 and 200; they are not selected targets.
Report their conditional outcomes separately from unconditional results across
all 24 preparations.

- **Retention and regeneration:** every descendant of each stable strict origin
  retains its original band at lineage-stage 100, 150 and 200, with new
  dominant-marker production at least ten allocated initial amounts by 200.
- **Inheritance:** every descendant's G/N window profile remains within 0.05
  RMS of its matched undivided ancestor in the same environment at 150 and
  200, with stable undivided references.
- **Return:** after input withdrawal, every challenged descendant is within
  0.01 maximum normalized instantaneous G/N/R/E distance of its same-count
  common-input sham at 150 and 200. Strict-origin endpoints must also match
  their previously certified common-input intracellular root within $10^{-5}$.
- **Effective challenge:** G-origin displacement under low input and N-origin
  displacement under high input must each reach 0.01 in actual G/N window
  response relative to matched common-input shams at 100. Every cell receives
  the same input in each comparison; different gains are not used for G and N.

The strongest preparation-level conjunction requires retained opposing
formation, at least two stable source mothers of each strict profile, all
their descendants satisfying the applicable criteria in every environment and
both count arms, and successful naive instruction controls. Intersect both
inherited source clocks. All 24 preparations remain the denominator; six
qualifying preparations is the predeclared condition-level evidence floor.
Also report exact positive cases below that floor. Cells, descendants, inputs,
clocks and solvers are nested observations, not independent histories.

## Numerical gates and stopping

The formation stage must pass its registered conservation, shared-pool,
correction and timestep readout gates before lineage runs start. Formation
qualification compares pooled condition-level band fractions and mean G/N,
as in the parent method. It does not assert identical stochastic cell
trajectories: report every individual band discrepancy and each preparation's
deviation. Lineage trajectories use BDF and Radau with
rtol $10^{-11}$ and atol $10^{-13}$, sparse analytic Jacobians, independently
reconstructed rates, windows, amount budgets and event maps. Their path and
window limits are $10^{-6}$; solver categorical decisions must agree.

The fixed maximum is 576 noisy-source lineage trajectories plus twelve naive
controls, each with four integration segments. Do not add seeds, environments,
noise amplitudes, kinetic changes, later times or extra divisions after outcomes.
Predictions are recorded before production. Preserve numerical failures and
scientific null results. No empirical held-out dataset is opened by this test.
