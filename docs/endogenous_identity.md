# Regulatory memory with endogenous population signaling

This fixed follow-up asks whether fresh regulatory choices survive after
supplied receptor input is replaced by the population's own evolving ligand.
It follows every cell in the same 24 preparations used in the
[qualified formation-to-inheritance study](fresh_identity_assessment.md).
It does not generate new chemical preparations or zygote histories.
[Machine-readable registration](endogenous_identity_protocol.json).

## The question and its limits

The previous experiment established autonomy of state choice at three supplied
input values: formed cells retained different regenerated profiles although
naive cells followed the input. That leaves an important question: can the
population generate the signaling support needed to maintain those choices?

Here, intracellular kinetics, ligand secretion/loss, source cells, horizon and
division maps remain unchanged. Natural-input branches receive no prescribed
receptor signal or fixed reservoir. A positive result supports regenerated
regulatory memory within a closed, communicating population. It would not
establish that an isolated cell maintains its state without ligand, or that
simulated profiles correspond to experimentally validated lineages.

The source population contains high-N and coexpressing ligand producers.
The existing obstruction to an isolated stationary strict-G cell therefore
does not decide the outcome of this population experiment. With local exchange,
the equilibrium ligand obeys

$$
(k_F M+K)F=Mq(N).
$$

Here $M=\operatorname{diag}(V_i)$ contains compartment capacities, $q(N)$ is
secretion per unit capacity and $K$ is the symmetric conductance matrix.
A cell can receive ligand secreted by other cells. A frozen-secretion linear
solution is a diagnostic, not a coupled regulatory equilibrium certificate.

## Sources and the four conditions

Reuse the exact formation-time-200 GNRE and ligand arrays from both qualified
source clocks. Preserve all sixteen mothers in each preparation, including
coexpressing cells, late strict origins and formation failures. Do not wash
ligand, select successful G/N cells or average the two clocks.

1. **Common benchmark.** Receptor input remains the previous permissive
   value $S_0=0.05854575468468396$. Each cell's own unperceived ligand still
   evolves through secretion and loss, matching the earlier common-input
   assay. This is a supplied-input reference.
2. **Shared endogenous ligand.** All cells perceive the finite, well-mixed
   pool supported by their combined secretion. No external signal is supplied.
3. **Local endogenous ligand.** Each cell perceives its local ligand, exchanged
   conservatively around a declared compartment ring.
4. **Rearranged local neighbors.** The local branch briefly changes adjacency
   at elapsed time 75 and restores the original adjacency at 100. It changes
   neither intracellular state nor ligand content at the event.

The actual inherited ligand is about 0.06113–0.06409, rather than $S_0$.
The common benchmark thus changes perceived input immediately. It does not
isolate endogenous temporal variation from an otherwise identical natural
sham. Shared, local and rearranged branches do start with identical perceived
ligand; their transport comparisons are matched.

Every condition has an undivided arm and a 16→32→64 arm, with births at
elapsed 50 and 125. Capacities split 45:55 and G/N/R amounts split equally,
as before. Total capacity remains constant; there is no cell growth or 3D
cytokinesis. All source ancestry is measurement metadata, not a kinetic input.

## Full ligand dynamics and conservative exchange

Write secretion as

$$
q_i=q(N_i)=\rho_F+v_F\frac{N_i^z}{K_F^z+N_i^z}.
$$

The parameters retain their source values: $\rho_F=0$, $v_F=0.6$,
$K_F=5$, $z=4$, and $k_F=0.0825$. They specify basal secretion, maximum
regulated secretion, half-activation concentration, Hill exponent and loss
rate, respectively. These are model units, not fitted physical measurements.

In the shared pool,

$$
\bar q=\frac{\sum_i V_iq_i}{\sum_iV_i},\qquad
\dot F_i=\bar q-k_FF_i,\qquad S_i=F_i.
$$

The replicated $F_i$ coordinates start identically and remain on the uniform
pool manifold, checked independently throughout. Capacity weighting is
essential after unequal divisions; an unweighted cell average would alter the
pool's amount balance. Own secretion is not replaced by an imposed reservoir.

Local exchange uses

$$
\dot F_i=q_i-k_FF_i+\frac1{V_i}\sum_j g_{ij}(F_j-F_i),
\qquad S_i=F_i,
$$

$$
g_{ij}=\frac{D}{(V_i+V_j)/2},\qquad D=0.0825.
$$

Only neighboring compartments exchange. The ring has unit cross-section,
widths equal capacities and fixed total length. It is an explicitly declared
one-dimensional transport idealization, not a reconstruction of embryo
contacts or a new extracellular diffusion model. Rebuild conductances from
actual daughter widths after every birth.

During the rearrangement, ancestral-family blocks follow the fixed order
`[3,8,13,2,7,12,1,6,11,0,5,10,15,4,9,14]`. Each family's descendants remain
contiguous. Construct conductances in that order and map them back to the
original state indices. At 100 restore native order. Cell contents, capacities,
counters and ancestry are continuous across both events. This is a graph
rearrangement experiment, not mechanically simulated movement or proven
opposing instruction.

## Amount accounting

The integrated state has sixteen entries per current compartment: GNRE,
ligand, G/N observation quadratures, gene production/loss counters, ligand
production/loss counters and signed net ligand exchange $T_i$.

$$
V_iF_i=Q_{i,0}+P_{F,i}-D_{F,i}+T_i,\qquad \sum_iT_i=0.
$$

For local transport, $\dot T=-KF$. For the shared pool,
$\dot T_i=V_i(\bar q-q_i)$. These transfers redistribute ligand; they are
neither production nor monotone nonnegative counters. Origins and counters
start a declared measurement epoch at transfer, without resetting physical
states. At each birth, ligand origins, production/loss and exchange counters
split by daughter capacity. Gene origins and production/loss split equally.
The original formation ligand origin and cumulative production/loss are
retained for a combined formation-to-lineage budget.

The 200-unit continuation spans 16.5 modeled ligand lifetimes. Under the
linear ligand-loss law, the passive fraction of the ligand present at transfer
is at most $e^{-16.5}=6.83\times10^{-8}$ by the endpoint. This analytic bound
does not alone establish maintenance; actual secretion, state retention and
amount budgets must pass.

## Fixed measurements and decisions

Use the same ten-unit G/N observation windows ending at 40, 100, 150 and 200.
Strict G/N bands and normalization are unchanged. Stable source origins are
defined entirely by the three original formation windows: 143 N and 50 G
mothers; no new targets are selected. All 384 mothers and all descendants
remain visible, including the other 191 origins.

- **Retained choice:** every descendant keeps its source strict profile at
  100, 150 and 200.
- **Regeneration:** retained descendants produce at least ten allocated
  transfer-origin dominant-marker amounts by 200. This cumulative measure
  includes inherited pre-birth counter allocations. Separately report new
  production after the last birth, subtracting those inherited counters and
  normalizing by actual post-birth stock; no new gate is added.
- **Inheritance:** every descendant also remains within 0.05 normalized G/N
  RMS of its own stable undivided ancestor in the same condition at 150/200.
- **Effective neighbor challenge:** every corresponding descendant differs
  from its local sham by at least 0.01 in the actual G/N window response at
  100. A changed neighbor order or ligand value alone does not prove an
  effective regulatory challenge.
- **Return after neighbor restoration:** regenerated descendants with stable
  local references return within 0.01 maximum normalized instantaneous GNRE
  distance of their matched local sham at 150/200. Record ineffective challenge,
  unstable reference, switching, coexpression and failed return separately.

For each condition independently, the preparation-level conjunction retains
the original opposing-formation requirement, at least two stable G and two
stable N mothers, and every eligible family passing regeneration/inheritance
in both count arms. Intersect both source clocks; all 24 preparations remain
the denominator. Six preparations remains the declared evidence floor, with
exact counts below it also reported. Shared and local successes are separate
results. The stronger rearrangement conjunction additionally requires every
stable origin to experience an effective challenge and return; an ineffective
cue cannot count as resistance.

Sixteen canonical deterministic naive paths start from the original sixteen
identical progenitors, crossed with all four conditions, both count arms and
both solvers. They test partition responses without preformed strict states;
they are not sixteen extra independent preparations. No new formation noise,
reception bias or kinetic adjustment is introduced.

## Qualification and stopping

The fixed maximum is 768 source continuations plus sixteen canonical controls,
each with five phases. Use four single-thread CPU workers, BDF and Radau with
relative tolerance $10^{-11}$ and absolute tolerance $10^{-13}$. Independently
check rates, analytic Jacobians, event maps, amount conservation, signed
exchange, uniform shared ligand, graph spectra, observation windows and all
reported decisions. Physical path and window disagreements must stay below
$10^{-6}$ and solver classifications must agree. The common benchmark must
reproduce pinned earlier common-input physical paths/windows within $10^{-6}$;
segmentation differs, so adaptive internal steps need not be bitwise equal.

Freeze the protocol, code, tests and source-only checks before production.
Preserve the complete 661-file parent inventory and its manifest. No extra
kinetics, diffusion values, permutations, noise levels, later horizons,
histories or divisions are added after outcomes. A loss of G under local
communication is an informative limit of the current circuit, not a reason
to keep tuning until it retains the desired state.
