# Division, adverse instruction and conditional regulatory memory

The isolated-cell result supports [conditional intracellular memory](intrinsic_memory_assessment.md):
formed G and N profiles regenerate and recover toward different stable states
under identical supplied receptor input. It does not establish closed-cell
self-sufficiency. At the unchanged kinetics, a stationary strict G state in
closed isolation is analytically excluded. More of the same isolation runs
cannot remove that structural limit.

This next test asks a different question: **does the already formed regulatory
choice survive conservative division and recover after a bounded adverse
receptor perturbation, while endogenous ligand and local exchange evolve?**
The [registration](division_memory_protocol.json) fixes the source, eight arms,
counter bookkeeping, observations and acceptance limits before new outcomes.
No kinetic fitting or success-selected source states are introduced.

## Preparation and eight matched arms

Reuse the same 24 chemical preparations and both inherited source states from
the qualified local instruction archive. Start each with its own full raw
32-cell G/N/R/E and ligand, original capacities, selected G/N targets and
global ligand production/loss history. Do not wash ligand, average sources or
choose the finest source as truth. The original common-target rule is retained;
there is no new target selection.

| Factor | Conditions |
|---|---|
| Reception | Common supplied input $S_0$; full local endogenous ligand |
| Cell number | Undivided 32; all mothers divide to 64 at elapsed 50 |
| Perturbation | Sham; adverse reception gain during elapsed 100–110 |

There are 24 preparations × two inherited sources × eight conditions × BDF
and Radau: **768 trajectories**, each split into four segments ending at 50,
100, 110 and 200. Use four single-thread CPU workers, sparse analytic Jacobians
and bounded saved-case readers. All initial states and coefficients are shared
between matched conditions. There is no new noise, growth, physical cell
movement, mechanics or new independent zygote history.

This is a prescribed **material-ring compartment assay**, not moving 3D
development. Division changes compartment geometry and communication; it does
not simulate a contractile ring or progressive cytokinesis. The general 3D
mechanics gates remain separate.

## Reception and full ligand dynamics

Keep the same intracellular circuit and all kinetic coefficients. Ligand
continues to be secreted, lost and exchanged in every arm:

$$
\dot F_i=q(N_i)-k_FF_i+
\frac{g_{i,i+1}(F_{i+1}-F_i)-g_{i-1,i}(F_i-F_{i-1})}{V_i},
\qquad
g_{i,i+1}=\frac{D}{(V_i+V_{i+1})/2}.
$$

Here $V_i$ is both effective capacity and compartment width, cross-section
is one, $D=0.0825$ and the periodic length remains 16. The published
N-dependent source $q$ and ligand loss coefficient are unchanged. The
operator is conservative in amounts, rather than degree normalized.

Ordinary receptor input is $S_i=F_i(t)$ in the local arm and
$S_i=S_0=0.05854575468468396$ in the common arm. The latter is an idealized
reception override; it is not a physical ligand bath or a ligand mass source.
Endogenous ligand still evolves there but does not control reception.

During the declared pulse only,

$$
S_i^{\rm pulse}=\eta_i S_i,
\qquad
\eta_i=\begin{cases}
0.95 & \text{selected G-origin cell or descendants},\\
1.05 & \text{selected N-origin cell or descendants},\\
1 & \text{all other cells}.
\end{cases}
$$

At fixed physical state, lowering reception lowers ERK activation and opposes
the G-associated direction; raising reception opposes the N-associated
direction. This is a controlled intervention using source ancestry, not a
fate-dependent kinetic law. Ordinary reception is restored at 110. Physical
ligand is never clamped, injected or removed by this intervention.

Five percent is a fixed finite test, not a guarantee of switching or even a
resolved response in both profiles. Record each daughter's received signal,
ERK trajectory and displacement relative to sham. Local inputs may approach
or pass a state-existence boundary. Failure to recover after a perturbation
that eliminates a branch does not generally disprove intracellular memory.
No amplitude rescue is permitted after outcomes.

A reciprocal G/N placement swap is deliberately excluded as the adverse
challenge: source-only inspection finds more ligand at the N site in every
preparation, so moving G there and N to the G site initially favors both donor
states. Retention after that move would not demonstrate resistance to
opposing instruction.

## Conservative division and analysis epochs

At time 50 every mother of capacity $V$ divides into fractions
$f_0=0.45$ and $f_1=0.55$. Each daughter receives equal G/N/R amount proxies:

$$
V_d=f_dV,\qquad
x_{d,j}=\frac{0.5}{f_d}x_j\quad(j=G,N,R),
\qquad E_d=E,\quad F_d=F.
$$

Thus each mother's G/N/R and ligand amounts are conserved. ERK is copied as
an activity fraction, without a molecule-count claim. G/N/R concentrations
change by +11.11% and −9.09%; this is an explicit uncalibrated partition
perturbation. Do not clip daughters at the usual production-bound normalizers:
valid initial daughter concentrations can exceed them. Use enlarged invariant
bounds from the maximum of each post-event initial coordinate and its
production bound. E remains in [0,1].

Preserve actual parent capacities. The new widths are repeated parent widths
multiplied by the fractions, producing values including 0.2025, 0.2475 and
0.3025. They are not a fresh tiled sequence of 0.45/0.55. Rebuild the ring
conductances from these widths. Division changes the transport discretization
and ligand reach, so a local difference is not a pure biological cleavage
effect.

The global ligand budget retains its original source reference and counters:

$$
Q=\sum_iV_iF_i,\qquad Q-Q_{\rm origin}-P_F+D_F=0.
$$

Division changes neither this origin nor cumulative $P_F,D_F$. Every face
transfers equal and opposite amounts. There is no hidden reset of ligand
history at transfer, division or pulse boundaries.

Production/loss accounting for G/N/R/E is tracked for the selected families.
At time 50 **both cell-number arms** start a new explicitly recorded analysis
epoch, setting these measurement counters to zero with the current
post-event $V_ix_i(50^+)$ as origin. This resets an instrument, not the physical
state or regulatory dynamics. Check the pre-event accounting separately.
For the later epoch,

$$
V_i[x_i(t)-x_i(50^+)]-P_i(t)+D_i(t)=0.
$$

Report new dominant-marker production relative to each descendant's own
post-event initial amount. The passive G/N/R stock fraction at 200 is bounded
by $e^{-150}$ under the model's unit linear loss rates. ERK counters measure
activity flux, not protein turnover. Continuous G/N concentration quadratures
are copied at division; their common ancestral offsets cancel in later
observation windows.

## Observations and hierarchy of claims

Use ten-unit G/N means ending at 100, 110, 150 and 200. Normalize G/N/R/E
by [2.202, 1.856, 5.6, 1]. Keep the previous strict bands: G has
$g\ge0.8,n\le0.1$; N has $n\ge0.8,g\le0.1$. Coexpression and Other remain
explicit. Record **every daughter**, alongside capacity-weighted family
means. A family mean cannot hide one daughter's loss or switching.

Report these separate levels:

1. **Regenerated profile retention:** each relevant cell retains the ancestral
   strict band at both 150 and 200 and produces at least ten times its
   post-50 initial dominant-marker amount.
2. **Division inheritance:** additionally, both daughters' G/N window profiles
   remain within 0.05 normalized RMS of the matched undivided sham mother's
   profile at both later windows. The undivided sham mother must retain the
   original band at 100, 150 and 200. Band-only survival remains visible if
   this stronger criterion fails.
3. **Recovery after adverse reception:** the pulse cell returns within 0.01
   normalized maximum G/N/R/E distance of its same-count matched sham at
   150 and 200, with stable sham, original late bands and regeneration.
4. **Resolved origin-specific response:** compare pulse-minus-sham G/N
   window responses at 110. Their capacity-weighted G-family versus N-family
   vector contrast must exceed or equal 0.01. Also report each daughter's
   own displacement; this paired contrast does not imply both profiles were
   individually perturbed above the floor.
5. **Common-input intracellular root recovery:** at 200, each selected cell
   is within $10^{-5}$ normalized maximum G/N/R/E distance of its corresponding
   previously certified common-input stable root. Reference intracellular
   spectra must be stable. Do not compare network ligand with the isolated
   reference ligand, and do not apply these common-input certificates to a
   local-network attractor.

The strongest common-input divided flag requires both G/N families and every
daughter to satisfy inheritance in both sham and pulse arms, pulse recovery,
regeneration, root recovery in both arms and the resolved paired response.
The local counterpart omits the inapplicable
common-root certificate and is explicitly **finite-window coupled retention
and recovery**, not proof of an autonomous attractor.

All 24 preparations remain in the primary denominator. Report individual
source-clock outcomes and intersect their flags for robust preparation counts.
Clocks, solvers, families, daughters and arms are nested observations, not new
replicates. This new assay tests transmission and resilience of already formed
states; it does not establish their formation from independent zygotes.

## Numerical gates, forecast and stopping

Freeze sources and manufactured tests before new source integrations. Verify
the 543-file parent archive and 2,356-file memory-reference inventory. Test
off-root analytic/finite-difference Jacobians, per-mother division amounts,
ligand conservation, analysis-counter resets and enlarged physical bounds.
Retain accepted and sampled solver states, both sides of the division event,
right-continuous sampled pulse inputs and exact sham/pulse prefixes.

Require normalized BDF/Radau physical paths and G/N windows to agree within
$10^{-6}$, with zero categorical solver disagreements. Relative regulatory
and ligand budgets must pass $10^{-9}$; independent rates and windows must
agree within $10^{-10}$ and $10^{-11}$, respectively. An independent reader
reconstructs equations, event maps, observations and claims from saved arrays.
Source sensitivity is reported separately from within-source solver agreement.

The declared forecast is common-input recovery of the intracellular branches
after partition, with local signaling potentially preserving or removing G
support as transport changes. The forecast is not a promised positive result.

Stop after this one fixed battery. Do not add times, amplitudes, basal
production, source selections or division rounds to obtain preferred autonomy.
Positive common-input inheritance would strengthen conditional heritable
regulatory memory. Signal independence, autonomous biological lineage,
experimentally calibrated function and moving 3D development remain distinct
claims requiring their own evidence.
