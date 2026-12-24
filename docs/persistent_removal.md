# Can the remaining population compensate for selective state removal?

The [protocol](persistent_removal_protocol.json) defines one shared-pool cohort:
16 cells, twelve original random seed families 11001–11012, Gaussian reception
amplitude 3%, fixed GNRE kinetics and full dynamic ligand. This tests conditional
recruitment and composition compensation, not autonomous identity or biological
proportion regulation.

## One preparation, six matched forks

Maintain each seed's original gains from 0 to 100, starting from uniform GNRE/F.
At 100, fork that exact state into continued original gains versus all gains one.
Within each policy, remove all endpoint N-dominant cells, remove an equal number
of coactive cells, or leave every cell. Selection uses the existing activity
regions; matched coactive cells are chosen by ascending original cell index.
Preserve survivor ordering and each surviving GNRE vector. Retained gains are
neither recentered nor rescaled after removal. Their mean can change when the
lowest-gain cells are removed; report it rather than silently restoring mean one.

This uses a common preparation to isolate continued exposure after intervention.
It differs from the review's pulse-withdrawn-at 10 preparations. Its retained-cue
seeds 11001–11003 are known exploratory forecasts (new-N counts 3,0,1 after removing
6,4,4). These outcomes are already exposed; this is a registered two-method,
twelve-family extension, not a wholly unseen validation.

If the preparation has no N-dominant cells, keep it in every cohort count and
run empty deletion maps; mark its replacement ratio ineligible/null. If there
are fewer coactive cells than N-dominant cells, or fewer than four survivors,
stop with explicit feasibility failure rather than changing the removal number.
Before follow-up, both methods must agree on selection maps and pass preparation
path, bound and amount gates. The preparation need not be exactly stationary;
untouched continuations distinguish recruitment from continued formation.

## Removal law and amount balance

Each cell contributes one unit of well-mixed ligand-pool capacity. Removing
$k$ cells removes their $k$ units of fluid at the current concentration $F_0$:

$$
V_{\mathrm{after}}=16-k,\qquad
R=kF_0,\qquad F(100^+)=F(100^-).
$$

Here $R$ is the recorded removed extracellular ligand amount. This is an explicit
intervention law in the model, not a fitted experimental ablation procedure.
The survivor concentration remains continuous; pool capacity and total amount
change together. Preserve cumulative production $P$ and loss $D$ at the fork.
Thereafter require

$$
(16-k)F(t)-16F_{\mathrm{initial}}-P(t)+D(t)+R=0.
$$

No budget reset, hidden dilution, state rounding, new noise or fresh draw is
allowed. Untouched branches have $k=R=0$. Evolving secretion and clearance operate
with the new capacity and surviving cells throughout 100–300.

## What counts as replacement or restoration?

A newly recruited N-dominant cell was outside that band immediately after
removal and remains inside it at **every sampled time 280–300**. Record original
cell IDs, lost N-dominant cells, every continuous GNRE/F endpoint, all four final
and late activity-band counts, and band stability. Subtract new conversions
that occur in the same original survivor IDs in the matched untouched branch;
this measures recruitment beyond continued formation.

For N-dominant removal, report new stable N-dominant cells divided by removed
N-dominant cells. This is different from restoring the original fraction. If
$r$ of 16 cells were N-dominant before removal, the target count after deletion is

$$
N_{\mathrm{target}}=(16-k)\frac{r}{16}.
$$

Report initial/final fraction errors and whether the late stable N count lies
within half a cell of this target (tolerance 0.5+1e-12, with r>0). This accepts
the nearest attainable integer count; it does not equate replacement ratio one
with fraction restoration or establish a biological set point. Report all
families, including those with no removable N-dominant cell.

## Bounded computation and validation

Compute 24 preparation trajectories, then 144 experimental follow-ups (12 seeds,
2 methods, 2 cue policies, 3 interventions). Two reused qualified zero-cue time 100
endpoints supply two new homogeneous 100–300 continuations. Thus 170 new
integrations, two reused endpoints, 26 represented preparations and 146 follow-ups.
Use two single-thread CPU workers, analytic-Jacobian BDF/Radau, rtol=1e-13 and
atol=1e-16 for every new integration, 0.25 maximum step and sample spacing.

Retain path/log limits 1e-7/1e-5, physical-box 1e-12, ligand-budget 1e-9 and uniform
control 1e-8. Check exact state/attribute maps, instant amount loss, cumulative
accounting, both methods' paths and all final/late classifications. An independent
saved-array reader imports no model or producer functions. Manufactured fixtures
test both the preparation and intervention readouts before launch. CSV and figure
exports follow the complete audit. No new experimental observations are opened.

Stop after this cohort. No extra amplitude, seed, duration, gain normalization,
transport law, tolerance sweep, root finding, fitting, mechanics or division.
Persistent heterogeneity is a declared maintained input; any compensation is
conditional on that assumption and must not be called autonomous memory.
