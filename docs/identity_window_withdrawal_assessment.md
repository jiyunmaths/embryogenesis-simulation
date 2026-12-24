# Identity window: source withdrawal and matched perturbations

**The held source maintained the original G-high/coexpressing split, whereas
removing the external source converted the original coexpressing cells to
N-dominant profiles while the original G-high cells remained G-high.** The
result is a G/N contrast after withdrawal, not persistence of both original
profiles. It is a result for a deterministic, finite shared-pool circuit in
uncalibrated model units; it does not establish autonomous biological cell
identity.

This is a follow-up to the window-hold result. The
[protocol](identity_window_withdrawal_protocol.json) was defined after the
parent results were examined, and the two marker boxes below were deliberately
chosen using the parent endpoints. The boxes are exploratory model readouts,
not prospectively blinded or validated marker measurements. The previous
G-minus-N classification was retained as a separate readout.

## Experiment and matched controls

Each preparation began with all 16 cells and the actual shared-ligand state
from one of the four patterned shared-pool source-0.00516 endpoints
(`alternating_plus/minus`, `long_plus/minus`). BDF and Radau each used their
own matching parent endpoint. The same parent was continued under a held
source, an immediate source removal, and a 100-time-unit linear withdrawal.
Endogenous ligand secretion and loss remained active in **all** arms; only
the externally supplied source was removed. The physical ligand and all cell
variables were retained at restart. The integrated ligand production/loss
counters alone were zeroed, with the pre-restart ligand amount used as the
new mass-accounting origin.

Each condition included a native-copy sham and two matched, uniform, 1%
opposing G/N initial-state perturbations. These small perturbations test local
response for this preparation; they are not verified instructive cues. The
resulting **72/72 integrations** completed. They are nested comparisons on one
fixed graph, with four deterministic seed profiles; neither the paths nor the
16 cells are independent embryos. There is no movement or division.

## Readouts at 600 and 1200 model-time units

The new exploratory boxes identify G-high as `G >= 1.80` and `N <= 0.20`, and
coexpressing as `G >= 1.40` and `N >= 0.60`; other states remain unresolved
under these two boxes. Values are 10-time-unit trapezoidal means at the two
follow-up times. Every cell remains in the denominator.

| Parent profiles | Initial G-high / coexpressing | Source held: retained G-high / coexpressing | Immediate or ramped withdrawal: retained G-high / coexpressing | Previous rule after withdrawal: G / N |
|---|---:|---:|---:|---:|
| Alternating plus or minus | 8 / 8 | 8 / 8 | 8 / 0 | 8 / 8 |
| Long plus or minus | 5 / 11 | 5 / 11 | 5 / 0 | 5 / 11 |

The entries are identical at 600 and 1200, across both solvers and all three
perturbations. In the held-source arms, the earlier rule `G - N > 0.5` labels
all 16 cells G-type, obscuring the original two-box split. Under withdrawal,
that existing rule instead labels every originally coexpressing cell N-type
(`N - G > 0.5`). The initial G-high cells remain G-high. No conclusions about
unsampled threshold-crossing times follow from the saved five-unit samples.

For the withdrawal shams at 1200, the formerly coexpressing cells have
approximately **G = 0.0045–0.0143 and N = 1.831–1.843**, while the original
G-high cells have **G = 1.965–2.082 and N = 0.038–0.085**. The actual shared
ligand is about **0.06586** for alternating and **0.08826** for long-wave
parents. These differences in ligand make clear that removing the added source
does not impose a common or zero chemical environment.

The late centered normalized G/N difference between each small-perturbation
arm and its own same-condition sham is at most **2.1e-15 RMS** in the saved
summaries. Thus these two perturbations returned to essentially the same
spatial contrast by 1200 in this deterministic assay. This does not establish
robustness to larger interventions, new environments, or daughter partition.

## Numerical qualification and provenance

The producer check passed all preregistered gates: maximum BDF/Radau
box-normalized physical-path difference **5.74e-9** (limit 1e-6), maximum
source-inclusive relative ligand-budget residual **8.22e-10** (limit 1e-9),
no physical-box excess, and no endpoint box-label disagreements. The budget
is close to its declared limit; the stated result is limited to these solver
settings and sampled paths. The pair comparison includes the two inherited
parent endpoints. A separate read-only saved-data audit independently
reconstructs the numerical and label checks; see its
[assessment](../archive/study-reviews/2026-11-20-identity-window-hold/withdrawal_assessment.md)
and [recount](../archive/study-reviews/2026-11-20-identity-window-hold/withdrawal_recount.json).

For two representative source-zero Radau endpoints from the immediate
withdrawal sham, the audit also evaluated the full coupled system. The
alternating-plus and long-plus endpoints had maximum absolute RHS residuals
of 2.22e-16 and 4.44e-16, respectively. Finite-difference full-Jacobian
eigenvalues had maximum real parts of **−0.08644** and **−0.10316** per model
time unit, with maximum analytic-versus-finite-difference Jacobian errors of
4.19e-10 and 3.19e-10. These support local linear stability of those two
endpoints in this coupled system; they do not prove global attraction,
stability of every path, or isolated single-cell memory.
The [stability record](../archive/study-reviews/2026-11-20-identity-window-hold/withdrawal_endpoint_stability.json)
and [saved matrices](../archive/study-reviews/2026-11-20-identity-window-hold/withdrawal_endpoint_matrices.npz)
record the sampled endpoints and source hashes.

Before launch, the eight selected parent hashes were verified against the
independent parent recount. Scientific Python sources, protocol, tests,
launcher, recount, parent arrays and Python/NumPy/SciPy versions were pinned
for this new run. The original study's missing transitive-source and runtime
pins cannot be recovered retrospectively: the parent recount establishes its
own later snapshot, not unchanged provenance since the original launch.
The data, case hashes, production report, and per-case traces are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-withdrawal-v1/`.

## Interpretation

This bounded intervention suggests that the externally supported
G-high/coexpressing arrangement is an intermediate in this model: removing the
added source drives the formerly coexpressing cells toward an N-dominant
profile while the existing G-high group remains. This observation is
compatible with a role for signal history in selecting the final profiles,
but no independent test here establishes the mechanism or uniqueness of that
route. The finite shared ligand pool itself can still support collective
behavior. These data do not distinguish cell-intrinsic from collective memory,
demonstrate experimentally calibrated lineages, test stronger opposing
signals, test inheritance through division, or demonstrate emergence from a
zygote. In particular, the source withdrawal outcome is **not** evidence that
the original coexpressing identity remained autonomous after its environment
changed.
