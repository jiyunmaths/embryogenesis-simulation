# Local reseeding: fine-grid growth confirmed, panel not fully qualified

All 18 paths completed without operational failures in 224 seconds (3m44s),
finishing on 2026-11-08 at 16:02:46 UTC / 11:02:46 EST. **Small extra-phase
insertions grow on both fine-grid saved states, with qualified continuation-clock
and amplitude agreement.** The coarse-grid control decays, but fails the
registered amplitude-independence criterion. The complete panel is therefore
not a pass, and the alpha=1 material remains unqualified for development.

## Results

Gain means the fourth-phase fraction at the selected voxel divided by the
inserted fraction. The continuation lasts 0.1 model time from the saved t=6 state.
Each range below covers both insertion amplitudes (1e-8, 1e-7) and both
continuation timesteps (2.5e-5, 1.25e-5).

| Starting state | Final gain | Largest clock discrepancy in gain | Largest amplitude discrepancy in gain | Registered response qualification |
|---|---:|---:|---:|---|
| Fine grid, parent dt=2.5e-5 | 2.68811–2.68900 | 0.00624% | 0.02697% | Pass: growth |
| Fine grid, parent dt=5e-5 | 2.66404–2.66492 | 0.00615% | 0.02682% | Pass: growth |
| Coarse grid, parent dt=2.5e-5 | 0.00009817–0.00014106 | 0.52966% | 30.06386% | Fail: amplitude independence |

All eight fine-grid seeded paths reach their maximum recorded and per-step peak
at the final time. Growth is therefore still present at the end of this short
window, rather than an earlier peak followed by return. This does not establish
long-term persistence. The coarse paths lose more than 99.985% of the inserted
fraction and never exceed their initial peak, but their normalized gains differ
by about 30% across amplitudes, against the fixed 5% threshold. Preserve that
failure: consistent decay direction is observed, but the registered source-level
response is not qualified.

All six sham paths keep the fourth phase exactly zero. This mobility cannot
create an exactly absent phase. In the seeded arms the fourth phase remains
confined to the single seeded voxel, so its peak, local value and integrated
amount are proportional readouts, not three independent lines of evidence.
The largest final fourth-phase fraction is only about 2.69e-7: this is small-
perturbation amplification, not a visible new cell, cavity or macroscopic domain.

## Numerical checks and independent reproduction

All 18 individual numerical paths pass, and all nine paired-clock comparisons
pass. Maximum whole-field discrepancy between continuation clocks is 6.62e-8,
below the registered 0.002 limit; peak/local/integral gain discrepancies all
remain below the 2% relative limit. Four of six amplitude comparisons pass;
the two coarse-grid comparisons fail. The report's aggregate
`numerical_passed=false` includes those amplitude-response failures; it does
not mean a clock or integrator guard failed in this assay.

Maximum recorded simplex error is 8.65e-13, maximum recorded energy increase is
zero, and endpoint reference force discrepancy is at most 3.20e-14. Split
restarts are exact. Initial reference checks remain as registered.

The additive [reproduction script](../archive/study-reviews/2026-11-08-junction-local-challenge/reproduce.py)
verifies all 99 pinned source/evidence files and saved history/field hashes,
recomputes all 378 saved-field readouts and clock/amplitude/sham comparisons,
and reproduces the original report exactly except for its timestamp. It also
repeats all 18 endpoint reference probes and three initial energy decompositions,
with exact agreement. See [verification](../archive/study-reviews/2026-11-08-junction-local-challenge/verification.json).
All 76 focused tests pass again. Per-step extrema are retained runner evidence;
sparse fields cannot independently reconstruct every intermediate step.

Original data:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-local-challenge-20261108`.
The [protocol](junction_local_challenge.md), parent results and failed gates
remain unchanged. No production code was modified during this review.

## What causes the sampled energy weakness

For the fine-grid source inherited from parent dt=2.5e-5, the proportional-
insertion slope density separates as follows:

| Contribution | Slope density |
|---|---:|
| Local potential | +0.85349 |
| Gradient coefficient derivative | -0.00570 |
| Gradient flux | -39.75624 |
| Ternary correction | +34.23654 |
| Total | **-4.67191** |

The gradient-energy contribution dominates the negative direction. The other
fine-grid parent gives the same balance: total -4.61701, including gradient flux
-39.70143 and correction +34.23576. Coefficient-derivative and flux terms are a
force decomposition of the same gradient energy, not independent energy laws.
Independent 100-digit calculations confirm negative finite energy changes at
both insertion amplitudes on both fine-grid sources.

The corresponding initial linear growth coefficients are 9.76073 and 9.64646
per model time. The actual finite-insertion initial rates per inserted amount
are close to these values, and the continued trajectories amplify the
perturbations. Thus the earlier negative slopes have a measured short-time
dynamical consequence; they are not just signs in an energy diagnostic.

At the coarse selected site, the total slope is positive (+0.000272723), and
both finite insertion energy changes are positive. Its limiting growth
coefficient is -88.1206, whereas initial finite-amplitude rates are -95.1632 and
-156.7273. The amplitude-sensitive response is already present at initialization,
consistent with the failed linear-response check; it is not explained by the
small continuation timestep differences. This does not justify changing the
amplitude threshold or retrospectively selecting another site.

## What this establishes, and what it does not

The current discrete alpha=1 material does not reliably suppress an unwanted
phase on the evolved fine-grid states tested here. Decay of the initial broad
Gaussian in the parent study did not establish suppression of later local
perturbations. The correction offsets much, but not all, of the negative
insertion slope arising from the gradient term at the sampled interfaces.

These are two numerical realizations of one material setup, not independent
embryos. Qualification is conditional on the inherited saved fields: short-
continuation clock agreement does not repair the parent's failed full-window
clock comparison or its nonstationarity. Coarse/fine sources have different
histories and selected positions, so their opposite responses are not a
controlled spatial-convergence result. A single-voxel perturbation also changes
physical support under refinement and is not a resolved physical nucleus.
No new cell-identity, sorting, axis or inheritance claim follows; zero new
developmental histories are added.

## Next decision

Close this short challenge with the fine-grid amplification accepted within its
stated scope and the coarse amplitude failure retained. Do not automatically
extend it or launch another coefficient sweep merely to obtain a pass.

The next decision-relevant check is controlled spatial/profile refinement of the
failing interface and insertion direction. Use a common specified physical
profile and a smooth perturbation with fixed physical support across grids;
separate potential, gradient and correction slopes, retaining the actual
saved-state failure as an anchor. This should distinguish sensitivity to the
discrete representation from a weakness that persists as that representation
is refined, before selecting a different energy formulation or correction.
Further developmental integration, packing and contact-transport calibration
remain gated by material qualification. No new job was launched in this review.
