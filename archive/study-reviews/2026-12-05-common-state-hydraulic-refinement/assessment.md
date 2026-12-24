# Common-state hydraulic refinement before contact loss

**The same enclosed cavity passes the 80% maintenance gate at the three finest hydraulic timesteps, but the hydraulic solution is not converged.** The two intermediate clocks dip below 80%, and the finest endpoint differs from the preceding endpoint by 2.38 percentage points. All six runs completed through t=48 and passed the conservation, containment and identity checks. These outcomes qualify neither a unique quantitative trajectory nor a general cavity-formation claim.

## What was fixed and what evolved

Regenerated the pinned persistent-compartment history 1314 at developmental dt=0.5. Its snapshots, every late hydraulic observation, contact conversion, final bulk state and water/salt ledgers exactly reproduce the archived coarse reference. Save one checkpoint at t=43, just before its dominant contact disappears at t=43.5. The checkpoint contains fluid amounts, stress, slit modes, film banks, adaptive routes, persistent identities and accumulated source ledgers. [Inputs and hashes](inputs.json) · [Protocol](protocol.md)

All six branches restart that identical checkpoint and receive the same ten half-unit moving-geometry intervals through t=48. Raw contacts, affine deformation, outer envelopes, per-cell identity inputs and seal values are recorded from the reference. The native slit mesh stays at 256 intervals. Water, salt, stress, fluid pressure, native slit openings, charged films, adaptive hydraulic routes and the stronger donor-only source evolve anew at each hydraulic clock. Geometry is held within each recorded interval and updated at the same times in all branches. Chemistry and mechanics do not respond anew to the different replayed fluid states. This is a conditional replay of one moving path, not a new bidirectionally coupled developmental run.

## Results at every microstep and geometry boundary

The gate requires the same fluid identity above 80% of all water, including films, throughout t=43–48. It also requires envelope clearance at least 0.01, no wet exterior crossing, and no native slit rejection. The common starting share is 85.4607%.

| Hydraulic dt | Minimum share t=43–48 | Share at t=48 | Maintenance gate | Wet compartments at t=48 |
| --- | ---: | ---: | --- | ---: |
| 0.005 | 85.46% | 86.40% | Pass | 4 |
| 0.0025 | 76.97% | 82.50% | Fail | 4 |
| 0.00125 | 69.10% | 81.19% | Fail | 4 |
| 0.000625 | 85.46% | 86.28% | Pass | 3 |
| 0.0003125 | 85.46% | 86.20% | Pass | 4 |
| 0.00015625 | 85.46% | 88.57% | Pass | 5 |

Every final share exceeds 80%. Final-state scoring alone would therefore hide the two transient failures. The original registered four-clock panel was non-monotonic; a bounded amendment added two successive halvings before their outcomes were inspected. All six are retained in this report. The passing finest steps are 8 times, 16 times and 32 times smaller than the original hydraulic step, respectively. [Audited summary](summary.json) · [Refinement figure](common_state_refinement.png)

At every clock, the same original pocket converts to independent compartment cavity-0084 at t=43.5, with one recipient and no redistribution of its water. The dominant identity remains this compartment throughout all six replays, including the failing intervals. The smallest normalized clearance across the entire panel is 0.28618, comfortably above 0.01. No native slit rejection or wet exterior crossing occurs.

## Why the failing percentages are not cavity disappearance

At the minimum in the 0.0025 run, t=46.0025, the dominant cavity still holds 2.0055 pL, but the total liquid reaches 2.6057 pL and its share falls to 76.97%. At the minimum in the 0.00125 run, t=44.47125, it holds 2.0044 pL against 2.9005 pL total, giving 69.10%. Its inventory is close to the common starting 2.0044 pL. The transient percentage losses reflect water accumulating outside the main compartment rather than its contact-loss remap dispersing it.

The inventory increase is accounted by the explicit native and external source ledgers. Cumulative donor replenishment at t=48 ranges from 7.394 to 7.998 pL across clocks. This shows timestep sensitivity in the coupled flow/source response. The data do not identify which individual opening, wet/dry transition, donor switch or nonlinear reconstruction event causes the bursts; that event-level diagnosis remains open. Conservation alone does not establish time accuracy.

## Numerical qualification

The 0.005 restart exactly matches all 1000 reference microsteps, its final dominant-compartment record and final fluid totals. Saved tuple-valued identities were normalized to JSON lists for this equality test; the first validation attempt failed on that representation difference. The solver and physical parameters were unchanged. Historical capture and baseline runners and their registrations are preserved alongside the corrected runner. `qualification.sha256` pins the final runner, protocol, audit and plotting code.

The final audit verifies the identical checkpoint hash, geometry/input sequence, 256-interval slit mesh, expected microstep and boundary clocks, conversion time and recipient count, physical independent-compartment identity after conversion, gate scoring, film charge/release balance and native/external water-and-salt budgets. Maximum final restart balance residual is below 8.3e-14 model units. Native slit rejection counts and exterior crossing counts are zero in every branch. [Audit code](audit.py) · [Audit log](audit.log)

At common observation times, the maximum discrepancy between 0.000625 and 0.0003125 is 0.8502 percentage points, with only 0.0827 percentage points at t=48. The next halving increases the maximum and endpoint discrepancy to 2.3768 percentage points. Its final dominant cavity volume is 2.142 pL, versus 2.012 pL at 0.0003125. These differences do not show a shrinking quantitative refinement error. Three consecutive passing binary outcomes support maintenance on these tested fine clocks, while quantitative convergence remains unresolved.

The previous fully moving developmental dt=0.25 branch failed to form a dominant cavity. This replay starts from the dt=0.5 branch's mature, already dominant state and uses its recorded path. It does not resolve the earlier developmental discrepancy or show robust cavity formation from a zygote.

## Model limits and next discriminator

The inherited cap wall, pressure/pumping attachment and neighbor-corridor proxies remain. Outer-envelope containment does not resolve an explicit deformable lumen wall, liquid/cell excluded volume or merger of resolved fluid interfaces. The stronger donor-only source is an imposed external reservoir with unlimited cumulative supply. The panel covers one starting state and one recorded geometry path.

Before expanding coupled formation claims, instrument the first divergent wet/dry, opening and donor-supply events on this same replay. Compare bracketed or event-aligned substeps while preserving the same source law and budgets. This targets the residual time sensitivity without changing developmental geometry or searching for a more favorable parameter setting.

## Reproduction

From this study directory, with the repository on PYTHONPATH, run the reference capture, the four original clocks, the two-clock registered extension, then the audit and plot. Capture overwrites its own checkpoint and input files; preserve the saved bundle when comparing against the archived panel.

```bash
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py capture > capture.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py replay --workers 2 > replay.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py refine --workers 2 > refinement.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python audit.py > audit.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 python figure.py
```
