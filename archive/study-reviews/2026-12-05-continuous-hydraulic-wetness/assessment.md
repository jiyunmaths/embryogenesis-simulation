# Hydraulic wetness separated from pocket reporting

**Yes, for this prescribed 1314 maintenance replay. All seven shared-pressure runs reach t=48 without the former wet/dry chattering and retain the same enclosed cavity above 80% throughout t=43–48.** The finest run has a minimum share of 85.42% and an endpoint share of 92.47%. However, the strict full-water/salt convergence gate remains open, and the coarse coupling audit shows that late survival mostly retains an already isolated compartment. This is not a new cavity-formation result.

## Model and experiment

Restart the identical history-1314 t=43 checkpoint and replay the same ten half-unit moving-geometry intervals, outer envelopes and recorded identity inputs through t=48. Keep 256 native slit intervals and the existing contact-loss retention scheme. The large pocket becomes independent compartment cavity-0084 at t=43.5. No new chemistry or mechanics responds to fluid changes in this conditional replay.

Hydraulic wetness uses a geometric layer volume at the existing 5 nm capture length. Pressure and finite reservoir-to-film coupling vary continuously with free water. Films conduct below 5 nm and take finite time to fill, with all water and salt charged to their suppliers. Native eligibility uses exact dryness, not the reporting cutoff. The donor source replaces export and a continuous fraction of ordinary losses, avoiding the old binary activation of full loss replacement.

One shared compartment pressure is used in membrane flux, native slit flow/forces and thin films, with the established 50 Pa conversion for native variables. It retains the recorded 0.22 identity-dependent tension factor. The earlier additive native compliance/crowding pressure proxy is absent from this capillary-pressure hypothesis. The 5 nm scale, finite port resistance, wetting mobility and source law are constitutive assumptions, not fitted outcomes. The external donor reservoir remains unlimited. [Equations, units and rationale](model.md) · [Registered protocol and amendments](protocol.md) · [Physical metadata](metadata.json)

The reporting cutoff remains 0.001 model water units. Contact-loss retention has its own fixed 0.001 representation parameter. The numerator of the cavity score is the largest free bulk compartment, and the denominator is all liquid including film and native-slit water. It is not a percentage of total embryo volume.

## Completed persistence results

| Hydraulic step | Minimum share t=43–48 | Share at t=48 | Reported wet compartments at t=48 | Same enclosed cavity above 80% |
| --- | ---: | ---: | ---: | --- |
| 0.00500000 | 85.29% | 92.54% | 2 | Pass |
| 0.00250000 | 85.38% | 92.48% | 2 | Pass |
| 0.00125000 | 85.41% | 92.47% | 2 | Pass |
| 0.00062500 | 85.42% | 92.46% | 2 | Pass |
| 0.00031250 | 85.42% | 92.47% | 2 | Pass |
| 0.00015625 | 85.42% | 92.42% | 2 | Pass |
| 0.00007813 | 85.42% | 92.47% | 2 | Pass |

The same physical retained compartment is the dominant identity in all branches and at all sampled microsteps and geometry boundaries. Every branch closes its native/external water, salt and film ledgers, with zero native slit rejections and zero wet exterior crossings. The two formerly chattering contacts show one and zero within-interval crossings of the old reporting threshold at every clock; their crossing counts do not grow as the step is refined. The saved-state tests also show continuous local drift across that threshold. [Audited summary](summary.json) · [Trajectory and refinement figure](continuous_wetness_refinement.png)

## What is numerically qualified

The last two clocks, 0.00015625 and 0.000078125, differ by at most 0.0641 percentage points at common observation times, and by 0.0525 percentage points at t=48. They pass the registered one-percentage-point observable tolerance. The >80% outcome is consistent over the entire 64-fold step range.

The stronger registered full-state criterion also requires nonincreasing final water and salt vector errors. That criterion does not pass. On the final halving the maximum water difference increases from 0.00013942 to 0.00022255 model units, and the maximum salt difference from 0.00082481 to 0.00105596. Small cavity-share differences therefore do not establish convergence of every local state. No additional unregistered halvings or parameter search were used to obtain a full-state pass.

The maximum restart water/salt balance residual across all seven runs is 5.51e-14 model units, the maximum film-ledger residual is 2.8e-14, and the maximum reservoir-port residual is 6.05e-15 model volume per unit time. The smallest dominant-compartment envelope clearance is 0.29066, above the registered 0.01 margin. Conservation checks qualify accounting, not temporal accuracy by themselves.

The exact current-code coarse replay reproduces the full shared-pressure output, including microsteps and ledgers. Independent fixtures verify passive pressure dissipation, water/salt conservation, zero pressure at zero liquid, identical native/film pressure after unit conversion, zero-time film charge equal to zero, finite filling proportional to a sufficiently small timestep, and continuity at all four saved chattering states. [Fixtures](fixtures.py) · [Fixture results](fixtures.json) · [Audit](audit.py)

## Reporting controls

At step 0.000625, changing only the reporting cutoff to 0.0005 or 0.002 leaves every saved physical diagnostic and final full water/salt array exactly identical to the 0.001 run. Reported pocket counts differ by as many as 36 and one during the trajectory. All three cutoffs end with two reported wet compartments. This confirms that pocket reporting no longer determines the hydraulic boundary condition.

## Why this is maintenance, not new coalescence

The instrumented coarse run exactly reproduces the uninstrumented output. Its retained cavity starts with 2.004441 pL and ends with 2.004545 pL, a gain of only 0.000103 pL. Net film delivery during t=43–48 is about 9.17e-7 pL. Its higher percentage is mainly caused by water declining elsewhere. At t=48 it has eight geometrically safe candidate links and two selected film links, but neither selected link contains film water.

The inherited pumping/contact area is only 0.0273% of the footprint area inferred from the cavity's cap volume. Thus the old disappearing-contact proxy is a very weak coupling to an already retained liquid region. The positive numerical survival result cannot be presented as evidence that active drainage or a resolved cavity wall maintains the lumen. This audit covers the coarse branch; it is not a seven-run interface measurement. [Coupling audit](coupling_audit.py) · [Coupling results](coupling-summary.json)

## Scope and remaining gates

The old reporting-threshold switching bottleneck is removed in this tested constitutive bundle. All clocks complete and pass the finite-time dominant-cavity gate. The method remains a study-local hypothesis with prescribed moving geometry, inherited cap walls and supporting-cell attachment, no explicit cavity-wall deformation and no liquid/cell excluded volume. The native slit mesh and geometry sampling interval were held fixed, so this is time refinement of one replay, not spatial convergence.

Before a physical blastocyst claim, replace the disappearing-contact area/attachment proxy with an actual cavity interface and qualify its conservative cell–liquid coupling. The local water/salt state accuracy also needs an error-controlled or suitable implicit time integration assessment under the frozen constitutive law; simply obtaining another positive cavity percentage is insufficient. Fresh zygote-to-cavity formation with the new law remains a separate test. No seven-history or new embryo conclusion follows from this single recorded path.

## Execution history and reproduction

The initial `report-0.001` pilot applied route renewal inside flux evaluation and one worker failed during concurrent input-link creation. Input linking is now idempotent. `primary-report-*` contains the corrected route-staging pilot but retains split native/film pressures; it is not the final shared-pressure evidence. Its finer extension was stopped when the common-pressure inconsistency was identified. These pilot files and logs are preserved.

Only `shared-report-*` is scored above. It uses the corrected common pressure and route-event staging. Historical launch code is preserved; explicitly writing nominal-tension route ranking instead of multiplying by its initial unit factor reproduced the complete coarse output exactly. The coupling instrumentation independently reproduces that output again. [Current-code recheck log](current-code-recheck.log) · [Shared run log](shared.log) · [Extension log](shared-extension.log)

From this study directory, with the repository on PYTHONPATH, run:

```bash
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python fixtures.py
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py run --workers 2
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py extend --workers 2
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py reporting --workers 2
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python coupling_audit.py
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python audit.py --complete
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 python figure.py
```
