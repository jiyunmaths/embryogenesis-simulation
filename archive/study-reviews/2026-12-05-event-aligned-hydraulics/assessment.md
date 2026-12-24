# Event-aligned hydraulics and the wet/dry switching bottleneck

**Event-aligned substeps do not resolve this replay. None of the four aligned branches reaches t=48, so persistent dominance through t=48 remains unassessed under this method.** The tests identify two separate issues: call-frequency-dependent instantaneous film capture after contact loss, and an attracting wet/dry switching surface that produces repeated donor and pressure changes. The retained main cavity remains enclosed and above 80% over the observed partial intervals. This is a numerical qualification failure, not evidence that the cavity physically collapses.

## Fixed state and registered tests

Use the same history-1314 t=43 checkpoint and ten recorded half-unit moving-geometry intervals as the preceding [common-state refinement](../2026-12-05-common-state-hydraulic-refinement/assessment.md). Keep 256 native slit intervals, persistent cavity identities, finite charged film water and salt, the native water-constrained slit solve, and the stronger donor-only external source. Physical parameters, thresholds and closure loads are unchanged. The source still has unlimited cumulative inventory. [Protocol and amendments](protocol.md)

Trace hydraulic steps 0.005, 0.0025, 0.00125 and 0.00015625. The instrumentation exactly reproduces the earlier complete trajectory and ledger output at all four clocks. Record the native shared-neck opening gate, film capture/opening, wet-pocket sets, donor activation and source decomposition.

The alignment tests use maximum steps 0.005, 0.0025 and 0.00125 at event-time tolerance 1e-6, plus 0.0025 with tolerance halved to 5e-7. All are restarts from the identical checkpoint and replay identical recorded geometry and biochemical inputs. Geometry and chemistry do not respond anew to hydraulic differences in this diagnostic.

## First divergent events

At the t=43.5 contact update, the main pocket becomes independent compartment cavity-0084. The next call seeds existing candidate films at the rule's finite 5 nm capture layer, while subsequent calls propagate capture to additional connected paths. That seed is an instantaneous water transfer rather than a dt-scaled invasion law.

| Fixed hydraulic step | First post-update film opens | First donor active |
| --- | ---: | ---: |
| 0.005 | 43.50500000 | 43.51000000 |
| 0.0025 | 43.50250000 | 43.50500000 |
| 0.00125 | 43.50125000 | 43.50250000 |
| 0.00015625 | 43.50015625 | 43.50031250 |

The delays are exactly one and two hydraulic steps. The first donor is contact 000110–001100 at every clock. Its initial source includes both film-export replacement and ordinary-loss replacement, so the timing of donor activation also changes when that extra source becomes active. The earliest common-time difference between 0.005 and 0.00125 is visible at t=43.505. No native shared neck meets the registered opening gate anywhere in these four traces. Here the initial divergence is in thin-film capture and network activation; it is not an observed native-neck opening event. The traces do not establish that this first event alone explains every later discrepancy. [First-event details](first-events.json)

## Event-aligned timing interpretation

Compose the existing zero-time film-capture and route-update maps at each physical event until the bank, free state and native engagement stop changing. Charge every captured layer from existing liquid, retain salt transport and prohibit external water/salt addition during a zero-time update. This is an explicit interpretation of instantaneous capture, not a calibrated physical invasion time or a claim that the original per-call map was unchanged.

After capture settles, rollback trial steps bracket changes in wet-pocket, native-opening, conducting-film and donor sets. Split until the endpoint state is unchanged or a transition lies within the declared time tolerance. Rejecting a trial restores film banks, liquid state, slit modes, route state, source ledgers and numerical counters. Only accepted steps are recorded. All fixed geometry and route-ranking times remain aligned. Endpoint guard tests are empirical; they do not certify the absence of two crossings within one step.

The zero-time maps settle in at most seven iterations in the assessed runs. Their maximum water/salt redistribution residual is approximately 1.02e-20 model units, with exactly zero external addition. The branches are close through t=44. The next switching episode prevents advancement to t=48.

## Bounded alignment outcomes

Stop a branch if one guard changes at least 32 times among 64 consecutive localized brackets spanning at most 0.001 model time. This operational diagnostic identifies unresolved rapid switching; it does not prove an infinite-event mathematical singularity.

| Maximum step | Event tolerance | Stop time | Switching contact | Repeated guard changes | t=48 |
| --- | --- | ---: | --- | ---: | --- |
| 0.005 | 1e-06 | 44.232612305 | 000001–001100 | 42 | Not reached |
| 0.0025 | 1e-06 | 44.000322876 | 000110–001100 | 34 | Not reached |
| 0.00125 | 1e-06 | 44.000371094 | 000001–001100 | 36 | Not reached |
| 0.0025 | 5e-07 | 44.000197144 | 000110–001100 | 34 | Not reached |

All dominant compartments remain above 80% over their observed partial trajectories. Minimum observed shares are 81.68% for the 0.005 branch and 85.46% for the other three. These are not full t=43–48 scores. None completes, and none is promoted to cavity-maintenance acceptance. The prior complete fixed-step replays remain earlier-method observations.

Halving the event tolerance does not clear the bottleneck. At maximum step 0.0025, the two tolerances encounter contact 000110–001100 around t=44.0003 and t=44.0002. Its wet/dry classification changes 34 times in clusters spanning 2.45e-4 and 1.19e-4 model time. The finer bracket compresses the switching cluster rather than producing a resolved continuation.

The initial two pilot workers were interrupted after spending over two CPU minutes without a half-unit checkpoint. They are preserved as an operational pilot. All four instrumented tests were then run with explicit cluster detection. Adding failure checkpoints and partial budget reporting reproduced their accepted trajectories exactly. [Audited summary](summary.json) · [Diagnostic figure](event_alignment_diagnostic.png)

## What the local probes show

The critical variable is free bulk water after film and native slit storage, v. The current pressure-terminal classifier changes at v = 0.001 model water units. Below that value a site acts as a dry relay; above it the site supplies a pocket pressure and can become a donor. The classification changes the film pressure solve, exchange, external replacement and film-water allocation.

Probe each saved failure state just below and above this cutoff, using offsets 1e-7, 1e-8 and 1e-9. Preserve each perturbed pocket's salt concentration and hold the rest of the state fixed. Repeat the tiny drift evaluation at dt = 1e-9 and 5e-10. The signs persist across all 48 evaluations and both probe clocks.

At the 0.0025 / 1e-6 failure state, for example, free water increases at approximately +0.02519 model units per unit time just below the cutoff. Just above it, the site becomes a donor and free water decreases at approximately -0.51422. The vector fields on both sides point toward the switching surface. This explains why simply locating successive crossings more accurately does not produce an ordinary smooth continuation.

A local counterfactual withholds the computed donor source for that same pressure/film step. The below-cutoff rate remains positive and the above-cutoff rate becomes more negative, approximately -0.63342. The attracting local switch therefore does not require external donor replacement at that state. This is an instantaneous mechanism check, not a full source-off trajectory or a claim that supply is irrelevant to the eventual cavity outcome. [Probe code](probe.py) · [Saved probe results](probe-summary.json)

## Audits and limits

Four fixed-clock instrumented trajectories match the earlier complete outputs exactly. Four saved failed-event states exercise real positive trial external input, repeat the same trial twice, and restore the entire captured physical state and ledgers exactly after rollback. The local probe balances close.

All assessed partial native/external water and salt budgets close to better than 5.4e-15 model units; film-ledger residuals are below 9.8e-15. Native slit rejections and exterior wet crossings remain zero over the observed intervals. These checks establish conservative bookkeeping during the attempted continuation, not a result at t=48. [Audit code](audit.py) · [Audit log](audit.log)

The guard test, instantaneous capture interpretation and chattering stop are numerical/modeling choices. The local signs support an attracting switching-surface interpretation, but do not prove that every possible integrator fails, identify a unique generalized solution, or validate a physical wetting law. The inherited cap wall and pressure/pumping attachment remain proxies; cell–liquid excluded volume and an explicitly deforming lumen wall remain unmodeled. No new embryo or experimental data was used.

## Next model decision

Separate the reporting cutoff for a visible bulk pocket from the constitutive law determining hydraulic wetness, pressure support and film connectivity. A site should not change its physical boundary condition solely because it crosses a scoring threshold. Specify a consistent wetting/pressure or contact-complementarity law, including how a draining site transitions to a liquid film, and test this saved two-sided fixture before another full t=48 run. A hysteresis width, continuous interpolation or generalized sliding rule would be a declared constitutive/timing choice requiring its own limit checks, not a tolerance adjustment to obtain a favorable outcome.

## Reproduction

The runner verifies the pinned predecessor and copies the saved common-state bundle into this study directory. Four trace branches and four alignment branches use two CPU workers with one BLAS thread each. The `reference` symlink points to the predecessor's qualified reference and is recreated by `initialize()`.

```bash
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py trace --workers 2 > trace.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python -u run.py align --workers 2 > aligned-final.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python probe.py > probe.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../../../ python audit.py > audit.log 2>&1
MPLCONFIGDIR=/tmp/codex-embryo-mpl OPENBLAS_NUM_THREADS=1 python figure.py
```

The historical trace/pilot code and protocols are preserved with their original hashes. `qualification.sha256` pins the final protocol, source, probe, audit and plot. The `before-checkpoints` files are the completed chattering assessments before checkpoint/reporting instrumentation and are used to verify numerical trajectory identity.
