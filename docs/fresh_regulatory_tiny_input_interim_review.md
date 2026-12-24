# Tiny-input experiment: OOM interruption and provisional fine-geometry results

Reviewed 30 October 2026. **The experiment is incomplete.** Four of ten new
integrations finished; six remain unfinished or unstarted. The service journal
and kernel log confirm an out-of-memory kill at **13:55:57–59 EDT**, about
22 minutes after launch. No study workers remain, and the saved `running`
status is stale. The registered complete audit has not run. There is no current
completion ETA while execution is stopped.

[Registered design](fresh_regulatory_tiny_input.md) ·
[Partial saved-data review](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input/interim-review.json) ·
[OOM evidence](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input/oom-evidence.json)

## What completed

The fine-geometry zero-input and tiny-input paths both complete with Radau and
BDF at rtol=1e-13 / concentration-scaled atol=1e-15. These are four numerical
integrations nested in **one history, 1201, with mechanical feedback off**.
Each finishes t=24 with all 31 division maps, 32 cells and 161 observations.
The four saved individual budget, birth, event, impulse and applicable baseline
online/reference checks pass. No ordinary numerical exception is recorded in
the interrupted worker folders.

The missing work is the two fine-geometry perturbed 1e-12 paths and all four
refined-geometry perturbed paths. Four of these have partial progress through
the final division; the two 1e-12 BDF cases never created a worker folder.
The missing final interval is t≈15.35–24, where expression profiles resolve.
Partial progress files contain no restartable chemical state.

The review verifies all **219 protocol pins**, the protocol hash and all sixteen
new result/array/sample/impulse file hashes. It reconstructs the first impulse
from the saved predivision state and birth map; N amount is conserved exactly
to saved precision, and the prescribed input is the only initial difference.
It also reconstructs observation profiles and maternal eligibility. This is
a partial check, not a replacement for the full registered event/budget audit.

With six reused baseline references, **13 of the required 24 within-arm native
comparisons are available; all 13 pass**. Maximum log discrepancy is 3.863e-6,
below 1e-5. The two completed perturbed references agree within **1.962e-7**
on all native knots. Eleven reference comparisons, perturbed cross-clock checks
and the complete independent audit remain unavailable.

## Provisional scientific readouts

The table compares tighter Radau paths on the fine geometry. Tighter BDF
reproduces their outcome classifications and closely matches the continuous
effects. These are **single-geometry observations**, not accepted cross-clock
findings.

| Measurement | Zero input | Single 1e-6 input |
| --- | ---: | ---: |
| Final N-high / G-high / intermediate cells | 16 / 16 / 0 | 16 / 16 / 0 |
| Primary profile coexistence onset | t=18.15 | t=18.15 |
| Primary persistence confirmation | t=19.20 | t=19.20 |
| Loose-threshold onset | t=17.70 | t=17.85 |
| Strict-threshold onset | t=18.60 | t=18.60 |
| Final SD(log N) | 2.8139256 | 2.7955668 |
| Resolved mothers at division, all thresholds | 0 | 0 |

Final profile assignments are identical cell by cell under all three thresholds.
There are transient assignment differences: 26, 22 and 20 cell/time entries at
strict, primary and loose thresholds, respectively. Both solvers reproduce these
counts. They are nested observations, not independent cells or histories.
The loose-onset delay is one observation interval (0.15), below the registered
0.30 onset-effect floor. All profiles still resolve after the final division;
there are no eligible resolved maternal profiles for testing inheritance.

**Continuous concentrations change despite identical endpoint categories.**
The maximum SD(log N) change is 0.02861, and the final change is −0.01836.
The maximum log-concentration distribution distance is 0.05580; final N
distribution distance is 0.04804. For example, cell 32 (lineage `10011`) ends
with N=0.46045 without input and N=0.24200 with input, while retaining its
G-high profile. At t=22.2, its G changes from 0.66088 to 1.49279. The largest
saved-observation homologous log difference is 0.81482; its endpoint counterpart
is 0.64328.

These within-geometry effects are much larger than the observed Radau/BDF
disagreement, and the continuous aggregate effects exceed the 0.01 reporting
floor. **The registered sensitivity criterion is nevertheless undecided**:
it also requires all reference settings, both geometry clocks and their
uncertainty comparison. The results do not prove full robustness of profile
selection, that numerical noise caused the baseline pattern, autonomous identity,
or inheritance. The baseline's separate cell-specific trajectory limitation
remains in force.

## Execution failure and recovery recommendation

The kernel records **global OOM**, rather than a finite memory-cgroup constraint,
and identifies worker PID 11336 as the victim with **16,124,016 KiB resident
anonymous memory (about 15.4 GiB)**. Inspected current ancestor cgroups have no
finite memory maximum. The process-pool failure follows this kill. Post-exit
`systemctl show` defaults report success for the unloaded unit, but the retained
journal explicitly records `oom-kill`; the journal and kernel event are the
historical evidence.

The unchanged reference wrapper requests `dense_output=True` for an entire
interdivision interval and retains every accepted internal state. Installed
SciPy also retains an interpolant for every internal step; BDF copies its
difference array into each interpolant. This is an avoidable source of memory
growth in long, tightly integrated intervals. It has not yet been separately
profiled as the sole cause of the peak, and the machine's other memory use at
the kill is not attributed here.

Before resuming, bound the output-storage memory: sample the declared native
knots as integration proceeds, retain positivity/budget checks on every accepted
internal step, and discard past interpolation objects. Confirm agreement with
the existing saved references before using that execution change. Then restart
only the six missing cases, initially with one or two workers and a fresh
process per case. Preserve all four completed outputs and archive partial
folders/status. Keep equations, geometry, impulse, solver tolerances, maximum
step and every acceptance criterion unchanged. Do not simply repeat the
four-worker launch, thin geometry, or loosen tolerances.

No simulation was relaunched, pinned code changed, or new scientific claim
accepted by this review.
