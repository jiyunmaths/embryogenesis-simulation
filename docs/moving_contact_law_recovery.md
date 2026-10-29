# Moving contact-law reporting recovery

All eight registered actual-start CPU/GPU prefixes and exact eight-step restart
checks passed. Maximum errors were chemical-log1.5513e-8, relative-transport
4.0442e-7, relative-volume2.3048e-11, polarity3.4778e-10, visible-phase2.9803e-8
and effective-phase1.7073e-9, within the original limits. Qualification took429s.

The first long path then stopped at its initial audit, before any integration:
`KeyError('volume_projection_max')`. The developmental backend returns this
additional audit field, but the new coordinator initialized only four reporting
accumulators. This is a reporting failure, not a failed CPU/GPU comparison or
an observed physical trajectory failure.

The original source, protocol, status, log and failure checkpoint remain intact
under data4's `output/studies/moving-contact-law`. A separate
[recovery script](../archive/study-reviews/2026-10-26-moving-contact-law/reporting_recovery.py)
adds only `volume_projection_max=0.` to the reporting accumulator initialization.
The exact source replacement is registered, and two regression tests ensure
that all physical steps, thresholds and outcome calculations remain unchanged.
The original45 focused tests also passed.

The [separate saved-state audit](../archive/study-reviews/2026-10-26-moving-contact-law/startup_review.json)
checks hashes, all eight recorded prefix gates, exact inherited geometry,
polarity, lineage, RNG, phase carry and correction ancestry, plus the intended
near-uniform chemical reset. Recovery preparation additionally proves every
array and metadata field in the failed checkpoint is identical to its prepared
state. This audit does not independently rerun mechanics or accept full-window
results.

The fresh recovery directory is
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-contact-law-reporting-recovery`.
It links to the qualified starting checkpoints and reports, avoiding duplicate
large arrays. The recovery protocol pins those originals and the exact repair;
new trajectories and results are written only to the recovery directory.
The [launch record](moving_contact_law_recovery.json) identifies its process and
protocol. All eight240-unit paths, paired-clock gates and final scientific review
remain required. No horizon, coupling, calibration or tolerance was changed.

Startup verification after recovery confirms the first membrane/probe path
advanced through elapsed4.5 with no clipping, maximum volume error1.0523% and
conservative residual6.66e-16. A separate compact-array spectral reconstruction
agrees within8.89e-16. The designated GPU is active. Initial runtime estimate
is14–18 hours for the complete eight-path comparison, excluding final review;
this estimate uses early throughput and is not a completion guarantee.
See the [verification record](../archive/study-reviews/2026-10-26-moving-contact-law/running_verification.json).

For this registered recovery, run the script with `prepare` once, then `run`,
using the same GPU and environment as the original design. It deliberately
rejects any different failure or already-started recovery. Keep the original
generic runner pinned until its recorded study has been reviewed; a later
framework revision can incorporate this reporting correction with an explicit
source transition.
