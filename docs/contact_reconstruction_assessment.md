# Contact reconstruction: conditional profile inversion passes

The [registered benchmark](contact_reconstruction.md) completes all 144 cases
in **16.37 seconds on four CPU workers**. The unchanged reconstruction rule
passes the bounded profile panel. This qualifies inversion of the specified
noiseless measurement profile; it does **not** qualify contacts in evolving
tissue or replace the production overlap estimator.

## Results

| Registered check | Result |
| --- | --- |
| Core cases resolved with correct contact/gap status | 128/128 |
| Touching area, relative error at most 5% | 32/32; maximum error 7.996e-9 (fraction, not percent) |
| Positive gaps, inferred area at most 1% of matched touching area | 96/96; all inferred direct-contact areas exactly zero |
| Quarter-interface-width gaps | 32/32 correctly identified as gaps |
| Off-model deformed profiles | 16/16 UNRESOLVED; null area and conductance/P |
| Paired mesh/sampling comparisons | 16/16; maximum relative area difference 4.769e-9 |
| Pose comparisons | 4/4; maximum relative area spread 7.940e-9 |
| Independently supplied 128-gon faces | 128/128; maximum circle-area discrepancy 0.04015%, gaps exactly zero |
| Operational errors | Zero |
| Focused tests | 18 pass, including label swap, null-exchange rejection and JSON-order regression |

The minimum scaled-Jacobian singular-value ratio is 0.01058 against the 1e-8
local conditioning limit. The maximum full-support residual is 1.326e-7 against
the 1e-6 maximum-residual limit; full-support RMS and held-out gates also pass.
The deliberately curved profiles have full-support RMS residuals 0.00657–0.00809,
far above the pinned 1e-7 RMS limit, and fail both residual gates. The method
therefore abstains rather than assigning confident zero exchange to them.
This is one specified model-mismatch control, not a comprehensive uncertainty
assessment or proof of global identifiability.

There are 32 touching cases and 96 positive-gap cases, spanning two radii,
two spacings, four orientations and two offsets. They are manufactured
measurement fixtures, not independent embryos or developmental histories.
No moving mechanics, chemistry trajectory or biological permeability fit is run.

## What the result means

The large overlap-area and gap-leakage errors in the earlier
[scorecard](mechanics_contact_scorecard.md) are not inevitable under this known
profile assumption. The sampled fields contain enough information for a
profile-specific fit to recover the hidden geometry without receiving its true
radius, gap, orientation or center. That is a useful distinction between the
information present in the fixture and the accuracy of a chosen readout.

The result depends strongly on the assumed generator. The candidate fits the
same product of logistic profiles used to construct the core fixtures. It has
not independently identified a physical sharp interface, and the tiny errors
are not a biological accuracy estimate. The 1e-4*epsilon gap convention is a
numerical decision rule for these noiseless fields. Noise, incorrect width,
noncircular/curved contacts, closed cell shapes and general moving interfaces
are not qualified. The single curved control is rejected, not reconstructed.

Consequently, do not export this global seven-parameter cylinder fit as a
general developmental contact operator. Continue to preserve UNRESOLVED as a
missing measurement, never an imputed zero conductance. Resolving the physical
contact representation for curved interfaces remains the next decision; that
could require explicit shared-interface tracking or an independently validated
local reconstruction. Extracellular ligand transport needs its own route and
parameters. Moving-material timestep, stationarity and extra-phase failures
also remain unchanged. No developmental promotion follows from this panel.

## Preserved reporting failure

The first run finished in 16.38 seconds with every individual accuracy and
rejection check passing, but the aggregate panel-completeness gate failed.
The runner assigned fixture identifiers using dictionary insertion order;
sorted JSON serialization changed that order before the summary regenerated
the expected panel. This was a reporting/identity defect, not a fit failure.

The original protocol, runner snapshot and failed report remain under data4
`output/benchmarks/contact-reconstruction-v1/`. The only runner correction
sorts normal/offset labels canonically in four loops. A regression test verifies
identical fixture identities before/after JSON round trips and dictionary
reordering. A newly pinned v2 repeats the same 144 geometries, decoder and
limits. No optimizer start, profile coefficient or scientific threshold changes.
The independent audit compares results by geometric specification so the case
identifier change cannot hide a different input or fit.

## Reproduction and independent verification

Use the project Python, with a new output directory:

```bash
python benchmarks/contact_reconstruction.py prepare \
  --config docs/contact_reconstruction_config.json --output /path/to/new-run
python benchmarks/contact_reconstruction.py run --output /path/to/new-run --workers 4
python -m pytest -q tests/test_contact_reconstruction.py
```

The runner pins eight consumed source/configuration files before fitting,
limits BLAS/OpenMP to one thread per worker, and saves atomic per-case results.
Dense arrays are regenerated from the pinned analytic recipe rather than
duplicated on disk. Scientific acceptance is independent of wall time.

Independent saved-result verification regenerates field hashes and samples,
evaluates fitted geometry without importing candidate prediction functions,
rechecks accuracy/coverage/pose gates, and compares the original and corrected
runs. All 144 field hashes, 432 sampling hashes and eight source pins verify;
maximum residual-metric disagreement is 1.11e-16. Four independent central-
difference Jacobian checks agree. All 144 original/corrected fits and inputs
agree when paired by geometric specification. The audit takes 41.86 seconds
on one CPU worker.

A separate four-case diagnostic uses a transverse-vector norm to avoid the
radial squared-distance subtraction. Point predictions differ by at most
4.70e-9 and every original residual-gate decision remains unchanged. This is
an arithmetic check, not another physical validation or a relaxed tolerance.
Audit receipts and exact source snapshots accompany the final results at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/contact-reconstruction-v2/`.
