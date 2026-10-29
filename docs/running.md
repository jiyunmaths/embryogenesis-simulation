# Running and reproducing the project

The [README](../README.md) describes the scientific model and claims. The [lab notebook](lab_notebook.md) records execution status; [backend policy](backends.md) defines which numerical regimes are qualified. A demonstration run is not a reproduction of a reviewed scientific experiment.

## Install

From the repository, with Python 3.10 or newer:

```bash
python -m pip install -e '.[test]'
```

Core dependencies are NumPy, SciPy, Matplotlib and scikit-image. Scientific GPU paths additionally require the compatible PyTorch/CUDA environment and compiled kernels described in the backend documentation. They are not automatically enabled by installing the package or opening the dashboard.

## Interactive demonstration

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m embryo.dashboard
```

Open [http://127.0.0.1:8765](http://127.0.0.1:8765). Run/pause/resume advances the simulation; reset applies edited parameters to a new zygote. Cell-surface rendering, polarity/contact views, retained-frame playback and benchmark controls are explained in [the dashboard guide](dashboard.md).

The historical dashboard/core model includes a supplied fate switch and can show A/B labels. Those labels are not used in the current attribute-based identity research. Downloaded visualization frames are not full restart checkpoints.

## Scientific experiments

Use an experiment's frozen protocol, prescribed preparation and gated coordinator. The [notebook report catalog](lab_notebook/run_records.md) links launch records and assessments; each study's method document specifies prerequisites and invocation. Full source checkpoints and local result artifacts are required when the preparation depends on earlier studies.

Do not substitute a dashboard preset, restore into a different simulation class, or change a pinned parameter merely to launch a reviewed experiment. Such changes define a new preparation and need their own numerical checks. Observe the distinction between fresh zygote development and continuation of prepared mature chemistry.

| Compute path | Role |
| --- | --- |
| `AttributeSimulation` / native CPU variants | Attribute-based reference and historical research preparations; supported numerical scope depends on the protocol. |
| `ReferenceDevelopment` / `DevelopmentGpu` | Progressive cleavage with mandatory phase-carry, chemical-correction and developmental checkpoint fields. |
| Resident PyTorch/custom CUDA mature adapters | Gated continuations of compatible mature states, with no unsupported division or silent schema transition. |
| SciPy frozen ODE solvers | Chemical systems on measured fixed operators, with independent integration comparisons. |
| Core `Simulation` | Historical supplied-fate demonstrations and reproduction of their original outputs. |

The qualified GPU architecture uses PyTorch arrays/matrix operations and custom CUDA mechanics/geometry/polarity. GPU choice is machine-specific; use the designated device recorded in the launch metadata. Avoid competing coordinators on the same device. [Backend scope](backends.md), [developmental method](development_gpu_qualification.md), [fresh-zygote protocol](fresh_zygote_pilot.md).

The opt-in N/G/F regulatory adapter has a separate
[complete-checkpoint qualification](regulatory_checkpoint.md). Its new
`CheckpointRegulatoryGpu` inherits the accepted numerical step and saves
regulatory amounts, correction terms, budgets, inherited capacities, division
state and native geometry history alongside mechanics. Its loader requires
the explicitly named schema and matching provenance. Original
`endpoint-fields.npz` files are diagnostics and cannot be resumed. Entering
from an inheritance start uses the separate `from_inheritance` conversion
followed by declared regulatory initialization; it is not a substitute for
restoring an evolved regulatory checkpoint. Full replay qualification must
pass before these endpoints support a subsequent scientific intervention.

## Parameterized frozen-context assays

New crossed-context, equilibrium and withdrawal tests use one CPU framework,
`embryo.frozen_assays`, with a JSON configuration. The historical study modules
remain available for exact reproduction. The framework checks the accepted
parent assessment and hashes the small input arrays it actually consumes; it
does not rehash unrelated raw phase-field archives.

For a new reproduction, choose a new output directory (existing outputs are
never overwritten):

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m embryo.frozen_assays prepare \
  --config docs/kinetics_robustness_config.json \
  --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/kinetics-robustness-repeat
python -m embryo.frozen_assays run \
  --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/kinetics-robustness-repeat
python -m embryo.frozen_assay_review \
  --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/kinetics-robustness-repeat \
  --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/kinetics-robustness-repeat/review.json
```

The supplied configuration uses four CPU workers and no GPU. `prepare` requires
the accepted fresh-context inputs at their pinned paths. Change variant lists,
coupling scans or schedules in a copied configuration before preparing a new
study. See the [kinetics design](kinetics_robustness.md) for equations and scope.
`completed_pending_review` denotes completed computation, not acceptance.
The review uses separate rational-root bracketing and BDF reconstruction.

For full 16-cell steady-state branches, use the same `prepare`/`run` commands
with `docs/network_continuation_config.json` and a new output folder. Its
`kind: network_continuation` selects the full-network model and pseudo-arclength
engine; all neighboring chemical states remain free. The separate audit command
is `python -m embryo.network_review --root <study-folder> --output <new-review-folder>`.
That audit also runs the registered selected Radau/BDF integrations. See the
[continuation design](network_continuation.md); do not confuse these 32-variable
branches with the earlier two-variable target/reservoir polynomial.

The same entry point also runs `kind: network_regulation`. The
[extracellular comparator configuration](extracellular_regulation_config.json)
selects `model: extracellular`: finite extracellular capacities, conservative
signal exchange and continuously active intracellular regulators. It reuses
the population-intervention and outcome code, with per-family timing overrides.
Its [prospective design](extracellular_regulation.md) specifies geometry-only
calibration, early/mature eligibility, paired source clocks and independent
Radau/BDF solves. Use a fresh root; the live GPU model is a separate code path.

The [retained-space configuration](retained_space_config.json) uses the same
adapter with `assay: retained_space_removal`. It reuses qualified parent
preparations and exclusions, replays one accepted deletion per family, and
compares retained with initially cleared extracellular spaces. Intracellular
and extracellular state counts can differ. See the [registered design](retained_space.md)
for zero-initial-signal handling, amount accounting and continuous-expression
metrics. The separate [saved-data audit](../archive/study-reviews/2026-10-28-retained-space/review.py)
checks the declared output root and uses a transport linear program independent
of the simulation's assignment-based distance calculation.

The [mechanism configuration](extracellular_mechanism_config.json) uses that
same adapter with explicit `selection` filters and `arms`. `no_vacant_decay`
preserves retained space but sets its vacant-site decay to zero; `kron_routes`
uses the exact stationary reduction to add indirect routes to surviving sites.
The latter does not reproduce finite-time storage dynamics. The prior retained
comparison and its reviewed arrays are pinned as additional references. See the
[assessment](extracellular_mechanism_assessment.md) and its
[saved-data audit](../archive/study-reviews/2026-10-28-extracellular-mechanism/review.py).
Reuse `prepare`/`run` with a new root; do not rerun into completed output folders.

The [clearance-split configuration](clearance_split_config.json) adds named
`clearance_fractions` and selected `arms`. The model receives bulk decay and
per-cell uptake capacities separately and saves the derived effective loss
rate. `arm_replays` check endpoint fractions against pinned accepted trajectories
before each family's new cases. Additional reviewed references are hashed along
with the parent inputs. The [physical model](extracellular_clearance.md) explains
the exact intact-state equivalence; the [assessment](clearance_split_assessment.md)
links the separate audit. This remains a frozen CPU assay.

The reusable [amount-coordinate kernel](../embryo/extracellular_amount.py)
supports changing volumes, conservative remaps and division in a separate CPU
reference model. Its [qualification](extracellular_amount_assessment.md) uses
a small archived validation harness, not the live GPU runner. To reproduce the
main checks, copy [the configuration](extracellular_amount_config.json), change
its `root` to a fresh data4 folder, and run from the repository root:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python archive/study-reviews/2026-10-28-extracellular-amount/run.py prepare --config path/to/new-config.json
python archive/study-reviews/2026-10-28-extracellular-amount/run.py run --config path/to/new-config.json
```

The [direct-kernel reference supplement](../archive/study-reviews/2026-10-28-extracellular-amount/kernel_reference_check.py)
and [independent audit](../archive/study-reviews/2026-10-28-extracellular-amount/review.py)
complete the qualification; the main run alone is insufficient. These archived
scripts target the recorded output root. For a fresh reproduction, copy them
and set the output/input roots to that new run before execution; preserve their
forcing, tolerances and gates. The supplement refuses to overwrite existing
evidence. The [audit notes](../archive/study-reviews/2026-10-28-extracellular-amount/review_notes.md)
explain the coverage supplement and an arithmetic-roundtrip audit correction.

The reusable [compartment replay adapter](../embryo/compartment_replay.py) adds
an offline, single-generation reconstruction of recorded volumes, conductances
and division maps. The [bounded study](extracellular_geometry_replay_assessment.md)
is complete but failed its moving qualification screens. To reproduce it, copy
[its configuration](extracellular_geometry_replay_config.json), select a fresh
data4 `root`, and run:

```bash
python archive/study-reviews/2026-10-28-extracellular-geometry-replay/run.py prepare --config path/to/new-config.json
python archive/study-reviews/2026-10-28-extracellular-geometry-replay/run.py run --config path/to/new-config.json
python archive/study-reviews/2026-10-28-extracellular-geometry-replay/review.py --root path/to/new-root --output path/to/new-review.json
```

Keep the single-thread BLAS settings above; the configuration uses four CPU
workers. Compact saved geometry is sufficient, with no new 3D mechanics run.
The independent audit implements concentration dilution and ligand budgets
separately. Completion does not override the recorded timestep/sampling failures.

The [dense geometry follow-up](extracellular_geometry_refinement.md) restores the
same accepted GPU starts and observes unchanged mechanics every 0.075 units,
including separate graphs on both sides of each division. `RecordedInheritanceGpu`
only adds observation; it retains the qualified inheritance backend and rejects
any changed old observation, event or endpoint. `EventCompartmentReplay` then
interpolates within intervals of fixed cell count using measured event limits.
The [launch record](extracellular_geometry_refinement_launch.json) identifies
the collector, log and queued postprocessing.

Its archived `collect.py prepare --config <new-config>` registers fresh geometry
output; `collect.py run --root <new-root>` executes both GPU clocks sequentially.
Use the GPU UUID in the configuration and the thread settings above. After
successful geometry reproduction, `replay.py prepare/run --root <new-root>`
creates and executes the CPU study in `<new-root>/chemistry`; `review.py --root
<new-root>/chemistry --output <new-review.json>` runs its independent audit.
The registered `after_geometry.py` coordinator targets the recorded configuration,
pins its queued scripts and runs replay, audit and reporting automatically.
It stops on failed geometry or execution errors and preserves chemical gate
failures in the assessment. Use separate configuration and reporting copies
for a new reproduction; existing results are not overwritten.

The first dense CPU attempt stopped on cancellation roundoff when an edge
reached zero at a division boundary. The [recovery](extracellular_geometry_recovery.md)
preserves that attempt and uses convex endpoint interpolation, with no
conductance clipping. Its `recover.py prepare/run --root <geometry-root>`
registers and executes all CPU jobs in `<geometry-root>/chemistry-recovery`.
The unchanged `review.py` accepts that directory through `--root`; the recovery
report is `report_recovery.py`. Original geometry need not be rerun. Existing
historical protocols intentionally retain their original source hashes; they
must not be silently repinned to the corrected adapter.

The [online regulatory test](online_regulation.md) uses
`embryo.regulatory_torch` for float64 amount arrays and
`OnlineRegulatoryInheritanceGpu` for actual division callbacks. Its study
driver is `archive/study-reviews/2026-10-28-online-regulation/run.py`, with
`prepare`, `preflight` and `run` stages. Use `docs/online_regulation_config.json`,
the designated GPU UUID, and the thread settings above. A full-window CUDA
chemistry preflight must pass before the live stage. `pipeline.py` runs the live
stage followed by `review.py` and `report.py`, preserving failed checks.

The two chemical preparations and full/half geometry steps share one mechanical
path per clock. Compact native-step volume/contact arrays permit a separate CPU
concentration/dilution audit. No future daughter map is used during the live
update. Regulatory checkpoint/resume is not implemented: the experimental
adapter rejects the historical checkpoint writer rather than silently omitting
its additional amounts and corrections. Interrupted studies retain partial
records and require a separately registered restart; original inputs are kept.

The original online CPU audit and its native-boundary follow-up retain their
reference-method failures. The [independent amount-reference method](online_amount_reference.md)
now [qualifies this bounded window](online_amount_reference_review.md), using
saved geometry and both stable Radau concentration references. Its successful
execution recovery is `archive/study-reviews/2026-10-29-amount-reference/recovery.py`;
the original `run.py` and failed attempt remain preserved. The driver has
`prepare`, `run` and `assess` stages and saves under the data4
`online-regulation/amount-reference-recovery` directory. Preparation refuses
an existing directory; do not overwrite or silently repin the registered run.
This CPU reference needs no GPU and changes no production simulation code.
Acceptance is limited to the declared history, preparations, clocks and horizon.

For the frozen contact-law comparison, use the same `prepare`/`run` commands
with `docs/contact_law_comparison_config.json` and a fresh data4 output folder.
Its `kind: network_transport` uses the shared full-network chemistry with
alternative conservative contact laws, one fixed reference calibration and
paired Radau/BDF integrations. It reads compact accepted histories only.
See the [design](contact_law_comparison.md) and
[accepted assessment with separate audit](contact_law_comparison_assessment.md).

## Parameterized moving contact assays

The bounded [moving transport comparison](moving_contact_law.md) uses
`embryo.moving_assays` and [a JSON configuration](moving_contact_law_config.json).
For a new reproduction, copy the configuration and choose a fresh `root` in
that file; existing evidence is never overwritten.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e
python -m embryo.moving_assays prepare --config path/to/new-config.json
python -m embryo.moving_assays run --config path/to/new-config.json
```

Use the GPU/environment recorded in the protocol. The coordinator checks all
actual-start CPU/GPU prefixes before beginning long runs, then stops on failed
physical or paired-clock checks. Its status distinguishes qualification, running,
failure and completion pending review. Law-specific checkpoints require
`ContactTransportGpu.restore`; neither the dashboard nor old checkpoint readers
can silently adopt this transport model. The selected mature16-cell source and
constant-adhesion restrictions remain explicit; this is not a general
developmental runner or a resume command for an interrupted protocol.

The first registered contact-law run required a one-field audit-reporting
correction after all eight prefixes passed, before its first long step. Its
[explicit recovery](moving_contact_law_recovery.md) preserves the original
source/protocol and reuses the audited preparations. Use that recovery script
to reproduce the active study; the original generic source remains pinned.
This does not select membrane transport in the dashboard or live GPU model.

## Outputs and checkpoints

| Artifact | Meaning |
| --- | --- |
| `protocol.json` | Frozen design, thresholds, configuration, source/input hashes and interpretation limits. |
| `status.json`, per-job progress | Live execution state, including stops and failures. Completion is not acceptance. |
| History/network/event records | Observed chemistry, volumes, contacts, spectra, polarity, geometry and cleavage diagnostics. |
| Full `.npz` checkpoint | Physical state, lineage, random state and the correction/schema fields required by that backend. |
| Result/comparison records | Protocol-associated quality gates and paired numerical decisions. |
| Independent assessment | Reviewed evidence with its stated scope; preserves earlier failed comparisons. |
| `viewer.html` / sampled surfaces | Visualization; insufficient for complete state reconstruction or exact continuation. |

The large `outputs` and `output/studies` trees live on the data drive through symlinks. Some protocols retain canonical paths and require the SHA-validated relocation wrapper. Preserve original paths and use the launch record's adapter rather than rewriting hashed paths. [Storage instructions](output_storage.md).

Never overwrite recorded scientific outputs. Use a fresh directory for a new preparation and the study's explicit restart/resumption procedure for an interrupted run; not every coordinator supports resumption. Validate the required checkpoint schema before stepping it.

## Software verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q
```

GPU tests are opt-in and need the compatible environment/device; see the corresponding test module and qualified backend protocol before enabling them. Software tests, backend equivalence, spatial/time accuracy and scientific mechanism tests are different decisions. Use checks appropriate to the changed component, and retain all scientific gate failures.

The [verbatim former README](../archive/study-document-snapshots/2026-10-11-before-readme-notebook-consolidation/README.md) preserves earlier CLI examples and output tables as historical documentation. Current experimental parameters and accepted scope come from the recorded protocols and assessments.
