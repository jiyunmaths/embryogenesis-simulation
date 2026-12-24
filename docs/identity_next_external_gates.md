# External prediction and moving-tissue gates after the identity battery

**14 November 2026.** This is the bounded input and component assessment for
priorities 4 and 5 of the next identity battery. It does not change the frozen
identity protocols, reopen reserved experimental outcomes, or qualify a new
developmental simulation. The first three priorities can be investigated as
regulatory-system experiments while these two gates remain explicit.

## Decision

| Priority | What can be checked now | What is not established |
| --- | --- | --- |
| Experimental prediction excluded from fitting | Reconstruct the already qualified ordinal observable and verify that its missing-input guards still reject an unsupported circuit comparison | A mapped model-to-experiment prediction; the missing observation, initialization, time and intervention inputs have not appeared |
| Moving 3D tissue and fresh zygotes | Regress the exact clock, collision, explicit contact, conservative ligand and bidirectional material-work components | General free multicell mechanics, topology-changing developmental division, a conservative closure for the production phase fields, or new zygote histories |

The completed checks below are useful engineering and provenance tests. They
are not substitutes for the absent inputs or failed spatial mechanics gates.

## Experimental observable: inputs needed before prediction

The current [ordinal observation assessment](identity_observation_assessment.md)
uses 26 endpoint embryos from four reused early experimental litters. Its
equal-litter probabilities are 0.676688 for higher treated NANOG and 0.730434
for lower treated GATA6. These are cross-sectional marker comparisons, not
same-cell transitions or new lineage observations.

The saved reader continues to report `ready: false` and
`empirical_circuit_scoring_permitted: false`, with exactly four missing inputs:

1. **Shared readout and error law.** Supply preparation-linked measurement
   information supporting a common marker observation law and residual error
   or offset bounds across treatment arms. A monotone transformation preserves
   ranks only conditionally; it does not estimate arm-dependent errors.
2. **Independently justified starting ensemble.** Map the starting preparation
   to intracellular G/N/receptor/ERK and ligand states, retaining uncertainty.
   Starting and cultured fixed-embryo measurements have different processing
   scales and do not identify a same-cell trajectory.
3. **Physical time conversion.** Establish the model-to-culture clock
   independently of the scored response. An arbitrary model duration is not a
   calibrated culture duration.
4. **Drug-to-signal intervention.** Justify the effective MEK/ERK inhibition
   induced by the experimental treatment. The simulated receptor-gain cue
   used in recent identity assays is not automatically that intervention.

No new inputs were supplied in this turn. Late Saiz outcomes and reserved
reporter outcomes were not accessed. The existing bounded comparison remains
capped at sixteen integrations: two fixed circuit packages, matched
control/intervention, BDF/Radau, and two tolerances. Concrete inputs and gates
must be registered first; no noise, clock, kinetic or initial-state sweep can
stand in for their identification. This is an input-identification stop, not a
new failure or success of either circuit.

The mechanical-loading alternative has a separate prerequisite chain. A
single fully mapped WT pull needs its table/sample ID and movie crosswalk,
last-failed/first-successful pressure brackets with frame times, measured
probing-pipette radius and authoritative image calibration. A genuinely
reserved loading protocol is needed after that reconstruction. The
[local request draft](contact_physics_data_request.md) is not a data return;
no request was sent. Previously derived midpoint forces cannot be inverted
and reused as independent pressure measurements.

## Geometry and contact transport: exact current gate

The current evidence distinguishes three representations:

- The free bonded doublet qualifies deforming vertices, interface and rim in
  its fixed topology. It does not qualify a developing multicell tissue.
- The confined power partition qualifies a force-driven, contact-changing
  four-cell-plus-medium bridge and bidirectional chemistry/material work in
  that declared preparation. Planar convex faces and a confining box are
  imposed. Shared contact gives direct conductance `g = P A`; a resolved
  positive medium gap gives zero direct conductance. Full ligand dynamics
  remain explicit.
- The free curved four-cell panel remains **unqualified**. Smaller timesteps
  did not repair raw facet rim-force balance, finer-mesh settling or one
  fitted-angle spatial trend. The exact clock and collision repairs qualify
  their separate components, not this complete time-180 recovery.

The [mechanics integration report](mechanics_integration.md) and
[component qualification](vertex_numerics_qualification.md) preserve these
different scopes. At refined meshes 6/9/12, raw rim-force RMS is
0.51762/0.33933/0.23807 against 0.40/0.25/0.18 limits. Late RMS speed on meshes
9/12 is 2.4360e-4/3.8334e-4 against a 1e-4 limit.

The [saved-state contact-rate diagnostic](contact_area_rate_assessment.md)
already answers a useful part of the residual-motion question. Tangential
motion accounts for 99.50–99.98% of squared late speed; physical shared-area
changes over time 170–180 are only 0.0037–0.0054%. However, medium/fine shared
areas differ by 1.606%. Thus another timestep-only full rerun is not the
decision-relevant next test. Shared-area neutrality also does not establish
cell–medium transport accuracy, chemical harmlessness or spatial convergence.

The next legitimate mechanics experiment is a new **spatial force and mesh
method test**, informed by the saved trajectories and registered before new
outcomes: independently reconstruct the force balance at rims and quantify
normal versus tangential geometric errors, then test any proposed
reparameterization or discretization repair against the unchanged physical
energy, volume, dissipation and convergence gates. Neither deleting
tangential velocity nor loosening the speed gate is already justified.

If a bounded coupled test is needed sooner, the qualified confined
preparation is available. Its geometry, contact/medium law and supplied
mechanical loading must remain explicit. A new identity assay would still
need a pinned adapter for its full state/cumulative amounts, an agreed
observation and lineage rule, and matched fixed-contact/material/polarity
controls. Existing component tests are not an executed version of that new
assay. Fresh zygote development and physical divisions follow the applicable
mechanical and transport gates; they are not replaced by prescribed growing
rings or by the old phase-field runs.

## Checks executed in this assessment

The following source-only suite passed **201 tests in 27.05 seconds** on the
current checkout. Observation fixtures are manufactured; no experimental
outcomes are read by those tests. Geometry and chemistry fixtures check
existing components rather than generating new developmental histories.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /home/sji/miniforge3/envs/deeplearning/bin/python -m pytest -q \
  tests/test_identity_observation.py \
  tests/test_vertex_clock.py tests/test_vertex_intersection.py \
  tests/test_power_partition.py tests/test_spatial_ligand.py \
  tests/test_contact_coupling.py
```

The independent ordinal reader also passed **213 checks**, with zero
integrations and zero fits. It enumerates cell pairs directly with exact
nested rational weights and uses only the existing permitted early export.
Without `--write-report`, the command prints its result and writes no archived
study files:

```bash
/home/sji/miniforge3/envs/deeplearning/bin/python \
  benchmarks/stage_response/audit_identity_observation.py \
  --root /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-ordinal-observation-v1
```

The small status files listed below were reread and hashed. No full raw-array
re-audit, new free-mechanics trajectory, experimental fitting or new zygote
simulation was performed. All prior frozen results remain unchanged.

| Saved evidence under the data4 `output/benchmarks/` root | Current status | SHA-256 |
| --- | --- | --- |
| `identity-ordinal-observation-v1/result.json` | Observable complete; empirical comparison blocked; late/reserved outcomes unopened | `190b53c1f709c4c513d39ea51c67538d95169f26a0eeff106e8fe5305384f1c7` |
| `free-four-cell-full-clock-refinement-v1/analysis/joint_assessment.json` | Complete, `qualified: false` | `1cdf2a0ee685567ac58a3c39dc38054e29238c899c7df552c0772aecb8dc7647` |
| `vertex-clock-collision-qualification-v1/joint_assessment.json` | Components pass; full mechanics false | `348dcb07f4cb12a55df48e47af1a035cd4e631eec79e59695ab293a7ec225e6f` |
| `bidirectional-contact-coupling-clock-followup-v1/analysis/joint_assessment.json` | Confined coupled model qualifies; no new histories | `4da9b16f08ad4d24c61af6c6f1b7aab1a242aea8d30a9b548b5f467ec6f6c04d` |
| `contact-area-rate-diagnostic-v1/results.json` | Saved-state diagnostic complete; no chemistry integrated or permeability calibrated | `3f84a7caaf465ff4261e6e2088a455100740898c4154b684e481b88c526d034d` |

This report closes the available prerequisite and regression checks for this
battery. It leaves the prediction and general-development gates open, rather
than converting missing inputs or an old failed mechanical panel into passes.
