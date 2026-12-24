# Prescribed curved contact and transport: assessment

The [manufactured panel](curved_contact_manufactured_protocol.md) passes its
declared gates and both saved-data reviews. It establishes a test fixture for
changing curved-cell contact geometry and conservative tracer exchange. The
geometry is **prescribed**: four cells form two separated doublets, and no
force-driven topology transition or connected free tissue is simulated. The
outer surfaces are curved, but each shared contact is a flat disk; curved
shared interfaces remain untested by this fixture.

## Geometry

All 33 explicit meshes (three resolutions, eleven sample times) have closed,
oriented cell shells, correct shared-interface ownership and zero detected
nonlocal intersections at the sampled coordinates. An independent reader
uses a separate spatial broad phase and the same exact triangle predicate; it
measures 15 positive-gap snapshots directly from mesh vertices, with gaps
0.0012566–0.2000 in the model's length units. At both exact tangencies the
topology remains unresolved. No continuous-time collision or clearance
guarantee follows from the sampled checks.

| Subdivisions | Maximum relative mesh-volume error | Maximum contact-area error | Maximum free-area error |
| --- | ---: | ---: | ---: |
| 12 | 0.02823 | 0.006977 | 0.17863 |
| 24 | 0.007119 | 0.001749 | 0.04481 |
| 48 | 0.001784 | 0.0004375 | 0.01121 |

Area errors use the protocol's unit reference length. The largest mismatch
between saved triangle interface area and the polygon formula actually used in
transport is 2.0e-15. The chemical calculation uses fixed **continuum** cell
volumes and analytic free areas rather than these imperfect mesh volumes or
mesh free areas; it is a declared hybrid, not a mesh-consistent transport
solver. The finite medium is a well-mixed pool, not a resolved fluid domain.

## Transport and controls

All **36 matched cases** and **18 equilibrium/zero-permeability controls**
completed. The independent reader checks saved amounts, each clock and event
boundary, pair-transfer balances, reference trajectories and source hashes.
Maximum concentration differences from the matching independent continuous
reference were 2.64e-4, 6.72e-5 and 1.78e-5 at the three meshes. Relative
amount drift is below 3.2e-15 across the 36 matched cases and below 6.6e-15
including controls. The deliberately unaligned clock is split at
the two events.

In the fine moving-medium case, direct 0–1 transfer during the open gap is
exactly zero; exchange through the pool remains nonzero. Holding that direct
contact artificially fixed produces 0.05160 amount units of direct transfer
during the same gap. This is a numerical control demonstrating why an old
contact cannot simply be carried across a geometric separation; it is not a
prediction of embryo signaling. Results cover passive tracers, not the full
ligand and regulatory model.

The limits were declared before the full panel, but static geometry errors and
four fine-mesh transport examples were inspected in preflight; this is not a
blind validation. The saved reference/exact-clock artifacts were hashed after
the run rather than pinned individually in the original manifest.

## Limiting mesh quality and next step

A [separate exploratory probe](curved_contact_collapse_probe.md) evaluates
the same prescribed mesh as its contact disk shrinks. At $d=2-10^{-3}$ its
minimum triangle quality is 0.0546–0.0552 across the three meshes; at
$d=2-10^{-4}$ it is 0.0172–0.0174, below the existing free-vertex solver's
0.05 quality guard. This is a property of this specific triangulation, not a
proof that all meshes must fail. It identifies the practical gap: a
force-driven solver needs a conservative, well-audited event or remeshing
method **before** the contact becomes a degenerate set of triangles.

Passing this benchmark does not solve detachment, contact creation,
force/work accounting across topology change, or physical cell division.
A [separate high-contact-tension free-vertex pilot](curved_contact_force_pilot.md)
has now run. The coarser clock reduced its bonded interface from 1.158 to
0.207 by time 20, while the lower-tension control expanded to 1.964. Both
finer-clock paths stopped at time 2.25 after an endpoint-roundoff-sized
accepted step triggered the declared stall guard; their journals preserve the
partial paths. These are unqualified exploratory fixed-bond paths, with no
collision check or detachment. A separate [carry-clock repeat](curved_contact_force_clock_pilot.md)
completed all four paths to time 40. High tension reduced the interface to
0.06540–0.06543, approximately 94.35% below its initial area, while the
control increased to approximately 2.1451. An independent saved-data audit
verifies the clock sums, journals, energy and volumes; the largest common-time
high-tension area difference between clocks is 0.000217. These are still
one-mesh, fixed-bond, collision-unchecked exploratory paths. The original
partial outcomes remain recorded.

A further [nonblind extension](curved_contact_force_extension.md) reran the
two high-tension paths from the original mesh with unchanged guards. Both
stopped at time 61.36–61.37, with finite interface area 0.0206334–0.0206336
(about 98.22% below its initial area). The final accepted minimum triangle
quality is just above 0.05, and each next step exhausted its 13 backtracking
trials because predictor quality fell below the guard. The independent
saved-data audit verifies the exact clocks and journals, and reproduces each
path's time-40 prefix bit for bit. The minimum-quality face is on the free
surface next to the contact rim. A separate localization reports a minimum
quality of 0.050 in rim-adjacent free faces versus 0.434 in interface faces.
The rejected candidate vertices were not saved, so this describes the last
accepted mesh and does not identify the exact face causing rejection. This is
a mesh-quality stop in one model and one mesh, not physical detachment or a
collision-safety result.

A [post-result edge-flip screen](../archive/study-launches/2026-11-15-curved-contact-force-pilot/edge_flip_probe.md)
tested 768 locally admissible, single-diagonal changes between free-surface
triangles on the final fine-clock mesh, without moving vertices. None improved
the minimum quality of its affected triangle pair. Every screened flip also
changed cell volume and increased the free-area energy before any correction.
This rules out only these uncorrected individual proposals; coordinated
remeshing, vertex relocation and topology-changing methods remain untested.

## Reproducibility

- Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-manufactured-v1/`.
- Producer result SHA-256: `640185af8bead9ca038733a226939449924c96f78c484c383ab5e7f27dec6e0b`.
- Independent transport review: `9843d7da4b784433ecce6202eb617cd81e94cc4b06ccc61c0808a27c4bf73495`.
- Independent mesh review: `2969534eae764d596eaebfada0ae941c2fa308b2763aba23d2b70f8a33f3280f`.
- Separate collapse probe:
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-collapse-probe-v1.json`,
  SHA-256 `64245562067eb74ab0ac6031756717607bedc03879296306cfd2ce0d14ae9709`.
- Force extension result:
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-force-extension-v1/result.json`,
  SHA-256 `f2174749fec6d96b4b651b3c89727c8d9313c203e37b383713cf7106d9d36bf1`.
- [Independent force-extension audit](../archive/study-launches/2026-11-15-curved-contact-force-pilot/independent_audit_extension_v2.json).
- [Last-state quality localization](../archive/study-launches/2026-11-15-curved-contact-force-pilot/quality_localization.json).
- [Benchmark source](../benchmarks/curved_contact_manufactured_panel.py),
  [mesh and transport reviewers](../archive/study-launches/2026-11-15-curved-contact-manufactured/).
