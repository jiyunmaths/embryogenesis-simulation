# Fixed-bond mechanics and passive transport bridge

The registered [numerical bridge](consistent_metric_transport_bridge_protocol.md)
reuses all 12 independently audited consistent-metric doublet paths. It computes
the area of the actual shared triangular interface and both mesh volumes at
every saved mechanical frame, and integrates direct passive exchange on a
piecewise-linear interpolation of those areas and volumes. The comparator
freezes contact area at its initial value but retains the same measured volume
history. Zero permeability and equal-initial-concentration cases are controls.
Permeability is the uncalibrated value 0.2 in model units; no mechanics is
changed by the tracer.

The producer completed all 12 cases and all numerical gates. Across four
branches, maximum midpoint-versus-knotwise-Radau concentration error was
`1.424e-15`, maximum relative amount drift was `1.235e-15`, and maximum
signed-transfer bookkeeping discrepancy was `4.319e-16`. The worst mesh-volume
relative deviation from its target was `2.007e-13`. The maximum difference in
the endpoint response between the two saved mechanical-clock paths was
`7.331e-12` concentration units; this comparison changes the geometry path and
is distinct from the transport-substep check on a fixed geometry path.

At the finer mechanical clock, the endpoint concentration shift in cell 1,
changing contact minus fixed initial area, is:

| Mesh sectors | Control preparation | Distorted preparation |
| ---: | ---: | ---: |
| 16 | `-2.461e-9` | `+2.782e-8` |
| 32 | `-9.656e-10` | `+3.791e-8` |
| 64 | `-3.100e-10` | `+4.593e-8` |

The declared response floor was `1e-9` absolute concentration units. Thus
the control effects on the 32- and 64-sector meshes are unresolved under
this rule, not zero; the three distorted-preparation effects exceed it. These
very small changes are specific to this short horizon and chosen permeability,
and their finite mesh sensitivity is descriptive. They are numerical
preparations, not embryo histories, biological signal levels or evidence of
identity differentiation. Passing exchange checks does not imply physical
contact-area accuracy against a curved interface.

This is a fixed-bond replay: the new consistent-metric solver did not open a
gap or change neighbors, and the calculation has no medium, secretion,
extracellular transport, reaction, feedback or division. Interpolated area
and volumes do not determine the unsaved physical surfaces. Changing-contact
mechanics still requires an explicit contact/medium and topology-event law,
including gap resolution, force/work and amount mapping across events, as well
as conservative transport tests. The separately qualified confined
power-partition bridge is a restricted alternative and is not a free-vertex
topology-change qualification.

The [independent saved-data audit](../archive/study-reviews/2026-11-15-consistent-metric-transport-bridge/independent-audit.json)
passed all **800 checks**, using independent triangle and signed-volume
arithmetic and integrating-factor quadrature for the piecewise-linear amount
ODE. Across all saved frames, independent maximum relative volume discrepancy
was `2.753e-14`; maximum concentration reconstruction discrepancy was
`1.863e-14`, below the declared `1e-10` limit. It verified the producer's
source pins, all four branches and controls, saved fluxes, response-floor
classifications and the producer report hash. These checks qualify this
particular prescribed-path bridge, not unobserved between-frame geometry.

The source panel, all previous failures and gates remain unchanged. Output is
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/consistent-metric-transport-bridge-v1/`;
the `result.json` SHA-256 is
`fa6d12c909af44eb2217ba510fff128ecf15eff7abfdb13fddc10dcb3a2934b6`.
The 26 focused bridge, friction and journal regression tests pass.
