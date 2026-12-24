# How to reproduce and interpret the unloading assay

[Registration](protocol.md) · [Mesh and flow probe](contactmesh.py) · [Evolution](study.py) · [Independent chamber calculation](budget.py) · [Clock diagnostic](short_clock.md)

## Moving wall and fluid

Each mesh restarts from its own saved geometry and chamber inventories at second 7 of the [previous direct calculation](../2026-12-03-pressure-wall/method.md). The applied load and imposed pressure head are released. The finite chambers retain their calculated pressures. The pressure-driven and elastic support, viscosity, wall drag and open-port conditions are inherited. Positive axial flow is from left to right. A negative cumulative mid-section flux means a net return toward the left chamber since release.

At a wall vertex of gap $h$, the proposed normal speed $v$ must satisfy $h+\Delta t\,v\geq0$. The monolithic Stokes and overdamped wall solve is repeated with each active constraint. Newly touching vertices must have a compressive normal reaction. Only bound vertices receive exact zero height on landing. Adhered vertices retain zero normal speed on subsequent steps. Any tensile reaction needed for that assumption is recorded. The original lateral borders are dry throughout and are excluded from the first-touch count. No microscopic wetting or rupture law is supplied.

At zero height, the coincident vertical mesh vertices are identified and tetrahedra with collapsed edges are removed. The code verifies the retained fluid volume against the original mesh at the same positions. Fluid bodies are joined across wet triangular faces. Separate bodies have independent fluid unknowns even if they share a dry geometric point. Each pressure probe fixes all walls and imposes a 1 Pa difference between the chambers. The reported conductance averages the left and right port rates divided by that pressure difference. The actual unloading flux includes water displaced by wall motion and can have another magnitude or direction.

The inventory update subtracts the measured fluid stored on each side of the middle section from the corresponding chamber-plus-storage inventory. An independent calculation integrates the velocity at each end port and subtracts the change in shoulder storage. It can disagree with the update even when total inventory is exact. In the short diagnostic, axial coordinates remain fixed while width and height both move linearly within a step. The volume of a fluid tetrahedron is therefore quadratic in step progress. If $V_0$, $V_m$ and $V_1$ are geometric volumes at the start, halfway along the accepted displacement, and at the end, then $2(V_1+V_0-2V_m)$ is the part missed when integrating the initial volume rate as a constant. The diagnostic sums that term independently in the two half-necks. It never alters a trajectory.

## Reproduction

Run with the project's NumPy/SciPy environment. The four immutable input checkpoints and input archive are named and hashed in `receipt.json` in the raw archive. Use an empty directory for `S` below. The run refuses to replace an existing registration.

```bash
D=archive/study-reviews/2026-12-03-local-contact
S=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cp "$D/protocol.md" "$S/"
python "$D/checks.py" "$S"
python "$D/study.py" "$S"
python "$D/budget.py" "$S"
python "$D/short_clock.py" "$S"
python "$D/report.py" "$S"
```

The main NPZ files contain a trajectory at every step, frozen pressure probes, and selected complete shapes. `shape_times` gives synthetic seconds. Each shape concatenates the gap field, the two wet rim widths and the two outer widths at each axial location. `probes` contains time and the three left, middle and right frozen-wall flows. `trace` contains the following zero-based columns.

| Columns | Quantities |
|---|---|
| 0–5 | Time, minimum dry clearance to exterior, left and right chamber volumes, signed and gross cumulative middle transport since release |
| 6–10 | Minimum cross-section area, maximum gap, number of newly dry interior sites currently held dry, projected dry-face area, left–right wet-path indicator |
| 11–15 | Left, middle and right moving-wall flux for the step ending at the recorded time, maximum absolute independent chamber discrepancy, relative total water residual |
| 16–20 | Viscous dissipation including condensed bubbles, relative virtual-work residual, number of previously dry sites under measurable tension, maximum required tensile reaction density, maximum volume discrepancy on mesh collapse |
| 21–24 | Number of wet connected components, middle cross-section area, left and right shoulder volumes |

Lengths are in µm, volumes in µm³, flux in µm³ per synthetic second, and pressure in Pa. The same three-cell fixture supplies every run. Numerical resolutions are not independent embryos.

For the added two-mesh check through 7.6 s, run `python "$D/near_contact.py" "$S"`. Its [separate registration](near_contact.md) preserves the original primary window. `near_comparison.json` records both the original and extended observations. The 7.5 s clock-only diagnostic is in `short_comparison.json`. Raw output lives under the configured data-drive benchmark directory in `blastocyst-local-contact-v1`.
