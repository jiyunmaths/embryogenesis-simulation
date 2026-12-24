# Does fluid pressure keep the moving junction inside the tissue?

**At the inherited chamber stiffness, pressure feedback alone did not preserve the seal. Adding an elastic connection to the outer tissue preserved it throughout the applied load, without a hard stop on the rim.** This is a result for a three-cell synthetic fixture released from a previously open state at second 2. The finest direct 3D calculation could not follow one wall vertex into contact during unloading. Persistence through the full release window remains unresolved.

![Water entering and leaving the neck at equal end pressures, and the seal margin and smaller chamber volume with and without elastic outer support](pressure_and_seal.png)

The left panel replays the measured motion of the previously contained fixture. The two right panels show evolving walls with their own calculated fluid forces. The vertical dotted line marks load withdrawal. A cross marks an exterior crossing. The green circle is the last valid direct 3D state before a local contact invalidated the wet mesh.

## Flow into a moving connection

The instantaneous reference solves 3D no-slip Stokes flow throughout the actual neck. With identical pressures at its two ends, the opening neck drew **0.462 µm³/s from each chamber** at second 2. About 0.924 µm³/s went into enlarging the neck, with essentially zero net flow across its middle. During contraction at second 7.05 it expelled **2.607 µm³/s toward each chamber**. The mean neck pressure relative to the ports shifted from **−0.658 to +1.919 Pa**. The walls did positive work on the fluid at both times (0.612 and 10.318 Pa·µm³/s). These are instantaneous rates under prescribed motion on the reference trajectory.

With walls held stationary and a 1 Pa pressure difference, the fine three-dimensional flows were 0.207 µm³/s at second 2 and 0.529 µm³/s at second 7. The faster axial model matched port flows to within 3.8% across the registered comparisons. Its mean unloading pressure was **1.687 Pa instead of 1.919 Pa**, a **12.1%** error that missed the 10% transfer criterion. Using the axial model alone for a quantitative explanation of wall loading would therefore be premature. The analytic elliptical-duct error fell from 7.98% to 3.38% to 1.86% across the three 3D meshes. Middle-to-fine differences in the registered normalized pressure and flow metrics were at most 2.00%. The finer wall-velocity clock changed them by at most 0.012%. [Registered protocol](protocol.md) · [Numerical comparisons](verification.json)

## Which feedback changes the outcome?

The reduced experiment separately switched fluid pressure feedback and a deformable elastic exterior on or off. It preserved the finite water inventory, allowed the rim to move freely and stopped at an exterior crossing. The direct 3D comparison then applied actual pressure and viscous traction to the moving walls in the two pressure-on arms. It was registered after the axial pressure discrepancy was known. No embryo outcomes were used. [Direct 3D protocol](direct_protocol.md) · [Equations and assumptions](method.md)

| Calculation, inherited chamber stiffness | Result during load, seconds 2–7 | Smaller chamber at crossing or end of load, µm³ |
|---|---|---:|
| Axial model, prescribed normal traction | Crossed exterior by 3.111 s | 3.452 |
| Axial model, fluid pressure drives walls | Crossed exterior by 3.252 s | 3.362 |
| Axial model, elastic exterior alone | Stayed sealed through 7 s | 1.286 |
| Axial model, fluid pressure and elastic exterior | Stayed sealed through 7 s | 1.450 |
| **Direct 3D, fluid traction on walls** | **Crossed between 3.325 and 3.350 s** | **3.333** |
| **Direct 3D, fluid traction and elastic exterior** | **Stayed sealed through 7 s** | **1.657** |

The pressure-only donor still contained water when the seal failed. The first limiting event was the rim reaching the exterior. In the direct combined arm, the outer tissue moved by up to 0.223 µm and the thinnest remaining dry margin was **0.276 µm** during the load. The neck attained a peak separation of 1.164 µm, and **2.173 µm³ net** crossed its middle from release at second 2 through second 7. This distinguishes elastic accommodation from an imposed position ceiling. Only the faster model includes the exterior-only control, so the evidence that elasticity alone suffices is specific to that model. The direct 3D result tests the effect of adding elasticity with fluid feedback active.

In the reduced combined arm, increasing chamber stiffness to 4 Pa/µm³ left at least 4.697 µm³ in the smaller chamber through 7.5 s. Removing the externally imposed axial head also kept both chambers positive. That arm inherits the unequal starting volumes from the original preparation. Neither sensitivity establishes whether a stiffer chamber law alone could prevent breach. There is no independent embryonic value for these stiffnesses.

## What happened after unloading?

All direct meshes kept the combined junction contained during the registered loading window. Only the coarsest mesh completed the requested 7.5 s. The fine mesh's last valid state was **7.425 s**. The middle mesh stopped at **7.475 s**, or **7.4875 s** with the halved timestep. The class of stop therefore differed across refinements and the full-window combined result **did not qualify**. The axial model completed the window on every mesh.

We replayed each interrupted trajectory from its saved second-7 state and reproduced the saved clearance, smaller chamber volume and peak aperture before the event. In every rejected step a **single interior wall vertex nearest one transverse rim at the inlet** would have crossed its opposed wall. On the fine mesh just before this step, the smallest cross-sectional area anywhere along the neck was **0.192 µm²**, its smallest centerline height was **0.156 µm**, the thinnest outer dry margin was **0.540 µm**, and both chambers held at least **3.198 µm³**. The attempted local overlap was 0.000259 µm. These measurements are evidence of a local mesh/contact event. They do not establish closure of the whole neck or leakage through the outer seal. [Fine replay](contact_fine.json) · [Middle replay](contact_middle.json) · [Clock replay](contact_clock.json)

The sealed loading result survives the separately reported spatial and clock comparisons. From the middle to the fine direct mesh the largest difference during loading was 0.0105 µm in peak wall height, 0.0282 µm³ in smaller-chamber inventory and 0.0149 µm³ in cumulative mid-section transfer. On the fine combined run the independent port-based inventory check differed by at most 0.0152 µm³ through the last valid state. This check matters because the update enforces total water conservation by construction. Stokes dissipation was nonnegative, and the largest direct fine relative work residual was below 2.4 × 10⁻¹². The pressure-only arm passed its registered event and refinement checks. [Common-window readouts](windows.json)

## Decision

**Next, allow localized wall contact while the rest of the fluid section remains open.** Restart from the saved second-7 combined states, resolve or remesh the contacting edge, preserve both finite chamber budgets, and compare the remaining flowing area, signed port flows, and actual time of hydraulic disconnection across meshes. Count exterior breach, local wall contact and loss of the continuous fluid path separately. This directly tests whether the difference between solvers after unloading reflects real dewetting or mesh limitations.

These tests start with a connection that already contains fluid. They give no biological opening threshold or embryo-specific flow rate. The elastic exterior represents a local tissue response, not a validated three-dimensional embryo envelope. History 1301 and the 64-cell cavity replay remain on hold.

## Reproduction

The study took about four minutes for the eight direct traces with up to four single-threaded workers. The registered stationary/moving Stokes reference and axial studies finished separately. The full raw archive, including input digests, intermediate geometries and signed flows, is at `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressure-wall-v1/`. Original input geometry uses the adjacent archived mobile-rim study. Two Numba typing errors before the axial panel started were fixed without changing model parameters. The archived logs and original source copies preserve both failed compile attempts.

From the repository root, reproduce in a new empty directory with the project's scientific Python environment.

```bash
D=archive/study-reviews/2026-12-03-pressure-wall
P=/home/sji/miniforge3/envs/deeplearning/bin/python
S=$(mktemp -d)
cp "$D/protocol.md" "$D/direct_protocol.md" "$S/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
"$P" "$D/shared.py" "$S"
"$P" "$D/stokes.py" "$S"
"$P" "$D/coupled.py" "$S"
"$P" "$D/direct.py" "$S"
"$P" "$D/contact_readback.py" "$S"
"$P" "$D/verify.py" "$S"
"$P" "$D/summarize.py" "$S"
"$P" -m pytest -q "$D/test_pressure_wall.py"
```
