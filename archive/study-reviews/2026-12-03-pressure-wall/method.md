# A hydraulic test that distinguishes filling a neck from transferring water

## What is shared between arms?

All runs begin at second 2 of the previously qualified [supported three-cell fixture](../2026-12-03-mobile-rim/assessment.md). We regenerated its wall field, matched the eight saved fine-grid shapes exactly, and used its measured initial transfer. Each chamber originally held 6 µm³. The left and right volumes at release are what remains after filling the wet neck and its shoulders. They are recomputed conservatively on each mesh. The new calculation starts from an open, liquid-filled connection. It cannot determine how a dry junction first opens. Timing is in synthetic seconds.

The old hard stops are removed in every evolving arm. The original wall springs, adhesion and drag remain. The nominal 24 Pa loading is held until second 7 and then withdrawn. The earlier spatial variation in normal traction is retained as an external stress. In a feedback run the spatially uniform contribution to normal traction comes from the computed fluid solution. In a control the whole normal traction is prescribed. The finite chambers supply pressure at the ends according to

$$
p_{L,R}=P(t)\ \mathbin{\pm}\ H(t)/2 + K_c(V_{L,R}-6).
$$

Here $P$ is the nominal load, $H$ the externally imposed longitudinal pressure difference and $K_c$ the chamber pressure change per unit volume. A smaller inventory lowers the corresponding pressure. The primary arms use $K_c=0.12$ Pa/µm³. The 4 Pa/µm³ sensitivity also changes the initial chamber pressures at a common volume. It is a material-law sensitivity and has no independent embryo calibration. Even with zero imposed head, inherited unequal chamber volumes can produce a pressure difference. No extra water is pumped in.

## 3D reference and direct coupling

On a body-fitted tetrahedral mesh of the full 2 µm neck, solve

$$
-\mu\nabla^2\mathbf u+\nabla p=0,\qquad \nabla\!\cdot\mathbf u=0 .
$$

Viscosity is 0.02 Pa·s. The reference sets velocity at each wall to its measured material velocity, including sideways rim motion. Pressure loads act at the open end faces through the natural vector-Laplacian outlet condition. This is one stated end condition. We do not include entry resistance from the larger pockets. The tetrahedral velocity space uses linear functions enriched with an interior bubble and a continuous linear pressure. Element bubble unknowns are eliminated locally. Signed fluxes are surface integrals of axial velocity, positive toward the right. The moving mesh has fixed axial coordinates. Thus inlet flow minus outlet flow must equal the rate of increase of neck volume. Negative pressure relative to equal ports means a pressure depression inside the neck.

In the direct moving experiment, wall velocities are **unknowns**. Interior and wall coordinates are solved together with the fluid pressure. If $T$ maps unconstrained fluid and wall velocities into a no-slip fluid field, imposing that map in the Stokes operator gives the reaction $T^T$ applied to fluid forces. The wall equation includes that reaction, wall drag, elastic and adhesive forces, the external spatial stress and end pressure work on the shoulders. Viscous traction as well as pressure can act on the moving surface. The exterior includes two lateral support coordinates per axial station. When enabled, an elastic ligament connects each rim to its outer support, which can itself move against an elastic bed. The ligament is stress-free at release. The ligament and bed both have stiffness 32 in the fixture's rim-force units, with drag 12 for the exterior. There is no divergent repulsion, no rim position ceiling and no guarantee of a seal. When disabled, the physical outer boundary stays at ±1.5 µm and exerts no additional ligament force. A crossing is a failure of containment. We stop there rather than assigning a leakage rate.

At every step the independent variables are updated from their solved velocities. Each chamber inventory is reconstructed from the actual side volume of the mesh, shoulder volume and the integrated mid-section transfer. The shoulders have linear taper over 1.5 µm. Their storage equals 0.75 µm times the end area. We independently integrate both port velocities and adjust only for shoulder storage to detect discrepancies in the chamber bookkeeping. The algebraic total budget alone is insufficient. Dry contact can change mesh topology. If even one formerly positive-thickness interior node reaches zero on the proposed step, we keep the last valid state and separately inspect the rejected step. A lost mesh is not evidence for a closed fluid path.

## Reduced comparison and causal controls

Each transverse section solves for a no-slip longitudinal velocity amplitude varying across its width, with a parabolic variation through its height. The viscous energy includes both transverse gradients. Adjacent conductances are combined in series. The axial pressure must supply any change of cross-sectional volume as well as through-flow. In the interior the discrete continuity equation is

$$
w_i\frac{A_i^{n+1}-A_i^n}{\Delta t}=Q_{i-1/2}-Q_{i+1/2}.
$$

Here $w_i$ is the length represented by section $i$, $A_i$ its actual cross-sectional area and $Q$ a signed flow. Pressure acts on each wall and rim through its derivative of water volume. End stations carry the same additional shoulder quadrature weight in storage, drag and external work. This is one difference from continuing the historical prescribed-load calculation from a closed neck. We run a new matched prescribed-traction control for that reason. The faster solver resolves axial pressure only. Its quantitative accuracy is judged against the 3D solution on the same geometry.

The four principal reduced controls switch calculated normal pressure and the elastic exterior on and off independently. They distinguish whether pressure changes the timing of an exterior event from whether it can prevent that event. The direct 3D study repeats the two pressure-on conditions. Neither model reconstructs a multicell embryo's whole outer envelope, cell polarity, junction rupture or actual drainage to an exterior bath.
