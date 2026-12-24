# Can an almost closed contact still transfer fluid?

**Yes. A narrow liquid path restarted exchange between the two pockets that had stopped changing in the six-pocket network.** Flow went from the smaller pocket to the larger one in both saved starting states. Over the next 12 model time units, the larger pocket gained only about 0.0025 percentage points of the retained water. A completely plugged path gave zero transfer. A tissue can therefore appear to retain two stable pockets over this window even when the pockets still communicate. [Protocol](blastocyst_residual_channel_protocol.md) · [Earlier network result](blastocyst_contact_network_assessment.md)

## How much water crossed?

The starting states were the two bias directions from one constructed geometry. Reversing the original bias exchanged which surviving pocket was larger. The four small residual pockets retained their original volumes and count toward all reported shares. The table uses a sealed bath, so each unit of water crossing the center of the slit appears as a gain at the larger pocket. Paired values give the original and reversed biases, respectively.

| Connection between the survivors | Measured open area | Water gained by the larger pocket by +12 (model volume) | Gain in retained share (percentage points) | Time to 80% if the path stays fixed (model units) |
|---|---:|---:|---:|---:|
| Solid plug | 0 | 0 / 0 | 0 / 0 within numerical precision | Unreachable by this path |
| Narrow slit, height 0.25 | 0.125 | 0.000621 / 0.000629 | 0.00253 / 0.00255 | 42,203 / 42,035 |
| Wide slit, height 0.50 | 0.250 | 0.002677 / 0.002714 | 0.01089 / 0.01100 | 9,795 / 9,756 |

Doubling slit height increased measured sealed conductance by a factor of **4.31**. For the narrow slit, the larger pocket ended at 55.111% and 55.194% of retained water. Neither pocket reached 80% in any of the 18 simulated conditions. The last column extrapolates the sealed two-reservoir balance using its measured conductance, spherical Laplace pressures and a permanently fixed aperture. The simulator ran through +12. These extrapolations have no calibration to embryo hours. [Saved trajectories and calculations](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-residual-channel-v1/summary.json) · [3D flow section and transferred water](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-residual-channel-v1/residual_channel.png)

## What happens when the vent seals?

We attached the vent to the left chamber in both starting states. With the narrow slit and a continuously open vent, 0.00510 / 0.00548 model volumes drained to the bath over 12 time units. When the vent closed at +3, cumulative loss stopped at 0.00128 / 0.00137 and remained constant through +12. Water continued to cross the internal slit after resealing. Over those last nine units, the larger pocket gained 0.000465 / 0.000472. With the solid plug the left pocket could drain through the open vent, while the center cut carried zero flow. These controls distinguish water retained inside the preparation from water actually transferred to the other pocket. [Independent flux readback](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-residual-channel-v1/readback.json)

## What was resolved in three dimensions?

The fluid mesh contains two access chambers, the connecting slit, and a side branch ending at the bath. The walls were fixed, with no slip. We solved the three velocity components and pressure for stationary incompressible Stokes flow. The reservoir pressures changed as the pockets gained or lost water. At each time, linear combinations of the unit-pressure solutions gave the three-dimensional velocity and the flux through the middle of the slit. We also measured reservoir and bath fluxes independently at their respective ports. The narrow-path entry velocity sums agreed with the reported cut flux for both bias directions and both vent settings. The largest absolute local water discrepancy across saved fine trajectories was $1.7\times10^{-14}$ model volumes. [Stokes discretization](../benchmarks/blastocyst_channel_stokes.py) · [Reservoir continuation](../benchmarks/blastocyst_residual_channel.py)

At six cells across the narrow aperture, the straight reference duct missed the analytical conductance by 6.88%, above the registered 5% limit. The narrow fixture and its vented or plugged variants also required the registered finer-grid check for parts of their response. At eight cells across the narrow aperture, the reference error fell to **3.90%**. The final wide-duct error was **2.65%**. The narrow and wide fixture conductances changed by 3.25% and 3.85% at their final refinements. All final spatial checks and all 80 continuation checks passed. Both the original failed checks and the finer comparisons are saved. [Spatial qualification](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-residual-channel-v1/fields/qualification.json) · [Independent test cases](../tests/test_blastocyst_residual_channel.py)

## Implication for the next mechanical test

The calculation determines flux *given* an aperture. The walls, viscosity and vent-sealing time were supplied. The four original cells did not deform, and this experiment cannot determine whether an embryonic contact actually leaves a liquid film. In the next pressurized-doublet test, pressure and interfacial tension should move the contact rim. Measure the minimum aperture during loading and release, then compare its lifetime with the time required for fluid transfer. A transient opening and a lasting opening of the same peak size can have different effects on cavity selection. [Blastocyst test plan](blastocyst_test_plan.md)
