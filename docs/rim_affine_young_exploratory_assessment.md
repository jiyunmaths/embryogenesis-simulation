# Exploratory check: the shape perturbation changes the contact angle

A post-result calculation finds that the volume-preserving shape perturbation also takes the **initial continuum contact rim out of tension balance**. It is a plausible contributor to the strong initial response and its mesh dependence; this calculation does not establish the complete cause of the finite-time response or show how to correct the solver.

The [exploratory protocol](rim_affine_young_exploratory_protocol.md) uses the original unit-sphere caps with center offset `c=0.6`, rim radius `r=0.8`, equal unit free-surface tensions and contact tension `1.2`. Scaling the radial coordinates by `a` and height by `b` changes the free-surface conormals. The net radial Young force per unit rim length is

$$
J = 1.2 - \frac{2ac}{\sqrt{(ac)^2 + (br)^2}}.
$$

For the control and uniform-volume scale, `a=b` and `J=0`. Both the determinant-one shape change and combined change have `b/a=1.05`, giving **`J=+0.0375236`**. A volume-preserving change can therefore still alter the contact angle and impose an initial line-force imbalance. Volume constraints supply separate distributed forces, so this line residual is not the full constrained nodal force.

Independent triangle-edge conormals reconstructed from the saved meshes approach the continuum prediction:

| Rim sectors | Control mean radial conormal | Shape mean radial conormal | Shape minus control | Initial area-rate contrast |
|---:|---:|---:|---:|---:|
| 16 | 0.246535 | 0.282190 | 0.035655 | −0.010981 |
| 32 | 0.117194 | 0.154411 | 0.037217 | −0.022698 |
| 64 | 0.056992 | 0.094507 | 0.037515 | −0.045145 |

The signed shape-minus-control line-force contrast approaches `0.0375236` across these three meshes even as the instantaneous fractional area-rate contrast grows in magnitude in this three-mesh sample. The coarse faceted control itself has a substantial residual and approaches the continuum zero only with refinement. A line force acting with the present area-weighted nodal mobility offers a testable explanation of the observed response; the data do not prove a continuum singularity, establish convergence of the full evolution, or identify the effect of a selective force change. These are different polyhedral approximations and the controls were not retuned.

All 12 input geometry files matched the audited upstream fingerprints and their affine maps; edge tangent and axial residuals are negligible by symmetry. The output and per-edge vectors are in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-affine-young-exploratory-v1/`; result SHA-256 `0674985ab546af0ef782f8fc4ed86f753a673605f60cd7134d430bf8f4129e6d`. This is an exploratory reanalysis selected after the mesh failure. An [independent audit](../archive/study-reviews/2026-11-15-smooth-young/rim-affine-young-independent-audit-20261115.json) reproduced the analytic formula and all 12 per-edge reconstructions. No new movement, force intervention, biological calibration or mechanics qualification is claimed.
