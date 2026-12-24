# Replay normal-dose FGF4 in two spatial layouts

Use radial histories 1311 and 1313 with the late cavity, corrected polarity tension, continued divisions, and all reference chemistry and mechanics. Use dt = 0.125 through t = 34.5. These histories form a paired pilot.

Record endogenous emission with all cells secreting, at 33 points per chemistry interval and with the integrated amount from the donor's reaction ledger. Save the donor's TE repression factors R(u) at the same intervals. Compare two replays.

- **Original layout.** Prescribe the donor's per-cell emissions by address using the existing monotone, interval-by-interval interpolation, rescaled to match its integrated amount.
- **ICM-biased layout.** Multiply the same interpolated per-cell emissions by the donor's R(u), then normalize at each solver evaluation so that their sum equals the original replay's instantaneous total. This favors cells with low TE program rather than imposing a hard ICM-only gate. The replay uses the same donor role weights even if the recipient's roles change.

Ligand transport, uptake and decay, cellular responses, memory, mechanics and water continue to evolve. Only secretion is prescribed in the two replay arms. Require the original-layout replay to reproduce all NANOG/GATA6 labels and ICM membership at 64 cells and t = 34.5, to have a clean geometry and water ledger, to open within one step of the native run, and to reproduce its normalized endpoint cavity centroid within 0.01 embryo radii. Run the biased replay after the sham passes. Verify aligned addresses and intervals and match the native secretion per step to within 1e-8 absolute plus 1e-5 relative. Keep failed gates visible.

At 64 cells and at the endpoint, report N-high, G-high and undecided counts in ICM-class cells. Compare the same cell addresses classified as ICM in both replays and report changes in the ICM membership separately. Record sensed FGF4 by address, excluding the memory offset. Compare its pre-64-cell history within the same baseline ICM cells and report the normalized cavity-center displacement along with opening time and water. A pattern in two histories is a pilot result.
