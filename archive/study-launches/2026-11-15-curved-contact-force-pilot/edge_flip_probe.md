# Static edge-flip feasibility screen

This post-result diagnostic reads the last valid `high_dt010` mesh from the
time-80 extension, stopped at time 61.3689404296875 at its existing mesh
quality guard. It does not move vertices, mutate the input, run dynamics,
apply a mesh map or change the recorded result.

The smallest triangle quality is 0.050000000366; it occurs on free triangles
touching the interface rim. Define the worst set prospectively for this
screen as every rim-touching free triangle within an absolute 1e-6 of that
minimum. There are **48** such triangles. The top 24 were also examined.

All **768** same-cell, two-free-face edges pass the screen's local diagonal,
nondegeneracy and conservative normal-orientation tests. **None** of these
flips improves the minimum quality of its two affected triangles; none
improves any member of the worst set by that criterion; none improves the
global minimum with one flip. For a best-scoring proposal, the local minimum
falls from approximately 0.0500000 to 0.0482107. Its free-area energy rises
by approximately 5.45e-7 at free-surface tension 1, and its signed cell volume
changes by approximately −3.02e-5. All screened area-energy changes are
positive (range approximately 5.45e-7 to 0.0870), and the absolute cell-volume
changes range approximately 3.02e-5 to 0.00518.

The exact values and every proposed diagonal, local-quality change, area
change and signed-volume change are in [edge_flip_probe.json](edge_flip_probe.json).
The JSON binds the probe source and both input/result SHA-256 digests; the
producer's result and data hashes were checked before and after. Three
[manufactured tests](test_edge_flip_probe.py) pass, including a planar flip,
an existing diagonal, inconsistent orientation and a nonconvex example.

The uncorrected volume jump exceeds the existing volume tolerance. A flip
would need separate volume and energy accounting, local/global geometry
checks, and collision safety before it could be considered for a trajectory.
The normal check does not prove embeddedness or collision safety. This screen
does not rule out other reparameterizations, multiple simultaneous flips,
vertex relocation, another mesh, or a topology-changing contact law.
