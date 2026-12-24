# Exploratory limiting-contact mesh diagnostic

The manufactured curved-contact fixture prescribes its geometry; it is not a
force-driven contact transition. This diagnostic asks a narrower engineering
question: how do its triangle quality, area and edge length behave as its
contact shrinks toward zero? A finite triangulation cannot represent a
zero-area interface as ordinary nondegenerate triangles.

For the 12, 24 and 48 subdivisions of the manufactured panel, inspect the
fixed separations $d=2-10^{-k}$ for $k=1,\ldots,10$, with the control pair
held at $d=1.8$. Compute geometry from the generated vertices and faces. Record
the minimum of $4\sqrt3 A/\sum_e\ell_e^2$, triangle area, edge length,
and contact area. Compare with the *existing* free-vertex solver guards
`minimum_triangle_quality=0.05`, `minimum_area_scaled=1e-10`, and
`minimum_edge_scaled=1e-8`, at the unit reference length. These guard values
are diagnostics for another mesh, not a new acceptance criterion or proof
that that solver can use this fixture. Record all results, including early
failures; do not select another parameter to obtain a pass.

The probe has prescribed spherical caps, no time integration, no force law
and no physical remeshing. It does not decide when biological contact is lost,
establish an event algorithm, or prove that all possible meshes fail. It only
shows what the specified mesh does near this known limiting event.
