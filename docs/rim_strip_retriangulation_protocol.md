# Coordinated strip retriangulation: static test

On each of the two saved fixed-bond endpoints, identify the 24-face-wide
free-surface band around each side of the shared contact. Its 48 original
triangles connect the interface rim ring to the neighbouring free-surface
ring. Replace that band with five rings of quadrilateral strips split into
triangles: add four rings at fractions 0.2, 0.4, 0.6 and 0.8 along the
existing rim-to-neighbour ring edges. Use a fixed consistent diagonal in
each strip. This changes connectivity across original face boundaries; new
vertices lie on old mesh edges but the new triangles need not stay in their
original parent planes. The interface remains untouched.

Apply a volume-only Newton correction to all non-interface vertices, including
new vertices, using the two cell-volume constraints. There is no parameter
search, physical force, or elapsed time. Compare the original and candidate
using the same bounds as the [previous static relocation](rim_relocation_protocol.md):
minimum quality >=0.055 and improvement >=0.005; each cell relative volume
error <=1e-10; absolute relative surface-energy jump <=1e-4; maximum
displacement of *original vertices* <=0.06 L and maximum component normal to
their original incident faces <=0.01 L; bidirectional sampled surface distance
<=0.005 L; unchanged interface; and sampled nonlocal intersection and closed
shell/ownership checks on both meshes. Here L is the cube root of the mean
original cell volume; distance samples vertices and face centroids against
the opposing triangulation, and is not a full Hausdorff certificate. Newly
introduced vertices have no original material displacement; their geometric
effect is measured by the sampled surface-distance and energy checks.
The candidate must also commute with a fixed rotation and translation to
within 1e-10 L. Record source and input hashes, all failures, and the actual
instantaneous energy jump. Do not launch dynamics if either endpoint fails.
