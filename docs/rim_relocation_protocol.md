# Coordinated rim-adjacent relocation: static screen

This second exploratory proposal is distinct from the preceding failed
face-preserving subdivision. On each saved doublet endpoint, identify each
free-surface vertex connected to an interface-rim vertex. Move each of those
vertices simultaneously by **0.1 times** the vector toward the mean of its
incident rim neighbours. Keep all interface vertices fixed. Then restore
the two original cell volumes using a Newton correction restricted to
free-surface vertices. The correction uses only volume gradients; it is not a
mechanical timestep, a force, or an energy-minimization step. No topology is
changed and no parameter sweep is used.

Predetermined static gates on **both** stopped meshes: final minimum quality
at least 0.055 and improvement at least 0.005; relative volume error <=1e-10;
absolute relative surface-energy jump <=1e-4; maximum vertex displacement
<=0.06 L; maximum displacement component normal to any incident original
face <=0.01 L; bidirectional sampled surface distance <=0.005 L; unchanged
interface; and original and relocated meshes pass closed shell, ownership and
sampled exact intersection checks. Here L is the cube root of the mean
initial cell volume. Sampled distance means the maximum nearest-triangle
distance at all vertices and face centroids in each direction; it does not
prove a global Hausdorff bound. The displacement and energy limits are
engineering screens, not calibrated biological thresholds.

The operation must also be rigid-motion equivariant, assessed on the first
saved mesh using a fixed 3D rotation and translation: transformed output
after volume correction must match the rotated original output within
1e-10 L. Record numerical failure or any gate failure and do not advance a
trajectory unless the entire static screen passes. Save parent and source
hashes before and after; never overwrite the original trajectories.
