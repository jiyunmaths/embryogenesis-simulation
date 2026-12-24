# Fixed-iteration retraction in moving midpoint paths

Registered before moving runs. Repeat the prior fixed-bond midpoint panel on
the same 16- and 32-sector starts, forces, parameters, horizon 1/128 and three
clock denominators 8192, 16384, 32768. Unloaded and loaded paths have identical
starts. Replace only volume retraction with the two-full-Newton-update
candidate. Fixed iteration does not imply accuracy; final volume error must
remain <= 2e-13 and all old guards and limits are unchanged.

The independent saved-trial replay audit and old static qualification must
pass, and all original hashes must match, before launching this panel. Its
results do not replace or relabel the previous strict audit failure. Each path
saves every endpoint and midpoint, energy, force, reaction, displacement,
volume, clock, work and dissipation, and retraction metadata. Any exception,
failed guard, or resource/time cap retains partial data and is a failed case.
One worker and one BLAS thread, maximum 6 GiB address space, and 300 seconds
per case. Record source and data hashes before/after and use a fresh directory.

The previous protocol's gates all apply: relative volumes <=1e-10 for all
samples (and <=2e-13 at retraction); KKT and tangent residual <=1e-10;
sampled reaction >=-1e-10; triangle quality >=0.15, interface quality >=0.5,
sampled endpoint intersection checks; absolute work-energy residual <=1e-6;
matching clocks; matched starts and final loaded-minus-control rim RMS >1e-7.
Compare fine two endpoint coordinates, requiring <=1e-5 and error ratio >=2
unless the fine change is <=1e-10, in which case require the coarser change
<=2e-10 and mark the observed order unresolved. Compare old and new final
positions with a bound of 1e-10 and work-energy budgets with absolute
difference <=1e-8, without claiming exact equality or new physics. An
independent audit must reconstruct all steps and assemble physical quantities
independently, validate registered hashes and sampling, and inspect actual
accepted clocks. No continuous-time event certificate is implied.
