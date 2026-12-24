# Minimum held ligand for G-high settling after t = 36

Use the same t = 36 daughter states from the 45.6% partial-sham
assay, retaining each daughter's measured volume. Scale each
daughter's own sham ligand at t = 36 by the tested held fraction.
Use the archived original and reduced marker states, both mechanical
clocks and both source chemistry steps.

Bracket the G-high settling threshold for each of the three daughters
that settled N-high at 45.6%, using 45.6% and 60.0% as the endpoints.
Search on a fraction grid with step 0.00001, or 0.001 percentage
point. Use DOP853 and BDF independently to classify which side of
the fixed-input saddle the trajectory reaches. A pair of marker
coordinates strictly ordered relative to the saddle stays ordered.
The direction of ligand action also orders trajectories as a
function of the fixed dose, supporting the threshold search.

Report the individual daughter brackets and their spread across
numerical variants. Validate the highest first-passing fraction and
the immediately preceding grid point in all 64 daughters with
both solvers. Use the original terminal-hold settling criterion
and record any loss of G-high before settling. The requested
minimum refers to the smallest passing fraction on the declared
grid. Each daughter continues from the original 45.6% trajectory
through t = 36 and receives its new constant input only after that.
