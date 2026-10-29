# Native-geometry boundary check for the online regulatory reference

## Fixed scope

The [original online test](online_regulation_review.md) remains failed for its
two near-uniform independent-reference comparisons. This separate CPU check
uses its unchanged saved geometry and chemical preparations: history 1101,
physical time 258–270, sixteen divisions, two mechanical clocks, near-uniform
and patterned starts. No GPU mechanics or new scientific trajectory is run.
There is still no regulatory feedback onto mechanics or polarity.

The hypothesis is numerical: adaptive concentration solvers previously crossed
native geometry knots where the piecewise-linear volume derivative changes.
The dilution term therefore has discontinuities that their integration schedule
did not explicitly resolve. Error can subsequently grow during pattern formation.
Neither the origin nor the magnitude of this effect is assumed in advance.

## Reference calculation

Reuse the independently implemented concentration/dilution equations and
analytic Jacobian from the immutable original audit; do not import the
production Torch regulatory kernel. Integrate each native geometry interval
separately, with Radau and BDF. On a given interval, interpolate volume and
conductance convexly between its measured endpoints and use that interval's
constant volume derivative at both ends. The next interval restarts with the
same concentration and the new derivative. This explicitly supplies the left
and right limits; no conductance, volume or chemical value is clipped.

Always run both tolerance levels: the original rtol=1e-9, atol=1e-11 and a
tenfold tighter rtol=1e-10, atol=1e-12. Retain the original maximum step 0.01875;
the native interval endpoints additionally bound every solve. There are eight
jobs (two clocks × two preparations × two tolerance levels), each using both
solvers, with up to eight CPU workers and single-threaded BLAS. Save every
native-boundary state, integrated ligand production/loss, solver statistics,
common observations and both sides of each division.

Rebuild division transfer matrices from the recorded mechanical daughter IDs
and measured volume fractions, then compare with the saved online transfer.
Partition intracellular and extracellular amounts, secretion and uptake;
convert back to concentration with actual post-event volumes. Check positivity,
the cumulative ligand budget at every native boundary and division, and
birth concentration changes. All equations, parameters, inputs, physical
duration and acceptance limits remain unchanged.

## Acceptance and stopping policy

- Radau/BDF maximum absolute log concentration difference must be <1e-5 at
  every native boundary and on both sides of divisions, at each tolerance.
- Original/tighter tolerance differences must be <1e-5 for each solver on the
  same native boundaries and event sides. Both tolerance levels must pass;
  do not select only a favorable result.
- Online half-interval chemistry versus each new reference must remain <0.001
  at all saved common observations and event sides. The existing full/half
  step, prior-replay and mechanical-clock gates must still pass unchanged.
- Relative cumulative ligand-budget residual must be <1e-8; division
  amount/capacity error <1e-10; birth log concentration and actual volume
  adjustment <1e-7. Concentrations must stay positive and finite without clipping.
- Recheck the original source/input/output hashes and retain the already passed
  mechanics, conservation and preflight evidence. Inspect actual daughter labels
  at all three registered thresholds, separately from numerical acceptance.

Compare each new reference with its original Radau/BDF result to locate changes;
these comparisons are diagnostic, not an additional relaxed acceptance gate.
Convergence after explicitly resolving knots would support the proposed
reference-integration explanation, without proving a unique cause or physical
accuracy of the extracellular geometry approximation.

If any registered check fails, retain it and stop before regulatory feedback.
No automatic tolerance ladder, further GPU run or new biological experiment is
queued. A passing result qualifies only this bounded online integration window;
it does not repair the immutable original failed audit or establish cell identity.
New arrays and run metadata go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/online-regulation/native-knot-reference`.
