# Temporary high-ligand hold followed by a return to 45.6%

Start from the unchanged t = 36 NANOG and GATA6 states of the
45.6% partial-sham experiment. Each daughter's volume and sham
ligand reference stay fixed at their t = 36 values. Give every
daughter 51.012% of its own sham ligand for the same duration.
Then step the ligand to 45.6% with no change in marker amounts
and continue under that input.

Use both mechanical clocks, both chemistry steps and the original
and reduced starting states. Search for each of the three failed
daughters' shortest successful duration on a 0.01-model-unit
grid between 0 and 100. For two durations, the longer exposure
gives pointwise greater or equal ligand throughout the experiment.
The marker equations order their trajectories accordingly, so
the G-high outcome can be bracketed. Use DOP853 and BDF independently
to resolve attraction on return to 45.6%.

Verify all 64 daughters at the highest first-passing duration
and the immediately preceding grid point. Do the same around
the minimum for each starting-state variant. Follow each
confirmation for 200 model units after returning to 45.6% and
apply the existing equilibrium and rate tolerances. Compare
settling and any sampled exits from G-high. Count daughters as
observations within one simulated tissue.
