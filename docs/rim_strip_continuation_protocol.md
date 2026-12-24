# Short fixed-bond continuation after static strip retriangulation

After both strip candidates pass the registered static checks and an
independent saved-data topology/volume/energy audit, continue each saved
endpoint under the existing energy-budgeted free-vertex equations. Pair its
retriangulated mesh with the identical original endpoint and unmodified
connectivity. These are two timestep variants of the same engineered doublet,
not independent tissues. No contact loss, adhesion change, chemistry, cell
division or biology is simulated.

Each case has a maximum duration of 0.125 simulation time; the two maximum
timesteps are respectively 1/128 for `high_dt010` and 1/64 for `high_dt020`.
Both are dyadic, as are backtracking halvings; sum the actual accepted steps
with exact rational arithmetic, retain all states and steps, and do not round
the physical clock. Limit to 2,048 accepted steps and stop if an accepted step
falls below 1e-8. Record and retain partial paths and guard failures. The two
original cases are controls: their inability to advance is reported rather
than treated as a successful remeshed simulation.

Keep the existing dynamics parameters and guards (free tension 1, contact
tension 2.4, mobility 0.05, minimum quality 0.05, existing volume and
one-percent local energy-budget controls). Require each remeshed path to reach
the horizon with finite states, all stored accepted-step quality >=0.05,
cell volumes within 1e-10 of their starting values, and nonincreasing
physical-step energy to a 1e-11 absolute roundoff allowance. Reconstruct the
one-percent dissipation budget from each stored accepted step and fail if it
exceeds the recorded tolerance. Audit the initial and every accepted mesh for
closed oriented shells, interface ownership and nonlocal intersections using
the existing exact IEEE-coordinate predicate with a conservative broad phase.
Stop on the first failed accepted-state audit.

Record the **positive instantaneous remesh energy jump** separately from all
subsequent physical-step energy changes: it is not mechanical dissipation.
The jump remains subject to its previously registered static 1e-4 relative
limit. Hash inputs and sources before and after. A passed short continuation
is only an engineering screening result for sampled endpoints: it does not
establish continuous-time collision avoidance, mesh/timestep convergence,
contact loss, any topology-change law, or a successful long continuation.
