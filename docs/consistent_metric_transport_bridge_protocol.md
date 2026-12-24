# Prescribed-mesh transport bridge: registered test

This registration precedes all transport calculations in this panel. It uses
the twelve independently audited, complete 16/32/64-sector, control/shape,
1/8192 and 1/16384 trajectories of the common-clock consistent-metric
fixed-contact doublet. It does not change mechanics, rerun the trajectories,
fit permeability, or include cell division. The source panel and independent
audit, the exact case array hashes, this protocol and the source code are
hashed before and after execution. A case is admitted only when its source
case and saved independent audit were passed, its full source array hash is
unchanged and its clock, starting volumes, shell ownership and positive shared
interface have been checked. Save all cases and the overall assessment; a
missing, changed or incomplete source is a failure, not a dropped case.

## Model and numerical experiment

For each saved mesh frame, compute actual shared-triangle area and each closed
shell's oriented volume directly from the coordinates. The supplied interface
is counted once. The candidate treats these sampled geometries as given: area
and each volume are linearly interpolated in time between consecutive accepted
frames; it does not interpolate vertex positions, and the physical geometry
between frames is unknown. Positive volumes and positive contact area are
required throughout this piecewise-linear interpolation. The case's fixed
contact control replaces area by its initial value but uses the identical
interpolated volumes, initial amounts and clock. Thus the control freezes
conductance, not all geometry or dilution.

For both treatments, concentration is `c_i=m_i/V_i(t)` and
`dm_1/dt = P*A(t)*(c_2-c_1) = -dm_2/dt`, with `P=0.2` in arbitrary
model units. Initial concentrations are `(1, 0.2)`, and initial amounts use
the measured starting volumes. Direct exchange is assumed to occur across the
supplied shared interface only. Each cell is a well-mixed compartment; no
medium compartment, extracellular transport, reaction, ligand dynamics,
cutoff, or physical pressure-film model is included. Volumes are explicitly
measured and interpolated even though the source mechanics holds them nearly
constant. The mechanics is unaffected by the tracer.

Use frozen-midpoint conservative exact exchange on each geometry interval;
also run two half-steps per interval on exactly the same interpolated path.
An independent Radau reference integrates the same amount ODE separately on
every saved geometry interval, rtol `1e-12`, atol `1e-14`, max_step equal to
the mechanical step and evaluates every saved frame. Thus no reference step
straddles an interpolation knot. The independent audit compares the reference
against a separately implemented scalar quadrature solution on the linear
geometry path. If the solver fails, the case fails. Run matching zero permeability
and equal-initial-concentration controls on the same changing geometry;
because volumes can vary, equality of concentrations is not assumed after
initial time. The zero-permeability control must preserve each amount exactly
to roundoff, not necessarily each concentration.

The response is the signed difference in final cell-1 concentration between
changing-area and fixed-area treatments on the same mesh path. Its `1e-9`
absolute concentration resolution floor is fixed before execution; a smaller
response is unresolved, not evidence of no physical effect. Report response
for every case without using its sign or a postselected size as a numerical
qualification. Compare coarse/fine mechanical clocks at the same mesh and
start; this compares two saved mechanical paths and is distinct from the
one-versus-two-substep transport check on each path. Report the spatial
16/32/64 differences descriptively, without claiming asymptotic convergence.

## Gates and audit

For all branches require nonnegative finite amounts to `1e-13`, maximum
relative total amount drift `1e-12`, exact zero direct transfer in the zero-P
control to `1e-13`, and each shell-volume relative difference from the target
at most `1e-10` at all saved frames. For dynamic and fixed area, both transport
substep calculations must agree with Radau at every saved frame to absolute
concentration error `1e-10`; apply the same comparison to both controls.
Their final responses must agree to `1e-10`,
and signed pair flux must reconstruct each amount change to `1e-12` absolute.
The sum of independently computed physical triangle areas is the reference for
the represented polyhedral contact, not an accuracy claim against an unknown
curved physical interface. Compare contact area and signed volume in a
separately implemented independent saved-array reader to `1e-12` relative and
independent Radau plus a closed-form constant-volume control to `1e-10` in
concentration. Require 12/12 cases, both substep branches and both controls;
one case failing invalidates the numerical panel. Check all saved samples,
not continuous collision safety between them.

Run one CPU worker, one BLAS thread and a bounded fresh output directory on
the designated data4 drive. All data are small and no source is overwritten.
A pass only qualifies this fixed-bond, prescribed-trajectory, passive-tracer
bridge on the declared finite panel. It does not solve a contact/medium law,
gap, opening/reconnection or rearrangement event, identify an extracellular
signaling route, qualify force-driven topology change or demonstrate biology.
