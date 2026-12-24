# Mechanical creation and loss of a contact: prospective minimal test

## Decision and scope

The [curved-interface reference](contact_geometry_assessment.md) can measure
area given material topology. The next question is whether a mechanical state
can generate contact events and update conservative exchange without supplied
contact labels, stale edges or an arbitrary proximity cutoff.

Use a **reduced, dry, nonadhesive contact law** first. This is a force-driven
mechanical demonstrator, not a calibrated cell-cortex model, a Hertz model,
or a replacement for the phase-field solver. Dry contact assumes that apposed
surfaces exclude medium. Film drainage, molecular junction formation, adhesion
and adhesive rupture are not derived here. The test can qualify numerical
event/transport handling under that assumption, not its biological validity.

## Mechanical state and imposed constitutive rules

Let x be signed approach of two deformable reference objects. Positive approach
represents indentation, not interpenetration of actual material boundaries.
Define indentation delta, gap h and reaction r by

$$
\delta=[x]_+,\qquad h=[-x]_+,\qquad r=k\delta,
\qquad h\geq0,\quad r\geq0,\quad hr=0.
$$

With a constant force F within each loading segment,

$$
E(x,t)=\frac{k}{2}[x]_+^2-F(t)x,\qquad
\dot x=-\mu\frac{\partial E}{\partial x}
=\mu\left(F(t)-k[x]_+\right).
$$

Here k is force/length, mu is length/(force*time), F is compressive-positive
force, and tau=1/(mu*k) is the relaxation time. Within a constant-force segment,
energy decreases at rate -mu*(F-k*[x]_+)^2. Changing the applied force changes
external potential/work; do not demand decreasing energy across force jumps.

For reference radii R1 and R2, impose the small-indentation area proxy

$$
R_{\mathrm{eff}}=\frac{R_1R_2}{R_1+R_2},\qquad
A(x)=\pi R_{\mathrm{eff}}[x]_+,\qquad g(x)=P A(x).
$$

This linear area relation is a declared closure, not an area measured from
deformed cell surfaces. R_eff is a length and P is length/time. No stiffness,
mobility, permeability or duration is fitted to Firmin data or embryo outcomes.
Nominal transport volumes are fixed reference-sphere volumes; the test does
not construct closed deformed shapes or evolve their volume. Force protocols
are inputs; contact times and CONTACT/GAP labels are outputs.

## Events and exchange

Mechanics determines the active set from x. Positive x gives CONTACT, negative
x gives GAP, and an exactly located zero is a TRANSITION with zero area. There
is no small-positive-area deletion threshold. Each new contact receives a new
episode identifier; detachment removes its edge. Recontact must not resurrect
a stale conductance or reset accumulated exposure/chemical amount.
If approach reaches zero exactly at a force reversal, opposite boundary markers
may share a clock. Such a zero-duration graze has no positive-area episode or
chemical exchange. It must not leave an active edge or create an integration loop.

Fixed-step RK4 operates on the smooth contact branch, jointly advancing x and
the area exposure J, where J'=A. Gap motion is linear and has J'=0. Split steps
at force changes and localized x=0 crossings. Contact-to-gap roots are located
within the numerical RK4 branch; gap-to-contact roots follow the linear motion.
Only a verified event may reset its root residual to exact zero. Fixed root and
step rules are exported by the candidate's pinned `protocol()`.

Sample common reporting clocks using within-step RK4/linear partial flows.
Do not linearly interpolate trajectories or force extra mechanical steps at
every reporting point. Contact events inside a step must already have split
that step. This keeps the three timestep comparisons meaningful.

For two fixed unequal volumes, passive chemical contrast q and conserved mean
cbar have the exact fixed-exposure update

$$
I(t)=P J(t),\qquad q(t)=q(0)\exp\!\left[-
\left(V_1^{-1}+V_2^{-1}\right)I(t)\right],
$$

$$
\bar c=\frac{V_1c_1(0)+V_2c_2(0)}{V_1+V_2},\qquad
c_1=\bar c+\frac{V_2}{V_1+V_2}q,\qquad
c_2=\bar c-\frac{V_1}{V_1+V_2}q.
$$

This isolates transport; it does not replace the scientific activator/inhibitor
or full regulatory ligand dynamics. Chemistry does not feed back on mechanics
in this qualification probe.

An independent declared uncertainty interval for x that touches or crosses
zero is UNRESOLVED, with null area/conductance. Exchange conversion must reject
it even if P=0. These interval controls are not claimed to be rigorous global
error bounds for the numerical trajectory. Numerical errors are assessed
separately against the analytic motion/events below.

## Frozen panel and independent references

The [configuration](contact_dynamics_config.json) fixes seven force protocols,
each at tau/8, tau/16 and tau/32: one compression/tension cycle, two cycles,
zero-force release, always-separated no-force, insufficient compression,
initial contact followed by pulling, and a matched zero-permeability cycle.
There are 21 numerical paths, not independent developmental histories.

The zero-force release is a critical negative control: positive indentation
decays exponentially but never reaches separation in finite time. An OFF event
there would reveal an invented cutoff. The always-separated and insufficient-
push controls must never form an edge or exchange chemical amount. Three
uncertain intervals must remain unresolved without being counted as gaps.

Use independently implemented piecewise analytic motion:

$$
x(t)=x_s+\mu Ft\quad\text{in a gap},\qquad
x(t)=F/k+(x_s-F/k)e^{-\mu k t}\quad\text{in contact}.
$$

Contact onset from a gap under compression is -x_s/(mu*F). Under constant separating
force F=-F_r, a positive x_s detaches after
`log(1+k*x_s/F_r)/(mu*k)`. For a positive-contact interval of duration u,

$$
\int_0^u A\,dt=\pi R_{\mathrm{eff}}\left[
\frac Fk u+\frac{x_s-F/k}{\mu k}(1-e^{-\mu k u})\right].
$$

The reference derives all contact times from force/state, rather than receiving
expected events. Evaluate on accepted states and 201 common clocks per path.

## Prospective acceptance and stopping

Require every path to have the correct ordered ON/OFF events and positive-area
episode counts, with no spurious duplicate events or zero-time integration
loops. Let the length scale be the larger
of |initial x| and max|F|/k, and time scale tau. Require:

- Maximum normalized state and event-time errors at most 1e-5.
- Maximum area-exposure error divided by the final positive reference exposure
  at most 1e-5; when reference exposure is zero, numerical exposure is exactly zero.
- Maximum concentration error at most 1e-6. At fixed exposure, an independent
  matrix exponential must agree within 1e-12; relative chemical amount error
  must be at most 1e-12.
- Exactly zero exposure increments on gap substeps and no negative exposure.
  Concentrations stay nonnegative; they remain unchanged in no-exchange controls.
- No energy increase within constant-force substeps beyond 1e-12 of the
  declared scale k*length_scale^2. Treat external-force jumps separately.
- Nonincreasing state/event/exposure/concentration errors with refinement,
  allowing 1e-12 roundoff slack in their normalized comparison quantities.
- All three uncertain intervals remain unresolved; operational exceptions do
  not count as successful abstention.

Preserve failed gates; do not tune the force schedule, add a cutoff, alter
the area law or relax tolerances after scoring. A pass qualifies mechanically
generated adjacency and conservative exchange **for this reduced dry-contact
law**. Close this numerical event panel after its decision. It cannot repair
the existing moving-material failures or justify developmental promotion.

Before further integration, the physical closure still needs to explain when
medium drains, whether adhesion sustains contact and how true membrane area
relates to the mechanical state. Keep those calibration/model questions
separate from whether the event code implements its stated assumptions.

## Reproducibility

Prepare a new protocol receipt before scoring, pinning the candidate, runner,
configuration and this protocol plus any consumed local helper sources. Use
four CPU workers with BLAS/OpenMP thread counts one. Save states, force pieces,
event certificates, uncertainty controls, source hashes and gate outcomes on
data4. Independently audit with another ODE implementation and amount equations,
and verify every registered reference/gate without importing candidate step or
classification functions. Production mechanics and scientific chemistry remain
unchanged; this test adds no GPU run, division or identity/shape result.
