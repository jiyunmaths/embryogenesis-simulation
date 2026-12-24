# Qualify opposing pathway inputs before interpreting identity resistance

The [daughter exchange](graph_daughter_exchange_assessment.md) initially gave
donor-reinforcing signals. This bounded test asks whether the signaling axis
can actually drive both source profiles toward their opposite references.
The [protocol](opposing_input_control_protocol.json) fixes two equation-defined
input limits before execution. It is a held-input positive control, not yet a
pulse-withdrawal or biological fate-memory experiment.

## Input and conservation

Use the original time-190 post-cleavage states, with no daughter-state exchange,
in the same 32-node ring. Select boundary daughters 1 and 2 for the positive
orientation, shifted by two sites for the rotated source. The daughter with
larger source G receives zero receptor activation; the other receives the high
input. Validate that their N ordering is opposite. This selection uses source
attributes, not fixed cell-type labels.

Write the existing receptor-mediated ERK activation in terms of occupancy u:

$$
u=\frac{S}{K_d+S},\qquad
\dot E=v_a R u\frac{1-E}{K_a+1-E}
-v_{\rm in}\frac{E}{K_i+E}.
$$

All intracellular coefficients remain fixed. Only the selected cells' input u
is overridden. Actual ligand pools retain production from current N, loss and
conservative exchange; capacities, graph, physical initial states and cumulative
budgets are unchanged. The intervention changes perceived pathway activation,
not ligand mass. Initial ERK-rate shifts must point toward the opposite G
direction, but that directional check alone does not qualify switching.

Four arms use the same time 190–280 window:

| Arm | G-richer target | N-richer target |
|---|---|---|
| Native | Natural F/(Kd+F) | Natural F/(Kd+F) |
| Sham | Natural input, same initial state | Natural input, same initial state |
| Bounded opposing | u=0 | u=F_bound/(Kd+F_bound) |
| Saturated opposing | u=0 | u=1 |

F_bound is the invariant concentration maximum from the source initial F and
maximum ligand secretion at the N activity bound divided by ligand loss. It
is an upper bound, not proof that the closed network can attain it. The u=1
arm is the ideal limit S→infinity at current receptor R; it is not a finite
ligand concentration or calibrated treatment. Store u rather than an infinite
signal value. Both interventions cut the natural ligand-to-ERK path at the
targets while retaining all actual pool dynamics. Neither supplies mass to
those pools or alters the source kinetic parameters.

## Operational switching readout

At every observation use the accepted dynamic native profiles at the source
site and the opposite selected site as original and opposite references. Let
m_k be their midpoint and B_k the invariant activity bound. For k=G,N define

$$
z_k=\frac{x_k-m_k}{B_k}
\operatorname{sign}(x^{\rm opposite}_k-x^{\rm original}_k).
$$

Marker inversion requires z_G and z_N above 0.01 at **every** observation in
time 260–280. Also compute full four-variable normalized RMS distances and
require d_original-d_opposite above 0.01 throughout that window. Qualify switching
only when **both** rules pass. Report marker-only, profile-only and neither
without forcing a result. This is reference-relative regulatory reversal, not
a categorical lineage assignment or exact opposite-profile recovery.

Native/sham should not reverse and must agree bitwise. Both must replay the
accepted native trajectories within the existing tolerance. Use every variant's
own source and native reference. Report actual ligand and imposed occupancy,
initial ERK drive, marker margins, absolute distances and late nearness margins.

## Numerical gate and fixed budget

Manufactured fixtures check zero/saturating ERK limits, equivalence to finite-S
equations where applicable, analytic/complex-step Jacobians, unchanged ligand
budgets, source selection and classification. Execute **32 continuations**:
four arms × two source orientations × four Radau/BDF variants, on two single-
thread CPU workers. Use maximum step and observation spacing 0.25, retaining
361 observations and accepted internal states. No new prefix is integrated.

Require source mapping, unchanged ligand/budgets, physical bounds, full-history
amount balance, natural/sham replay, variant path/log agreement, rotational
symmetry, correct input occupancy and signed initial ERK drive. Independently
reconstruct all numerical gates and switching outcomes from saved arrays.
Scientific absence of switching is not a numerical failure. Preserve it.

No dose fitting, duration extension, new target, changed kinetics, withdrawal,
further division, mechanics or fresh-history study follows automatically. A
saturation-only success would establish pathway capacity under an ideal input
limit, not a qualified finite or experimentally realizable cue. A finite cue
and an observation/time/drug mapping would still require separate qualification.

```bash
python -m embryo.opposing_input_control --execute --output /new/immutable/root
```
