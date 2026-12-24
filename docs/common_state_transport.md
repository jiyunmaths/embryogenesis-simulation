# Common-state transport control after cue withdrawal

The [temporary-cue comparison](regulatory_ligand_pulse_assessment.md) changes
transport during both establishment and retention. This control isolates
post-cue transport by giving both models the **same** time-10 starting state.
The [pre-outcome protocol](common_state_transport_protocol.json) fixes the
source hashes, mapping, time window, outcome and budget before execution.

For each of four solver variants, load its own accepted shared-pool prefix at
time 10: positive cue, negative cue or no cue. The positive and negative cues
were imposed alternating ±3% reception biases during time 0–10. No new prefix
is integrated. Preserve every intracellular G/N/R/E value and both cumulative
total secretion/loss budgets. The source F is already uniform and can therefore
be represented without homogenization in either transport model:

$$
F_i(10)=F(10),\qquad V_i=1,\qquad Q_{\mathrm{local}}(10)=16F(10)
=Q_{\mathrm{shared}}(10).
$$

The local model is the same 16-node ring with conductance 0.0825 per edge;
the shared pool has capacity 16. Source coefficients remain fixed. Continue
time 10–100 under equal reception, with full endogenous ligand secretion,
degradation and transport. The local and shared branches initially have
identical intracellular derivatives and identical mean ligand/budget rates.
Local secretion rates can differ immediately, producing different local F
and hence subsequent intracellular responses. Thus the intervention changes
the transport law without an imposed change in initial concentration or
intracellular activity. This is an engineered effective-pool test, not a
resolved extracellular FGF experiment.

Use the parent's finite-window criterion: both box-normalized G/N ranges above
0.001 and negative centered covariance at every observation in time 80–100.
Retention additionally requires resolved opposing profiles at the start and
preserved signs of both alternating gene projections. Report raw ranges,
projections and local ligand heterogeneity. No-cue starts are uniform controls;
both cue orientations are rotation controls, not independent histories.

Radau and BDF at original and tighter tolerances give **24 continuations**
(three starts × two transport laws × four variants), on two single-thread CPU
workers. The observation interval and maximum integration step are 0.25. Save
both sampled and accepted internal states. All shared continuations must
replay their exact accepted parent suffix within 1e-7 normalized activity,
and cumulative budgets within 1e-7 relative scale. Starting cell states,
concentrations and budgets must match exactly between each paired branch;
total amount agrees to roundoff, checked against the 1e-9 budget limit.

Validate the mapping and independent RHS/Jacobian equations with manufactured
fixtures, including equal initial cell derivatives, conservative exchange and
the mean ligand rate. Audit physical bounds, cumulative budgets from the
original time-zero source, variant path/log agreement, no-cue symmetry,
opposite-cue rotation, source replay and common-state equality. An independent
saved-array reader reconstructs these gates and classifications without
integrating or importing assay analysis. Source snapshots precede execution.

This tests retention of one cue-established profile, not arbitrary attractors,
autonomous identity, experimental prediction, spontaneous patterning or
division inheritance. The shared alternating preparation reduces to two cell
groups. No transport/dose/horizon sweep or developmental expansion follows
automatically, regardless of outcome.

```bash
python -m embryo.transport_retention --execute --output /new/immutable/root
```
