# Bounded conditional early-response calibration

## Question and boundary

Does the retained intracellular circuit reproduce early control and MEK-inhibited
ICM fractions once the two known measurement-construction defects are removed?
This replaces neither the rejected first calibration nor its evidence. Freeze
this protocol, configuration, source hashes and input hashes before fitting.
Use only the prepared early calibration export: four litters on four collection
dates, nine untreated starting embryos and 26 endpoint embryos. Later outcomes
stay closed. Conditional prediction given measured starting profiles does not
qualify the metadata-only late benchmark.

Retain alpha=10, K=0.9, tau_G=tau_F=0.1 and the full evolving shared ligand:

$$
\dot N_i=\frac{\alpha}{1+(rFG_i/K^2)^2}-N_i,\qquad
\tau_G\dot G_i=\frac{rF}{1+N_i^2}-G_i,\qquad
\tau_F\dot F=\overline N-F.
$$

Control r=1; one fitted remaining-reception coefficient r applies to every drug
sample. This is an effective model input, not a measured MEK activity. A common
clock k converts recorded exposure hours to model time. No division, changing
cell number, mechanics, new regulatory term or fate locking is introduced.

## Mapping and observation assumptions

Refit only the already registered early binary marker rule to each training set.
Carry all nine bounded mappings from `OBSERVATION_BRIDGE.md`: independent N/G
width factors 0.25, 0.5, 1 times training IQR. Initial F=mean(N). No unconstrained
gain can take concentrations outside [0,alpha]. An admissible box is not proof
of developmental reachability.

At endpoints use the existing hard model EPI condition N>0.8*x_M and G<G_star.
Compare its fraction with published `Identity.km` EPI/ICM, retaining PRE/DP/DN
in the denominator. This explicitly assumes that this model region corresponds
to the cultured binary marker class. **Starting and cultured fluorescence are
not assumed to have the same scale.** No cultured intensity is mapped into a
concentration. Endpoint-class correspondence remains a hypothesis tested by
response fit and readout sensitivity, not validated by the starting-label test.

After fitting, evaluate all nine combinations of endpoint N/G cut multipliers
0.9, 1, 1.1 without refitting. Apply these only at endpoints, leaving the initial
measurement calibration unchanged. This modest sensitivity does not exhaust
uncertainty in the observation model.

## Search and independent-litter prediction

For each width family, evaluate a fixed 33-by-33 logarithmic grid:
k in [0.02,1] model units/hour and r in [0.0001,1]. This is a bounded grid
screen, not a guarantee of the continuous optimum. Hard-class fractions have
plateaus; record all ties and parameter ranges of near-optimal candidates. For
a given embryo and r, integrate once to the longest time and sample the same
trajectory at all 33 candidate k values. The untreated trajectory is reused
across r. Do not replace ligand dynamics by a steady-state approximation.

Use four CPU processes with one numerical-library thread each. For each of the
five training sets (all four litters, then each omitted litter), fit thresholds
and IQRs using its starting samples only. Compute nine width-family grids.
Average starting-embryo predictions within litter; independently average observed
endpoint embryos within each litter/arm. Loss is mean squared error over
training litters and the two endpoint arms. Initial fraction is a separately
checked constraint; it is constant across k, r and widths. Do not double-count
treatment effects in the loss. No held-litter label or endpoint informs parameter
or width selection.

Choose minimum training loss. Break grid ties by proximity to the center of
the log grid, then ascending k index and r index; break width ties by N then G
width factor. Report all family optima, selected predictions, and held-litter
prediction ranges from every grid candidate within 0.0025 of the minimum
training loss. This is a practical identifiability screen, not a confidence
interval. Report boundary participation; avoid precise biological time/drug
estimates when the screen is broad.

Compare omitted-litter treatment-effect MAE with zero, training-mean and
linear duration-only baselines (fit only the other three litters; clip effects
to [-1,1]). Report every omitted litter, not just a pooled average.

## Checks, acceptance and stop

Use adaptive LSODA, rtol=1e-11 and atol=1e-13, with the retained analytical
Jacobian. Do not clip solver states. Fail nonfinite states or excursions outside
the invariant box by more than 1e-9. At the selected full fit and each selected
omitted-litter prediction, compare endpoint fractions and 13 sampled states with
independent Radau and BDF integrations (rtol=1e-11, atol=1e-13, max_step=0.05).
Save selected reference arrays. Require maximum state discrepancy/alpha <=1e-7
and identical hard fractions (absolute tolerance 1e-8). Report log errors using
a 1e-10 floor as a separate diagnostic, with minimum concentrations, rather
than claiming relative accuracy for vanishing expression. These gates qualify
the scored endpoints of this assay, not production trajectories generally.

Keep the earlier practical scientific limits: every training and omitted-litter
initial fraction, endpoint-arm fraction and treatment effect within 0.10 of
experiment. Report mean errors and baseline comparison separately. A stricter
robustness flag requires every near-optimal omitted-litter candidate and every
selected-fit endpoint-threshold sensitivity to meet those same limits. Preserve
the exact duplicate endpoint row in the primary estimate; remove exact repeats
without refitting in a separate sensitivity. No replacement labels or endpoints.

Passing numerical checks alone is not a biological success. A failed grid fit
rejects these candidates, not all parameterizations or the circuit itself. Even
a pass cannot establish autonomous identity or a prospective prediction. Stop
after the registered grid, selected-fit references and readout/duplicate checks;
do not expand kinetics, launch GPU histories or score late outcomes automatically.
