# Regulatory state to live fluorescence: contract and qualification test

## Decision being tested

Specify an observation operator before fitting another mechanistic forecast.
Check its algebra, division interpretation, and whether two measured channels
alone specify a unique initial-value forecast. This is a synthetic qualification
and metadata audit, not a new fit or an experimental prediction. Keep the failed
shared-offset comparison intact. Do not open any experimental observation array,
treated outcome, reserved NG-1/3 array or quarantined NG-6 array in this test.

## Experimental quantity and model variables

The experiment uses endogenous NANOG–mCherry and GATA6–eGFP fusions. Its pipeline
registers reporter images to the nuclear channel and averages signal within each
nuclear mask. Protein/tag correlations support reporter relevance, but do not
calibrate absolute molecules or response time. These measurements differ from
whole-cell amounts and from our dimensionless N/G activities.
[Kim-Yip et al., 2025, reporter validation and image-analysis methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/).

The following equations are **our observation assumptions**, not equations fitted
or validated by that experiment. For marker m in nucleus i, write

$$
Y_{i,m}(t)=\beta_{e,m}+g_{e,m}\frac{Q^{\mathrm{bright}}_{i,m}(t)}{V^{\mathrm{nuc}}_i(t)}+\varepsilon_{i,m}(t).
$$

Y is the recorded nuclear mean intensity; beta is additive background; g is a
positive optical gain; Q-bright is the amount of fluorescent nuclear reporter;
V-nuc is nuclear volume; epsilon collects measurement departures. Constant gain
and background within the forecast window are assumptions. Incomplete reporter
maturation, bleaching, localization and segmentation can violate this simple
map. No distribution or magnitude for epsilon is estimated here. Whole-cell
phase-field volume cannot simply replace nuclear volume.

The smallest conditional bridge assumes instantaneous proportionality of bright
nuclear concentration to X, where X=N for NANOG and X=G for GATA6. Absorb that
proportionality into a positive coefficient a:

$$Y_{i,m}(t)=\beta_{e,m}+a_{e,m}X_{i,m}(t).$$

This is an explicit approximation, not a measured reporter maturation model.
Let B be the existing median raw mother fluorescence at the eligible predivision
times and X-ref the median model state at exactly those times. Define q=beta/B.
For the noiseless affine map with constant coefficients,

$$
\frac{\widehat Y(t)}{B}=q+(1-q)\frac{X(t)}{X_{\mathrm{ref}}},
\qquad
\frac{\widehat Y(t)-B}{B}=(1-q)\left(\frac{X(t)}{X_{\mathrm{ref}}}-1\right).
$$

Thus gain cancels in a *given trajectory's relative observation*, but background
does not. Zero background would allow relative fluorescence to equal relative
modeled state; it must be labeled an assumption. Gain is still needed to place
the initial state on the fixed nonlinear GRN scale. Setting every cell to the
same dimensionless state after normalizing would remove its measured level
differences. X-ref is not automatically the state at division. With noise, the
median relation is not exact and must not be silently enforced as ground truth.

## Division is an amount/volume event, not an intensity-halving rule

In an idealized nuclear partition with fractions r and 1-r, assign both amount
and volume in the same proportions. Each daughter's concentration Q/V and mean
signal then equal the mother's, while the two amounts sum to the mother's.
If amounts partition in different proportions from volumes, concentrations can
change. Neither equal partition nor conservation of bright signal during real
mitosis is established here; nuclear disassembly, maturation and imaging remain
possible departures. Do not add a mandatory factor of one half to N, G or mean
fluorescence merely because a cell divides.

## Full ligand dynamics and time are separate initialization requirements

The current circuit in `embryo/regulation.py` is retained unchanged:

$$
\frac{dN_i}{ds}=\frac{\alpha}{1+(S_iG_i/K^2)^2}-N_i,
\qquad
\frac{dG_i}{ds}=\frac{S_i/(1+N_i^2)-G_i}{\tau_G},
$$

$$
\frac{dF_i}{ds}=\frac{N_i-F_i}{\tau_F},
\qquad S_i=\sum_j W_{ij}F_j,\qquad s=k t_{\mathrm{hours}}.
$$

F is the modeled ligand state, not fluorescence; W is the declared reception
matrix and k converts hours to model time. Neither is measured by the two
reporters. Do not replace evolving F by N just to obtain an initial condition.
The parameters alpha=10, K=0.9, tau-G=tau-F=0.1 define the existing comparator;
the two numerical tau values are our modeling choices. They are not measured
reporter lifetimes. The earlier Saiz immunostaining map and fitted clock cannot
be imported as calibrated values for this live preparation.

## Registered synthetic checks

Use the separate JSON configuration, pin this document, implementation, tests,
current regulatory code and the prior result/review before execution. The only
experimental file read is the existing extraction **metadata** result; retain
only column names for longest development recordings, never outcome values.

1. Verify gain invariance of relative signal, background attenuation, the
   amount/volume partition identity, and rejection of invalid inputs.
2. At identical initial N=2 and G=0.5 and known optical coefficients, compare
   ligand F=0.5 versus F=4. Same initial fluorescence need not imply the same
   derivative. This is a one-cell self-reception counterexample, not an embryo.
3. Rescale initial N/G by two and divide their gains by two, with the same F.
   Initial fluorescence is unchanged, but the fixed nonlinear circuit can give
   different futures. This is observation-scale ambiguity at an instant, **not**
   a symmetry of the full calibrated dynamics or proof that complete time
   series could never identify the scale.
4. Integrate each synthetic case over two illustrative hours using k=0.05,
   with unchanged full ligand dynamics. This clock is an arbitrary test input,
   not transferred from a fit. Compare production RHS/DOP853 against separately
   written scalar equations/Radau, and compare analytical initial derivatives.
   Require maximum state difference <=1e-8 and algebra differences <=1e-12.

All synthetic nuisance choices demonstrate dependence; they are not inferred
biological bounds. No experimental errors, performance rankings or confidence
intervals are computed. The test does not reproduce all predivision samples
under the alternative latent states and cannot establish practical trajectory
nonidentifiability from the full available history.

## Requirements before an experimental mechanistic forecast

Freeze a development-only initialization/fitting protocol specifying gains and
backgrounds (or explicit sensitivity assumptions), reporter response, N/G/F
initialization from preforecast information, reception, physical clock, and
division partition. Where feasible, test parameter identifiability from complete
training trajectories; independent measurements are an alternative, not the
only allowed route. Keep target observations out of initialization and tuning.

There is also a population mismatch to resolve: the 201-event benchmark includes
all eligible lineages without terminal ICM selection, whereas this GRN is an
ICM EPI/PrE comparator. Final fate or final ICM labels cannot retrospectively
define the predictor's eligible starting population. Qualify a preforecast ICM
assignment or explicitly change model scope before interpreting its all-cell
performance as ICM biology. Nuclear centroids alone are not contact conductances
or validated compartment labels.

Any future eligible-population change requires a new registration and recomputed
constant baseline on the exact same events; do not overwrite the all-cell result.
Retain native two-hour observations, embryo-balanced absolute errors, signed
bias and reporter-specific reporting. Use omitted development embryos for model
comparison, with all fitted parameters learned without that embryo's future
values. Freeze the predictive gate before execution. The previous rule (joint
improvement without embryo or primary-marker degradation) is the default; do not
open reserved embryos until a complete forecast has passed development review.

This contract does not authorize a new kinetic sweep. The immediate decision is
whether the observation bridge is mathematically consistent and what information
still prevents a uniquely specified, biologically matched forecast.
