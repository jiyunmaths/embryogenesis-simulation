# Separate the volume effects that seed the fresh zero-cue split

Replay zero cue in histories 1301, 1302 and 1303 from the original
single-cell state through t = 31.5. Use the archived moving contact
conductances at every recorded time. The same conductance matrices,
division times, lineage order and conservative birth maps apply in
every arm. Preserve the fixed kinetics and endogenous ligand.

The native volume is V. Construct a matched volume W by applying each
recorded birth map to the volumes immediately before division. Between
births give every cell in that epoch the same fractional volume change,
following the recorded total tissue volume. Use the inherited shares
at the start of the epoch. At a birth allow a common renormalization to
the recorded total volume. This retains each realized daughter fraction.
Start W and V at the same zygote volume.

In the concentration equations volume enters the following terms.

- Dilution uses the logarithmic growth rate of the volume that stores
  N, G and extracellular ligand.
- Ligand production uses the inherited secretion capacity divided by
  extracellular volume.
- Ligand uptake uses the inherited uptake capacity divided by that volume.
- Exchange converts each conductance-weighted flux to an extracellular
  concentration rate using its receiving volume.

Use V or W for each term independently in a 2⁴ factorial. The all-V
arm reproduces the original model. The all-W arm is the complete
volume-matching test. The mixed arms are interventions on individual
concentration-rate terms. In them track effective ligand amounts in
the dilution volume. If the exchange term uses another volume, log
its net effective amount contribution explicitly. For all-V and all-W
require conservative exchange. At every birth apply the recorded
transfer to marker amounts, ligand amounts and production and uptake
capacities. Keep the bulk ligand decay term fixed.

Score primary N-high/G-high/intermediate classes immediately after the
last initial cleavage, at t = 24 and at t = 31.5. Record the first
across-cell log range exceeding 10⁻⁵ at an assessed chemistry step,
and which marker and addresses define it. Report arms giving both
profiles, the degree of agreement with the all-V lineage map, and
maximum log spread at the endpoints. Assess the single-term arms
before interpreting combinations. In the uniform matched case the
analytical homogeneous solution has zero exchange regardless of
the conductances.

Use two chemistry steps on each recorded geometry. Check positivity,
volume totals, the unmodified lineage map, and material budgets. Require
agreement on whether an arm has both profiles at t = 24 and on the
all-V and all-W endpoint classifications. Report any arm-level label
or onset sensitivity when halving the step. Use the established
physical-amount replay to cross-check both all-V and all-W.
