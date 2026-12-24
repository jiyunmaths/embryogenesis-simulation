# Formation during sparse cleavage: second developmental background

This registered replication asks whether regulatory profiles can form during
two staggered divisions in **history 1202**, after the positive primary overlap
in history 1203. The source is a different independent zygote history, already
used in the fresh regulatory cohort. This assay adds no newly generated
history; histories 1202 and 1203 remain two developmental backgrounds, with
branches, mothers, daughters and numerical clocks nested within them.

## Source, selection and fixed schedule

Use the accepted **material-feedback** branch of `fresh-regulatory-h1202`.
Recover t=16.2 by exact forward continuation of each intact
`active-generation-4.npz`. All 32 source cells are intermediate at all three
thresholds at this entry, with no active furrow. Preserve the inherited
chemical state, capacities, phase carry, corrections, cumulative budgets,
RNGs, native geometry and previous birth events. No chemistry reset,
interpolation, reconstructed diagnostic checkpoint or additional noise is
allowed. Compare every replayed observation and native geometry knot with
the accepted source; stop on any difference.

Select the same lexicographic rule from the entry, without later profiles:
the first two living addresses with different immediate mothers. This fixes
`00000` and `00010`. Compare:

1. **No division:** disable all future due times.
2. **Division:** `00000` due at **17.55**, `00010` due at **18.60**; all other
   due times disabled, including those of new daughters. Permit 32 to 34 cells.

The existing no-division material trajectory has primary onset t=18.30 and
confirmation t=19.35. The schedule uses the **same onset-relative offsets as
the preceding pilot: -0.75 and +0.30**. Thus it replicates a timing-aligned
overlap challenge, not identical absolute due times or a prospective test
with unknown onset. The schedule is fixed before division results exist;
do not retime, replace mothers or extend the window to obtain overlap.

Keep c_gamma=0.25, c_A=0.35, chi=0, zero chemical partition noise, no growth,
the original shape-directed spindle, progressive contractile ring and
conservative birth maps. Use the accepted PyTorch/custom CUDA equations and
two original mechanics timesteps, 0.000234375 and 0.0001171875. Continue to
**t=24**, observing every 0.15. Require both births by **20.7**; otherwise
preserve the failed window without forcing abscission or extending it.

## Outcomes and scope

Retain the preceding pilot's primary definition: sustained coexistence of
N-high and G-high at threshold **0.2/0.8** for at least one time unit. Full
overlap requires both onset and confirmation during active cytokinesis and
confirmation before the last new birth, at both clocks. Record the actual
births inside that interval. Report partial overlap, absence and timestep
disagreement. Numerical acceptance does not require a positive overlap result.

Report thresholds 0.15/0.85 and 0.25/0.75 separately. Compare with no division:
formation timing at the 0.15 observation resolution, continuous contrast,
composition, conductances/spectra, axis ratio and spatial correlation with
and without sister contacts. Full overlap in only some thresholds remains
threshold-dependent. No observed timing difference is not proof of an exactly
zero division effect.

For each selected family, report the maternal state immediately before
abscission, the copied birth state and the first saved daughter observations
at least one and three time units after birth. Intermediate mothers are
excluded from resolved-mother retention denominators. Their daughters may
subsequently resolve; this is distinct from inheritance. Report censoring,
switches and the matched no-division maternal outcomes.

**The source passes aggregate numerical gates but fails whole-tissue
individual-cell trajectory qualification** (material-branch homologous log
disagreement about 0.01357, limit 0.01). Do not remove that failure or use this
history as a qualified cell-specific source. The registered primary endpoint
is aggregate formation. Compute the whole-window qualification and the
separate selected-daughter continuous/categorical gate exactly as before;
unqualified individual results remain descriptive. Endpoint agreement or a
positive overlap does not establish autonomous identity or lineage commitment.

## Validation and execution

The complete scope remains **two source preparations, four scientific GPU
paths, sixteen independent CPU references and two branch audits**. The
schedule adapter serializes entry/due parameters explicitly and inherits all
step, force, polarity, ring and birth methods from the accepted 32-to-34
adapter. Historical source/adapters/protocols remain unchanged.

Before execution, require focused CPU/GPU tests, complete source-checkpoint
restart probes and unchanged force calculations at counts 32, 33 and 34.
After source recovery, require exact original-versus-new continuation and
complete checkpoint preservation. Gate the division arm on no-division
reference/audit acceptance and **exact reproduction of the original t=0–24
observations, full endpoint/native state and occupied field**, normalizing
only the declared due-time intervention. Probe both active furrows, each
visited count and the final state, with exact restored/uninterrupted checks.

Retain every earlier physical and numerical limit, including volume error
<5%, daughter radius >=4 voxels, connected nondividing cells/transport graph,
boundary occupancy <0.01, positivity, zero clipping, conservative amounts and
capacities, cumulative budgets, chemistry substeps and mechanics-clock gates.
Independent Radau/BDF references use both accepted tolerances (1e-12/1e-13,
atol=rtol/100), maximum step 0.0046875, the complete native t=0–24 history
and all actual birth maps. Native solver log disagreement must remain <1e-5
and online/reference log disagreement <0.001. Selected-daughter qualification
requires log disagreement <0.01 and matching labels at every threshold.

Use one GTX 1080 Ti path and two single-thread CPU reference workers under
48-GiB/no-swap service limits and 12-GiB per-reference address-space limits.
Fail closed without relaxing gates, escalating timesteps/tolerances or queuing
another cohort. This remains a sparse-division assay, not unrestricted
proliferation, a 32-to-64 continuation, a polarity comparison or a population
success rate.

Save new simulation data under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/formation-during-division-h1202`.
Run status and completion belong in the lab notebook; this protocol remains
fixed after launch.
