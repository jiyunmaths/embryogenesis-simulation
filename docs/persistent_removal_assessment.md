# Persistent reception heterogeneity supports partial recruitment after removal

The registered study is complete and numerically qualified. Keeping the original
reception differences supports newly N-dominant survivors after selective removal
in 10/12 preparations, versus 1/12 after cue withdrawal. It does **not** reliably
restore the original population fraction. These are twelve paired random
preparation families, not twelve developmental histories.

## Comparison and readouts

Sixteen cells with fixed GNRE kinetics and full dynamic shared ligand receive
the original mean-centered 3% reception gains through model time 100. Each exact
prepared state then forks into retained gains or gain one, with three matched
interventions: remove all N-dominant cells, remove an equal number of coactive
cells, or leave the population untouched. Surviving gains are not recentered.
Coactive removal follows the declared ascending-original-index rule.

Removing k cells deletes k units of pool capacity and ligand amount kF, keeping
concentration continuous. This is an explicit intervention assumption, not a
calibrated physical ablation law. Surviving intracellular states are preserved.
The [fixed method](persistent_removal.md) and
[protocol](persistent_removal_protocol.json) specify the complete comparison.

New N-dominant cells must start outside that activity band after intervention
and remain inside it at every late sample over 280–300. Their original IDs are
compared with the same survivors in untouched controls. Replacement means
new-N count divided by removed-N count. Fraction restoration instead compares
the final count with the original N fraction times surviving population size,
using the registered half-cell nearest-count criterion. The two measures answer
different questions; neither is an experimental fate classifier.

## Qualified outcome

| After removal of all N-dominant cells | Gains retained | Gains withdrawn |
|---|---:|---:|
| Preparations with new stable N-dominant cells | 10/12 | 1/12 |
| Preparations with excess conversion over untouched | 10/12 | 1/12 |
| Total new N-dominant cells | 14 | 1 |
| Mean replacement ratio across preparations | 32.92% | 1.39% |
| Original fraction restored by nearest-count criterion | 1/12 | 0/12 |

There are 44 removed N-dominant cells across the twelve preparations. The reported
replacement percentages average the twelve individual ratios; they are not the
pooled ratios 14/44 and 1/44. Retained gains yield more new N-dominant cells in ten
paired families, with two ties and no reversals. The mean paired difference is
1.0833 cells. Only seed 11005 meets the fraction-restoration criterion after
N-dominant removal; every preparation remains below its exact fractional target.

Neither untouched continuation nor matched coactive removal produces new
N-dominant cells under either cue policy. All preexisting surviving N-dominant
cells in those controls retain their late band. Thus recruitment after N removal
exceeds ongoing conversion in the untouched populations. Withdrawal does not
make recruitment impossible: seed 11001 still produces one new N-dominant cell.

Two coactive-removal preparations meet the descriptive restoration criterion
under both policies without any N conversion or loss: seeds 11006 and 11011
keep two N-dominant cells where the target is 1.75. This is rounding tolerance,
**not active recovery**. Untouched populations passing that criterion likewise
do not demonstrate restoration after perturbation.

Most survivors remain coactive. Averaging final fractions across preparations,
N removal leaves 9.84% N-dominant with retained gains and 0.83% with withdrawn
gains, compared with 22.92% before removal. G-dominant fractions are 0.83% in both
removal policies; the remaining 89.32% and 98.33% are coactive. Coactive-removal
controls can also change G-dominant composition, so N recruitment alone is not a
complete description of the regulatory response.

![Paired replacement and fraction errors](images/persistent-removal.png)

Each line is one paired random family. The right panel reports the final N
fraction error relative to that preparation's original fraction. Repeated points
overlap; the table supplies the family-level denominators.

## Numerical and provenance checks

All 170 new integrations finish: 24 preparation integrations and 146 follow-ups,
including two homogeneous continuations from reused qualified zero endpoints.
BDF and Radau agree on classifications and survivor IDs. All 547 preparation
gates, 3,603 final numerical gates and 17,434 independent reconstruction checks
pass. The 131 focused preflight tests passed before execution. Integration and
producer summarization took about 10.1 minutes on two single-thread CPU workers;
this is not a GPU or developmental benchmark.

Maximum bound-normalized solver path difference is 1.7441e-9 (limit 1e-7),
eligible positive-log difference 1.7194e-8 (limit 1e-5), and relative ligand-budget
residual 1.2324e-14 (limit 1e-9). All 369 manifested artifacts and pinned live
source/parent hashes were rechecked without mismatch. The figure was visually
inspected and copied unchanged into this document. The immutable automatic
verification file predates that visual review and retains its false visual flag.

Saved output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/persistent-removal-v1`.

- Result SHA-256: `a42c9b89afc0c49fa07f152df6510c5dde67a43a98c63953c03ec01331a3a5b4`.
- Independent audit SHA-256: `0d47578f25cb824b85bcbb92238031e1033841e1d264cead75e798f790ec7a9e`.
- Registration SHA-256: `b90c5a14a3a699b59c9addd5c3ab4e4741542ecc7ae069ff412902cb5d110465`.

## Interpretation and next decision

Persistent imposed reception differences support **partial recruitment** following
selective removal. Reliable proportion regulation remains unestablished. The
matched policy comparison isolates ongoing cue exposure after a common prepared
state; it does not establish cell-autonomous identity, biological compensation,
inheritance, movement, division or 3D organization. Three retained-cue outcomes
were already exposed in the review and are not independent predictions. This
withdrawal occurs at time 100, unlike the review's earlier pulse-off preparation.

Close this registered matrix without adding doses or longer horizons. Before
another simulation, analyze the saved survivor gains and ligand trajectories to
explain which survivors convert and why recruitment usually stops below the
original fraction. Any fitted cut remains a post-hoc diagnostic. No new jobs
were launched for this assessment.
