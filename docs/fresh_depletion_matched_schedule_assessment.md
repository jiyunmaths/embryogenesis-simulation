# Separatrix proximity ranked replenishment best in the matched-schedule holdout

Histories 1304–1306 all finished at 64 cells and t = 31.5. The intact
3e-5 cue yielded 13 eligible two-cell depletions and 62 intermediate
mother-by-depletion cases. Five mothers recruited both daughters into
the depleted profile at birth and retained it through t = 31.5. Both
matched sham daughters ended in the opposite profile in each case.

| History | Eligible depletions | Candidate mother-by-depletion cases | Mothers recruiting both daughters |
|---|---:|---:|---:|
| 1304 | 5 | 15 | 0 |
| 1305 | 6 | 42 | 5 |
| 1306 | 2 | 5 | 0 |

## Locked primary comparison and preregistered secondary score

All four scores were compared on the same 62 candidates, including
mothers whose matched sham would already produce the depleted profile.
The signed saddle score, starting NANOG/GATA6 balance, and first 0.30
time units of ligand change remained the primary predictors. Unsigned
separatrix proximity, defined as $-|d|$ from the same frozen saddle
distance, was preregistered separately before candidate forecasts and
depletion outcomes were available. Higher proximity scores rank mothers
nearer the boundary between the two frozen-ligand marker states.

| Predictor | Correctly ranked pairs within the same depletion | Correctly ranked pairs pooled across depletions |
|---|---:|---:|
| Signed saddle distance | 17/31 (54.8%) | 126/285 (44.2%) |
| Starting NANOG/GATA6 balance | 17/31 (54.8%) | 120/285 (42.1%) |
| Early ligand change | 14/31 (45.2%) | 187/285 (65.6%) |
| **Unsigned separatrix proximity** | **27/31 (87.1%)** | **266/285 (93.3%)** |

Within the same depletion, signed saddle distance and starting marker
balance tied for the best primary ranking. Early ligand change led the
pooled primary comparison. Unsigned proximity ranked better in both
comparisons. The two chemistry steps, 0.001875 and 0.0009375, gave the
same classifications, recruit counts and rankings. The primary input,
replay input, frozen forecast and secondary scorer fingerprints were
verified.

## Which mothers were close to the separatrix?

All five recruits in history 1305 had $|d|\leq 0.110$, with observed
distances of 0.031–0.110 in log NANOG/GATA6 space. The **eight candidates
in 1304 and 1306 whose sham lacked the depleted profile in at least
one daughter** all had $|d|\geq 0.281$, and none recruited.
This comparison uses sham endpoints to describe that subset. The rank
analysis above uses all eligible candidates without that filtering.

Some nonrecruits in 1305 were also close to the boundary. For example,
mother `01010` in the N-high depletion of founder 0 had $|d|=0.0534$,
closer than the recruited mother `00101` at $|d|=0.0576$. The reported
distance ranges describe the observed separation across histories and
were never used as a classification cutoff. **All five recruits and
all within-depletion responder pairs came from 1305.** The other two
histories supply nonresponders for the pooled comparison. Replication
of successful recruitment across independent histories remains open.

Each recruit supplied two extra daughters relative to deletion alone.
Four of the five responses moved the depleted profile's share closer to
the undepleted sham. The replays used recorded moving geometry and
allowed chemical and transport changes after depletion. Mechanical
relaxation in response to removal is a separate intervention.

[Primary protocol](fresh_depletion_matched_schedule_protocol.md) ·
[Secondary registration](fresh_depletion_proximity_secondary_protocol.md) ·
[Frozen forecasts](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-depletion-matched-schedule-v1/predictions-before-depletion.json) ·
[Primary outcomes](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-depletion-matched-schedule-v1/comparison.json)
