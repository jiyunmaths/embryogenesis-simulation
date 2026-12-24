# How much of a zygote cue must survive until first division?

The primary experiment diffuses each mass-balanced patch before the first division of a 3D zygote, then follows all descendants on the saved developmental geometry. It varies the pre-cleavage mixing rate while holding the regulatory equations and scoring rules fixed. [Registered experiment](zygote_cue_mixing_protocol.md)

## The inherited signal can be amplified after cleavage stops

Without mixing, the weaker polar patch gave one daughter extra N equal to 0.216% of the mean first daughter's N amount. The stronger patch gave 2.16%. Reversing the patch reversed the bias. The table gives the strongest tested mixing condition at which all 32 matched descendants changed between N-high and G-high and the extra N correctly identified the receiving lineage. The mixing index counts half-lives of the slowest spatial variation in three model time units. Higher values mean faster mixing. The percentages in the third column use the original **unmixed daughter imbalance** as the denominator. The table describes the two fine-timestep trajectories.

| Scoring time and patch | Strongest successful mixing index, aligned / rotated | Unmixed daughter imbalance remaining, aligned / rotated | Direct switches at next stronger rate, aligned / rotated |
|---|---|---|---|
| Last cleavage, weaker | 1 / 0.25 | 57.9% / 93.7% | 16/32 at 2 / 16/32 at 1 |
| Last cleavage, stronger | 4 / 4 | 7.06% / 6.92% | 16/32 at 6 / 0/32 at 6 |
| t = 24, weaker | 8 / 8 | 0.427% / 0.410% | 0/32 at 10 in both |
| t = 24, stronger | 10 / 10 | 0.105% / 0.100% | 24/32 at 12 in both |

At the weakest surviving signal tested that gave a full reversal at t = 24, the polar daughter imbalance was approximately 0.0009% of mean daughter N. For the weaker patch at index 8 and the stronger patch at index 10, all 32 cells were still intermediate at the last division in both orientations, whichever pole received the patch. By t = 24 the 16 descendants of the receiving daughter were N-high and the other 16 were G-high. The initial asymmetry can therefore influence the terminal map before either lineage has a distinct marker profile. The sampled rates bracket the loss of a full reversal.

The in-plane patches reproduced the zero-cue lineage labels at every tested rate in both fine orientations. Complete mixing erased the directional effect, while the zero-cue t = 24 map still contained 16 N-high and 16 G-high cells. Partial control also occurred. With the stronger patch at index 12, reversing the pole switched 24 of 32 addresses. Both polarities gave 12 N-high and 20 G-high. The simulations test lineage selection under a specified axial mixing law. Relating its rates to an egg requires a physical measurement of intracellular mixing. Identity commitment requires following these cells through a challenge.

![Number of matched descendants that switch profiles as mixing increases](figures/zygote_cue_mixing.png)

Solid lines show the aligned cleavage frame and dotted lines show the rotated frame. Each marker gives a simulated count. The rates are displayed as discrete conditions, and the last position denotes complete mixing. [All dose and lineage comparisons](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1/overview.json)

## Follow-up on the early orientation difference

The two fine runs gave different last-cleavage switch counts for the weaker patch at one mixing half-life and the stronger patch at six. After observing those counts and before running the crossover, select exactly these two treatments. For each recipient geometry, replay the positive and negative fractional daughter imbalances measured on the other geometry, preserving recipient total N, birth times, contacts, volumes and kinetics. Score the same 32 addresses at last cleavage and t = 24. If the counts follow donor dose, the size of the inherited asymmetry explains the difference under this crossover. If they follow the recipient, the relevant differences remain in the developmental geometry or timing. Report mixed outcomes as such. This follow-up is exploratory.

Exchanging the two doses left every lineage label unchanged in both recipients at both times. At last cleavage, the weaker patch still gave 32 switches when aligned and 16 when rotated. The stronger patch still gave 16 and zero, respectively. At t = 24 all four comparisons gave 32 switches. The small orientation difference in the amount inherited therefore cannot account for the early discrepancy in these two cases. Differences in the subsequent trajectories, including the age at the last-cleavage observation, remain possible. [Matched crossover](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1/dose-crossover.json)

## Numerical checks

An independent adaptive BDF integration on the aligned fine geometry checked two finite-mixing treatments. All 32 labels agreed for each treatment at both times. The largest absolute log-concentration discrepancy was 2.54 × 10⁻⁸. During scoring, a zero-dose comparison with all 32 cells intermediate could initially be flagged as directional agreement. The corrected flag requires 32 direct N-high↔G-high switches and opposite signed daughter imbalances. Replaying the affected case reproduced the same concentrations, labels and direct-switch counts. [Numerical comparisons](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1/clock-audit.json)

At the last division, halving the mechanical timestep from 0.000234375 to 0.0001171875 preserved every label in all 81 cue conditions in both frames. In the aligned frame the two timesteps also agreed on every label at t = 24. The weaker patch at index 8 and the stronger patch at index 10 reached full reversal in the same respective 0.05-unit observation intervals on both aligned timesteps. Each frame is a deterministic geometry, and the two timesteps are numerical checks on that geometry. The live results table includes the rotated endpoint and time course as soon as the native geometry reaches t = 24. [Results and clock comparisons](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1/summary.md)

## When the late reversal became visible

For the weaker patch at index 8 and the stronger patch at index 10, score the two polarities every 0.05 model time units during the 32-cell stage. These conditions were selected after observing the two registered endpoints. Report the interval between the last sample without the full directional reversal and the first sample with all 32 addresses following the receiving lineage through every subsequent sample to t = 24. Preserve all intermediate counts. Require the replay of both polarities to recover the saved endpoint labels and concentrations. This timing estimate resolves the sampling interval only.

| Initial patch and mixing index | Aligned time interval | Rotated time interval |
|---|---:|---:|
| Weaker, 8 | 21.75–21.80 | 22.75–22.80 |
| Stronger, 10 | 19.85–19.90 | 20.20–20.25 |

The table shows the fine-timestep runs, with interval boundaries rounded to two decimal places. The last cleavages occurred at 14.69 and 14.74, respectively. With the weaker patch, acquiring opposite profiles in all 32 addresses took about seven to eight further model time units. These intervals measure when all descendants met the marker rule under both cue directions. Earlier samples already had some descendants in opposite profiles. [Aligned time course](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1/aligned_fine/timing.json) · [Rotated time course](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1/oblique_fine/timing.json)

## Reproducing the experiment

The GPU capture repeats the first cleavage and saves axial occupancy and cue integrals. The CPU solver reads those fields and the native Part B geometry, saves the signed inheritance forecast, then scores all 81 conditions at the two anchors. The audit compares individual addresses across clocks and runs the selected BDF and dose checks. The timing replay streams the 32-cell contact matrices. [GPU capture](../benchmarks/stage_response/zygote_cue_mixing_fields.py) · [Mixing and developmental replay](../benchmarks/stage_response/zygote_cue_mixing.py) · [Independent checks and crossover](../benchmarks/stage_response/zygote_cue_mixing_audit.py) · [Timing replay](../benchmarks/stage_response/zygote_cue_mixing_timing.py)

```bash
CUDA_VISIBLE_DEVICES=GPU-58eb27b5-82c6-5b40-14bc-0c962bede594 python -m benchmarks.stage_response.zygote_cue_mixing_fields
python -m benchmarks.stage_response.zygote_cue_mixing --wait
python -m benchmarks.stage_response.zygote_cue_mixing_audit --bdf --swap-doses --follow
python -m benchmarks.stage_response.zygote_cue_mixing_timing --wait
python -m benchmarks.stage_response.zygote_cue_mixing_audit --summary
python docs/figures/zygote_cue_mixing.py
```
