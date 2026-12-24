# A single NANOG-origin cell switches to GATA6 and keeps its new state among signaling neighbors

**All 235 targeted NANOG-origin cells switched to GATA6 dominance. None recovered NANOG dominance after withdrawal.** Each target received the 48-hour pulse in a separate copy of its original 16-cell preparation. In all 40 preparations, every tested target was still GATA6-dominant and settled at +480, +960 and +1440 simulated hours. None returned to the NANOG band even for one hourly reading after withdrawal. All 235 untreated counterparts retained NANOG dominance. [Registered test](single_nanog_pulse_protocol.md)

![Single-cell targets retain GATA6 dominance. Whole-preparation exposure produces a temporary NANOG return and then double-positive cells. Shared ligand trajectories differ after withdrawal.](figures/single_nanog_pulse.png)

The upper panels show the marker classes of the same NANOG-origin targets. Each preparation has equal weight. The dotted line marks withdrawal. The lower panel shows median shared ligand and the middle half of preparations, after averaging single-target copies within each preparation. The imposed 0.200 was the selected cell's perceived ligand during the pulse. The plotted concentration is the actual pool.

## The environment determines the outcome after the same cellular switch

All copies started at the complete formation checkpoint from the [fresh intact-feedback cohort](fresh_feedback_pulse_assessment.md). For the single-cell exposure, the target perceived ligand 0.200 while each of its 15 neighbors continued sensing that copy's current shared concentration. Every cell contributed endogenous secretion and the pool continued to turn over. On withdrawal the target resumed sensing the same pool as its neighbors. The matched whole-preparation pulse supplied the same input to all 16 cells.

| Exposure | Target during 48-hour exposure | Target after withdrawal | Actual shared ligand at withdrawal, model units |
|---|---|---|---:|
| Untreated | All 235 stayed NANOG-dominant | 235/235 retained NANOG dominance | 0.06026–0.06343 |
| One cell | All 235 first reached GATA6 dominance at the hour-28 reading | 235/235 settled GATA6, 0/235 revisited NANOG | 0.05575–0.05969 |
| Whole preparation | The same 235 first reached GATA6 dominance at hour 28 | 235/235 temporarily revisited NANOG, then settled double-positive | 0.02225–0.02405 |

Every target in both pulse conditions held GATA6 dominance through the last five hourly pulse readings. Identical intracellular kinetics and receptor input during exposure predict the same target trajectory in this circuit. Its four normalized intracellular variables agreed to within 2.57 × 10⁻⁷ between single-cell and whole-preparation pulses. The different shared ligand histories after withdrawal therefore account for the difference between the two target responses within these equations. This comparison leaves open which part of that ligand history drives the outcome. [Whole-preparation comparison](fresh_reverse_pulse_assessment.md)

## Cell switching and preservation of the two-group tissue

Every one of the 235 single-cell pulse copies still contained at least two settled NANOG-dominant and two settled GATA6-dominant cells at the final observation. In 221 copies, all 15 unpulsed neighbors ended in their untreated counterpart's marker class. In the remaining 14 copies, one unpulsed neighbor settled NANOG-dominant while its untreated counterpart stayed double-positive. These 14 challenges came from only two original preparations, seven each in histories 26 and 45. Thus some copies replaced a lost NANOG group member through a different cell. The targeted cell itself stayed GATA6-dominant in every case. [Per-preparation results](../archive/study-reviews/2026-11-25-single-nanog-pulse/preparations.csv) · [Paired target outcomes](../archive/study-reviews/2026-11-25-single-nanog-pulse/targets.csv)

## Numerical checks and scope

A strict marker band requires the dominant marker to reach 80% of its reference maximum while the opposing marker stays at or below 10%. A settled endpoint must retain its band for the last 25 hourly readings and have normalized intracellular drift below 10⁻⁶ per model unit. The primary result was 0/40 preparations with any settled NANOG recovery. The same 40 chemical preparations supplied all 235 nested challenges.

DOP853 and RK45 agreed on every recorded categorical comparison, including switch hour, recovery, neighbor class differences and coexistence. Both formation timesteps gave the same decisions. Replaying the receptor-input overrides for no cells and all cells reproduced the archived reference bands. Three individual LSODA runs checked the first, middle and last target independently of the batched integration. All three agreed on every hourly marker class, with maximum normalized target-marker error below 4 × 10⁻¹⁰ and shared-ligand budget residual below 2 × 10⁻¹⁵. [Assessment](../archive/study-reviews/2026-11-25-single-nanog-pulse/assessment.json) · [Neighbor and independent solver audit](../archive/study-reviews/2026-11-25-single-nanog-pulse/trajectory_audit.json) · [Data manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/single-nanog-pulse-v1/run.json)

The result demonstrates a durable change of marker state in a nondividing simulated cell surrounded by responsive cells. All cells continued to interact through one well-mixed ligand pool. Independence from that pool, daughter inheritance and embryonic lineage commitment remain open.
