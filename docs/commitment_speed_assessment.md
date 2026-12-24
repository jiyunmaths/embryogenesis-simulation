# commitment-speed-v1: assessment

Run 24 November 2026, 22:34:21–22:46:37 (736 s; 4 workers, nice 19, no GPU). Protocol: `docs/commitment_speed_protocol.json`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-speed-v1/`; score and post hoc logs in `commitment-speed-v1-logs/`. Scored with
the pinned scorer. One run.

**Who launched it.** A Codex process started the exact registered command, with the registered environment, about two minutes before the user's "Yes, run it" was acted on here. I did not
launch a second run. The result carries the registered protocol hash (`875d9bf1…`), and all 37 pins matched during and after the run.

## Verdict: qualified (all gates). No commitment within 24 h

| Item (Kin2 x0.5, noise and gain spread, unless stated) | Result | Line | Holds | Forecast |
|---|---|---|---|---:|
| S1: Dc within 8 h | 15.4 units (51 h) | ≤ 2.4 | no | 0.35 |
| S2: Dc within 24 h | 15.4 units | ≤ 7.2 | no | 0.70 |
| S3: T90 within 24 h | 34.9 units (116 h) | ≤ 7.2 | no | 0.75 |
| S4: both lineages | 24/24 | ≥ 90% | yes | 0.80 |
| S5: both lineages, noise only | 24/24 | ≥ 75% | yes | 0.25 |
| S6: fate follows gain | AUC 0.81 | ≥ 0.90 | no | 0.70 |
| S7: N share 0.25–0.75 | 24/24 | ≥ 75% | yes | 0.35 |
| S8: N before G | 15/24 | ≥ 75% | no | 0.50 |
| S9: memory after revert | 98.2% of 381 cells | ≥ 95% | yes | 0.45 |
| S10: control does not commit fast | never reaches 0.90 | – | yes | 0.90 |
| checks pass | all | – | yes | 0.85 |

Brier 0.298 over 11 entries, worse than answering 0.5 to every entry (0.25). The coarse timestep gives every verdict unchanged. An independent recount of S4–S9 agrees.

**Fixed reading.** The committed-cell time exceeds the 24 h window. Fate does not track gain at the registered level. Noise suffices without pre-set gain to give both lineages.

## Why I was wrong (post hoc from here)

Scripts: `archive/study-launches/2026-11-24-commitment-speed/posthoc_checks.py` and `posthoc_checks2.py`.

1. **The pilot's fast number replicates; its meaning did not.** On the pilot's statistic (time from 77% to 10% coexpressing) the registered run gives D 2.25 and T10 5.0 without noise,
   against the pilot's 1.75 and 4.5. But the cells that leave coexpression do not commit. At t = 7.25, 87% (with noise) and 95% (without) are in the unclassified band: GATA6
   about 1.3 to 1.4, below the 1.76 needed to count as G, and NANOG about 0.2. By t = 15 about half to 70% are coexpressing again, and they then commit at 20–35 units. The draft named this trap ("D can be short for the wrong reason") and scored committed
   cells for that reason, yet I set S2 and S3 from the pilot's T10.
2. **The classes are not the cause.** If unclassified cells are assigned to the marker that exceeds the other two-fold, Kin2 x0.5 reaches 0.90 at 6.5 units, but 0.88 of cells are then "G" and 56% of these end as N. The
   fast event is a population-wide swing toward GATA6 that then partly reverses.
3. **Kin2 x0.5 is no faster than no switch at first.** C reaches 0.5 at 24.0 units, against 23.0 for the noisy control. The control then slows (0.75 at 51, never 0.90); the switch finishes the job. The control with noise and gain
   spread commits 82% of cells by t = 300 without any switch. The draft's "none: never" had no intrinsic noise.
4. **The 0.90 line is sensitive in some arms.** In candidate 1 (variation b) C reaches 0.80 at 10, then lies between 0.84 and 0.92 from 15 to 60 as noise knocks cells out of the class bounds. The Dc bootstrap interval over histories is 8 to 34 units. Its
   T90 of 33 (abrupt) against 12.9 (ramp) is this effect. Kin2 x0.5 is not like this (Dc interval 14–17).
5. **No arm meets the 24 h line for T90.** The fastest is candidate 1 without noise (11.0 units, 37 h); it is also the only arm with Dc below 7.2 (5.75). With noise and gain spread the fastest is the candidate 1 ramp (12.9 units, 43 h), then vsn1 x2 (16.3 units, 54 h). 24 h would need a NANOG half-life of about 0.5 h for
   Kin2 x0.5, 1.0 h for vsn1 x2, and 1.3 to 1.5 h for candidate 1 at best. None used a faster time unit.
6. **Commitment is often changed.** In candidate 1, 30% of cells end in a lineage other than the one they first committed to: only 48% of first-N cells stay N, and all first-G cells stay G. In Kin2 x0.5 it is 5.5%. Order of appearance is therefore
   not a fate order (S8).
7. **Memory is arm-specific.** S9 concerns Kin2 x0.5. For candidate 1, returning the published kinetics at t = 60 turns 143 of 247 G cells into N, so about 59% of committed cells keep their class. Its fates belong to the changed kinetics.
8. **Gain still matters under noise, but less.** AUC is 1.00 in every arm without noise, 0.98 in the control with noise, 0.95 (vsn1 x2), 0.94 (Kin2 x0.7), 0.83 (candidate 1) and 0.81 (Kin2 x0.5). S6's failure shows that noise partly overrides the gain cue, not that the cue is absent.
9. **S5 and the pilot differ in kind.** The pilot's 0 of 8 used a one-time 5% spread. Continuous noise gives 24 of 24. Without the switch, noise alone gives both lineages in 46% (variation a) of histories, so the switch adds
   to symmetry breaking under identical gains, but the published circuit plus noise already breaks symmetry part of the time.
10. **Ramp.** Kin2 x0.5 with a 5-unit ramp never reaches 0.90: 16% of cells remain unclassified at t = 300, against none after an abrupt switch. Its result depends on how the change is made.

## What this changes

- **Commitment is slow in this circuit even after removing the coexpressing state.** Of the five kinetic settings tested, none reaches 90% committed cells within 24 h at a 2.3 h half-life. Loss of coexpression and commitment are different
  events, and earlier D values measure the first.
- **Noise, not pre-set gain, is sufficient for both lineages after the switch.** That weakens the claim that the two-lineage result is only a readout of gain. Gain still biases which cell takes which fate.
- **The Kin2 x0.5 hypothesis is not supported as a speed mechanism.** The registered S2+S4 reading does not apply. It does form lasting, balanced lineages (S4, S7, S9).
- **Timing under a faster unit is untested.** Reaching 24 h would require a time-unit change of two to five times, or a different mechanism. No unit change was fitted to any outcome here.

## Limits

One circuit, one start state, 16 cells, no division or geometry. The hours conversion assumes kdg = kdn is a protein loss rate and takes 2.3 h from NANOG. Arms share noise streams, so histories are not independent across arms. Candidate 1 was selected for speed.
Nothing here identifies a molecule or tests an embryo.
