# Saved trajectories against the old pressure law's ripening threshold

Claude session, 5 December 2026, about 19:20 EST, at the user's request ("Yes, run it"). This is a read-only analysis of saved outputs from histories 1311–1315. I ran no new simulation and edited no one's files.

- **Script:** `reviews/2026-12-05-claude-saved-trajectory-ripening.py`
- **Output:** `reviews/2026-12-05-claude-saved-trajectory-ripening.log` and `.json`

**A correction first.** In my [threshold correction note](2026-12-05-claude-ripening-threshold-correction.md) I had the stability orientation of this law reversed. I have now marked those statements as wrong in that note and in the [continuous-wetness review](2026-12-05-claude-continuous-wetness-review.md). The right orientation:

- **The law:** p(v) = 0.25 + 1.5v + A[(v+F)^{−1/3} − F^{−1/3}], so dp/dv = 1.5 − (A/3)(v+F)^{−4/3}.
- **Below v\*:** the slope is **negative**. A larger pocket has lower pressure, so ripening is favourable.
- **Above v\*:** the slope is **positive**. The 1.5v term stabilizes the pocket.
- **Thresholds:**
  - Working law, with the identity factor ρ between −1 and 1: v\* = 0.21–0.30 raw units, about 0.56–0.81 pL.
  - Merger-study law, which has no ρ term: v\* = 0.256.
  - 4× curvature: v\* = 0.64–0.90.
- **The rule that follows:** N equal connected pockets holding total water W form a stable state exactly when W/N > v\*. This reproduces the synthetic study's thresholds of 9.16 for two survivors and 5.43 for three.

## Data used

- **`zygote-closed-loop` branches:** histories 1314 and 1315, nominal law, eleven arms. Snapshots every 0.5 units from t=18 to t=36 give total water W, the leading share and the wet-pocket count. They also record wet-pocket mergers (`new_wet_pairs`).
- **`live-curvature-cavity` branches:** history 1314, 4× curvature, two clocks.
- **`zygote-cavity-merger` histories 1311–1313:** the merger law, endpoint at t=120.
- **Dry-scaffold cell-contact matrices** for 1314 and 1315, t=18–36. These are from the dry run, not the wet arms.

The leader's volume is L = share × W. Saved snapshots do not keep the volume of every pocket, so the other pockets appear only through their mean, (W − L)/(N − 1).

## Results at the last saved time

| Runs | Wet pockets | Leader L (raw units) | L relative to v\* | W/N | Equal-split state stable? | Merger events after t=18 |
|---|---:|---:|---|---:|---|---:|
| 1314, nominal, 7 arms | 9–14 | 0.22–0.38 | 0.7–1.8× | 0.06–0.10 | No | 0–1 |
| 1315, nominal, 5 arms | 4–14 | 0.24–0.53 | 0.8–2.6× | 0.06–0.21 | No in 4; borderline in one (0.212 against 0.208) | 0 |
| 1314, 4× curvature, 2 clocks | 4 | 0.34–0.41 | 0.4–0.6× | 0.23–0.25 | No | 1–3 |
| 1311–1313, merger law, core demand, t=120 | 3 groups | 0.37–0.39 | 1.44–1.54× | 0.288 | **Yes** (0.288 > 0.256) | — |

Contact turnover in the dry scaffold, t=18–36:

| | 1314 | 1315 |
|---|---:|---:|
| New cell–cell contacts | 8 | 6 |
| Lost contacts | 9 | 15 |
| New links between two contacts that both already existed | 32 | 26 |

## What this shows

1. **In the nominal 1314 and 1315 runs, the leftover pockets survive despite the pressure law, not because of it.**
   - Nine to fourteen wet pockets remain, at an average of about 0.06 raw units each. That is far below v\*, on the ripening-favourable branch.
   - Each of them is at higher pressure than the leader. With my numbers, a 0.046 pocket sits about 0.42 model units (about 21 Pa) above a leader at v\*.
   - So the law favours draining them into the leader.
   - That they persist means they are not hydraulically linked to the leader, their links conduct too little, or pumping refills them faster than they drain. The saved snapshots can't tell these apart.
   - Only zero to three wet-pocket mergers happen after t=18 in any run.
2. **The leaders mostly sit near or above v\*.** In 1314 they cluster at 0.22–0.25, the bottom of the v\* bracket. In 1315 they reach 0.43–0.53. Being past v\* doesn't stop a leader taking water from much smaller pockets, which are still at higher pressure. It only matters against competitors of comparable size.
3. **In the merger histories 1311–1313, the law itself holds three pockets apart.**
   - Each ends with three separate groups. W/N = 0.288 is above v\* = 0.256, so the three-way split is a stable state of the law.
   - Even with full connectivity, this law at this water level permits three pockets.
   - **So "the bottleneck is connectivity," which I wrote earlier, is right for 1314 and 1315 but not for 1311–1313.**
4. **The 4× runs are the reverse case.** v\* is high, so every survivor is on the ripening-favourable branch and the equal split is unstable. Their failure, four pockets with the leader at 34–45%, is connectivity. That matches the live-curvature assessment, where no wet-to-wet path ran longer than one edge.
5. **Rearrangement does create new links, but rarely between wet pockets.**
   - In the dry scaffold, 26–32 new links formed over 18 time units between contacts that already existed, about 1.5–1.8 per unit among roughly 300 contacts.
   - In the live runs, wet pockets merged only zero to three times.
   - I did not determine how many of the geometric links joined two wet pockets. The saved snapshots don't record wetness for every contact.

## What it implies for the extension test

- **Running past t=36 at nominal curvature might absorb more of 1314's small pockets into the leader,** since the law favours it and links keep appearing. That is the most a longer run can show.
- **It cannot by itself produce one cavity at physical tension:**
  - Two survivors would be unstable only if v\* > W/2 ≈ 0.43.
  - That needs A ≈ 1.55, about 1.9× the nominal value.
  - The top of the physical tension bracket (0.8 mN/m) gives A = 1.52 and v\* = 0.42, just short.
  - So at the simulated water level, the old law allows two pockets at the top of the bracket and three at the working tension, however well they connect.
- **Dominance under this law needs one of three things:**
  - less total water while selection runs, as the synthetic envelope studies found;
  - weaker compliance (a smaller 1.5v term);
  - the new continuous law, which has no stabilizing branch.
- **The cheapest decisive test is therefore the law comparison** I suggested in the continuous-wetness review: one history from the zygote, old law against new law, nothing else changed. A water-budget arm would add to it. The extension past t=36 would mostly confirm point 1.

## Limits

- Leader volume comes from share × total water. I have no per-pocket volumes for the other survivors, only their mean.
- ρ for each leader isn't extracted. I used the full bracket of ρ from −1 to 1.
- The contact turnover is from the dry scaffold, not the wet arms. Fluid loads may change it.
- The merger histories use a group pressure on merged totals and core-demand forcing. Their stable three-way split is specific to that setup.
- One 1315 run (full, dt 0.25) is within 2% of the stability boundary, so its classification is fragile.
