# Third review of Codex's studies, 23 November 2026

Claude session, 23 November 2026, 17:58–18:10. Read-only: no Codex file was edited and no registered study was launched. All
checks here are post hoc, with outcomes known. Follows `2026-11-23-claude-codex-forecast-review.md`. It covers the fifteen studies from
11:20 to 18:02: two ERK-reading studies in simulation, then thirteen using real data (Simon et al. 2020 ERK reporter movies; the
NG-2/5/7 dual-reporter movies; fixed Saiz littermates), three of them with a circuit comparison.

Scripts: `archive/study-reviews/2026-11-23-claude-check-of-codex-real-data/`.

## Verdict

**The arithmetic reproduces almost everywhere, and moving to real embryo data is the right step. Several headlines say more than the
measurements support.** The three that matter most:
1. *Formation:* the circuit's 14 "settled" cells never became single-positive. At 12 h, 12 of 14 are still in the model's own
   double-positive band, the other 2 are outside every band, and none is NANOG-high or GATA6-high.
2. *Sustained ERK:* the comparison frame, minute 0, is the worst single frame of the 24. About half the reported advantage is that choice.
3. *ERK reading:* a better gain estimate without any ERK reading beats the ERK-reading forecast on the same 360 new histories.

## What I verified

| Check | Result |
|---|---|
| Tests for these studies | 58 pass (excluding the 18:00 study) |
| ERK-reading and replication pins | unchanged |
| Reserved data | NG-1, NG-3 and NG-6 not read; loaders accept development recordings only |
| ERK replication, 360 histories, four arms | confusion counts and early error exact for all three arms I reran |
| Simon cohort, starting ordering | 280 cells, 22 embryos, 65.8% exact |
| Reversal persistence | 130 and 57 pairs, 40.3%, 16.9% exact |
| Reversal depth | 11 embryos, 6.86, 8.46, -1.60 exact |
| Sustained ERK | all AUCs I recomputed exact |
| Circuit ordering | 123 pairs, 110 already separated, 100% exact |
| Circuit duration | -0.109, -0.022, +0.015 and AUCs exact (using Codex's fit) |
| Double-positive formation | 10/11/10 founders, 2 and 0 of 31; circuit 6 and 8 of 42 exact |
| Sister order | 7/77 and 112/840, 8.94% against 14.27% exact |
| Neighbor, sustained neighbor | 42/77 and +0.2525; 22/49 and -0.0099 exact |
| ICM entry and fixed embryos | 14/65 under raw cutoffs; 34/71 double-positive exact |
| Reporter precision | not exact: 5.6% and 90.2% (15 embryos, 96 tracks) against 5.86% and 91.2% (12 embryos, 97 tracks); my cohort differs |

Not recomputed: rank-endpoint log losses and its p = 0.008, the distance matching, the daughter tables, shuffle p-values, most intervals,
the ERK-reading study (its 360-history replication was), Codex's movie log losses beyond using its own fit function.
Movie loading is my own code, but uses Codex's saved or upstream raw values. The circuit checks use the same replay files.

## Findings

### 1. Double-positive formation: the circuit events are not identities
Both sources use each unit's own quartiles at entry. At model age 10 the circuit cells are nearly uniform, so a small drift crosses
a quartile. Fractions of maximum (GATA6, NANOG) of the eight "GATA6-only" cells end at 0.45–0.56 and 0.59–0.74; the six "NANOG-only" cells
end at 0.21–0.42 and 0.78–1.00. Every one of the 42 founders starts in the coexpressing band; 40 end there and 2 end outside any band. Of all
384 cells, the NANOG-high band grows from 36 to 63 and the GATA6-high band stays at 0.
- "The fixed circuit can generate both sustained marker profiles from observed coexpression" is therefore true only of the relative
  readout. It is not evidence of two identities forming.
- In the movies the same rule marks background as positive. In NG-2 the entry GATA6 median (128) is at the annotated epiblast level
  (130) and far below primitive endoderm (154). None of the ten NG-2 "double-positive" founders passes the GATA6 cutoff (141.9) that
  Codex fitted later that day. In NG-5/7 the raw cutoffs admit 14 of 65 entry nuclei, 6 of them with exclusively ICM descendants.
- The GATA6-only contrast (0/31 against 8/42) therefore compares two drifts in relative markers. Adding reading noise of 0.3 entry IQR, about
  the size of the jitter in NG-5 (0.35) and NG-7 (0.28), cuts the circuit's GATA6 rate from 19% to 12%.
- Codex states that the thresholds are relative and that clock and marker mapping are uncalibrated. It does not report the model's own bands.

### 2. Sustained ERK: real but smaller, and not shown to be duration
- Minute 0 has the lowest AUC of all 24 frames (0.620; mean of frames 5 to 60 is 0.685). Minute 60 (0.663) is also below average.
- Duration against the average single frame gains **0.020 nats** (0.004 to 0.038), against +0.041 reported against minute 0; 6 of 13 frames have
  an interval above zero. Against frames 5–60 only, the gain is 0.019.
- **The time-averaged rank does as well:** AUC 0.698, loss 0.618, against 0.719 and 0.609 for duration. The gain of duration over the average
  is 0.009 (-0.002 to 0.021), so it is uncertain. The protocol promised to report the average-rank forecast. The write-up gives the longest run
  but not the average. Nothing here says that sustained activity, rather than averaging out reading noise, is what matters: averaging two
  random frames already gives 0.692, thirteen give 0.699.
- **The effect sits in the later stage.** In the 8 embryos at 64–128 cells, duration against minute 0 is +0.080 and against minute 60 +0.078. In the 14 embryos
  at 32–64 cells it is +0.019 (interval spans zero) and +0.003. Stage values are in the saved summary, not the text.
- The endpoint AUC of a frame late in the movie (minute 115) is 0.70, so ERK at the end predicts as well as early ERK. That is what one
  expects if markers are already set. Codex says the timing is unresolved; the title "improved prediction of later GATA6 staining" hides it.
- A wide reading of "held-out" is not warranted: the same 22 embryos served six analyses, in sequence, each chosen after the last.

### 3. Circuit against movies: ordering is forced; duration sign depends on noise
- **100% ordering follows from the circuit.** At age 50 NANOG-high cells have ERK at most 0.147 and GATA6-high cells at least 0.358. The classes do not overlap,
  with a median log gap of 2.06. Codex notes 110 of 123 pairs were already separated, but does not say the two ERK ranges are disjoint.
- Independent 8% reading noise changes nothing: still 100%. It takes a log SD of about 2 to bring the circuit near 76% and more to reach 66%. So the gap
  is real in strength, but the reporter's reading-to-reading noise does not explain it. Cell-to-cell spread within a class, absent from the model, could. In the movies the
  within-class SD of an hour's mean log ratio (0.19) exceeds the class gap (0.15).
- **"The fixed circuit misses the movies' advantage" needs its assumption in the title.** The sign is a property of a noise-free rank. With
  6% frame noise the gain is -0.016; with 20% it is +0.085. Matching the movies' jitter-to-gap ratio (0.50) and cell-spread-to-gap ratio (1.24)
  gives early AUC 0.67, duration 0.68 and gain +0.004 (movies 0.62, 0.72, +0.041). That setting attributes all within-class spread to
  reporter bias and is not the only reading. The safe statement: a noise-free circuit separates classes too strongly; whether it
  can show a duration advantage has not been tested.
- Persistent reversals (40.3% of initially reversed pairs): circuit-ordered pairs persist 78.2% of the time under the same rule. Reversed pairs
  persist more than the class-shuffle null (17.8%) but that null also breaks stable cell bias, so it does not separate signalling from
  reporter offset. Codex says this.

### 4. ERK reading: the benefit comes from a weak competitor
Codex's replication is the best-controlled study here, and its 80.6% is correct. But the marker-only comparator still uses the unbounded gain
inversion. My bound (0.78–1.28) and 10%-spread prior were fixed in the 11:35 review, before these 360 histories were scored, so this is an
out-of-sample test of them. Same noisy readings, integrator and 16-unit rule:

| Gain information | Detected | False positives | Early ligand error |
|---|---:|---:|---:|
| Markers only, unbounded (Codex) | 96.3% | 26.7% | 3.52% |
| **Markers only, bounded** | **91.7%** (89.0–94.1) | **5.7%** (4.6–6.9) | **1.73%** |
| **Markers only, prior** | **93.8%** (90.8–96.4) | **4.6%** (3.5–5.7) | **1.36%** |
| Markers + own ERK reading (Codex) | 80.6% (77.9–83.3) | 8.8% (7.7–9.9) | 1.87% |
| Markers + ERK, bounded | 80.5% | 8.8% | 1.87% |
| Exact gains | 95.6% | 3.9% | 0.48% |
| All gains 1 | 14.6% | 3.1% | 4.09% |

At 2% marker and ligand error the added ERK reading is worse than the prior alone on every measure. The right next arm is the posterior combining
both. The prior uses the true generating spread and the fixed noise level, so its error is a best case.

### 5. Sister and neighbor studies: adequate nulls, small power
- Sister divergence: opposing orderings are rarer in sisters, but so are orderings of any kind. Same-daughter-higher-in-both-markers runs are 39.5% in sisters and
  53.5% in controls. Sisters are simply more alike, so the opposing fraction among sustained orderings is about the same (18% and 21%). A statement about opposing
  identity needs that denominator.
- At birth the sisters' NANOG and GATA6 differences correlate at 0.75–0.93 (falling to -0.09, 0.53, 0.23 by hour 8), which points to a shared
  brightness effect (nuclear size, depth, segmentation). Histone fluorescence is in the same files and was not used.
- The neighbor null: a family bootstrap gives +0.25 IQR (-0.05 to 0.57), and the hourly slope -0.01 (-0.16 to 0.14). It excludes strong
  effects only. The sister difference in change has SD 1.3 IQR.
- Three embryos throughout. Codex says so each time.

## Process

- **Good:** protocols precede runs; constraints on reserved movies respected; audits re-derive from upstream tables; null results reported; limitations
  stated. The post-run edits I checked were bug fixes (a duplicated track, a convergence check, bootstrap draws, the movie-end label) with no outcome choice.
- **From 11:49 on there are no registration pins or launch records.** Protocols are text files; file times are the evidence. Hashes are stored with results.
- **A completed study's runner changed.** `sustained_erk_gata6.py` was edited at 17:59 for the circuit study. Its hash on disk no longer matches the one in that
  study's `summary.json`; I found no archived copy of the original. Codex's audit reports the shared scorer reproduces the archived forecasts.
- Fifteen studies in under seven hours, each chosen after the last, on 22 and 3 embryos. Read p-values and intervals as descriptive.

## Suggested next step

Use a calibrated readout before more circuit–movie comparisons. (a) Score the circuit with its own bands, and the movies with a background-referenced cutoff,
on the same statistic; (b) give the ERK reading a noise and cell-bias model fixed from the MEK-inhibitor cells; (c) make the
averaged rank, not minute 0, the single comparator. For the forecast line, test the prior-plus-ERK posterior against the prior alone.
