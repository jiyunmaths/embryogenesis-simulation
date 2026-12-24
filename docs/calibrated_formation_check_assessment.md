# calibrated-formation-check-v1: assessment

Run 24 November 2026, 18:48:54–18:49:29 (35 s; one process, nice 19, no GPU). Protocol: `docs/calibrated_formation_check_protocol.json`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/calibrated-formation-check-v1/`; score, comparison and
post hoc logs in `calibrated-formation-check-v1-logs/`. Scored with the pinned scorer. One run. **Not blind**: Codex ran the same design at
18:37. This session had not opened those outputs until the scorer had run.

**Who launched it.** The user approved the run in this session ("Yes, run it"). A Codex process started the exact registered command
seconds before my launch, which then found the output folder and did nothing. I scored Codex's launch of my runner and did not
run it again. The result's protocol hash equals the registered one, and all 27 pins matched during and after the run.

## Verdict: qualified (14 of 14 checks)

| Item | Nominal result | Limit | Nominal | Robust | Forecast (nominal / robust) |
|---|---:|---:|---|---|---|
| F1: entry s below the circuit | 0.98 | 1.08 | holds | fails (6 of 9) | 0.70 / 0.25 |
| F2: movement above the circuit | 0.60 | 0.27 | holds | **holds (9 of 9)** | 0.80 / 0.50 |
| F3: total exit above | 0.41 | 0.31 | holds | fails (8 of 9) | 0.40 / 0.20 |
| F4: exit toward G above | 0.16 | 0.18 | fails | fails | 0.30 / 0.12 |
| F5: both lineages in each embryo | NG-5 has none toward G | – | fails | – | 0.30 |
| All checks | 14/14 | – | pass | – | 0.90 |

Brier 0.105 over ten entries. F2 is the only robust item. **Fixed reading:** F1 depends on reporter gain; F3 is calibration-dependent;
F4 shows no detectable excess. F2 is robust and F3 holds nominally but not robustly. The protocol has no line for exactly that pair: the
scorer, written before the run, applies "calibration-dependent; no reading" to F2 and F3 together, and I keep it. The plain fact is that
movement exceeds the circuit at all nine gain settings, and nothing registered licenses a claim about resolved identity.

## Comparison with Codex's run (reported, not scored)

All 162 shared statistics are equal (largest difference 1e-16). Every item has the same nominal and robust verdict, and fixed
limits would not change any of mine. The rule differences (noise scaled with gain, minimum 3 unresolved) changed no verdict. F3 passes 8 of 9
settings here and 7 of 9 in Codex's results file.

## What the numbers mean (post hoc from here)

Scripts: `archive/study-launches/2026-11-24-calibrated-formation-check/posthoc_checks.py` and `posthoc_both_high.py`.

1. **The contrast axis counts cells with both markers high as exits.** Of the 7.0 founders' weight that exits in the two test embryos,
   3.0 have the other marker at or below 0.4 and 1.5 have it at or above 0.6. In NG-5, 0.5 of 2.0. NG-2 is clean (2.0 of 2.0).
   Exit here is a difference of two rising signals, not a resolved profile.
2. **Cells end brighter than NG-2's "resolved" level in both channels.** Mean s at 14–16 h is 1.87 in NG-5 and 1.80 in NG-7, against 1 for a
   resolved cell and 1.2 for the circuit. In NG-5, 77% of weight ends with both markers at 0.6 or more (entry 0%), and in NG-7 33% (entry 11%);
   both markers rise (NANOG +0.56 and +0.48, GATA6 +0.36 and +0.31 anchor units). Either coexpression increases over this window, or NG-2's
   anchors are not the resolved levels of these embryos. NG-2 itself ends with s = 0.81. The data cannot separate these, so the scale's key assumption
   (one set of anchors for every embryo) is not supported.
3. **NG-7 drives F2.** Movement is 0.84 in NG-7 and 0.36 in NG-5. Against a one-preparation circuit interval (up to 0.30), NG-5 exceeds it at nominal
   gain and at every gain setting except NANOG × 0.8 (0.26–0.28). NG-7 exceeds it everywhere (0.67–1.05). Dropping any one founder leaves
   0.32–0.38 and 0.78–0.90.
4. **The clock matters.** At 0.5 h the circuit's movement limit is 0.50; the movies' nominal 0.60 exceeds it, the lowest gain setting (0.48) does not. The robust claim is for the assumed 2.3 h only.
5. **Common drift does not explain it.** Movement after removing each embryo's mean change is 0.30 (NG-5) and 0.80 (NG-7), against a circuit limit of 0.25.
6. **All usable nuclei** give smaller movement (0.30, 0.44) and exit (0.09, 0.29), so the ICM selection matters.

## Limits

Two embryos, 20 founders, retrospective ICM selection, linear reporter, no division in the circuit, no match between the circuit's starting stage and the
embryo's. Brier and items concern this scale only. Nothing here passes or fails the circuit.

## What this changes

- **Formation evidence:** the earlier "14 settled circuit cells" remain a self-normalised artefact. The replacement test gives a robust
  excess of reporter movement in these two embryos at the assumed clock, and no robust evidence of resolved identities.
- **The scale needs an independent check before more comparison.** The next measurement is which reporter levels are resolved in each
  embryo separately, not NG-2's.
- **The contrast axis is unsuitable for exits** unless the other marker is also required to be low. Any successor must score both.
