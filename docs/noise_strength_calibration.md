# Noise strength: a literature calibration of Omega, gain spread and the clock

Claude session, 25 November 2026. Desk work: no simulation, no registration, nothing scored. Calculation: `archive/study-launches/2026-11-25-noise-calibration/omega_cal.py`. Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies.

## Answer

| Quantity | Model now | Literature-based range | Reading |
|---|---|---|---|
| Omega (intrinsic noise) | 25, 100, 400; 100 is the project default | **about 4 to 86** (median 19) matched on variance; 1 to 26 matched on slow fluctuations | Omega 400 is outside every estimate. Omega 100 is just above the top end. **Omega 25 to 50 is the best-supported level.** |
| Gain spread (ERK sensitivity CV, fixed for life) | 0, 0.05, 0.10, 0.20 | **about 0.15 to 0.30**, indirect | The grid's top two values are the plausible ones. |
| Clock (one unit = protein lifetime) | 2.3 h NANOG half-life → 3.3 h per unit | NANOG 1 to 3 h; 2.1 ± 0.75 h in single cells | Supported for NANOG. **No GATA6 half-life found**, so equal G and N decay is an assumption. |

Combined with the earlier floor from within-class spread (Omega ≥ 18 to 43; `noise_gain_map_protocol_DRAFT.md`), the window is **about 18 to 86**. At that window and a gain CV of 0.15 to 0.30, CV·√Omega is 0.6 to 2.8. noise-gain-map put the mixed regime at 0.5 to 1, so calibrated values are **mixed to gain-leaning**, not chance-dominated.

## What the model's Omega is

The noise term is a chemical Langevin law on the protein only: production p and loss d add variance (p + d)·dt/Omega. With loss rate 1 and no feedback, a gene held at level x has stationary CV² = 1/(Omega·x). NANOG-high is about 1.5 to 1.7 (bound 1.856), so Omega 25, 100, 400 give open-loop CV 0.16, 0.08, 0.04.

Taken literally, Omega would be molecules per unit level. That gives NANOG-high about 170 proteins at Omega 100. Real transcription-factor proteins number in the thousands or more. That literal reading would make noise negligible. It is the wrong reading: almost all protein noise comes from bursty mRNA, which the model doesn't have. So Omega has to be read as an **effective** size, the one that reproduces the protein noise that the mRNA bursts cause.

## The calculation

For a two-stage gene, open-loop intrinsic protein noise is approximately CV² ≈ (F/m)·γp/(γp + γm). Here m is the mean mRNA count, F is the intrinsic mRNA Fano factor, and γp and γm are the protein and mRNA loss rates. The protein term 1/p is negligible. Setting this equal to 1/(Omega·x):

  Omega_eff = m / (F · x · f),  f = γp/(γp + γm)

| Input | Value | Source |
|---|---|---|
| Nanog mRNA per cell | 133 mean (serum/LIF, parental line); higher in 2i | Ochiai 2014, smFISH |
| Range tried | 100 to 400 | 100–400 is a literature range quoted by a 2024 modelling paper (see Sources), not checked at its primary source; 250 is that paper's assumption |
| Burst size b | 3.5 (serum), 6.7 (2i) → F ≥ 1 + b = 4.5 to 7.7 | Ochiai 2014, live MS2 imaging |
| Allele-level Fano | 40 to 50, about 45% intrinsic → F up to about 20 | Ochiai 2014, allele-specific smFISH |
| mRNA half-life | 4.7 h (parental; 3.3 h tagged) | Ochiai 2014, degradation rate 0.00245 per min |
| Protein half-life | 2.1 h (1 to 3 h in bulk) | Nanog-GFP single cells; GSK-3 study |
| f | 0.69 | from the two half-lives |

Across m 100 to 400, F 4.5 to 20 and x 1.5 to 1.7, **Omega_eff is 4.3 to 85.7, median 19.1**. The top end needs every favourable input at once: 400 mRNAs per cell, bursts as the only intrinsic noise, and the high NANOG level.

**Slow fluctuations are stronger than the variance match implies.** Nanog mRNA outlives its protein (4.7 h against 2.1 h), so the real noise is coloured with a correlation time of about 2.2 model units (the mRNA lifetime in protein lifetimes; corrected from "1.4", which was the half-life), while the model's noise is white. Matching the power at low frequency instead gives Omega_eff = m·(γm/γp)/(F·x), which is **1.3 to 26 (median 5.9)**. That is the relevant match for slow processes, such as the 26- to 28-unit unstable stretch in noisy-pulse-v1 or slow escapes near a fold.

## Gain spread

The model's gain is a per-cell ERK sensitivity, fixed for life. No measurement of per-cell FGF→ERK sensitivity in ICM cells was found. Simon et al. and Pokrass et al. (2020, ERK-KTR embryos) report qualitatively that ICM cells vary in ERK duration and magnitude. Two indirect anchors:
- Endogenous proteins in human cells vary between cells with CV 0.15 to 0.30, and the level persists for more than two generations (over 40 h) for many proteins (Sigal 2006). That is longer than the specification window, so "fixed for life" is reasonable.
- Nanog's extrinsic share (about 55%) in 2i implies an extrinsic CV of about 0.3. That figure also includes differences in regulatory state, so it is an upper value.

If ERK sensitivity scales with one pathway protein, the gain CV would be about 0.15 to 0.30. Pathway saturation would lower it, and several varying components would raise it.

## Tension with the earlier floor

The earlier floor compared the circuit's output spread within double-positive cells with the observed log SD (0.41 GATA6, 0.73 NANOG, measurement noise included). Lower Omega gives more spread than observed, so Omega ≥ 43, or ≥ 18 at the reference-ligand state. Taking out measurement and extrinsic noise would **raise** that floor. On the variance match the two approaches overlap at 18 to 86. On the low-frequency match the source estimate is at most 26. Then the window is about 18 to 26, or empty if the true floor is higher.

**An empty window would itself be a finding:** the circuit would amplify realistic expression noise into more within-class spread than embryos show. That would point at the circuit's double-positive state being too fragile, not at the noise. This can't be settled with these numbers.

## What it changes for past and next studies (not tested)

- **Omega 100, the project default, is at or above the weakest plausible noise.** Results at Omega 100 are mostly from the weak-noise side of the plausible range. **Omega 400 results** (noise-gain-map, noisy-pulse K5/K9) describe noise weaker than any estimate here.
- **noise-gain-map:** the published circuit formed both lineages in 100% of histories at Omega 25, 50% at 100 and 0% at 400. Calibrated noise puts it between the first two, so noise alone plausibly breaks symmetry in the published circuit.
- **noisy-pulse-v1:** groups re-formed at 100 and 400 already. Stronger noise would only make that easier. The weak low-pulse memory (seen at 100 and 400) may shrink at calibrated noise. That is a forecast, not a result.
- **Next study (lasting fates under noise):** Omega 25 and 50 should be the primary levels, with 100 as the weak-noise reference and 400 dropped. Gain CV should be 0.15 to 0.30. Because the noise is coloured, a model with an explicit mRNA step (or coloured protein noise with a 2.2-unit correlation time) would test whether white noise at matched variance under-states slow effects.

## Limits

- Embryonic stem cells, not ICM cells. **No absolute mRNA counts for Nanog or Gata6 in ICM cells were found.** Allègre 2022 uses relative single-cell qPCR and spot counts that appear only in a figure.
- Nanog only. Gata6 counts, bursting and half-life were not found, so its noise is assumed equal.
- Burst size comes from an MS2-tagged line whose mRNA is less stable and less abundant (77 against 133 per cell). The parental values are used where given.
- The two-stage formula is approximate. Slow promoter states (Nanog's long OFF periods) lengthen the mRNA correlation time, which pushes f towards 1 and Omega_eff lower.
- The gain spread is indirect and not from embryos.
- Secondary or summary sources were used for some values. They are marked below and should be checked in full text before any registration depends on them.

## Sources

- Ochiai et al. 2014, *Sci Rep* 4:7125, Nanog smFISH, MS2 bursting, mRNA decay, allele noise: [PMC4238020](https://pmc.ncbi.nlm.nih.gov/articles/PMC4238020) (Results read verbatim; 2i means and ON/OFF times are only in figures).
- Nanog protein half-life 1–3 h, GSK-3 inhibition study, *PLoS One* 2013: [PMC3618116](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3618116/). Single-cell Nanog-GFP 2.1 ± 0.75 h: from search summary only, primary not identified. **Check before use.**
- Modelling paper quoting 100–400 Nanog mRNA and assuming 250: *PLoS Comput Biol* 2024, [PMC11614244](https://pmc.ncbi.nlm.nih.gov/articles/PMC11614244/). **Secondary.**
- Allègre et al. 2022, *Nat Commun* 13:3550: [PMC9213552](https://pmc.ncbi.nlm.nih.gov/articles/PMC9213552) (relative qPCR, no absolute counts).
- Sigal et al. 2006, *Nature* 444:643: [nature05316](https://www.nature.com/articles/nature05316) (abstract-level values).
- Simon et al. 2020 and Pokrass et al. 2020, *Dev Cell* 55: [PMC7658048](https://pmc.ncbi.nlm.nih.gov/articles/PMC7658048), [PMC7658051](https://pmc.ncbi.nlm.nih.gov/articles/PMC7658051) (qualitative ERK variability).
- Earlier soft floor: `docs/noise_gain_map_protocol_DRAFT.md` (within-double-positive log SD).
