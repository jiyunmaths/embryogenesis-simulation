# How long does committed fate persist after FGF/ERK block? Literature check

18 Dec 2026, evening. Desk work: four web searches and three papers read through subagents (each read most of the text; figures and supplements were not read at first). Later the same evening I read Saiz's Supplementary Table 1 and measured Fig 2d (section "Supplement and Fig 2d" below). Nothing run beyond replays. Question: does the literature supply an independent value for the memory fade (about 16 h in the model's late-MEK fit, `2026-12-18-claude-memory-reversibility/result.md`)?

## Bottom line
1. **No source measures the persistence of committed fate in hours.** The windows are given in stage (cell number, embryonic day), not as a decay time after block.
2. **The stage pattern says plasticity ends with development, not with time since block.** A constant leak is the wrong kind of law.
3. **The late-MEK response in the embryo most likely comes from cells that are still plastic progenitors, not from reversal of committed cells.** The model's response to late block, and what a fade would do at 128 cells, is checked below.
4. **The fade is therefore not supported as a measured quantity.** It stays unadopted under the freeze.

## What the papers say
- **Saiz et al. 2016** ([Nat Commun 7:13463](https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222/)). ICM progenitors commit at different times between about 32 and 100–120 cells. The text calls specification unidirectional and says FGF modulation alters only the fate of double-positive progenitors, not committed EPI or PrE cells; this is an interpretation (marker patterns persisted), not a direct test. At 90–120 cells (about E3.75) double-positive cells are below 25% of the ICM, and at over 120 cells about 0–5%. Treatment from 64–90 and 90–120 cells still changes composition, "even more pronounced" at 90–120; treatment from 120–150 cells leaves embryos looking like controls, except that NANOG stayed high with MEK/FGFR inhibition. Releasing MEK inhibition after 30 h from the 8-cell stage regenerated PrE; releasing FGF4 did not regenerate EPI. Exposure hours for the late regimes and the late-stage fractions are in Supplementary Table 1 and Fig 2d, which I read afterwards (below).
- **Bessonnard et al. 2017** ([Sci Rep 7:12285](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/)). ICM cells are sensitive to FGF/ERK inhibition mainly between E3.25 and E3.75; 4 h applied late in that window (E3.5–3.75) is enough to make almost all inner cells NANOG-only, while 2 to 6 h from E3.25 has little effect and 8 h gives uniform epiblast. After E3.75 the effect is smaller: NANOG-positive cells rise from 46% to 77% over E3.75–E4.5, against 48% to 100% over E3.25–E3.75. Their legend says PrE progenitors still respond to inhibition after E3.75 while response to added FGF4 is lost. No washout or marker-loss time course was found in the text read.
- **Wigger et al. 2017** ([Sci Rep 7:15136](https://pmc.ncbi.nlm.nih.gov/articles/PMC5680175/)). Isolated ICMs: plasticity of PE/EPI precursors persists to about E4.5 but is much reduced. In isolated E4.5 ICMs 17 of 163 Pdgfra-positive cells (10%) converted to EPI and 43 (26%) died; at E3.5, 7 of 115 lost Pdgfra. Their discussion, citing Grabarek et al., puts the last switching at under 120 cells and complete commitment between 120 and 170 cells (second-hand). Reversibility after inhibitor removal is cited from another paper, not tested.
- **Grabarek et al. 2012** ([Development 139:129](https://pmc.ncbi.nlm.nih.gov/articles/PMC3231774)), from the search summary only: PrE precursors are more plastic than EPI precursors, with plasticity tracking Oct4 exclusion from PrE.

## What it means for the model's fade
1. **Stage, not time since block.** The embryo is plastic at 90–120 cells, nearly committed by 120–150, with committed cells unaffected thereafter. A constant fade acts equally at any stage. A replay of block from 128 cells (the R6 start) to t = 33.875 (`2026-12-18-claude-memory-reversibility/r6-output.txt`) shows the frozen law losing 0 of 89 PrE families, fade 10 losing 10 (11%; PrE share −4.5 points), fade 6 losing 22 (25%; −10.5). The embryo's R6 litters (EPI +24 and −5.7 points) are too noisy to separate these. (After reading Fig 2d below, I withdraw the "mild strike against a constant fade": the pooled embryos lose about 11 PrE points at R6, nearer fade 6 than the frozen law's 0, but that is the regime the authors call indistinguishable from controls, so the data support neither.)
2. **The late-MEK response probably comes from progenitors.** At 90–120 cells the embryo still has up to 25% double-positive cells; the model has about 4% unresolved ICM cells at t 22 (histories 1501–1505: 2/36, 0/30, 1/34, 1/32, 4/30). That is only an upper bound on the embryo side, so the comparison cannot be pressed, but it fits finding 5 of the reversibility test: the embryo's lost PrE cells partly end up neither marker-high, while the model's go to EPI.
3. **So the likely missing piece is a progenitor pool and stage-dependent commitment, not a leak.** That brings the late-block gap back to gap 1 (too-decisive fate switch) rather than to a new memory parameter.

## Supplement and Fig 2d (read later the same evening)
The fetch agents got only a placeholder from PMC and 403 from the publisher mirrors, so I opened the supplement PDF in the built-in browser and read the page images; nothing was saved to disk. Files: `2026-12-18-claude-saiz-supplement/` (`bars-raw.json`, `table.py`, `table-output.txt`).

**Supplementary Table 1 (read exactly).** Every regime is fixed at 120–170 cells. Start stage → treatment: 8-cell → 48 h (R1); 8-cell → 24 h + 24 h control (R8); 8-cell → 30 h + 18 h control (R9); 32–64 cells → 30 h (R5); 64–90 cells → 24 h (R3); 90–120 cells → 20 h (R4); 120–150 cells → 15 h (R6). A footnote says the real lengths varied because regimes were assigned afterwards. The model's late-MEK windows (R4 t 21.5 → 34, R6 t 24.5 → 33.875, at 1.6 h per unit) are 20.0 h and 15.0 h, so they match the paper's hours exactly.

**Fig 2d, MEKi minus control (points of the ICM; pixel read of the published JPEG, about ±1.5 points because 1 pixel is 1.2 points).**

| Regime | ΔPRE | ΔEPI | ΔDN | ΔDP | control PRE / EPI / DN |
| --- | --- | --- | --- | --- | --- |
| R3 (64–90 cells, 24 h) | −28.2 | +41.7 | −17.3 | +3.8 | 46 / 35 / 19 |
| R4 (90–120, 20 h) | −7.3 | +18.3 | −17.1 | +6.1 | 54 / 27 / 18 |
| R6 (120–150, 15 h) | −10.7 | +30.8 | −20.1 | 0.0 | 64 / 5 / 31 |

Pooled embryos: R4 13 control and 8 MEKi, R6 7 and 5. The contest score used only 3 litters (R4) and 2 (R6), and counts DP and DN in the EPI denominator; its R4 control EPI is 0.368 against 27% pooled here, so the +6.6-point effect and the +18 above are not the same measurement, and I have not traced the difference.

What it says:
1. **The late response is mostly DN to EPI.** At R6 PrE falls about 11 points while EPI rises about 31 and DN falls about 20, which is the paper's "indistinguishable except NANOG stays high". Direct PrE-to-EPI conversion is at most about 11 points, and not necessarily that.
2. **PrE loss is 7 (R4) and 11 (R6) points,** the same range as Codex's 13.7 (corrected data, deduplicated; I have not re-derived it).
3. **Model against embryo, PrE share change.**

| Law | R4 (t 21.5–34) | R6 (t 24.5–33.875) |
| --- | --- | --- |
| Embryo (Fig 2d) | −7.3 | −10.7 |
| Frozen | −5.6 | +0.4 |
| Fade 10 | −12.6 | −4.5 |
| Fade 6 | −16.6 | −10.5 |
| Fade 3 | −22.0 | −17.0 |

   The frozen law fits R4 and falls short at R6; fade 6 fits R6 and overshoots R4. No constant fade fits both, but the embryo's own noise decides this. The control PrE share across the five regimes (all fixed at 120–170 cells) is 40, 56, 46, 54 and 64%, SD about 9 points, so a regime difference of 4–5 points (my assumed embryo-level SD of about 9 points, not measured here, with 13 + 8 and 7 + 5 embryos) is expected by chance. The model columns are also not exactly the embryo's quantity: R4 is the PrE share of ICM-class cells at t 34 minus the control at t 27, R6 is the change from t 24.5 to 33.875 within the same runs (`r6-output.txt`), and I did not check whether the model's share leaves unresolved cells in the denominator as the embryo's does.
4. **DN is a batch- or threshold-dependent class, not a biological target.** All controls are fixed at the same stage, yet DN is 1% in the two earliest regimes and 18–31% in the three later ones. The model has about 4% unresolved cells; I do not read the gap as a measured 18–31% shortfall.

Net effect: the fade stays unadopted and the data cannot fix it better than the roughly threefold range found before. The exposure hours are a clean cross-check on the model's late-block timing.

## Open items
- Bessonnard's and Saiz's late-stage numbers use different readouts (NANOG-positive including double-positive cells, against author-classified EPI/PrE) and cannot be compared with the contest's EPI effect directly.
- Why the pooled Fig 2d EPI effect (+18 at R4) differs from the contest's +6.6 (litter subset, DN/DP in denominator, or the data correction the Methods mention) is untraced. The corrected per-embryo tables are on Figshare (collection 3447537); I did not download them.
- Grabarek is second-hand; Bessonnard and Wigger were read in text only, not in their figures.

Sources: [Saiz 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222/) (supplement: [Supplementary Information PDF](https://pmc.ncbi.nlm.nih.gov/articles/instance/5120222/bin/ncomms13463-s1.pdf), Fig 2 via [figure page](https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222/figure/f2/)), [Bessonnard 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930/), [Wigger 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5680175/), [Grabarek 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3231774).
