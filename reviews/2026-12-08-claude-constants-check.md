# Model constants against papers

Claude, 8 December 2026. Desk check, no simulation. Sources were read through automated fetches of open copies;
where a paper refused the fetch it is marked **unread** and the item stays unverified. Figures and supplements
could not be read, only body text.

## Summary

| Item | Model | Published | Verdict |
|---|---|---|---|
| Hours per doubling, 32→64 cells | 7.5 units × 1.6 h = 12 h | 32 cells at E3.25, 64 at E3.75 (Bessonnard 2017); fifth cycle 12–14 h (1983 study); ~12 h per cycle (review) | **agrees** |
| Cell number after 64 | stays at 64; later stages by extrapolated clock | embryos reach 100–150+ cells by E4.0–E4.5 | **model lacks the later divisions** |
| Hydraulic time unit | 400 s per unit | same embryo, so 5,760 s per unit | **conflict, ×14.4** |
| Cavity growth | ~100 pL in 10 units: ~6 pL/h on the gene clock, ~90 pL/h on the hydraulic clock | lumen ≥ 50% of embryo volume by E3.5, onset E3.0 (Ryan 2019): roughly 130 pL in 12 h, ~10 pL/h | gene clock right; **hydraulic clock ~9× fast** |
| Cavity onset | pump on at t = 18, opens t ≈ 19.9 (mapped to ~87 cells) | microlumina at E3.0, before 32 cells (Ryan); fluid from 28–32 cells (older review) | **about 1.5 doublings late** |
| Order of events | fates settle (by ~46 cells), then cavity | cavity starts (E3.0), then fates resolve (E3.25–E4.0) | **reversed** |
| Coexpressing cells | 0.85 at 37 cells, 0.07 at 46, 0 at 77 | 72% at 32 cells, 9% at 64 (Bessonnard); 50–75% at 32–64, 25–50% at 64–90, < 25% at 90–120, ~0–5% above 120 (Saiz 2016) | **early by half to one doubling, and far too synchronous** |
| Time for a block to convert | all cells in ~2 units (3.2 h); 1 unit reversible | 2 h insufficient, 4 h enough late, 8 h needed from E3.25 (Bessonnard) | agrees within a factor ~2 |
| End of responsiveness | time-4/8 memory: none from ~77 cells; time 16: full response at 104, 0.44 at 140 | window "from ∼32 to 100 cells"; treatment from 120–150 cells like control, except NANOG stays high (Saiz text) | 4/8 **lock too early**, 16 **too late** |
| Which cells commit | only GATA6-high cells (memory) | both: FGF changes "only … progenitors (DP cells) and not EPI or PrE cells" (Saiz) | **one-sided** |
| Route of GATA6 self-support | memory acts downstream of the inhibitor | ERK phosphorylation of GATA6 drives its auto-activation (Meng 2018, summary only) | **form not supported**; unverified |
| Release after a long block | two fates regenerate | PrE regenerates after MEK block; after FGF4, no epiblast returns (Saiz) | first agrees; second untested |
| Final ICM composition | NANOG-high 0.475–0.50 of all cells, no trophectoderm | 55–60% PrE, 40–45% EPI above 100 cells (Saiz) | slightly epiblast-heavy |
| NANOG half-life | 0.69 unit = 1.1 h | 2–3 h in stem cells (three sources) | ~2× fast |
| GATA6 time constant | 0.1 unit = 10 min | no number found; proteasome block changes GATA6 over 5 h (Bessonnard) | **probably far too fast**; unverified |
| Cavity pressure | 0.47–0.49 kPa at 100 pL, 0.9 at 250 pL; pump stall 1.99 kPa | ~700 Pa at E4.0, > 1,500 Pa at E4.5 (Chan 2019 preprint, snippet); ~1.4 kPa (hydrogel assay) | agrees |
| Membrane water permeability | 9e-13 m/s/Pa | 0.8–1.1e-12 (checked 6 Dec) | agrees |
| Wall tension | 0.34 mN/m | only "twofold rise" found; absolute values **unread** (Maître 2015) | unverified |
| Number of first pockets | one (race at 50 nm gap) | "string of pearls" microlumina merging over 2–3 h (Ryan); "hundreds" (Dumortier abstract) | **disagrees** |
| Microlumen pressure, contact angle | 35° cap, lens law | Dumortier 2019 **unread** (blocked again) | unverified |

## What matters most

1. **The cavity starts too late and after the fates.** In embryos fluid appears at E3.0 and fates resolve during
   the next 12–24 h, with the lumen expanding throughout. The model switches the pump on at t = 18, when its
   fates have been settled for about six units. The earlier conclusion that the objectives are "loosely coupled
   because fates settle before the cavity opens" therefore describes this setting, not the embryo. Ryan 2019
   reports that reducing lumen expansion (ouabain, or mechanical deflation) lowers PrE specification and that
   FGF4 placed in the lumen raises it. The early-cavity study found an early cavity fate-neutral, so the missing
   piece is more likely the ligand route into the lumen than the timing alone.
2. **Fates resolve too synchronously.** Embryo cells commit one by one between 32 and 100–120 cells (about 20 h);
   model cells resolve within about 1.5 units (2.4 h). That asynchrony is what produces partial responses to a
   block, which the commitment study could not reproduce. It supports testing cell-to-cell spread in commitment
   timing next.
3. **Two clocks.** Twelve hours per doubling is right. The hydraulic unit of 400 s then makes the cavity grow
   about nine times too fast in real time, although the pressure and the water permeability are right. With one
   clock, cavity growth has to be limited by something other than permeability times stall pressure (ion supply,
   or leak), which the model does not have.
4. **The memory is one-sided and its route is doubtful.** Published statements have both lineages committed and
   place GATA6 self-activation through ERK. A mutual lock (each fate stabilising itself) fits better than a
   GATA6-only memory downstream of the inhibitor.
5. **Gene time constants are short.** NANOG turns over about twice too fast and GATA6 in minutes. The slow-gene
   arm did not rescue the Saiz score, so this is a known inconsistency rather than a lead.

## Disclosure on held-out data

The Saiz paper's body text says embryos treated from 120–150 cells look like controls apart from maintained
NANOG. That is a published qualitative statement about the stage the benchmark holds out (> 120 cells). I did
not open the held-out litters, but the frozen late-stage predictions of the commitment study are no longer blind
to the direction of that result. Time 4 and 8 predict no response there; time 16 predicts a large one.

## Still unverified

Wall tension (Maître 2015), microlumen pressure and contact angle (Dumortier 2019), Chan 2019 pressures at E3.5
and cortical tension, GATA6 protein half-life, lumen volumes by stage (figures only), per-regime culture hours in
Saiz (supplement). The Meng 2018 point rests on a search summary, not the paper.

## Sources

- Bessonnard et al. 2017, Sci Rep: https://pmc.ncbi.nlm.nih.gov/articles/PMC5612930
- Saiz et al. 2016, Nat Commun: https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222
- Ryan et al. 2019, Dev Cell: https://pmc.ncbi.nlm.nih.gov/articles/PMC6912163
- Chan et al. 2019, preprint (search snippet only): https://www.biorxiv.org/content/10.1101/389619v1.full
- Fifth cell cycle, 1983: https://pubmed.ncbi.nlm.nih.gov/6655435/
- Cleavage cycles review: https://www.cell.com/current-biology/fulltext/S0960-9822(03)00933-3
- Hydrogel pressure assay: https://www.pnas.org/doi/10.1073/pnas.1719930115
- NANOG half-life: https://pmc.ncbi.nlm.nih.gov/articles/PMC8282470
- Meng et al. 2018 (summary only): https://pmc.ncbi.nlm.nih.gov/articles/PMC5912698
- Maître et al. 2015 (abstract only): https://www.nature.com/articles/ncb3185
- Dumortier et al. 2019 (abstract only): https://ui.adsabs.harvard.edu/abs/2019Sci...365..465D
