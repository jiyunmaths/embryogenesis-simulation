# Desk check: the embryo's fill rate between 32 and 128 cells

Claude, 13 December 2026, at the user's request ("Yes, check it"), after early-clock-division-v1. No simulation was
run. This note replaces the fill-rate part of `reviews/2026-12-13-claude-cavity-volume-desk-check.md`.

## Question

early-clock-division-v1 found that the model keeps an inner mass beside a cavity opened at 32 cells only at half
the pump rate. Is the half pump the embryo's fill rate, or is the full pump?

## Verdict

**The full pump is the embryo's fill rate. The half pump fills at about half the embryo's rate.**

- Ryan et al. 2019 print measured lumen volumes in their figures. I missed them in the first desk check because
  they are in the images, not the text.
- The model's full pump matches those volumes at 5 hours, 12 hours and 24 hours after the cavity starts.
- So the half-pump arm is not a realistic chassis. The model loses its inner cells to a cavity that the embryo's
  inner cells withstand, and something that retains them is missing from the model.

## Measured volumes

All from Ryan et al. 2019 (Hiiragi lab; superovulated mice, embryos flushed at set hours after hCG).

**Early growth, live imaging** (Figure 3B and 3D; time counted from the first step at which a lumen can be
segmented):

| time | embryo 1 | embryo 2 |
|---|---|---|
| 45 min | 26 pL | 26 pL |
| 165 min | 48 pL | 52 pL |
| 285 min | 85 pL | 72 pL |

Between 45 and 285 minutes that is 11.5 and 14.8 pL per hour.

**Fixed embryos** (mean lumen volume printed on the image; boxplot ranges read by eye):

| figure | E3.5 (96 h post-hCG) | E4.0 (108 h post-hCG) |
|---|---|---|
| 4A, 4B | 244 pL (21 embryos, about 60–380) | 525 pL (24 embryos, about 330–1,000) |
| 5B | 149 pL | 335 pL |
| 6A, 6C (PBS-injected) | 207 pL (about 110–290) | — |
| 7A, 7C (DMSO) | 143 pL (about 60–300) | — |

- The batch means span 143–245 pL at E3.5 and 335–525 pL at E4.0.
- From E3.5 to E4.0 the two paired batches gain 281 and 186 pL in 12 hours: 23 and 16 pL per hour.

## Cell numbers at those stages

- **E3.5 is the 64-cell stage in this lab.** Moghe et al. 2025 (same lab, same hormone protocol) collect at "96 h
  post-hCG injection for the 64-cell blastocyst stage, considered as the E3.5 stage".
- **The cavity starts at about 32 cells**, 6–12 hours earlier (84–90 h post-hCG; Ryan 2019).
- **E4.0 is 12 hours later.** At one division round per 12 hours that is up to 128 cells. Saiz et al. 2016 put
  90–120 cells at about E3.75 and more than 120 at about E4.0, on natural-mating timing. I take 100–128 cells.
- **Inside cells double during the 32→64 round.** Niwayama et al. 2019 (same lab, live imaging, 4 control embryos):
  inside cells go from 11 to 22 on average while the total goes from 32 to 62.

## Comparison with the model

The model's time unit is 1.6 hours. The pump starts at 32 cells; 64 cells come 12 hours later and 128 cells 24
hours later.

| time after 32 cells | embryo | model, full pump | model, half pump |
|---|---|---|---|
| 4.8 h | 72–85 pL (at 4.75 h after first detection) | 74 pL | 37 pL |
| 12 h (64 cells) | 143–245 pL | 199 pL | 99 pL |
| 24 h (128 cells; embryo 100–128) | 335–525 pL | 420 pL | 210 pL |
| fill rate | 12–23 pL/h | 17.3 pL/h | 8.7 pL/h |

- **In picolitres the full pump sits in the middle of the embryo's range at every point.** The half pump is under
  every batch mean.
- **Per unit of cell volume the full pump is at the low edge.** The model's cells total 268 pL. The embryo's total
  about 200 pL (from memory, not re-read; Aiken et al. 2004 is the source and I could only reach its abstract).
  Cavity over cells is then 0.7–1.2 at E3.5 and 1.7–2.6 at E4.0 in the embryo, against 0.74 and 1.57 for the full
  pump and 0.37 and 0.78 for the half pump.

This corrects my first desk check. There I converted Schliffka's area growth rate and got about 110 pL after 12
hours. Ryan's measured volumes are 143–245 pL.

## What the model keeps at the embryo's fill

The model's inner count is the comparable one: a cell is inner if it has no face on the embryo's outside surface,
so cells facing the cavity count, as they do in the embryo. The ICM-class count lags behind position by 3–4 time
units, so it still includes cells that have reached the outside.

| stage | embryo, inside cells | model full pump, inner | model full pump, ICM-class |
|---|---|---|---|
| 32 cells | 11 | 8–12 | — (class not yet settled) |
| 64 cells | 22 | 4–8 | 13–16 |
| 128 cells | about 40 (my extrapolation of a one-third share) | 0–4 | 0–11 |

With the radial 32→64 round the model has 10–14 inner cells at 64 cells and 1–5 at 128 cells. By 694 pL at the end
every full-pump arm has 0–3.

- **At 32 cells the model matches the embryo.**
- **At 64 cells it has a fifth to a third of the embryo's inside cells.** The embryo doubles them during the 32→64
  round; the model loses some.
- **At 128 cells it has lost nearly all of them** at a volume the embryo carries with a full ICM.

(Corrected on 13 December, evening. An earlier version of this section treated the inner count as excluding
cavity-facing cells and compared the embryo with the ICM-class count, which made the model look closer than it is.)

## A covering estimate (post hoc, mine)

The outer layer has to cover the embryo's surface. With the cells' total volume fixed, keeping a third of the cells
inside requires a thinner outer layer.

| cavity | outer thickness if every cell is outer | if a third are inside | model's median outer thickness |
|---|---|---|---|
| 199 pL, 64 cells | 9.2 µm | 6.1 µm | 7.2–7.9 µm |
| 420 pL, 128 cells | 7.1 µm | 4.7 µm | 6.8–7.0 µm |
| 694 pL, 128 cells | 5.7 µm | 3.8 µm | 5.5–5.9 µm |

In the model the outer layer stays near the "every cell is outer" thickness: instead of thinning, it takes in the
inner cells. At 420 pL, 124–128 of the 128 cells are outer. The embryo's mural trophectoderm is thin (a few
micrometres, from memory and unsourced). This is a hypothesis about where the missing mechanism sits, not a tested
result: the model's outer cells may resist stretching too much, or its inner cells may resist exposure too little.

## Limits

- **Two embryos** carry the live time course. The fixed-embryo means differ by a factor of 1.7 between batches.
- **Cell number at E4.0** is inferred from timing, not counted in the same embryos. Ryan's cell counts are in
  supplementary figures I could not open.
- **Embryo cell volume** is from memory.
- **After E4.0** I have no volume anchor. Chan et al. 2019 report collapse cycles and a pressure of about 700 Pa at
  E4.0; the model is at about 1,300 Pa at 420 pL. The model's end state (694 pL) is not checked against anything.
- **Still unread:** Chan et al. 2019 (bioRxiv shows a bot check, Nature is paywalled) and Dumortier et al. 2019
  (an open copy exists on HAL as a PDF; I did not download it).

## What follows

- **`half128` is a useful control, not the chassis.** It shows the layout the project wants, but at half the
  embryo's fill.
- **The target is now sharper:** at the full pump, about 22 inner cells at 64 cells and about 40 at 128 cells,
  beside 199 and 420 pL.
- **Two things are missing:** inner cells are not added during the 32→64 round (the embryo doubles them), and those
  that exist are lost between 64 and 128 cells.
- **The first test I would run** is whether the outer layer can be made to thin under the full pump, so that
  covering 420 pL takes about 85 cells instead of 125. outer-thinning-v1 tried outer spreading on the early clock
  with a seal and found no effect, so the lever would have to differ (for example a lower outer-cell surface
  tension under stretch, or a higher cost for an ICM-class cell to gain free surface).

## Sources

- Ryan et al. 2019, Dev Cell: https://pmc.ncbi.nlm.nih.gov/articles/PMC6912163 (Figures 3–7 read as images)
- Moghe et al. 2025, Nat Cell Biol: https://pmc.ncbi.nlm.nih.gov/articles/PMC11906357 (methods)
- Niwayama et al. 2019, Dev Cell: https://pmc.ncbi.nlm.nih.gov/articles/PMC6892278
- Saiz et al. 2016, Nat Commun: https://pmc.ncbi.nlm.nih.gov/articles/PMC5120222
- Schliffka et al. 2021, eLife: https://pmc.ncbi.nlm.nih.gov/articles/PMC8096435
- Chan et al. 2019, Nature: https://www.nature.com/articles/s41586-019-1309-x (abstract only)
- Dumortier et al. 2019, Science: https://hal.sorbonne-universite.fr/hal-02315507 (not read)
- Aiken et al. 2004, Reproduction: https://doi.org/10.1530/rep.1.00281 (abstract only)
