# Desk check: embryo cavity volume against cell number

Claude, 13 December 2026, at the user's request ("Yes, desk check"), after inner-retention-volume-v1. No simulation
was run.

## Question

inner-retention-volume-v1 showed that the model loses inner cells when the cavity outgrows the cell number. The
remedy I proposed was calibration: give the model the embryo's cavity volume at each cell number. This note checks
what the embryo's numbers are.

## Verdict

The calibration reading survives, with three corrections to what I said on 12 December.

1. **My guess was too high.** I said an embryo with a 450 pL cavity would have 150–200 cells. The evidence I can
   reach points to about 100–130 cells (around E4.0), and it is weak.
2. **At 64 cells the embryo-like cavity is 150–270 pL in model units**, not "about 150 pL". In that window the model
   keeps 9–18 strictly inner cells and 17–23 ICM-class cells on one side. The embryo has about 15–20 ICM cells then.
3. **The larger mismatch is timing, not volume.** The embryo's cavity starts at about 32 cells. The chassis that
   keeps an inner mass starts it at 64 cells.

## What I could read, and what I could not

| source | status | what it gives |
|---|---|---|
| Ryan et al. 2019, Dev Cell (PMC6912163) | full text read | lumen timing; lumen at least half the embryo's volume at about E3.5 |
| Schliffka et al. 2021, eLife (PMC8096435) | full text read | lumen growth rate; cell number at the blastocyst stage |
| Chan et al. 2019, Nature | abstract and search summary only | lumen pressure at E4.0 and E4.5 |
| Dumortier et al. 2019, Science | not reachable | — |
| Bohuslavová et al. 2026, Reproduction | abstract only | cavity expansion and ICM lineages; no numbers in the abstract |
| Aiken et al. 2004, Reproduction | not reachable | total embryo and cell volumes |

bioRxiv and PubMed blocked automated reading, and the volumes in Ryan 2019 and Schliffka 2021 are in figures, not in
the text. If you can supply the PDFs or source data of Chan 2019 and Dumortier 2019, the gaps below close.

## Anchors from the embryo

**A. When the cavity starts** (Ryan 2019, read).
- Just before fluid separates the membranes: about 84 h post-hCG, E3.0.
- Microlumina have merged into the main lumen by about E3.25 (90 h).

**B. Size at about E3.5** (Ryan 2019, read). By about 96 h post-hCG (E3.5) the lumen takes up at least half of the
embryo's total volume. So the lumen is then about as large as all the cells together. This is stated as a threshold
with an approximate time, not as a measured mean.

**C. Growth rate** (Schliffka 2021, read). In wild-type embryos the lumen's cross-section grows at 3.9 ± 0.5 µm² per
minute (20 embryos), timed from lumen opening.
- My conversion, for a sphere: dV/dt = 2r · dA/dt. That is 4.7 pL/h at a lumen radius of 10 µm, 9.4 pL/h at 20 µm
  and 14 pL/h at 30 µm.
- If the area rate stayed constant (my extrapolation; the paper calls it the initial rate), the lumen would hold
  about 110 pL after 12 hours and about 320 pL after 24 hours.

**D. Cell number** (Schliffka 2021, read). Wild-type embryos fixed at the blastocyst stage had 58.1 ± 2.9 cells
(23 embryos).

**E. Pressure** (Chan 2019; abstract and a search summary of the preprint, not the full text). About 700 Pa at E4.0,
rising to more than 1,500 Pa at E4.5.

**F. From memory, not re-read today.**
- Cell number: about 32 at E3.0–3.25, about 64 at E3.5, 90–120 at E4.0, 120–200 at E4.5. Staging tables differ; one
  table found by search puts E3.5 at about 32 cells and E4.0 at about 64.
- Total cell volume of a mouse embryo: about 180–220 pL. The model uses 268 pL (a 40 µm radius).
- ICM size: about 15–20 cells at 64 cells and 30–40 at about 128 cells.

Because the model's cells are larger than the embryo's, volumes are compared below as cavity volume over total cell
volume.

## Comparison with the model

**At about 64 cells (E3.5, 12 hours after the cavity starts).**
- Embryo: cavity over cells is about 0.55 (anchor C, with 200 pL of cells) to 1.0 (anchor B).
- In model units that is 150–270 pL.
- Model, late-clock chassis: 15–18 strictly inner cells at 150 pL and 9–13 at 270 pL; 19–23 and 17–21 ICM-class
  cells, all on one side of the cavity.
- Model, early clock: 254 pL at the 64-cell mark, inside the window, but only 3–7 inner cells.

**At about 128 cells (E4.0, 24 hours after the cavity starts).**
- Embryo: about 320 pL by my extrapolation of anchor C, a ratio near 1.6. In model units that is about 430 pL.
- Model, 128 cells at 448 pL: 16–24 strictly inner cells and 30–38 ICM-class cells.
- The pressure anchor disagrees: the model is at 1,356 Pa at 448 pL, against about 700 Pa in the embryo at E4.0. So
  either the embryo's cavity at E4.0 is smaller than my extrapolation, or the model's shell is about twice too
  stiff. I cannot tell which without Chan's figures.

**Fill rate.** The model's 17.3 pL/h is constant. The embryo's rate from anchor C rises from about 5 to about
14 pL/h over the first 12 hours. The model therefore fills about twice as fast in the first 12 hours (208 pL
against about 110 pL), and less so when compared per unit of cell volume.

## What follows

- **Calibration helps more than I could show, and less than I claimed.** At embryo-like ratios the model's ICM-class
  cells are about right in number and sit on one side. Strictly inner cells are right at the low end of the window
  and about a third to a half short at the high end and at 128 cells. That shortfall is the gaps in the outer cover.
- **The 150 pL hold is a slightly younger embryo than E3.5**, if anchor B is taken at face value.
- **The decisive missing test is the early clock with division continuing.** The embryo opens its cavity at about
  32 cells. inner-retention-volume-v1 only used the late clock. On the early clock the model has the right volume
  at 64 cells and the wrong inner mass, because few inner cells exist at 32 cells and the 32→64 round is not radial
  in the chassis.
- **The pressure law needs an anchor.** Volume and pressure disagree by about a factor of two at E4.0.

## Sources

- Ryan et al. 2019: https://pmc.ncbi.nlm.nih.gov/articles/PMC6912163
- Schliffka et al. 2021: https://pmc.ncbi.nlm.nih.gov/articles/PMC8096435
- Chan et al. 2019: https://www.nature.com/articles/s41586-019-1309-x (preprint
  https://www.biorxiv.org/content/10.1101/389619v1.full-text, not readable by automated tools)
- Dumortier et al. 2019: PubMed 31371608 (not reachable)
- Bohuslavová et al. 2026: https://pubmed.ncbi.nlm.nih.gov/41689192/
- Aiken et al. 2004: PubMed 15509698 (not reachable)
