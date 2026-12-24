# Is there a measured early spread in Fgf/ERK signalling of 5% or more?

Written 18 December 2026 by Claude at the user's request ("Yes, find the data"). Follows
`reviews/2026-12-18-claude-circuit-screen.md`, which found that the frozen circuit keeps about half of its
primitive endoderm at half Fgf4 only if cells differ by at least about 5% (coefficient of variation) in the
signal they read before deciding. The 3D model has 0.3–1%. Reading only; nothing run.

## Answer

**Probably yes, but no paper gives the number in its text.** Every study read describes pre-decision differences
between inner cells in Fgf/ERK components that are all-or-none in kind (on/off expression, ERK-inactive cells),
which are far larger than 5%. None reports a standard deviation or coefficient of variation in text; the values are
in figures and datasets. The route through a measured spread is **not closed**. One public dataset would give the
number directly (below).

The data also bear on *where* the spread comes from: the clearest evidence points to a cell-intrinsic difference
set at mitosis and partly inherited from the mother cell, not to local Fgf4 gradients.

## What each study establishes

| Study | Stage | What it shows | Numbers in text |
|---|---|---|---|
| Allègre et al. 2022, Nat Commun 13:3550 (single-cell RT-qPCR, immunofluorescence) | 16 cells | Epiblast and pluripotency markers vary at random between cells, uncorrelated with each other; Fgf4 barely detectable | none for spread |
| same | 32–90 cells | the variability persists in embryos lacking both NANOG and GATA6, and in those embryos cultured with FGFR and MEK inhibitors: it precedes NANOG, GATA6 and FGF signalling | none for spread |
| Ohnishi et al. 2014, Nat Cell Biol 16:27 (single-cell microarray, qPCR) | 32–50 cells | cells do not yet form clusters, but show stochastic expression variability; Fgf4 is already bimodal (on in some cells only); Fgf4 and Fgfr2 are the earliest differentially expressed signalling genes, followed by Fgfr1 | 33 cells from 4 embryos; no spread values |
| Pokrass et al. 2020, Dev Cell 55:328 (live ERK reporter) | blastocyst (about 64 cells) | 11.8% of cells are ERK-inactive at E3.5 (12.1% at E4.5); inactivity is a 1–4 h pulse right after some mitoses; the daughter's ERK depends on the mother's (R² = 0.41 over 90 min); sister cells behave alike; ERK-low daughters sit beside high-ERK neighbours | as listed; earlier stages (8- and 16-cell) in a figure only |
| same | — | the authors read the ERK split as set in the mother cell, not by local Fgf4 gradients, and suggest Fgf4 is locally saturating | — |
| Simon et al. 2020, Dev Cell 55:341 (live ERK reporter) | 32–64 cells | "relatively even" ERK across inner cells, with some low-ERK cells; differences grow from about 64 cells; primitive endoderm cells end with higher ERK | none in text; per-cell data public |

## What this means for the model

1. **Size.** The needed spread is small (about 5%). What the papers describe is larger in kind: on/off Fgf4 at
   32 cells, a tenth of cells ERK-inactive for hours, random marker variability at 16 cells. I expect the measured
   spread to clear the threshold, but this is an inference until the number is computed.
2. **Timing.** The 16-cell variability (Allègre) is the cleanest pre-decision evidence: it is random and survives
   loss of NANOG, GATA6 and FGF signalling. The 32-cell Fgf4 bimodality may already be part of the decision.
3. **Origin.** Pokrass points to a history-linked, cell-intrinsic source: ERK state set at mitotic exit, inherited
   in part from the mother. That supports the cell-history route more than the per-cell random draw, and is a
   better fit with the equation-driven strategy of 26 November. It does not point to internalization timing, which
   I had suggested earlier.
4. **A caution for the cavity line.** Pokrass's reading (Fgf4 locally saturating, no local gradients) and, per a
   summary I could not verify, Simon's report of no luminal Fgf4 accumulation, both disagree with the 3D model's
   cavity acting as a shared signal reservoir. That reservoir is what makes every cell read almost the same signal.

## The number, if wanted

Simon et al. published per-cell ERK tracks (GitHub `therealkatlab/Simon2020`, folder `R_and_data`, about 10 MB in
six CSV files). `Lineage_12hr.csv` covers 32–64-cell embryos over 12 hours, with each cell's final lineage;
`PD03.csv` (MEK inhibitor) gives the reporter floor. From these: the spread of each cell's time-averaged ERK across
inner cells, after subtracting the inhibitor floor, how long a cell keeps its level, and whether it predicts
lineage. One conversion remains uncertain: the reporter ratio is not linear in the signal a cell reads.

## Not read

- Figures and supplements of all four papers (spread values are there).
- Guo et al. 2010 and Morris et al. 2010; the claim that internalization timing biases fate stays unchecked.
- Saiz et al. 2020 (site blocked the fetch).

## Sources

- Allègre et al. 2022: https://pmc.ncbi.nlm.nih.gov/articles/PMC9213552
- Ohnishi et al. 2014: https://www.huber.embl.de/pub/pdf/Ohnishi2014.pdf (commentary: https://pmc.ncbi.nlm.nih.gov/articles/PMC3989636)
- Pokrass et al. 2020: https://pmc.ncbi.nlm.nih.gov/articles/PMC7658051
- Simon et al. 2020: https://pmc.ncbi.nlm.nih.gov/articles/PMC7658048 ; data https://github.com/therealkatlab/Simon2020
