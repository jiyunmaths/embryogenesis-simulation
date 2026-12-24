# Check of `docs/cell_identity_emergence_experimental_review.md`

Claude session, 20 November 2026. I checked the review against three things:

- the sources themselves (Crossref, PubMed abstracts, and PMC full text where available);
- the notes behind `reports/Cell identity emergence in embryos.md`;
- the project assessments it cites.

I did not edit the review.

## Verdict

**The review is accurate.**

- All 17 external citations resolve. The DOIs, PMIDs and PMC IDs match the titles, authors and years cited, including the two 2026 papers that our literature notes did not cover: Lilao-Garzón et al., *PLOS One*, and Bohuslavová et al., *Reproduction*.
- All 11 project links resolve.
- The project numbers match their assessments:
  - 0.676688 and 0.730434, from 26 embryos in four litters;
  - 48 ramp paths;
  - 72/72 hold integrations, all read as "16 G, not mixed" under the registered type rule;
  - 13/24 and 0/24.
- None of the claims I checked against sources was wrong.

**Two points need action, and two need tightening.**

## Needs action

### 1. The second priority's forecast targets are already published for the project's reserved embryos

The project's live data are the seven untreated NANOG/GATA6 embryos from [Kim-Yip et al. 2025](https://doi.org/10.1016/j.cub.2025.07.031) (NG-1 to NG-7), plus five NANOG/GATA6/SOX2 embryos. NG-1/3 are reserved and NG-6 is quarantined. See `benchmarks/stage_response/LIVE_OBSERVATION_CONTRACT.md` and the `*_RESULTS.md` files.

The paper's lineage-tree result covers exactly that cohort: seven embryos, 155 ICM lineages, and five SOX2-reporter embryos.

The review's second priority proposes predicting three quantities:

- the order of divergence;
- the number of strongly epiblast-biased founder families per embryo;
- the delay before GATA6 rises in other cells.

The review itself already states the published answer for the founder count: five of seven embryos had one or two 16-cell founders whose progeny were 75–100% epiblast. The paper also reports the GATA6-first response at the late 32-cell stage.

A forecast of these quantities on NG-1/3 or NG-6 would therefore not be blind. The aggregate outcome, including the reserved embryos, is public. That is not a protocol breach, since the paper is public, but it is exposure, and it should be disclosed the way the earlier schema exposure was.

**Recommendation:**
- Label these quantities as known from publication.
- Use them as development checks only.
- Choose primary forecast targets the paper does not report, or use embryos outside that cohort.

My identification of the published seven with NG-1 to NG-7 rests on matching counts (seven NG and five NGS files at the pinned `ddenberg/Cell-Fate-Specification` revision). I did not open any arrays to confirm it.

### 2. Which state is plastic in embryos is the opposite of the withdrawal result's framing

The review's withdrawal row says the result shows "prior state plus communication can produce different responses to the same manipulation". In the model, G-high cells stay G-high and coexpressing cells become N-dominant. Read with GATA6 as G-like, that puts the rigidity in the PrE-like state.

In embryos the asymmetry runs the other way:

- **Grabarek et al. 2012** (abstract): "epiblast precursors exhibit less plasticity than precursors of PrE". Individual ICM cells can contribute to all three lineages until peri-implantation.
- **Xenopoulos et al. 2015:** live imaging sees occasional PrE→Epi transitions and never Epi→PrE.
- **Bessonnard et al. 2017** (full text): a 4 h FGF/ERK inhibition just before E3.75 converts "almost all ICM cells" to epiblast. GATA6-high progenitors are included.

The model's withdrawal removes only the added source, while endogenous ligand stays active. So it is not the same as FGFR or MEK inhibition, and the review notes this. Even so, the row should say that a model in which G-high states are the locked ones disagrees with the experimental direction. That is a prediction to test, not support.

The third priority (donor origin crossed with recipient history) is the right design. Its expected sign should come from these papers.

## Needs tightening

### 3. The stage-dependent response windows are contested, not established

Under "The timing is experimentally accessible", the review gives Bessonnard 2017's windows as fact.

The figures are correct. The Figure 3 title in the full text says conversion "requires a 8 hours time period of FGF/ERK inhibition starting from E3.25", and the abstract gives the 4 h result.

But [Schrode et al. 2014](https://doi.org/10.1016/j.devcel.2014.04.011) found the opposite at E3.5:

- 500 ng/ml FGF4 for 24 h did not make GATA6 pan-ICM;
- 1 µM PD0325901 did not remove GATA6.

No paper resolves the disagreement; strain, dose and staging are the candidate explanations. The first priority rests on stage dependence, so it should name this conflict. It should also allow that a "stage-and-duration baseline" calibrated to one lab may not transfer to another.

### 4. Grabarek details

The review says plasticity "depended on donor stage and precursor type" but does not give the direction (point 2). The table row also says cells contributed "after transfer into a younger host". The abstract does not state the host stage, and the PMC record has no parsable full text, so I could not check that detail. Either cite the figure that supports it or drop "younger".

## Checked and correct

| Claim in the review | Source checked | Result |
|---|---|---|
| Double receptor mutants do not respond to added FGF4 | Kang 2017 full text; Molotkov 2017 full text | Both show it: the ICM stays NANOG+ at 1000–2000 ng/ml |
| FGF drives the whole ICM to GATA6 in mutants under some conditions | Molotkov 2017 full text | ≥1000 ng/ml FGF1/2/4 on *Fgf4*−/− gives an all-GATA4+ ICM by E4.5 |
| Bessonnard: 8 h from E3.25; 4 h before E3.75 | Full text and abstract | Correct |
| Kim-Yip: seven trees, 8/16 to 64–80 cells; 5/7 embryos with founders giving 75–100% epiblast progeny | Our notes (from the paper) | Correct |
| Yamanaka 2010: no link between lineage history and fate; Morris 2010: internalisation-wave bias | Our notes | Correct; the field still treats this as contested |
| Ryan 2019: FGF4 injected into the cavity partially rescues | Our notes | Correct |
| Bohuslavová 2026: p38 effect is ICM-autonomous | Crossref title; our notes | Correct |
| Lilao-Garzón 2026: Wnt/β-catenin affects decision timing | Crossref title | Matches the title; content not read |
| Sako 2016: extended Nodal favours prechordal plate and suppresses endoderm | PubMed abstract | Correct |
| Fischer 2023: signalling beyond nearest neighbours | Crossref title; our notes | Correct |

## Comparison with our report

The two reviews agree on every overlapping factual point:

- FGFR1 primacy;
- the revision of human FGF dependence;
- Kim-Yip's primary/secondary epiblast route;
- Saiz's feedback on lineage size;
- the polarity → Hippo sequence for the first decision.

**What the experimental review does better:**
- It ties each finding to a test the simulator can fail.
- It insists on embryo- and litter-level units.
- It separates state, bias, fate, potential and commitment more carefully.

**What it leaves out that bears on its own priorities:**
- the Schrode/Bessonnard conflict (point 3);
- the PrE→Epi-only asymmetry (point 2);
- collective models in which cell number itself is the bifurcation parameter (Stanoev et al. 2021), which matters for its "sixteen ICM-like model cells" remark;
- the YAP mechanosensing dispute (Chalifoux 2025 against Maître 2016 and Skory 2023), which matters if the zygote-to-blastocyst model returns.

## Error found in our own notes

`research_notes/Cell identity emergence in embryos/theory_and_evolution.md` reversed the direction in Grabarek 2012. It said epiblast precursors stayed plastic longer than PrE. That line is now corrected against the abstract. The final report did not cite Grabarek, so the report itself is unaffected.
