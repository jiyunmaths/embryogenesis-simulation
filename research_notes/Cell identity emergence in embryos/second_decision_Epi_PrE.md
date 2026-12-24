# Second cell-fate decision in the mouse blastocyst: epiblast (Epi) vs primitive endoderm (PrE)

Conventions used in these notes:
- Tags: **[Consensus]** means several independent groups agree. **[Contested]** means primary papers disagree; both sides are cited. **[Single study / emerging]** means one recent paper, not yet replicated.
- Citation links resolve to the DOI. Link text gives first author, year, journal and PMID.
- Stage equivalences (cell number ↔ embryonic day) are from [Simon et al. 2020, Dev Cell, PMID 33091370](https://doi.org/10.1016/j.devcel.2020.09.030): 32 cells ≈ E3.25, 64 cells ≈ E3.5, 100 cells ≈ E3.75. E4.5 ≈ 150–200 cells ([Saiz et al. 2016, Nat Commun, PMID 27857135](https://doi.org/10.1038/ncomms13463)).
- Sources were read as PubMed abstracts and open-access main text through NCBI E-utilities and PMC. No supplementary tables or raw datasets were downloaded, including those of Saiz et al.

## 1. Timeline and markers: from Nanog/Gata6 co-expression to salt-and-pepper to a sorted PrE epithelium; when is commitment reached?

### Takeaway
**Phase 1, E2.5–E3.25 (8–~32 cells).** Nanog and Gata6 are co-expressed in nearly all blastomeres.

**Phase 2, E3.25–E3.75 (~32–100 cells).** Cells progressively and asynchronously resolve into mutually exclusive NANOG+ Epi and GATA6+ PrE precursors, intermingled in a "salt-and-pepper" pattern. In parallel, PrE markers come on in sequence: GATA6/PDGFRA, then SOX17, then GATA4, then SOX7.

**Phase 3, E3.75–E4.5 (>~80–100 cells).** Cells sort into a polarised PrE monolayer facing the cavity, over a NANOG/SOX2+ Epi. The final ICM composition is ~60% PrE : 40% Epi (≈3:2, i.e. Epi:PrE ≈ 2:3).

**Commitment.** It is asynchronous and cell-by-cell. Bipotent double-positive (DP) cells are what respond to FGF manipulation. Lineage-restricted marker expression precedes loss of plasticity. PrE precursors stay plastic longer than Epi precursors. In unperturbed embryos fate reversals are rare and run PrE→Epi only.

### Cited Findings
**Co-expression phase (8 cells to early blastocyst) [Consensus]**
- Plusa et al. found Gata6 already present in most 8-cell embryos (9/11) and in some 4-cell embryos (2/9), but not at the 2-cell stage (0/17) — [Plusa et al. 2008, Development, PMID 18725515](https://doi.org/10.1242/dev.021519).
- In morulae (16–33 cells), 88.8% of 770 cells were NANOG+ and 92.2% of 380 cells were GATA6+, in both inner and outer cells, with overlapping (not mutually exclusive) localisation. Very early blastocysts (≤33 cells) looked similar: 83.3% of 1314 cells NANOG+ and 91% of 221 cells GATA6+ — [Plusa et al. 2008](https://doi.org/10.1242/dev.021519).
- Plusa et al. staged embryos by total cell number at ~3 h intervals from E2.75 to E4.75. They proposed a three-step model: stochastic TF expression at 16–32 cells, then maturation of mutually inhibitory pathways, then salt-and-pepper after the 64-cell stage — [Plusa et al. 2008](https://doi.org/10.1242/dev.021519).
- ICM cells at E3.0–3.25 co-express GATA6 and NANOG. Mutually exclusive expression is reached at E3.75–E4.0 — [Saiz et al. 2016, Nat Commun, PMID 27857135](https://doi.org/10.1038/ncomms13463).
- The fraction of NANOG/GATA6 co-expressing ICM cells falls from 72.4 ± 2.8% at E3.25 to 9.3 ± 2.8% at E3.75 and 0% at E4.5. The ICM ends at 40% Epi : 60% PrE at E4.5 — [Bessonnard et al. 2017, Sci Rep, PMID 28947813](https://doi.org/10.1038/s41598-017-12120-0).
- Fgf4 is the only FGF ligand expressed in the blastocyst during ICM specification. It is expressed from E3.0–E3.25 (~16–32 cells) in uncommitted ICM progenitors, and later by Epi cells — [Simon et al. 2020, Dev Cell, PMID 33091370](https://doi.org/10.1016/j.devcel.2020.09.030).

**Salt-and-pepper phase [Consensus]**
- Chazaud et al. described NANOG and GATA6 in a random, mutually exclusive "salt and pepper" pattern in the E3.5 ICM. Lineage tracing showed predominant restriction of single E3.5 ICM cells to one lineage — [Chazaud et al. 2006, Dev Cell, PMID 16678776](https://doi.org/10.1016/j.devcel.2006.02.020).
- During the 32→64-cell transition, the fractions of NANOG+ and GATA6+ cells fall to 63.3% (n = 2303 cells) and 62.7% (n = 346). GATA4 first appears in embryos of ≥58 cells (60% of 58–63-cell embryos). Only 15% of GATA4+ cells were NANOG+, against 48.5% of GATA6+ cells. By 58–79 cells, only 7.8% of GATA4+ cells are NANOG+ — [Plusa et al. 2008](https://doi.org/10.1242/dev.021519).
- Saiz et al. analysed 139 blastocysts and classed ICM cells as Epi, PrE, DP or DN (double negative). The DP fraction by stage was:
  - ~50–75% of the ICM at 32–64 cells (E3.25–3.5)
  - ~25–50% at 64–90 cells (~E3.5)
  - <25% at 90–120 cells (~E3.75)
  - ~5% or less at >120 cells (~E4.0)
  — [Saiz et al. 2016](https://doi.org/10.1038/ncomms13463).
- ICM composition stabilises at ~60% PrE / 40% Epi in embryos over 100 cells. In embryos over 150 cells, NANOG falls in the Epi. This produces GATA6−/NANOG− (DN) cells that keep OCT4 and are interpreted as primed, late Epi — [Saiz et al. 2016](https://doi.org/10.1038/ncomms13463).
- A quantitative 3D neighbourhood analysis challenged the "random" description. Same-fate cells form local clusters (the best-fit rule had clustering probability p = 0.55). The composition of a cell's neighbourhood mirrors the composition of the whole ICM — [Fischer et al. 2023, iScience, PMID 37915595](https://doi.org/10.1016/j.isci.2023.108106). See also [Fischer et al. 2020, PLoS One, PMID 32413083](https://doi.org/10.1371/journal.pone.0233030): the highest-NANOG cells have ~9 neighbours and GATA6 cells cluster by level. And [Mathew et al. 2019, Biophys J, PMID 30514631](https://doi.org/10.1016/j.bpj.2018.11.011): local same-fate clustering in embryos and ICM organoids. **[Contested]** whether the pattern is truly random.

**Sequential PrE marker activation [Consensus on order; exact timing of each step varies by study]**
- PDGFRα expression coincides with GATA6, the earliest PrE transcriptional regulator, and GATA6 is required to activate Pdgfra — [Artus et al. 2010, Development, PMID 20826533](https://doi.org/10.1242/dev.050864).
- A Pdgfra^H2B-GFP reporter is first detected in a subset of cells from the 16-cell stage and overlaps Gata6 from its onset — [Plusa et al. 2008](https://doi.org/10.1242/dev.021519).
- SOX17 is first salt-and-pepper, then restricted to the PrE epithelium. SOX7 is detected only in PrE cells contacting the blastocoel. The proposed order is GATA6 > SOX17 > GATA4 > SOX7, possibly mapping onto naïveté → commitment → sorting. Sox17 mutants maintain PrE epithelial integrity only in delayed blastocysts — [Artus et al. 2011, Dev Biol, PMID 21146513](https://doi.org/10.1016/j.ydbio.2010.12.007).
- Lrp2 is induced in late E3.5 embryos. Lrp2, Dab2 and Collagen-IV show the epithelial structure being acquired cell by cell, in successive steps — [Gerbe et al. 2008, Dev Biol, PMID 18083160](https://doi.org/10.1016/j.ydbio.2007.10.048).
- Single-cell qPCR of 7 PrE stage markers showed an approximate hierarchy of gene activation only at the E3.5→E4.5 transition, not at E3.25→E3.5 — [Ohnishi et al. 2014, Nat Cell Biol, PMID 24292013](https://doi.org/10.1038/ncb2881).
- Initiation of the PrE programme (Gata6) is Nanog-independent. Later SOX17 and GATA4 require FGF4 made by Nanog-expressing cells. Frankenberg et al. defined three phases of PrE differentiation — [Frankenberg et al. 2011, Dev Cell, PMID 22172669](https://doi.org/10.1016/j.devcel.2011.10.019).

**Epi markers**
- SOX2 is the earliest inner-cell marker in single-cell profiling — [Guo et al. 2010, Dev Cell, PMID 20412781](https://doi.org/10.1016/j.devcel.2010.02.012).
- SOX2 and PECAM1 are detected in 16-cell inner cells and become restricted to Epi by ~90 cells — [Allègre et al. 2022, Nat Commun, PMID 35729116](https://doi.org/10.1038/s41467-022-30858-8).
- Epi identity is defined by coordinated expression of pluripotency markers. ICM progenitors instead show random cell-to-cell variability in KLF4, SOX21 and others — [Allègre et al. 2022](https://doi.org/10.1038/s41467-022-30858-8).
- ESRRB is an Epi locus bound by GATA6 in blastocysts — [Thompson et al. 2022, Nat Commun, PMID 35871075](https://doi.org/10.1038/s41467-022-31938-5).
- ESRRB is required for PrE→Epi transitions in vitro — [Linneberg-Agerholm et al. 2024, Cell, PMID 38917790](https://doi.org/10.1016/j.cell.2024.05.051).
- ETV5 protein is low in DP progenitors and high in Epi at 64–128 cells — [Simon et al. 2025, Development, PMID 40007475](https://doi.org/10.1242/dev.204278).

**Sorting and epithelialisation**
- About half of embryos with 80–100 cells (53.1%, n = 32) show partial or complete segregation of GATA4+ cells to the PrE layer. In 80.2% of embryos with >100 cells (n = 96), GATA4+ cells are restricted to the PrE layer — [Plusa et al. 2008](https://doi.org/10.1242/dev.021519).
- PrE cells polarise and epithelialise only at the final pre-implantation stages, E3.75–E4.0 — [Ryan et al. 2019, Dev Cell, PMID 31735667](https://doi.org/10.1016/j.devcel.2019.10.011), citing Gerbe et al. 2008.
- aPKC is enriched in PrE precursors before sorting and before overt polarity. It becomes polarised only once PrE cells reach the cavity and form a mature epithelium — [Saiz et al. 2013, Development, PMID 24067354](https://doi.org/10.1242/dev.093922).

**Commitment and plasticity [Contested in detail; the outline is consensus]**
- Yamanaka et al. found that Nanog- or Gata6-expressing progenitors could still be shifted to the other fate by modulating FGF during blastocyst maturation. They concluded that progenitors are not fully committed when gene-expression segregation first occurs — [Yamanaka et al. 2010, Development, PMID 20147376](https://doi.org/10.1242/dev.043471).
- Grabarek et al. found that loss of plasticity does not coincide with lineage-restricted marker expression. It coincides instead with exclusion of OCT4 from the PrE. Individual ICM cells can contribute to all three blastocyst lineages until peri-implantation. Epi precursors are *less* plastic than PrE precursors — [Grabarek et al. 2012, Development, PMID 22096072](https://doi.org/10.1242/dev.067702).
- A live Nanog:H2B-GFP reporter showed irreversible commitment in vivo. A period of apoptosis coincides with fate choice and is followed by a burst of Epi proliferation. Occasional PrE→Epi transitions were seen, but never Epi→PrE. ICM cells commit in <24 h. NANOG half-life is ~4 h and the H2B-GFP reporter half-life is <4–6 h, so reversals would have been detectable — [Xenopoulos et al. 2015, Cell Rep, PMID 25753417](https://doi.org/10.1016/j.celrep.2015.02.010).
- Saiz et al. found that DP progenitors commit asynchronously. Only DP cells respond to FGF4 or MEK/FGFR inhibitors. Once committed, PrE and Epi cells no longer respond to extracellular FGF4 in vivo. The outcome of a timed modulation is predicted by the size of the remaining DP pool — [Saiz et al. 2016](https://doi.org/10.1038/ncomms13463).
- In wild-type embryos, both lineages are specified within a short period, up to ~100 cells. FGF4 (500 ng/ml) applied from E3.5 for 24 h did *not* give pan-ICM GATA6, and 1 µM PD0325901 at E3.5 did not remove GATA6 — [Schrode et al. 2014, Dev Cell, PMID 24835466](https://doi.org/10.1016/j.devcel.2014.04.011). This conflicts with the later conversion reported by Yamanaka et al. 2010 and with the late FGF/ERK-inhibition window of Bessonnard et al. 2017 **[Contested]**.
- Kim-Yip et al. imaged endogenous reporters live in unperturbed embryos. A trajectory switch (GATA6 decreasing again, giving "secondary Epi") occurs only within a defined window during the 32→64-cell divisions — [Kim-Yip et al. 2025, Curr Biol, PMID 40749677](https://doi.org/10.1016/j.cub.2025.07.031).
- No fate switching was detected between E3.5 and E4.5, while Epi and PrE physically sort. Moghe et al. conclude that fate and proportion are fixed during sorting — [Moghe et al. 2025, Nat Cell Biol, PMID 39966670](https://doi.org/10.1038/s41556-025-01618-9).
- **[Single study / emerging]** When experimentally challenged, the E3.5 PrE (made by FGF4 treatment of 8-cell embryos for 24 h, then immunosurgery) regenerated TE in 63.6% of embryos, against 79.2% of controls and only 29% of PD03-converted all-Epi ICMs. The PrE alone could regenerate a complete blastocyst. PrE commitment is held back by JAK/STAT signalling and OCT4 — [Linneberg-Agerholm et al. 2024](https://doi.org/10.1016/j.cell.2024.05.051).

### Inferences
- For simulation, a defensible baseline timeline (staged by cell number) has four steps: (i) co-expression to ~32 cells; (ii) progressive, asynchronous resolution, mostly between 32 and ~100 cells, with the DP fraction falling roughly linearly with stage; (iii) a fixed ~60:40 PrE:Epi composition from >100 cells; (iv) sorting complete in most embryos above ~100 cells.
- "Commitment" depends on the assay. Marker exclusivity (E3.5–3.75) comes earlier than resistance to FGF manipulation, which is lost cell by cell up to ~E4.0. Loss of multilineage potential under strong perturbation comes later still, peri-implantation, especially for PrE. A model should separate *specification state* from *competence to respond to FGF*.
- The asymmetry in reversals (PrE→Epi possible, Epi→PrE not observed) argues against a perfectly symmetric toggle switch for the late dynamics.

### Gaps
- Only the abstract of Grabarek et al. 2012 was accessible (the PMC body did not parse), so the exact stage at which Epi-precursor plasticity is lost could not be extracted.
- The full text of Chazaud et al. 2006 was not read, so quantitative lineage-tracing numbers from that paper are not given here.
- The timing of SOX7 onset by cell number was not found in an accessible text.

## 2. Mechanism: FGF4 → FGFR1/FGFR2 → MEK/ERK, inhibitor and FGF4 experiments, and windows of responsiveness

### Takeaway
**[Consensus]** In the core mechanism:
- FGF4, secreted first by a subset of uncommitted ICM cells and then by Epi cells, signals through FGFR1 (all ICM cells) and FGFR2 (PrE-biased cells, later) via GRB2/MEK/ERK.
- This maintains and raises GATA6 and drives the PrE programme. It also limits NANOG.
- Blocking the pathway from the 8-cell stage turns the whole ICM into NANOG+ Epi. Saturating FGF4 turns it all into GATA6+ PrE.
- FGF4 dose is limiting and sets the PrE:Epi proportion.

**[Contested]** The responsiveness windows: exogenous FGF4 is effective mainly before ~E3.25–E3.5, while inhibition remains effective up to ~E3.75–E4.0, with peak sensitivity in a ≤4 h window just before E3.75. The direct targets of ERK are also debated: GATA6 first or NANOG first.

### Cited Findings
- Grb2-null embryos form no PrE. They lose Gata6 and all ICM cells are Nanog+ — [Chazaud et al. 2006](https://doi.org/10.1016/j.devcel.2006.02.020).
- MEK/ERK blockade from the 8-cell stage does not prevent blastocyst formation but suppresses hypoblast (PrE). ICM size is not reduced, NANOG is expressed throughout the ICM, and these cells contribute to germline chimaeras. Dissociated late-blastocyst ICMs gave up to 12 ES-cell clones per embryo in 2i — [Nichols et al. 2009, Development, PMID 19710168](https://doi.org/10.1242/dev.038893).
- Yamanaka et al. found no clear link between lineage history from the 8-cell stage and ICM fate. FGFR/MEK inhibition shifts ICM cells to Epi and exogenous FGF shifts them to PrE. They proposed stochastic, progressive, FGF/MAPK-dependent specification — [Yamanaka et al. 2010](https://doi.org/10.1242/dev.043471).
- Fgf4 null ICMs are normal in size but lack PrE entirely and are all NANOG+ at implantation. An initial period of widespread Epi/PrE marker co-expression still occurs without FGF4, so FGF4 is needed for restriction, not initiation. Fgf4 heterozygotes have more NANOG+ and fewer GATA6+ cells. Sustained exogenous FGF4 either had no effect or converted all ICM cells to GATA6+ PrE, depending on dose — [Kang et al. 2013, Development, PMID 23193166](https://doi.org/10.1242/dev.084996).
- FGF4 is a limiting factor. There is a maternal Fgf4 contribution, but it is dispensable. Exogenous FGF4 raised PrE proportions progressively and dose-dependently, whatever the embryo's genotype — [Krawchuk et al. 2013, Dev Biol, PMID 24063807](https://doi.org/10.1016/j.ydbio.2013.09.023).
- **Receptors [Consensus since 2017; revised the earlier FGFR2-centric model]:**
  - Fgfr1 is expressed in all early ICM cells (E3.25, ~32 cells). Fgfr2 is PrE-biased from E3.5 (65–100 cells).
  - FGFR1, not FGFR2, is critical for PrE identity and also constrains NANOG levels in Epi.
  - Fgfr1−/− embryos had 0–50% PrE at mid-blastocyst. Loss of Fgfr2 delays PrE specification but does not reduce PrE numbers in late blastocysts.
  - Fgfr1−/−;Fgfr2−/− embryos lack PrE, phenocopying Fgf4 and Grb2 mutants. FGFR1 alone is enough for exogenous FGF to force all ICM cells to PrE.
  - The study profiled 534 single ICM cells.
  — [Kang et al. 2017, Dev Cell, PMID 28552559](https://doi.org/10.1016/j.devcel.2017.05.003).
- Independent knock-in reporters show Fgfr1 in all blastocyst cells and Fgfr2 restricted to extraembryonic lineages, including the PrE. Double loss prevents PrE, and FGFR1 plays the more prominent role — [Molotkov et al. 2017, Dev Cell, PMID 28552557](https://doi.org/10.1016/j.devcel.2017.05.004).
- An FGFR2-eGFP reporter is present at the late 8-cell stage but absent or reduced in the early-blastocyst ICM. It is only weakly correlated with GATA6 early, with the correlation rising later. This supports a *maintenance* rather than *initiation* role for FGFR2 — [Goissis et al. 2023, PLoS One, PMID 37471320](https://doi.org/10.1371/journal.pone.0279515).
- **Windows of responsiveness [Contested in detail]:**
  - Exogenous FGF4 strongly affects specification between E2.75 and E3.25: co-expressing cells fall from 72.4% to 23.3%, and GATA6+ cells rise from 11% to 72%. It has little effect from E3.25 to E3.75 and none from E3.75 to E4.5.
  - FGF/ERK inhibition (PD173074 + PD0325901) has no effect from E2.75 to E3.25. From E3.25 to E3.75 it makes 100% of cells NANOG+ (against 48% in controls). From E3.75 to E4.5 it raises NANOG+ cells from 46% to 77.2%.
  - Epi progenitors arise before PrE progenitors. In 8 h of culture from E3.25, co-expressing cells fall from 77% to 10%, and Epi progenitors reach 50% of inner cells within the first 4 h.
  - A 4 h FGF/ERK inhibition just before E3.75 is enough to convert the ICM to Epi. This conversion needs transcription (blocked by flavopiridol) and proteasome activity (MG132).
  — [Bessonnard et al. 2017, Sci Rep, PMID 28947813](https://doi.org/10.1038/s41598-017-12120-0).
- Saturating FGF4 (1 µg/ml) or MEKi (1 µM PD0325901) for 48–72 h from the 8-cell stage gives an all-PrE or all-Epi ICM. FGFR inhibitors (AZD4547 1 µM, SU5402 20 µM) mimic MEKi. Embryos released from 30 h of MEKi (~60 cells) regenerate a GATA6+ PrE because DP cells remain. FGF4 also reduces OCT4 specifically in PrE cells — [Saiz et al. 2016](https://doi.org/10.1038/ncomms13463).
- GATA6 is required downstream of FGF. Gata6−/− embryos do not respond to 500–1000 ng/ml FGF4 or FGF2 given for 48 h from E2.5: FGF4 is instructive, but GATA6 is needed to execute the PrE programme — [Schrode et al. 2014](https://doi.org/10.1016/j.devcel.2014.04.011).
- Mosaic Nanog knockdown is enough to induce PrE fate cell-autonomously. RTK dependence of Gata6 is initially direct but later indirect, via repression of Nanog — [Frankenberg et al. 2011](https://doi.org/10.1016/j.devcel.2011.10.019).
- **[Single study / emerging]** Live imaging of endogenous NANOG-mCherry/GATA6-eGFP showed that the first response to FGF/ERK is a *rise in GATA6* from the late 32-cell stage. The NANOG response trails behind. Under MEKi, GATA6-eGFP did not rise (p = 2.97 × 10⁻⁵ against p = 0.1 for NANOG). This contrasts with ESCs, where ERK destabilises NANOG directly — [Kim-Yip et al. 2025](https://doi.org/10.1016/j.cub.2025.07.031).
- In ESCs, MAPK signalling has two successive roles. It must first be inhibited to make the PrE programme accessible to GATA factors. Its level then sets the GATA-factor threshold for PrE differentiation, and so the proportion of PrE cells — [Schröter et al. 2015, Development, PMID 26511924](https://doi.org/10.1242/dev.127530).
- **Pathway readouts and feedback regulators:**
  - pERK is found in ICM precursors, PrE and mature Epi. DUSP4 depends on ERK in PrE. ETV5 is mainly in Epi and needs NANOG, not ERK directly.
  - Fgf4 and Etv5 are absent in Nanog mutants. The authors propose that NANOG induces Fgf4 (to make neighbours PrE) and Etv5 (to protect Epi from autocrine FGF).
  — [Azami et al. 2019, Development, PMID 31320324](https://doi.org/10.1242/dev.177139).
- Etv5−/− embryos have reduced PrE (57–63% Epi : 37–43% PrE in late blastocysts) and raised NANOG. Etv4/5 double loss delays naïve-pluripotency exit and Epi maturation, causing later AVE migration defects — [Simon et al. 2025, Development, PMID 40007475](https://doi.org/10.1242/dev.204278).
- A Spry4^H2B-Venus transcriptional FGF/ERK reporter marks the ICM and is abolished by genetic or chemical disruption of FGF/ERK — [Morgani et al. 2018, Dev Biol, PMID 29964027](https://doi.org/10.1016/j.ydbio.2018.06.017).
- **[Single study / emerging]** The blastocyst lumen may concentrate FGF4. FGF4 is present in early microlumina. Injecting FGF4 into the lumen speeds specification and partially rescues the reduced specification seen in embryos with smaller cavities — [Ryan et al. 2019](https://doi.org/10.1016/j.devcel.2019.10.011).

### Inferences
- In a model, FGF4 should be produced by uncommitted and Epi-biased cells (high NANOG/SOX2, low GATA6) and received through a pan-ICM receptor (FGFR1). FGFR2 can be treated as a later PrE-maintenance amplifier, not the initiating receptor. Older models (Bessonnard 2014, Tosenberger 2017) have FGFR2 as the receiver; this is outdated after Kang/Molotkov 2017.
- Two windows emerge: FGF4 sufficiency is early, inhibitor sensitivity is late. A model where competence to *gain* PrE fate closes earlier than competence to *revert* to Epi would reproduce both. This is consistent with the PrE→Epi asymmetry in Section 1.

### Gaps
- The in vivo diffusion range of FGF4 has not been measured directly. Estimates come from ESC co-cultures (see Section 5).
- It remains unclear why Schrode et al. 2014 saw no conversion with FGF4 or MEKi applied at E3.5, while Bessonnard et al. 2017 saw strong late inhibitor effects. Strain, dose or staging differences are possible, but no paper resolving this was found.

## 3. Transcription-factor network and modulating pathways

### Takeaway
**[Consensus]** The network core:
- NANOG and GATA6 are mutually antagonistic, and each is required for its own lineage.
- Gata6−/− ICMs become all-Epi. Gata6+/− embryos have fewer and slower-forming PrE.
- Nanog−/− ICMs fail to make Epi, and PrE maturation fails non-cell-autonomously because Fgf4 is lost.
- Nanog;Gata6 double knockouts stay in an uncommitted progenitor state.
- NANOG and GATA6 co-bind most shared enhancers in the co-expressing state.

**[Emerging]** Additional inputs modulate competence and timing: SOX2 and OCT4, ETV4/5, Wnt/TCF7L1/β-catenin, PI3K/AKT, p38-MAPK, JAK/STAT, the cell cycle, and lactate.

### Cited Findings
- Gata6−/− ICM cells all become Epi. Gata6+/− embryos show a dose-sensitive phenotype with fewer PrE cells and precocious Epi specification — [Bessonnard et al. 2014, Development, PMID 25209243](https://doi.org/10.1242/dev.109678).
- Gata6−/− embryos express NANOG in all cells from the 8-cell stage onward. NANOG falls and narrows in range earlier in Gata6−/− ICMs (at 64–128 cells, against >128 cells in wild type). Gata6+/− embryos have fewer PrE cells, slower commitment and more lingering DP cells. GATA6 dose sets both the rate and the probability of PrE specification — [Schrode et al. 2014](https://doi.org/10.1016/j.devcel.2014.04.011).
- **Nanog-null phenotype [Contested wording]:**
  - Nanog-mutant ICMs lack or strongly reduce GATA4, so loss of Nanog does not cause precocious endoderm. Nanog-null cells can still form PrE in chimaeras, which implies a non-cell-autonomous requirement — [Messerschmidt & Kemler 2010, Dev Biol, PMID 20435031](https://doi.org/10.1016/j.ydbio.2010.04.020).
  - Gata6 is maintained in Nanog-null embryos, but SOX17 and GATA4 require FGF4 from Nanog-expressing cells — [Frankenberg et al. 2011](https://doi.org/10.1016/j.devcel.2011.10.019).
  - Bessonnard et al. summarise this as "in absence of Nanog, all ICM cells adopt a PrE identity" — [Bessonnard et al. 2014](https://doi.org/10.1242/dev.109678).
- Nanog;Gata6 double-KO ICM cells differentiate into neither PrE nor Epi. They keep SOX2/PECAM1 and heterogeneous KLF4/SOX21. NANOG appears to promote SOX2–OCT4 and SOX2–KLF4 interactions (proximity-ligation foci), coordinating pluripotency gene expression. The authors infer that FGF acts downstream of Epi specification — [Allègre et al. 2022](https://doi.org/10.1038/s41467-022-30858-8).
- In the co-expressing state, GATA6 and NANOG co-bind the vast majority of Epi and PrE enhancers, in GATA6-induced ESCs and in blastocysts. Epi TFs are then evicted and chromatin and enhancer–promoter contacts remodelled. Chromatin accessibility changes start within 2 h of GATA6 induction, and a PrE-precursor-like state is reached by 16 h. In late blastocysts GATA6 still binds Epi CREs (e.g. Esrrb), presumably to repress them — [Thompson et al. 2022, Nat Commun, PMID 35871075](https://doi.org/10.1038/s41467-022-31938-5).
- **Modulating pathways:**
  - PI3K/AKT is constitutively active in preimplantation embryos. It maintains NANOG and confers FGF4 responsiveness, making it an upstream permissive regulator of both Epi and PrE specification — [Geiselmann et al. 2025, Dev Cell, PMID 39461340](https://doi.org/10.1016/j.devcel.2024.10.001).
  - p38-MAPK (Mapk14/11) acts downstream of FGFR and Tak1. It is needed before E3.75 for uncommitted cells to fully enter PrE, whereas Erk1/2 activity can be restricted to after E3.75 — p38 "enables", ERK "drives" — [Thamodaran & Bruce 2016, Open Biol, PMID 27605380](https://doi.org/10.1098/rsob.160190).
  - The p38 effect is ICM-autonomous, not secondary to cavity size — [Bohuslavová et al. 2026, Reproduction, PMID 41689192](https://doi.org/10.1093/reprod/xaag023).
  - Wnt/TCF7L1 repression of naïve and formative pluripotency genes (including Otx2 and Lef1) promotes PrE. Tcf7l1 deletion abrogates PrE — [Athanasouli et al. 2023, Nat Commun, PMID 36869101](https://doi.org/10.1038/s41467-023-36914-1).
  - β-catenin acts alongside FGF/ERK to guide cells toward PrE and stabilises GATA6/GATA4. Its inhibition delays PrE — [Lilao-Garzón et al. 2026, PLoS One, PMID 41790751](https://doi.org/10.1371/journal.pone.0344295).
  - LIF/JAK/STAT3 keeps early PrE uncommitted and plastic, together with OCT4 — [Linneberg-Agerholm et al. 2024](https://doi.org/10.1016/j.cell.2024.05.051).
  - Lactate rises preferentially in PrE precursors. It reciprocally reinforces paracrine FGF signalling from Epi, forming an intercellular positive feedback loop needed for PrE — [Hu et al. 2025, Cell Prolif, PMID 40579118](https://doi.org/10.1111/cpr.70088).
- **Cell cycle coupling:**
  - A subset of mitoses gives both daughters a 1–4 h pulse of ERK *inactivity*, which correlates with higher endpoint NANOG. In ESCs, ERK inhibition stabilises NANOG protein after mitosis (G1) — [Pokrass et al. 2020, Dev Cell, PMID 33091369](https://doi.org/10.1016/j.devcel.2020.09.013).
  - During PrE differentiation of ESCs, G1 lengthens, roughly doubling. In vivo at E4.5, Epi cells are mostly in S phase, while almost half of PrE cells are in G1 — [Perera et al. 2022, eLife, PMID 35969041](https://doi.org/10.7554/eLife.78967).
- Reviews summarising the network include [Chazaud & Yamanaka 2016, Development, PMID 27048685](https://doi.org/10.1242/dev.128314), [Chowdhary & Hadjantonakis 2022, Phil Trans R Soc B, PMID 36252215](https://doi.org/10.1098/rstb.2021.0252), [Athanasouli et al. 2025, Life Sci Alliance, PMID 39779220](https://doi.org/10.26508/lsa.202403091), and [Kim-Yip et al. 2026, Development review, PMID 42554498](https://doi.org/10.1242/dev.205485).

### Inferences
- The minimal intracellular circuit consistent with these genetics has four elements: NANOG ⊣ GATA6 and GATA6 ⊣ NANOG (mutual repression, with GATA6 dosage-sensitive); NANOG → FGF4 (directly or via SOX2); ERK → GATA6 up (first) and → NANOG down (indirect, GATA6-dependent); and a third "uncommitted" state that needs neither factor (the DKO stays progenitor). This supports a tristable or "ICM-state-retaining" design over a purely bistable one.
- A GATA6:NANOG *ratio* readout, rather than absolute levels, is suggested by Schrode et al. 2014 and by Pokrass et al. 2020, where the GATA6/NANOG ratio correlates with ERK at mitotic exit (r² = 0.332).

### Gaps
- Quantitative kinetic parameters for embryos (protein half-lives other than the ~4 h for NANOG cited by Xenopoulos et al. 2015, or Hill coefficients) were not found in an embryo context.
- Whether SOX2 directly sets Fgf4 levels in the first ("primary") Epi cells in vivo is proposed but not proven (Kim-Yip et al. 2025).

## 4. Early bias (lineage history, timing of internalisation) vs stochastic noise plus FGF feedback; single-cell transcriptomics

### Takeaway
**[Contested → converging]** The emerging synthesis is "biased but not determined."
- Cells internalised at different waves (8→16 vs 16→32) differ in Fgf4/Fgfr2 levels and in fate tendency, and the earliest ICM lineages (early SOX2+) tend to give a "primary Epi."
- But ICM cells keep unrestricted potential, and lineage history does not determine fate.
- Stochastic cell-to-cell variability (in NANOG, Fgf4 and other pluripotency genes), independent of FGF4, is amplified by FGF4/ERK reinforcement into two lineages.

Single-cell transcriptomics shows initially indistinguishable ICM cells at E3.25 and two clusters by E3.5. Fgf4/Fgfr2 are the earliest differentially expressed pair, with Fgf4 bimodal at E3.25.

### Cited Findings
**Bias from lineage history**
- In unmanipulated embryos traced live, ICM cells have unrestricted potential. Cells internalised in the first wave are biased toward Epi, while those internalised in the next two waves are strongly biased toward PrE. Second-wave cells upregulate Gata6 and Sox17, and mispositioned cells can sort — [Morris et al. 2010, PNAS, PMID 20308546](https://doi.org/10.1073/pnas.0915063107).
- Second-wave cells express more Fgfr2, and upregulating Fgfr2 biases cells toward PrE. The strength of the bias depends on how many cells the first wave produced and on FGF levels — [Morris et al. 2013, Open Biol, PMID 24258274](https://doi.org/10.1098/rsob.130104).
- Allocation is "biased but not determined" by the round of asymmetric division. Fgf4/Fgfr2 differences between primary and secondary inner cells reflect the number of cells expressing these genes. In aggregates, fate depends on the number of cells generated in each wave as well as on timing — [Krupa et al. 2014, Dev Biol, PMID 24041854](https://doi.org/10.1016/j.ydbio.2013.09.008).
- ICM cells sequestered early (prevented from TE differentiation after the 4th cleavage) are biased to Epi, with reduced Dab2/Lrp2 and membrane Fgfr2. This suggests the first two decisions are not independent — [Mihajlović et al. 2015, Sci Rep, PMID 26461180](https://doi.org/10.1038/srep15034).
- **[Single study / emerging; reconciling]** Kim-Yip et al. obtained complete lineage trees from the 8/16- to the 64/80-cell stage (7 embryos, 155 ICM lineages; plus 5 embryos with a SOX2 reporter, 137 traces).
  - In 5/7 embryos, one or two 16-cell-stage cells gave 75–100% Epi progeny ("primary Epi"). In 3/4 analysable embryos this lineage came from an early SOX2-expressing cell.
  - Primary Epi cells induce GATA6 in other ICM cells via FGF.
  - Among those cells, lower NANOG at the 32-cell stage biases toward PrE, while higher NANOG biases toward switching to "secondary Epi."
  - NANOG fluctuations were not correlated with onset time, cell-cycle length or SOX2, consistent with stochastic NANOG.
  — [Kim-Yip et al. 2025](https://doi.org/10.1016/j.cub.2025.07.031).

**Stochastic heterogeneity plus reinforcement**
- No clear link between developmental history from the 8-cell stage and later fate was found by live tracing — [Yamanaka et al. 2010](https://doi.org/10.1242/dev.043471). This conflicts with Morris et al. 2010 **[Contested]**.
- Ohnishi et al. profiled 66 single ICM cells by microarray (plus 137 by qPCR) at E3.25 (32–50 cells), E3.5 and E4.5. Cells are initially indistinguishable: E3.25 cells do not reproducibly cluster, while E3.5 cells fall into two clusters. Early lineage markers show no correlation, and a hierarchy appears only in late blastocysts — [Ohnishi et al. 2014](https://doi.org/10.1038/ncb2881).
- Fgf4 is bimodal at E3.25, the earliest stage. In Fgf4−/− embryos, differentiation of *both* PrE and Epi stalls. Fgf4−/− cells are distinct from wild-type Epi and lose the NANOG/GATA6/FGFR2 correlations. Initial gene-expression variability is unchanged without FGF4 (SD of log2 expression of the 100 most variable genes: 1.7 ± 1.2 in WT against 1.5 ± 1.2 in Fgf4−/−). The proposed model is stochastic heterogeneity followed by signal reinforcement — [Ohnishi et al. 2014](https://doi.org/10.1038/ncb2881).
- Morulae co-express lineage TFs. By 64 cells three types are distinguishable. Inverse correlation of Fgfr2/Fgf4 in the early ICM follows Id2 and Sox2 (the earliest outer and inner markers). The study profiled 48 genes in >500 cells from zygote to blastocyst — [Guo et al. 2010](https://doi.org/10.1016/j.devcel.2010.02.012).
- ICM progenitors show random cell-to-cell variability in pluripotency markers, independent of NANOG, GATA6 and FGF. NANOG then coordinates these markers in a subset of cells, "implying a stochastic mechanism" — [Allègre et al. 2022](https://doi.org/10.1038/s41467-022-30858-8).
- scRNA-seq from E3.5 to E6.5 suggests elevated transcriptional noise at E3.5 — [Mohammed et al. 2017, Cell Rep, PMID 28768204](https://doi.org/10.1016/j.celrep.2017.07.009).
- A gut-endoderm atlas of 112,217 single cells includes the emergence of PrE and its sister Epi from the blastocyst — [Nowotschin et al. 2019, Nature, PMID 30959515](https://doi.org/10.1038/s41586-019-1127-1).
- During TE/ICM segregation, scRNA-seq shows the TE transcriptional profile stabilising earlier than the ICM. ICM cells can regenerate TE up to the early blastocyst — [Posfai et al. 2017, eLife, PMID 28226240](https://doi.org/10.7554/eLife.22906).
- [Posfai et al. 2021, Nat Cell Biol, PMID 33420491](https://doi.org/10.1038/s41556-020-00609-2) is a totipotency-criteria paper. Its abstract does not address Epi/PrE heterogeneity (see Gaps).
- **[Emerging]** A model analysis (Robert et al. 2022) compared variance-to-mean ratios with experimental data. It points to the NANOG synthesis rate as the likely initial source of heterogeneity — [Robert et al. 2022, Interface Focus, PMID 35865503](https://doi.org/10.1098/rsfs.2022.0010).
- In ESC-derived PrE differentiation, primed subpopulations are selectively expanded through cell-cycle and survival differences. FGF/ERK also drives inheritance of similar cell cycles among sisters and cousins — [Perera et al. 2022](https://doi.org/10.7554/eLife.78967).
- Agent-based modelling of ICM organoids shows that same-fate clusters can arise from fate heredity during division alone — [Liebisch et al. 2020, Sci Rep, PMID 33376253](https://doi.org/10.1038/s41598-020-80141-3).
- A recent review frames the field as stochastic processes *and* positional history initiating specification — [Kim-Yip et al. 2026](https://doi.org/10.1242/dev.205485).

### Inferences
- A model should allow two independent heterogeneity sources: (i) a modest history-linked bias (early-internalised or early-SOX2 cells start with higher NANOG/FGF4 output, or lower FGFR2); (ii) stochastic NANOG and Fgf4 variability, present regardless of FGF4. FGF4 reinforcement then amplifies small asymmetries. Neither source alone determines individual fate. The population ratio is set by the feedback (Section 5).
- The "primary Epi → induces PrE → secondary Epi" sequence (Kim-Yip 2025) matches the Bessonnard 2014 model prediction that early induction of a subset into Epi initiates the salt-and-pepper pattern. It also matches the Bessonnard 2017 finding that Epi progenitors appear before PrE progenitors.

### Gaps
- Morris et al. 2010 and Krupa et al. 2014 give numerical bias strengths (e.g. % of first-wave cells becoming Epi), but these were not extracted; only the abstracts were read.
- Posfai et al. 2021 contains preimplantation scRNA-seq, but how it bears on Epi/PrE variability could not be confirmed from the abstract.

## 5. Cell-number control, scaling of lineage size, and ERK signalling dynamics (live reporters)

### Takeaway
**[Consensus]** ICM composition (~60% PrE : 40% Epi) is held across a roughly fourfold range of embryo or ICM sizes.
- This is achieved by incremental, asynchronous allocation of DP progenitors, with fate coupled to lineage size through FGF4 from Epi cells.
- Adding Epi-like cells (ESCs) or Epi-only (Gata6−/−) cells pushes host progenitors toward PrE. Ablating one lineage biases remaining progenitors toward the ablated lineage, with declining efficacy later in development.

Live ERK-KTR reporters show:
- ERK activity in all ICM cells, rising with stage.
- Higher, more sustained ERK in PrE; lower baseline with sporadic pulses in Epi.
- Brief post-mitotic ERK-off pulses linked to higher NANOG.

FGF4 acts over short range in ESC models (nearest and second-nearest neighbours). Whether the embryo integrates FGF locally or ICM-wide is **[Contested]**.

### Cited Findings
**Scaling and robustness of lineage composition**
- Half-size and double-size embryos have the same PrE:Epi proportion as controls. The average 3:2 PrE:Epi ratio (55–60% PrE to 45–40% Epi) is maintained across culture times (15–48 h) despite ICM shrinkage in culture. The TE:ICM ratio is constant across stages. Incremental allocation of DP cells is proposed as the substrate of tissue-size control — [Saiz et al. 2016](https://doi.org/10.1038/ncomms13463).
- **Chimaera tests [Saiz et al. 2020, eLife, PMID 32720894](https://doi.org/10.7554/eLife.56079):**
  - In wt↔GFP+ chimaeras, each component contributes proportionally to all ICM types, so fate is not determined by origin.
  - In Gata6−/−↔wt chimaeras, wild-type cells shift toward PrE. With ≥40% mutant cells (<60% wt), wild-type cells contribute almost exclusively to PrE.
  - ESC chimaeras were stratified by the ESC compartment relative to control Epi (1× Epi = 5–10 cells). Extra Epi-equivalent cells shift host progenitors away from Epi.
  - At 4× Epi, ICM composition approaches that of Gata6+/− or Fgf4+/− blastocysts (~40% PrE : 60% Epi), which are viable and fertile.
  - Laser ablation of PrE or Epi biases progenitors toward the targeted lineage, with declining ability to restore the ratio at later stages. 100% PrE ablation (N = 3) was not compensated.
  - In Fgf4−/− hosts, wild-type ESCs rescue PrE in proportion to ESC number, but Fgf4−/− ESCs do not. FGF4 is therefore the readout of lineage size.
- **[Single study / emerging]** In size-manipulated blastocysts (2/8× to 4×), the PrE proportion stayed fixed at 0.599 ± 0.006. Linear-fit PrE fractions were 0.595 ± 0.005 (mouse), 0.694 ± 0.011 (monkey) and 0.569 ± 0.024 (human). A geometric argument shows that 60% PrE maximises the probability of a gap-free PrE monolayer at mouse ICM size. That probability is 82.5% at normal size; 40% PrE gives gaps and 80% gives multilayers — [Moghe et al. 2025](https://doi.org/10.1038/s41556-025-01618-9).
- FGF4 dosage studies: Fgf4+/− embryos have more Epi and fewer PrE [Kang et al. 2013](https://doi.org/10.1242/dev.084996). The PrE fraction is FGF4-dose-dependent [Krawchuk et al. 2013](https://doi.org/10.1016/j.ydbio.2013.09.023).
- In ESC/8-cell chimaeras, both Fgf4+/+ and Fgf4−/− ESCs displace host cells from the Epi. Only Fgf4−/−-ESC chimaeras had reduced PrE and more TE. A compartment ODE model fitted by ABC preferred one with PrE feedback onto ICM specification (Bayes factor ~17), and a crowding-plus-FGF4 model for chimaeras (Bayes factor ~45). The baseline TE:unspecified-ICM split was 65%:35% — [Strawbridge et al. 2025, Development, PMID 40446208](https://doi.org/10.1242/dev.204518).
- Exogenous FGF4 directs all host blastomeres to PrE without affecting ESC localisation, giving pure ESC-derived Epi and mice — [Soszyńska et al. 2024, Theriogenology, PMID 38603966](https://doi.org/10.1016/j.theriogenology.2024.03.017).
- In 8-cell ↔ ICM chimaeras, downregulating FGFR1/FGFR2 in the 8-cell component inverts the PrE:Epi proportion — [Krawczyk et al. 2022, Open Biol, PMID 36382369](https://doi.org/10.1098/rsob.220193).
- PDGF signalling expands PrE. Pdgfra mutants have fewer PrE cells, worse in delayed implantation, and more Epi cells, suggesting PrE feeds back on Epi size — [Artus et al. 2010](https://doi.org/10.1242/dev.050864).

**FGF4 signalling range (ESC model) [Single study for the numbers]**
- Raina et al. measured FGF4 range in ESC co-cultures using a Spry4 reporter:
  - Reporter response around FGF4-producing cells: a plateau of ~14.4 µm, then exponential decay with length ~11 µm.
  - Nearest-neighbour distance 14.0 ± 3.2 µm; second-nearest 25.5 ± 5.3 µm. FGF4 thus mainly couples nearest and second-nearest neighbours.
  - Proportions were insensitive to medium volume, i.e. the ligand acts locally rather than through the bulk medium.
  - Wild-type cells buffered proportions over a wide range of initial GATA4-mCherry induction. Communication-deficient Fgf4-mutant cells, rescued with a fixed FGF4 dose, did not.
  - Isolated PrE-like cells re-established mixed populations. The authors draw a parallel with Delta–Notch lateral inhibition.
  — [Raina et al. 2021, Development, PMID 34651174](https://doi.org/10.1242/dev.199926).
- In embryos, spatial statistics favoured a distance-based signal integrating information from the whole ICM over nearest-neighbour signalling. Fischer et al. note that FGF4 range in the embryo is unmeasured — [Fischer et al. 2023](https://doi.org/10.1016/j.isci.2023.108106).
- ERK-KTR activity is correlated between cells within 20 µm (25 embryos), and cell movement scrambles daughter positions. On this basis Raju & Siggia argue FGF can be treated as spatially uniform but time-dependent across the ICM — [Raju & Siggia 2024, Development, PMID 38563517](https://doi.org/10.1242/dev.202467). **[Contested]** local versus global integration.

**ERK dynamics [Consensus on qualitative picture; two independent reporter lines]**
- Simon et al. made a targeted ERK-KTR mouse line:
  - All ICM cells relay FGF/ERK signals, with varying duration and magnitude. ERK activity rises with stage from E3.5 to E4.25.
  - In early blastocysts, single-cell ERK activity rose by 18% over 2 h, against +0.6% in mid-blastocysts.
  - PrE cells have higher mean and sustained ERK. Epi cells have lower baseline with sporadic pulses.
  - Exogenous FGF4 raises the baseline and moderately increases pulse frequency.
  - ERK in cells that become PrE tracks population-level FGF4 (paracrine), while ERK in DP and Epi cells (Fgf4 producers) does not.
  - Embryo-to-embryo variability is marked.
  — [Simon et al. 2020](https://doi.org/10.1016/j.devcel.2020.09.030).
- Pokrass et al. made an independent ERK-KTR transgenic line:
  - ERK is primarily active in ICM and TE because of FGF. ERK-inactive cells are rare: 11.8% of cells at E3.5 and 12.1% at E4.5.
  - Over 12 h of imaging, ERK rises approaching mitosis. At mitotic exit it bifurcates: daughters either resume high ERK or get a 1–4 h ERK-off pulse, and the latter end with higher NANOG and lower GATA6.
  - Mother-cell ERK level predicts daughter behaviour.
  - Inhibiting APC/C (APCCDH1) increased DP cells.
  — [Pokrass et al. 2020](https://doi.org/10.1016/j.devcel.2020.09.013).
- Fixed pERK immunostaining shows activity in ICM precursors, PrE and mature Epi — [Azami et al. 2019](https://doi.org/10.1242/dev.177139).
- **[Single study]** A spatial-stochastic model fitted by simulation-based inference found that FGF4 signalling (autocrine plus paracrine) reduces proportioning errors by 10–20% relative to a cell-autonomous system. Proportioning stays robust when <25% of the ICM has perturbed initial conditions — [Ramirez Sierra & Sokolowski 2024, PLoS Comput Biol, PMID 39541410](https://doi.org/10.1371/journal.pcbi.1012473).

### Inferences
- The robustness experiments (half/double embryos, chimaeras, ablation, Fgf4−/− rescue by ESC number) point to the same mechanism: PrE recruitment of progenitors is a function of the current Epi (FGF4-producer) fraction, an integral negative feedback on Epi fraction. This is formally a "community effect"/lateral-inhibition-like coupling. The ~60:40 setpoint is a property of the coupling parameters, not of initial conditions.
- Because DP cells are depleted over time, regulative capacity declines with stage (ablation rescue weaker later). Models should make the progenitor pool a finite, shrinking resource.
- Human/monkey/mouse differences in the PrE fraction (0.57/0.69/0.60), together with the geometric optimality argument of Moghe et al., suggest the setpoint may be tuned to ICM geometry. This is speculative and rests on a single study.

### Gaps
- The user mentioned "Fischer et al. 2023" under ERK dynamics. The Fischer 2023 paper found (iScience) concerns spatial pattern and signalling range, not live ERK reporters. No 2023 Fischer ERK-reporter paper was found.
- [Raina, Fabris, Morelli & Schröter 2022, Development] on intermittent ERK oscillations in ESCs is known from background knowledge but was not retrieved or verified here.
- The direct in vivo FGF4 diffusion length, and whether FGF4 accumulates in the lumen at functionally relevant levels, are unmeasured.

## 6. Mathematical models: what they assume and predict (multistability, community effects, position relative to bifurcations/criticality)

### Takeaway
Three families of models exist.

1. **Single-cell multistable GRN models coupled through FGF4** (Bessonnard 2014; De Mot 2016; Tosenberger 2017; Robert 2022/2025).
   - They predict tristability (ICM, Epi, PrE) over a window of FGF4 concentration.
   - Heterogeneity in extracellular FGF4 (or ~10% asymmetric partitioning at division) is enough to break symmetry.
   - Intrinsic TF noise alone causes unrealistic fate switching.
2. **Population-level, communication-generated states** (Stanoev 2021 IHSS; Raina 2021; Saiz 2020).
   - Differentiated types emerge collectively via symmetry breaking (a subcritical pitchfork), with cell number as an effective bifurcation parameter.
   - The system sits just *below* (before) the bifurcation, so growth itself triggers differentiation.
   - The proportions are robust and regenerate after perturbation.
3. **Geometric/landscape models** (Raju & Siggia 2024).
   - They argue for a "heteroclinic flip" bifurcation that does not need parameter tuning, with FGF feedback treated as ICM-wide.
   - They predict late FGF pulses to be most effective.

Mechanical/agent-based models (Krupinski 2011; Nissen 2017; Cang 2021; Moghe 2025; Fischer 2023; Liebisch 2020) add sorting, division and space. **[Contested]** whether the ICM decision is best described as single-cell tristability or a collective symmetry-breaking state.

### Cited Findings
**Bessonnard et al. 2014 (tristable network)**
- The ODE model tracks ERK, NANOG, GATA6, secreted FGF4 and FGFR2. Three stable steady states coexist (ICM, Epi, PrE).
- It reproduces mutant and inhibitor phenotypes.
- It predicts that initial induction of a subset of cells into Epi initiates the salt-and-pepper pattern, and that Gata6+/− embryos specify Epi precociously.
— [Bessonnard et al. 2014](https://doi.org/10.1242/dev.109678).

**De Mot et al. 2016 (origin of tristability, 25-cell simulations)**
- Tristability exists in a range of FGF4 concentrations. A simplified two-cell model and 25-cell population simulations were analysed with bifurcation diagrams.
- Heterogeneity in extracellular FGF4 is predicted to be primary for the salt-and-pepper arrangement.
- TF-expression noise instead produces unrealistic Epi↔PrE switches, and cells that bypass the ICM state.
— [De Mot et al. 2016, Biophys J, PMID 26840735](https://doi.org/10.1016/j.bpj.2015.12.020).

**Tosenberger et al. 2017 (3D multiscale model with division)**
- The model starts from 3–5 inner (In1) cells and adds In2 cells from asymmetric divisions. Perceived FGF4 is the average over a cell and its nearest neighbours.
- GATA6 inhibition of FGF4 secretion is needed for robustness.
- Simulated Gata6−/− and Gata6+/− embryos give 100% and 70% Epi; Nanog−/− gives 100% PrE.
- Without extracellular-FGF4 noise, ~10% asymmetric partitioning of molecules at division suffices to create the salt-and-pepper pattern without fate switching.
- Proportions are robust to division-timing noise. The GRN confers differential plasticity on the fates.
— [Tosenberger et al. 2017, NPJ Syst Biol Appl, PMID 28649443](https://doi.org/10.1038/s41540-017-0017-0).

**Robert et al. 2022 and 2025**
- 2022: in the tristable model, cell–cell coupling creates multiple steady-state fate configurations. Variance-to-mean comparisons point to the NANOG synthesis rate as the initial heterogeneity source — [Robert et al. 2022](https://doi.org/10.1098/rsfs.2022.0010).
- 2025: a toggle switch with auto-activation was analysed systematically. A stable non-differentiated (third) state makes proportions less sensitive to parameter asymmetry and stochastic noise, and prevents transitions after fate acquisition. Moderate noise helps escape from the progenitor state — [Robert et al. 2025, PLoS One, PMID 40106426](https://doi.org/10.1371/journal.pone.0316666).

**Schröter et al. 2015 (bistable switch with MAPK-set threshold)**
- A simple NANOG–GATA mutual-repression circuit in which FGF/MAPK level sets the GATA threshold, and hence the PrE proportion — [Schröter et al. 2015](https://doi.org/10.1242/dev.127530).

**Stanoev, Schröter & Koseska 2021 (population-based symmetry breaking; IHSS)**
- Generic u/v toggle in each cell. u promotes a secreted signal s, and s inhibits u. Coupling is through the neighbourhood-average signal.
- Isolated cells stay in a homogeneous "multilineage-primed" co-expressing state (HSS).
- Coupled cells undergo a *subcritical* pitchfork to an inhomogeneous steady state (IHSS) with mutually exclusive expression. HSS and IHSS coexist before the bifurcation, and saddle-node bifurcations stabilise the IHSS branches.
- Cell number acts as the bifurcation parameter. At the reference parameter, N = 2 stays homogeneous, N = 4 has coexisting HSS and IHSS, and N = 8 has only IHSS; the pitchfork point shifts from α_u ≈ 2.52 (N = 2) to ≈ 2.281 (N = 8). In 94% of stochastic runs, the switch happened at N = 8 after the third cycle.
- With N = 32 and short-range coupling, ratios are reproducible to ≤5% SD. They are robust to broader initial conditions (up to 8% SD) and to noise.
- Separated subpopulations regenerate both types within 1–2 cell cycles. Their final ratios differ by ~6%.
- The paper itself does not predict a specific Epi:PrE ratio.
— [Stanoev et al. 2021, Development, PMID 33472845](https://doi.org/10.1242/dev.197608). Details are from the journal full text (Results); the Discussion was only partly read.

**Raina et al. 2021 (experimental test of the IHSS in ESCs)**
- The NANOG/GATA6/FGF4 model is adapted from Stanoev 2021, with GATA6 downregulating FGF4 production. Bifurcation analysis of N = 2 coupled cells shows an IHSS.
- Experimentally, robust proportions arise from a wide range of initial conditions and are re-established after isolating one type, as the IHSS predicts.
- Short-range FGF4 is the minimal molecular mechanism. Later FGF4-independent sorting follows.
— [Raina et al. 2021](https://doi.org/10.1242/dev.199926).

**Saiz et al. 2020 (minimal growth-factor coupling model)**
- The model is dx_i/dt = α(1+x_iⁿ)ᵐ / [(1+x_iⁿ)ᵐ + (⟨x⟩_i/K)^{2m}] − x_i, with x_i = NANOG in cell i and ⟨x⟩_i its neighbourhood average (FGF4 as a proxy).
- Signalling creates an indirect NANOG–GATA6 mutual inhibition "reminiscent of lateral inhibition." This gives a balanced two-cluster attractor; the symmetric case is 50:50.
- The attractor is robust to perturbations along the trajectory and scales with cell number in 3D simulations.
- It correctly predicts the responses to chimaeras (added lineage-restricted cells) and to laser ablation.
— [Saiz et al. 2020](https://doi.org/10.7554/eLife.56079).

**Raju & Siggia 2024 (geometric model)**
- Generic lineage-level bifurcations were compared. In the "dual cusp," the ICM state loses stability at a point and needs parameter tuning. In the "heteroclinic flip," it loses stability along a line, with no tuning, and involves two decisions: destabilise the ICM, then choose PrE or Epi.
- FGF is modelled as proportional to the summed Epi-ward coordinates of cells, i.e. ICM-wide feedback. The ICM bifurcation is placed around E3.
- The model predicts that FGF pulses have little effect early and maximal effect as cells exit the ICM valley, consistent with the Bessonnard 2017 windows.
- The authors note that Saiz 2020 needed cells initialised at the DP saddle, which they find implausible, though its data fit the flip geometry.
— [Raju & Siggia 2024](https://doi.org/10.1242/dev.202467).

**Spatial-stochastic inference (Ramirez Sierra & Sokolowski 2024)**
- Combined autocrine plus paracrine FGF4 gives robust proportions and a defined time window of sensitivity to exogenous FGF4.
- High initial heterogeneity can *improve* the accuracy and precision of proportioning.
— [Ramirez Sierra & Sokolowski 2024](https://doi.org/10.1371/journal.pcbi.1012473).

**Spatial-pattern models**
- Nearest-neighbour signalling models do not reproduce the measured neighbourhood statistics. Distance-based signalling with a long range (q = 0.85, no division), or a short range with division, fits early and mid embryos — [Fischer et al. 2023](https://doi.org/10.1016/j.isci.2023.108106).
- Clusters can arise from division and inheritance alone — [Liebisch et al. 2020](https://doi.org/10.1038/s41598-020-80141-3).

**Agent-based and mechanical models**
- Differential adhesion between cell types is critical for robust endoderm formation. Either a directional force on PrE cells or blastocoel pressure plus differential adhesion can produce the layer — [Krupinski et al. 2011, PLoS Comput Biol, PMID 21573197](https://doi.org/10.1371/journal.pcbi.1001128).
- Four rules (polarity, cell–cell signalling, differential adhesion, apoptosis) suffice for blastocyst formation and reproduce mutant phenotypes without initial transcriptional variation. A fixed time point for FGF/ERK competence acts as an embryonic clock that enables scaling — [Nissen et al. 2017, PLoS Biol, PMID 28700688](https://doi.org/10.1371/journal.pbio.2000737).
- A 3D model informed by single-cell data infers selective EphA4/EphrinB2 adhesion (fate–location coordination) plus temporal attenuation of FGF signalling — [Cang et al. 2021, PLoS Comput Biol, PMID 33684098](https://doi.org/10.1371/journal.pcbi.1008571).
- Cellular Potts simulations of PrE migration with ECM deposition are presented in [Moghe et al. 2025](https://doi.org/10.1038/s41556-025-01618-9) (see Section 7).

**Model-centred review**
- [Simon, Hadjantonakis & Schröter 2018, WIREs Dev Biol, PMID 29709110](https://doi.org/10.1002/wdev.319) reviews these theoretical approaches. It argues that cell–cell communication exploits and buffers intercellular variability to give reproducible proportions.

### Inferences
- **"Position on a fold / near criticality."**
  - Stanoev 2021 is explicit: the uncoupled or small population sits *before* a subcritical symmetry-breaking pitchfork, and growth in N crosses it, so the embryo is organised near a bifurcation.
  - In the tristable models, the outcome depends on FGF4 lying within the tristable window. The salt-and-pepper split occurs because local FGF4 straddles the boundary where the ICM state loses stability, which is effectively near a saddle-node/fold.
  - Raju & Siggia argue the flip geometry makes this robust without fine-tuning.
  - No study has measured experimentally how close the in vivo system is to such a bifurcation (e.g. via critical slowing down).
- The models make distinguishable predictions:
  - Collective-IHSS models predict regeneration of both types from an isolated pure population. This is confirmed in ESCs (Raina 2021) and partly in embryos (ablation, Saiz 2020).
  - Single-cell tristable models with a stable ICM state predict a persistent progenitor population at low coupling. This is seen in Nanog;Gata6 DKO and Gata6+/−.
  - The flip model predicts timing-dependent responses to FGF pulses.
  - Combining a stable third (ICM) state with population-level IHSS coupling is consistent with the published evidence, though not uniquely so.
- Many models still use FGFR2 as the sole receiver and nearest-neighbour coupling. Both are now questioned (Kang/Molotkov 2017; Fischer 2023; Raju & Siggia 2024).

### Gaps
- Stanoev 2021: equations are images in the HTML and the end of the Discussion was not read. The exact functional forms and any embryo-specific predictions should be checked in the PDF.
- Bessonnard 2014 and De Mot 2016 parameter values and the bounds of the tristable FGF4 window were not extracted (no accessible PMC body for De Mot).
- No model paper found compares quantitatively against the live ERK-KTR dynamics of Simon/Pokrass 2020.

## 7. Sorting into layers: apoptosis, migration, adhesion, polarity (aPKC, Lrp2, Pdgfra), cavity mechanics

### Takeaway
Salt-and-pepper precursors become a PrE monolayer facing the cavity over a deep Epi, between ~E3.75 and E4.5 (80–>100 cells), through several partly redundant processes:
- Retention of PrE cells already at the cavity surface, plus passive incorporation as the cavity expands.
- Selective apoptosis of mispositioned PrE cells.
- Active, actin/RAC1-dependent, aPKC-polarity-dependent directed movement of PrE cells toward the cavity, guided by a self-generated laminin gradient.
- Lower interfacial tension and higher surface fluctuations (blebbing, pERM) in PrE cells.
- Lumen expansion and cavity oscillations that fluidise the ICM.

**[Contested]** Classic differential E-cadherin adhesion is not supported. The extent of active migration is disputed (Moghe 2025 vs Yanagida 2022).

### Cited Findings
- **Live-imaging behaviour of Pdgfra^H2B-GFP cells [Plusa et al. 2008](https://doi.org/10.1242/dev.021519):**
  - 32→64 cells: 72.5% of GFP+ cells starting in the cavity layer stayed there, against 34% of those starting in inner layers.
  - 64→128 cells: 100% (cavity) against 15.8% (inner) kept their position.
  - Most GFP+ cells ending in the cavity layer had started there or been passively incorporated by cavity expansion: 75.4% early and 67.3% late. Only 18% and 31.2% got there through other relocation.
  - Apoptosis was absent at 32→64 cells and rose after 64 cells. It hit 8.1% of cavity-layer GFP+ cells but 48.2% of isolated deep GFP+ cells, and deep survivors often downregulated the reporter.
  — Selective apoptosis plus sorting.
- A large fraction of ICM cells move between surface and deep compartments, mostly through actin-dependent protrusions. Some cells give rise to both lineages. GATA6 is required in surface cells but is not sufficient to reposition deep cells. Wnt9A from the surface ICM helps reposition Gata6+ cells. Modelling suggests PrE formation combines sorting with position-dependent induction — [Meilhac et al. 2009, Dev Biol, PMID 19422818](https://doi.org/10.1016/j.ydbio.2009.04.036).
- aPKC is enriched in PrE precursors before sorting and polarises in an FGF-dependent way once they reach the cavity. aPKC inhibition from mid-blastocyst blocks both sorting into a polarised monolayer and PrE maturation. Sorting and fate progression are interdependent — [Saiz et al. 2013](https://doi.org/10.1242/dev.093922).
- Lrp2, Dab2 and Collagen-IV mark progressive epithelial maturation of pre-PrE cells before polarisation — [Gerbe et al. 2008](https://doi.org/10.1016/j.ydbio.2007.10.048).
- **[Single study / emerging] Moghe et al. 2025 ([Nat Cell Biol, PMID 39966670](https://doi.org/10.1038/s41556-025-01618-9)):**
  - PrE cells form apical-polarity (aPKC)-dependent, branched-actin protrusions (13.4 µm on average, 18.8 µm at the 95th percentile). These drive RAC1-dependent directed migration toward the cavity, independent of distance to the cavity.
  - PrE cells have lower cell–fluid interfacial tension than Epi (micropipette aspiration) and are "trapped" at the surface.
  - Laminin is uniform at E3.5 and forms a gradient toward the ICM surface at E3.75, before forming the PrE–Epi basement membrane. The authors call this "breadcrumb navigation": PrE cells collectively guide their own migration.
  - Inhibiting aPKC (Gö6983) or RAC1 disrupts sorting without changing cell number.
  - Lamc1−/− phenotypes are rescued by laminin from wild-type cells.
- **[Single study / emerging] Yanagida et al. 2022 ([Cell 185:777–793, PMC8896887](https://pmc.ncbi.nlm.nih.gov/articles/PMC8896887/)):**
  - Sorting begins ~E3.75. Isolated ICMs sort PrE to the surface in ~12 h.
  - E-, N- and P-cadherin are not differentially expressed. Cortical tension (AFM, pMRLC, doublet contact angles) does not differ.
  - The measured affinity ratio β = 0.79 ± 0.04 is insufficient; simulations need β < ~0.5.
  - PrE cells show higher surface fluctuations (blebbing; fluctuation ratio ε ≈ 0.35), higher and spatially heterogeneous pERM, and higher effective membrane tension.
  - FGF increases fluctuations and PD03 reduces them. Constitutively active ezrin reduces fluctuations, and siERM/siACTN4 cells move outward in aggregates and chimaeras without changing fate.
  - The authors report almost no confined migration in ICMs, in tension with Moghe 2025 and Meilhac 2009.
- E-cadherin levels differ between Epi and PrE only *after* segregation, and manipulating E-cadherin does not affect specification or segregation. Vimentin/Twist accompany the later PrE→parietal-endoderm transition, consistent with EMT — [Filimonow et al. 2019, PLoS One, PMID 30735538](https://doi.org/10.1371/journal.pone.0212109).
- **Cavity and mechanics:**
  - Epi/PrE segregation directly follows lumen coalescence. Pharmacological (ATP1 inhibition) or mechanical deflation of the lumen impairs PrE specification and spatial segregation — [Ryan et al. 2019](https://doi.org/10.1016/j.devcel.2019.10.011).
  - **[Single study]** From mid-blastocyst, the cavity oscillates with rapid contraction and slow expansion. This fluidises the ICM, raises contact fluctuations and creates convergent flows that move PrE toward the lumen and Epi toward the TE. It also raises PDGFRα and nuclear YAP in PrE — [Guo et al. 2025, Cell Rep, PMID 39985766](https://doi.org/10.1016/j.celrep.2025.115342).
  - ECM–integrin β1 signalling provides "inside" positional information and is required for correct Epi/PrE patterning — [Kim et al. 2022, Development, PMID 34908109](https://doi.org/10.1242/dev.200140).
  - **[Single study, ESCs]** Optical tweezers show PrE-primed ESCs are stiffer: higher Young's modulus, lower loss tangent, lower power-spectrum exponent. A two-cell-type model differing only in elasticity segregates, but only if cells are active — [Ritter et al. 2025, Phys Rev Lett, PMID 40344104](https://doi.org/10.1103/PhysRevLett.134.168401).
- Differential adhesion is required for endoderm formation in simulations: [Krupinski et al. 2011](https://doi.org/10.1371/journal.pcbi.1001128), [Nissen et al. 2017](https://doi.org/10.1371/journal.pbio.2000737), [Cang et al. 2021](https://doi.org/10.1371/journal.pcbi.1008571) (EphA4/EphrinB2). Contrast with the experimental evidence against cadherin-based adhesion differences: [Filimonow et al. 2019](https://doi.org/10.1371/journal.pone.0212109) and [Yanagida et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8896887/) **[Contested]**.
- Short-range FGF4 requires opposite-fate cells to stay juxtaposed until fates are fixed, with sorting as a later, separate step. In ESC cultures this sequence (FGF4-dependent intermingled proportions, then FGF4-independent sorting) is conserved — [Raina et al. 2021](https://doi.org/10.1242/dev.199926).
- **Later PrE fates:** peripheral PrE cells at the PrE–TE junction break away to become parietal endoderm, and PrE cells next to the Epi become visceral endoderm — [Chowdhary & Hadjantonakis 2022](https://doi.org/10.1098/rstb.2021.0252). Sox17 maintains epithelial integrity in delayed blastocysts — [Artus et al. 2011](https://doi.org/10.1016/j.ydbio.2010.12.007).

### Inferences
- For a mechanics simulation, the best-supported ingredients are:
  - (a) A lower cell–cavity (fluid) interfacial tension for PrE than for Epi, so PrE preferentially wets the cavity.
  - (b) A fate-dependent active motility or protrusion bias toward the cavity, plausibly gated by aPKC polarity and FGF.
  - (c) Higher fluctuation or "temperature" (fluidity) in PrE.
  - (d) Apoptosis of PrE cells left deep.
  - (e) Passive capture by cavity expansion.
- Pure cadherin-based differential adhesion is not well supported experimentally, though non-cadherin selective adhesion (Eph/ephrin) remains a model inference.
- The 60% PrE fraction may be tuned so that the PrE number matches the cavity interface area (Moghe 2025). A model coupling fate ratio to geometry could test this.

### Gaps
- Moghe 2025 and Yanagida 2022 disagree on whether ICM cells migrate actively. Their measurement contexts differ (whole large or 3× blastocysts versus isolated ICMs and aggregates). No direct reconciliation was found.
- No quantitative values of absolute surface/interfacial tensions for ICM cells were extracted.

## 8. Human vs mouse: Epi/hypoblast segregation and FGF dependence

### Takeaway
**[Contested → revised]** Early inhibitor studies concluded that human hypoblast formation is not FGF/MEK-dependent (Kuijk 2012; Roode 2012), unlike in mouse. Studies from 2024–2025, applying FGF/ERK inhibition earlier (early blastocyst) or targeting ERK directly, show that FGF/ERK signalling *is* required for human hypoblast specification. Exogenous FGF4 dose-dependently expands it (Dattani 2024; Simon 2025). This points to conservation, with differences in timing (human Day 5–7) and in downstream wiring.

Other differences:
- The human PrE fraction is ~55–57% (monkey ~70%).
- Human NANOG loss abolishes Epi but leaves PrE differentiation intact, unlike in mouse.
- The human PrE marker sequence is PDGFRA → SOX17 → FOXA2 → GATA4, with OTX2 also in primate hypoblast.
- Whether human TE, Epi and PrE segregate simultaneously or sequentially is debated.

### Cited Findings
**Older evidence: weaker FGF dependence in human**
- In bovine embryos, FGF4 plus heparin makes an all-hypoblast ICM. MEKi increases Epi but does not ablate hypoblast, and FGFR inhibition has no effect. In human embryos, MEKi did not significantly change Epi or hypoblast precursor numbers, despite potent pERK inhibition in hESCs — [Kuijk et al. 2012, Development, PMID 22278923](https://doi.org/10.1242/dev.071688).
- NANOG and GATA4 are mutually exclusive in human blastocysts, but hypoblast formation was "apparently not dependent upon FGF signalling." Nanog+ cells persisted after FGF inhibition — [Roode et al. 2012, Dev Biol, PMID 22079695](https://doi.org/10.1016/j.ydbio.2011.10.030).

**Revised evidence: FGF/ERK required in human**
- Human naïve-PSC → hypoblast differentiation proceeds via a transitional ICM-like state, with a defined window in which FGF signalling is critical. FGF inhibition in the *early* human blastocyst suppresses hypoblast, which "revises previous reports" and establishes mouse–human conservation — [Dattani et al. 2024, Cell Stem Cell, PMID 38823388](https://doi.org/10.1016/j.stem.2024.05.003). Commentary: [Wu, Zhai & Wang 2024, Cell Stem Cell, PMID 38971145](https://doi.org/10.1016/j.stem.2024.06.010).
- Smith & Nichols published a 2024 commentary on Roode et al. 2012 "in light of current findings". Nichols was the senior author of Roode et al. 2012. — [Smith & Nichols 2024, Dev Biol, PMID 38677582](https://doi.org/10.1016/j.ydbio.2024.04.007). Content not read; see Gaps.
- **Simon et al. 2025 ([Nat Commun, PMID 40721412](https://doi.org/10.1038/s41467-025-61830-x)):**
  - FGF4 + heparin raises the hypoblast fraction from 39% (control) to 60% (250 ng/ml), 73% (500 ng/ml) and 75% (750 ng/ml). At 750 ng/ml, Epi falls from 8 to 3 cells per embryo (p = 0.015) and hypoblast rises from 8 to 12 cells (p = 0.21).
  - The ERK inhibitor ulixertinib (5 µM) lowers the hypoblast fraction from 52% to 9% (p = 0.0002), mostly giving all-Epi ICMs. Embryos with residual hypoblast were more advanced, consistent with specification before treatment.
  - pERK rises from Day 5 to Day 6.5. TE formation does not depend on ERK.
  - Human transcriptomes show pan-ICM FGFR1 and Epi-specific FGF4, as in mouse.
  - ERKi Epi stays more naïve and yields naïve hESC lines.
- In human blastocysts, PDGFRA marks the early ICM and then presumptive hypoblast, followed in sequence by SOX17, FOXA2 and GATA4. This supports sequential segregation: TE first, then Epi/hypoblast — [Corujo-Simon et al. 2023, Development, PMID 37102672](https://doi.org/10.1242/dev.201522).
- Sequential GATA6 → SOX17 → GATA4 activation is conserved in human and marmoset. OTX2 is unexpectedly associated with primate PrE, and the primate pluripotency network lacks some mouse regulators — [Boroviak et al. 2018, Development, PMID 30413530](https://doi.org/10.1242/dev.167833).

**Timing of human segregation [Contested]**
- From 1,529 cells of 88 embryos: an intermediate co-expression state, then *concurrent* establishment of TE, Epi and PrE at blastocyst formation — [Petropoulos et al. 2016, Cell, PMID 27062923](https://doi.org/10.1016/j.cell.2016.03.023).
- Pseudotime analysis instead shows TE/ICM divergence at the B2→B3 transition. IFI16 (Epi) and GATA4 (PrE) become mutually exclusive gradually — [Meistermann et al. 2021, Cell Stem Cell, PMID 34004179](https://doi.org/10.1016/j.stem.2021.04.027).
- Integrated reanalysis resolves post-hoc cell-type assignment and defines Epi and PrE prototypes — [Stirparo et al. 2018, Development, PMID 29361568](https://doi.org/10.1242/dev.158501).

**Network differences**
- **[Single study, 2026]** Adenine base editing that knocks out NANOG in human embryos disrupts Epi specification. Cells shift to PrE or TE programmes, and the retained PrE differentiation reveals functional compensation "distinct from mouse" — [Bower et al. 2026, Nature, PMID 42350792](https://doi.org/10.1038/s41586-026-10792-1).
- Coordinated expression of pluripotency markers defining Epi is likely conserved in human embryos — [Allègre et al. 2022](https://doi.org/10.1038/s41467-022-30858-8).

**Proportions and geometry**
- Mean PrE fractions are 0.55 ± 0.11 in human (n = 15) and 0.70 ± 0.05 in monkey (n = 15), against 0.59 ± 0.09 in mouse (n = 29). Monkey's larger interface area is argued to make 70% optimal there — [Moghe et al. 2025](https://doi.org/10.1038/s41556-025-01618-9).

### Inferences
- The "weaker FGF dependence in human" in older reviews should now be treated as outdated or contested. The likely explanation is treatment timing: specification may have begun before inhibitors were applied in earlier studies (Simon 2025 note on residual hypoblast in advanced embryos; Dattani's early-blastocyst window). Inhibitor target and potency may also matter (MEKi vs ERKi).
- Mouse-derived models can probably be transferred to human with re-timing, but the NANOG knockout result suggests the human Epi-promoting arm, and how NANOG loss affects FGF4 supply to PrE, differ from mouse.

### Gaps
- The content of the Smith & Nichols 2024 commentary could not be retrieved (no abstract), so their exact position is unverified.
- The temporal resolution of human FGF-responsiveness windows (equivalent to the mouse E3.25–E3.75 analysis) is not established.
- No human study gives live ERK dynamics comparable to mouse ERK-KTR.
