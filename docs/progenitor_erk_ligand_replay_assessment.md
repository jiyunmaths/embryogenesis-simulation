# Does the replenishment advantage survive a common ligand history?

**Yes. On either ligand source, retaining the original ERK gains of initially double-positive cells improved their response to GATA6-high depletion.** The increase was 19.5 percentage points on the double-positive-protected source and 17.1 points on the random-control source. Two-way replenishment also improved on both. There were 1,088 matched draws from 68 eligible preparations and 24 parent histories. A separate endpoint recount reproduced all challenge counts across the five receiver assignments.

| Gains protected in the ligand source | Gains protected in the receiver | After GATA6-high depletion | After NANOG-high depletion | Both challenges |
|---|---|---:|---:|---:|
| Double-positive | Double-positive | 842/1,088 (77.4%) | 583/1,088 (53.6%) | 415/1,088 (38.1%) |
| Double-positive | Equal number at random | 630/1,088 (57.9%) | 420/1,088 (38.6%) | 251/1,088 (23.1%) |
| Equal number at random | Double-positive | 792/1,088 (72.8%) | 594/1,088 (54.6%) | 418/1,088 (38.4%) |
| Equal number at random | Equal number at random | 606/1,088 (55.7%) | 483/1,088 (44.4%) | 266/1,088 (24.4%) |

The same-source intervals for the GATA6-depletion advantage were 9.2 to 29.6 and 8.8 to 25.3 points, respectively. For NANOG depletion the advantages were 15.0 (8.3 to 22.5) and 10.2 (4.2 to 15.7) points. The GATA6 advantage exceeded the NANOG advantage by 4.5 and 6.9 points on the two sources, but the respective intervals (−10.3 to 17.8 and −3.1 to 16.5) spanned zero. The result supports a receiver contribution in both directions. The cohort leaves the size of the directional difference uncertain. Intervals use paired resampling of histories and 97.5% coverage per source for the two-source comparison.

![Two ligand sources crossed with two receiver assignments, shown for each challenge and the combined endpoint](../archive/study-reviews/2026-11-22-progenitor-erk-ligand-replay/reciprocal_replay.png)

## What explains the GATA6 response?

Removing GATA6-high or NANOG-high cells changed the initial rate of ligand accumulation in opposite directions in every preparation. Relative to the sham, the median initial change was +0.000769 model concentration units per model time after GATA6-high depletion and −0.000784 after NANOG-high depletion. These instantaneous changes follow from which cells are left to secrete ligand. The two assignments have identical initial states and removal cell IDs and therefore start with identical ligand rates for a given operation.

The intact shams explain part of what it means for protected receivers to replenish GATA6-high cells more often. On the double-positive-protected ligand source, 5.2% of originally double-positive cell observations ended GATA6-high in the intact sham when their gains were protected. With random protection that share was 23.2%. After depletion the shares were 40.0% and 47.3%. Subtracting the sham gives a **34.8-point** response to removal with double-positive protection and a **24.1-point** response with random protection. On random-source ligand the corresponding increases were **31.1 and 22.6 points**. Each percentage uses 3,680 tagged cell observations across draws. They are descriptive repeated observations within the 24 histories. In both environments, random protection produced more GATA6-high cells even without removal, leaving less additional recruitment attributable to the challenge.

## What the replay tests

The coupled model has two ways to change a tagged cell's response. Its ERK gain changes how strongly it responds to ligand. Its gain assignment can also change the ligand that the whole population produces. We crossed the source of ligand with the gains of the cells receiving it to distinguish the two contributions. [Registered protocol](progenitor_erk_ligand_replay_protocol.md) · [Previous class-protection study](progenitor_erk_class_protection_assessment.md)

Every comparison started from the same adapted preparation and draw. The two ligand sources protected either the native ERK gains of all initially double-positive cells or the native gains of an equal number of randomly chosen cells. Both also protected the four cells selected for the depletion challenges. For each source we placed receiver copies alongside the source population. The copies read precisely the same instantaneous ligand concentration, and only the source cells could alter it. Once ligand is prescribed, the tagged cells' equations are independent of the other receiver cells, so tracking every initially double-positive cell suffices for this endpoint.

Each depletion and its intact sham generated their own ligand time courses. Keeping those courses distinct preserves what a surviving cell can sense about the depletion. Holding a single course fixed across the sham and depletion as well would give every tracked cell identical inputs in those two cases. The strict readout requires at least one net additional tagged cell in the depleted state relative to the sham, with no tagged cell newly entering the opposite state. A two-way success requires that criterion after both depletions.

## How differences are attributed

Changing receiver gains within one ligand source measures the response to the same extracellular history. Changing the source with receiver gains fixed measures sensitivity to the ligand history. Averaging each difference over the other factor gives two contributions that sum exactly to the original coupled contrast. This arithmetic shares the interaction equally. The separate source-specific contrasts show where the effects depend on each other. The replicate unit for intervals is the parent simulation history, with all its preparations and draws kept together.

| Difference in success frequency (percentage points) | GATA6-high depletion | NANOG-high depletion | Both |
|---|---:|---:|---:|
| Whole coupled difference | +21.7 | +9.2 | +13.7 |
| Average of changing receiver gains at fixed ligand | +18.3 | +12.6 | +14.5 |
| Average of changing ligand source at fixed receiver gains | +3.4 | −3.4 | −0.8 |

The mean source contribution to the GATA6-high endpoint had an interval of −2.1 to 9.7 points. The data support altered intracellular responsiveness as the larger estimated contribution to that endpoint. The external ligand can still influence individual responses. The experiment tests this shared-ligand model in adapted preparations and makes no inference about commitment in embryos.

## Numerical qualification and sensitivity

All 2,176 comparisons in which receiver and source assignments matched reproduced the earlier coupled depletion scores. The 12 preregistered independent dense-output BDF ligand and forced-cell Radau replays (two eligible history-zero preparations, two sources, three operations) agreed on endpoint marker classes. The maximum normalized receiver discrepancy in that panel was 2.76 × 10⁻⁸. Five draws needed extension past time 2,600, up to 4,200. Five individual binary readouts across all source and receiver combinations changed before settling.

Three draws were re-solved after an identical receiver copy drifted from its source cell or the regenerated source missed its trajectory tolerance. For those draws we used the source trajectory directly whenever cell ID and gain were identical, including in the crossed arms. We used two independent solver combinations for every other receiver. The correction changed two binary calls. The independent reruns agreed on final classes for all three draws. **Two draws still failed the full trajectory tolerance of 10⁻⁶.** In one, two tight integrations differed by 0.0481 on a normalized receiver trajectory. In the other, both tight integrations agreed within 5.2 × 10⁻⁹ on receiver trajectories, but the regenerated source differed from its stored parent by 1.20 × 10⁻⁶. These draws cannot support precise claims about switching times. [Numerical repair protocol](progenitor_erk_ligand_replay_repair.md)

The endpoint conclusion survives an adverse assignment of **all three** flagged draws. Giving protected receivers a failure and random receivers a success in every flagged draw still leaves GATA6-high advantages of at least **19.1 and 16.7 points**, with adjusted lower interval limits of 8.9 and 8.5. The corresponding worst-case lower interval limits for two-way replenishment are 7.7 and 7.2 points. [Full results](../archive/study-reviews/2026-11-22-progenitor-erk-ligand-replay/result.json) · [Independent endpoint recount and bounds](../archive/study-reviews/2026-11-22-progenitor-erk-ligand-replay/endpoint_check.json) · [Per-preparation scores](../archive/study-reviews/2026-11-22-progenitor-erk-ligand-replay/preparations.json.gz) · [Raw trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-erk-ligand-replay-v1) · [Corrected trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-erk-ligand-replay-v1-checked)
