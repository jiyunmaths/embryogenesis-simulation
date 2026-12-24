# Results ledger

**Current evidence is summarized in the [five core README claims](../README.md#current-claims)**,
led by fresh-origin histories 1101–1103 and linked to their individual assessments.
The mature-reset cohort (7–9) is separate. The table collection below is a
**historical 2026-10-04 snapshot**, preserved for provenance; its original no-carry
observations are not current qualified claims unless a later assessment explicitly
revalidates the same claim and scope. Later results do not retroactively repair
old timing, response amplitudes or spectral trajectories. See the
[lab notebook](lab_notebook.md) for the report catalog and the
[research priorities](plan.md) for outstanding tests.

## Recent results and open qualifications

**Continuous marker changes showed a calibration-dependent advantage for the circuit.** Under the primary transfer, no marker-by-time comparison beat the stage-and-starting-markers baseline in all three treated embryos. The circuit missed eight-hour NANOG change by more in every embryo. Its GATA6 error was smaller on average at both times, and its ranking of changes matched a common-endpoint prediction in all 12 embryo, marker and horizon combinations. Direct raw-unit transfer favored the circuit for GATA6 in all three embryos at both times. [Continuous forecasts, matched comparisons and independent audit](meki_continuous_change_assessment.md)

**At 16 hours of follow-up during continuous MEK inhibition, the fixed circuit and a stage-and-marker baseline both called all 117 descendants NANOG-only.** With the registered reporter transfer they tied in each of three held-out embryos, averaging 85.0% accuracy after weighting founder lineages and embryos equally. Both missed all 24 double-low descendants. The raw-cutoff sensitivity favored the circuit in aggregate, although its 16-hour prediction was still constant. The primary calibration identified no double-positive founders. [Public movie forecast, classifier comparison and calibration sensitivity](meki_movie_forecast_assessment.md)

**The public late-pulse data leave the held-out prediction for initially double-positive cells unscored.** Under equal lineage weights, the two-hour counts allow every such cell to finish NANOG-only, GATA6-only or double-positive in separate reconstructions. For the earlier-starting four-hour pulse, 79.2–100% must finish NANOG-only if the sampled group means apply. Testing whether the intracellular circuit improves on stage and the latest marker readings requires pretreatment and outcome measurements linked within the same embryo. [Pulse data, bounds and prediction comparison](stage_matched_dp_pulse_assessment.md)

**Lower starting ERK restored NANOG recovery below the eight-recipient range with donor 1025’s higher receptor.** The highest recovering ERK was 0.18674358 with donor 1025’s NANOG and 0.18716638 with donor 1041’s NANOG, respectively 0.00042559 and 0.00000279 below the observed minimum. Raising ERK by 0.00000001 from either value preserved double positivity through hour 1111. Both solvers and formation timesteps reproduced both brackets. [Below-range ERK sweep and numerical checks](below_range_erk_recovery_assessment.md)

**At fixed GATA6 and ligand, increasing starting ERK ended NANOG recovery at two distinct levels with donor 1041’s lower receptor.** With starting NANOG from 1025, the last recovery occurred at 0.18732985 and the first persistent double positivity at 0.18732986. With NANOG from 1041 the corresponding levels were 0.18775230 and 0.18775231. Both combinations with 1025’s higher receptor stayed double-positive throughout the observed ERK range. Both solvers and formation timesteps reproduced these brackets. [ERK sweep, figure and native recipient outcomes](starting_erk_donor_cross_assessment.md)

**In four of seven additional recipients, NANOG recovery required both donor 1041’s higher starting NANOG and its lower starting receptor.** These four reached lasting NANOG dominance at hour 200. The other three stayed double-positive under every combination through hour 1111. The receptor-alone endpoint switch and 43-hour timing effect reproduced in the separate 1022 control. [Seven recipients and matched donor swaps](seven_recipient_donor_swaps_assessment.md)

**For recipient 1022 at starting GATA6 0.724500, swapping the receptor between donors 1025 and 1041 reversed NANOG recovery in both directions.** With 1041’s lower starting receptor, both NANOG assignments led to settled NANOG dominance. With 1025’s higher receptor, both remained double-positive through hour 1111. Donor 1041’s higher starting NANOG advanced lasting NANOG dominance from hour 221 to 178 under the lower receptor. Both solvers and both formation timesteps reproduced the hourly classifications. [Four matched combinations](recipient_1022_donor_swaps_assessment.md)

**The same absolute starting GATA6 concentration produced different outcomes in the 56 selected pairings.** At 0.724500 with ligand fixed, 30 pairs recovered NANOG dominance and 26 stayed double-positive through hour 1111. Matched pairs show that changing starting ERK alone or donor NANOG and receptor together can reverse the outcome. Both solvers and both formation timesteps reproduced the same split at this concentration. [All 301 concentrations, pair IDs and timestep sensitivity](lower_ligand_gata6_absolute_assessment.md)

**The same 56 pairings first retained double positivity at 81.60–98.85% of the donor–recipient starting GATA6 gap, with a median of 96.18%.** A reduction of 0.01 percentage point below each fine-input threshold led to settled NANOG dominance. The two recovery solvers agreed for all 56 pairs. On coarser formation inputs, seven thresholds fell by 15.77–19.77 percentage points. These seven also lost the original selection criterion on those inputs. [Pair-specific thresholds and timestep sensitivity](lower_ligand_gata6_fraction_assessment.md)

**Donor NANOG and receptor alone kept 0/56 residual pairings double-positive.** With recipient GATA6 and ERK, all 56 recovered NANOG. Changing just the starting GATA6 to the same donor’s level kept 56/56 double-positive for 1111 hours. The endpoint contrast held on both formation timesteps. [Matched GATA6 omission, timings and pair-level results](lower_ligand_nanog_receptor_assessment.md)

**Donor GATA6, NANOG and receptor together kept all 56 residual pairs double-positive while retaining recipient ERK.** All 56 recovered NANOG under either double transfer on fine inputs. The triple and full transfers stayed double-positive at every hourly reading through 1111 simulated hours. The same triple-transfer result held on coarse inputs, where 49 of the original pairs still recovered after both double transfers. [Matched controls, cell-level results and hourly trajectories](lower_ligand_triple_swap_assessment.md)

**Adding donor NANOG or receptor to donor GATA6 kept all nine recovering recipients double-positive with at least one donor.** GATA6 alone blocked recovery in 20/171 pairings across eight recipients. GATA6 plus NANOG blocked 77/171, and GATA6 plus receptor blocked 115/171. Both preserved all baseline blocks. The receptor addition covered every additional pair blocked by the NANOG addition and 38 more. Both coarser-input comparisons reproduced the ordering and reached all nine recipients. [Paired transfers, recipient counts and hourly persistence](lower_ligand_double_swap_assessment.md)

**Lower starting GATA6 restored NANOG recovery in 170 of 171 swaps into the 19 lower-ligand false positives.** The reverse GATA6 swap blocked recovery in 20 of 171 pairings with nine recovering donors. NANOG and receptor each restored recovery in a subset of pairings, while an ERK swap alone changed no endpoints. The frozen predictor called NANOG for all 1,368 hybrids and missed all 430 persistent double-positive outcomes. Coarse formation inputs gave 169 GATA6 rescues and 32 reverse losses. [Component swaps, classifier distances and numerical audit](lower_ligand_component_swap_assessment.md)

**The frozen predictor identified 136/136 NANOG recoveries and 309/310 persistent double-positive outcomes from distant starting states at the fixed ligand cutoff.** These were 446 repeated challenges across 34 preparations. At a slightly lower fixed ligand, the predictor overcalled NANOG recovery in 19 of 34 cells conditioned with 3% higher GATA6 production. This same condition produced the single primary error. Both solvers and both formation timesteps reproduced all endpoint classes. [Distant-state forecast, preparation-level results and hourly persistence](distant_state_recovery_assessment.md)

**The frozen intracellular-state-plus-ligand predictor identified the endpoint in every disputed fresh exchange near the cutoff.** Nineteen NANOG-origin targets recovered under each of six above-cutoff ligand levels from history 1013 (114/114). The wider test covered 15 histories and both disagreement directions. All 261 predicted recoveries reached NANOG dominance and all 836 predicted double-positive outcomes retained both markers. These new assignments lay very close to old training examples. In the wider window, 364 of 7,552 endpoints changed with formation timestep, all involving history 1028. [Fresh near-cutoff exchange and numerical checks](fresh_cutoff_swap_assessment.md)

**A frozen predictor classified quiet GATA6-feedback restoration in all 34 eligible fresh preparations.** Forty of 48 independent preparations formed both groups. At hour 169, 209 targets in 34 preparations qualified. Nineteen targets in three preparations recovered NANOG without noise and 161 in all 34 did so with noise. Both reduced-feedback shams kept all 209 double-positive. A secondary native-ligand cutoff also classified all 209 quiet endpoints but missed half of the archived reciprocal state exchanges. In intact tissues with noise, both groups re-formed in 40/40 preparations while 134/252 NANOG-origin and 56/148 GATA6-origin cells recovered their original marker. [Component exchanges, fresh outcomes and timestep limits](restoration_components_fresh_assessment.md)

**Crossing hour-169 intracellular states with fixed ligand showed that switching depended on their combination.** Three of four prespecified preparation pairs yielded double positivity in both reciprocal crosses. The fourth yielded NANOG dominance in both. Each of the 27 original switchers retained double positivity with at least one of 36 retaining ligand donors and switched with another. The four primary classifications survived timestep refinement; two of 144 total pairing classifications changed. [Matched exchange and preparation-level audit](restoration_state_ligand_cross_assessment.md)

**Gradual GATA6 feedback restoration reproduced the same 27 switches at all eight tested ramp durations.** With ligand fixed, linear ramps of 12–1536 h from the hour-169 checkpoint gave NANOG dominance in all 27 prior switchers in four preparations. The other 208 targets remained double-positive throughout. The 1536-hour ramp shortened the remaining wait for settled NANOG dominance to 36 h after full restoration, or 1572 h from ramp start. [Ramp durations, matched target timings and checks](gata6_feedback_ramp_assessment.md)

**Restoring original GATA6 feedback after 169 hours of reduced feedback split the settled cohort.** Under the same fixed ligand, 208 targets in 36 preparations stayed double-positive and re-settled in 325–359 h. All 27 targets in the other four preparations switched to NANOG dominance and settled in 89–96 h. All 235 continued-reduction controls remained settled double-positive. [Restoration, matched controls and target timings](gata6_feedback_restoration_assessment.md)

**Reducing the GATA6 feedback response while matching production at handoff accelerated all 235 targets and kept them double-positive.** With a 75% weaker GATA6-dependent response and each cell’s starting production matched, the median settling time fell from 329 to 141 h and the last time from 674 to 169 h across the same 40 preparations. Directly lowering GATA6 self-production failed the joint criterion of faster cohort completion and full marker preservation at every tested reduction. [Gain comparison, finer-dose follow-up and numerical checks](clamped_gata6_self_activation_assessment.md)

**Holding ligand at its handoff value preserved slow GATA6 relaxation after the high pulse and shortened ERK relaxation after the low pulse.** In the same 40 preparations, all 235 high-pulse targets still took at least 325 h for GATA6 to settle, with the last time rising from 496 to 674 h. ERK settled sooner in all 142 low-pulse targets, with the cohort maximum falling from 504 to 183 h. All targets retained their original marker outcomes. [Matched ligand clamp and full-tissue checks](handoff_ligand_clamp_assessment.md)

**The last targets settled 496 hours after the high-pulse ligand handoff and 504 hours after the low-pulse handoff.** All 235 high-pulse targets already stayed double-positive at the +160-hour handoff. All 142 low-pulse targets reached lasting GATA6 dominance within 114 hours of the +125-hour handoff. GATA6 drift set the last high-pulse settling time and ERK drift set the last low-pulse time. Full 16-cell replays reproduced individual settling hours across the same 40 preparations. [Hourly trajectories and checks](post_handoff_settling_assessment.md)

**Hourly ligand handoffs resolved different exposure requirements in the same 40 preparations.** Following the high pulse, a handoff at +159 hours gave settled double-positive markers in 36/40 preparations and +160 gave 40/40 (235/235 targets). Following the low pulse, +124 gave GATA6 recovery in 38/40 and +125 gave 40/40 (142/142 targets). The matched single-cell signal continued after each handoff. Individual endpoint classes agreed under full-tissue checks at both boundaries. [Hourly counts and numerical checks](withdrawal_handoff_hourly_assessment.md)

**Post-withdrawal signal order determined the settled marker state in the same 40 preparations.** Whole-preparation ligand for the first 48 hours followed by single-cell ligand made 235/235 high-pulse NANOG origins settle back into NANOG, a third endpoint relative to the uninterrupted controls. After the low pulse, this schedule restored GATA6 in 0/142 at the +48-hour split, 120/142 at +120 and 142/142 at +168. Single-cell ligand first, followed by whole-preparation ligand, gave the single-cell endpoint at every tested split in both directions. [Early and late trajectory exchanges](withdrawal_ligand_segments_assessment.md)

**Swapping only the target’s post-withdrawal ligand trajectory exchanged the final marker state in all 40 preparations.** After a high pulse, whole-preparation ligand drove 235/235 NANOG origins to a temporary NANOG return and a double-positive endpoint, while single-cell ligand gave GATA6 dominance. After a low pulse, whole-preparation ligand restored GATA6 in 142/142 GATA6 origins, while single-cell ligand gave NANOG dominance. Every own-trajectory control reproduced its archived endpoint. [Matched ligand exchange and continuous-donor checks](withdrawal_ligand_swap_assessment.md)

**A 24-hour low-ligand pulse switched all 142 individually targeted GATA6-origin cells to NANOG dominance by the hour-20 reading. None returned to GATA6 in 1,440 simulated hours.** Under the same pulse applied to all 16 cells, all 142 recovered GATA6 by +960 hours. In 28 single-target copies from five preparations, double-positive neighbors instead settled GATA6-dominant. [Reciprocal single-cell test and matched controls](single_gata6_pulse_assessment.md)

**Pulsing one NANOG-origin cell at a time switched all 235 targets to GATA6 dominance across 40 preparations. None revisited NANOG during 1,440 simulated hours after withdrawal.** Every copy kept both marker groups with its neighbors signaling normally. Under a matched whole-preparation pulse the same targets temporarily revisited NANOG and later settled double-positive. [Single-cell pulse, matched controls and neighbor responses](single_nanog_pulse_assessment.md)

**All 235 NANOG-origin cells switched to GATA6 during a 48-hour high-ligand pulse. After withdrawal they passed through NANOG again, along with all 142 GATA6-origin neighbors, and the whole tissue returned to the double-positive starting profile.** The reciprocal 24-hour low pulse allowed all 142 switched GATA6 origins to settle back by +960 hours. None of the 40 paired preparations recovered both challenged states in their respective pulse branches. [Pulse duration and long recovery](fresh_reverse_pulse_assessment.md)

**Intact feedback produced both sustained marker groups in 40/48 fresh chemical preparations. Reducing self-activation to 75% gave 0/48, while halving NANOG-dependent secretion gave 34/48.** After a 24-hour opposing pulse in intact tissue, all 142 switched GATA6-origin cells returned to their marker band. By +480 hours, 85 in 17 preparations also met the settling rule. All 235 challenged NANOG origins ended double-positive and still drifting. [Paired formation and post-pulse recovery](fresh_feedback_pulse_assessment.md)

**All four two-stage strict retention failures were brief own-marker dips; all 63 initially dominant cells in those preparations ended in their original bands.** All 48 preparations passed without future noise; 39–47 passed per fresh-noise replay. After a 24-hour opposing pulse all 235 sham-stable GATA6-origin tags reached NANOG dominance; 112 later recovered GATA6 and 123 settled NANOG. All 264 sham-stable NANOG-origin tags settled GATA6 after a high pulse. [Cell trajectories, noise recurrence and settled pulse outcomes](marker_loss_memory_assessment.md)

**A common ligand increase from 0.07075 to 0.09375 at hour 48 preserved the same two marker groups continuously through hour 96 in 44/48 preparations.** Keeping the first level gave 34/48 on the fine timestep, and applying the second level from the start gave 45/48. Across all 72 schedules, history 6 lost NANOG retention and history 15 lost GATA6 retention at every second level. [Schedule comparison, loss times and endpoint check](two_stage_ligand_assessment.md)

**The lowest common ligand dose retaining both original marker groups in all 48 preparations rose from 0.06250 at 24 hours to 0.07075 at 48 hours.** At 96 hours the best tested common dose retained both in 45/48. At 0.06250 all 48 showed both groups at the 96-hour reading, while only nine retained the same cells continuously. [Dose windows, opposing marker responses and cell-level audit](ligand_maintenance_time_assessment.md)

**A common ligand concentration of 0.06250 model units maintained both marker groups for 24 hours in all 48 preparations after the 120-hour plateau.** The next lower dose, 0.06225, maintained both in 47/48. GATA6 retention set the threshold. Retaining 46% of each preparation’s individual baseline-to-plateau rise also gave 48/48, compared with 46/48 at 45%. [Dose curves, individual thresholds and cell IDs](ligand_maintenance_level_assessment.md)

**Even 120 simulated hours at high ligand gave same-cell retention for one day after withdrawal in only 3/48 preparations.** All 48 retained both NANOG- and GATA6-dominant groups in the matched high-ligand controls at that age. Across seven tested durations, 41/48 never retained both groups for the full first day at baseline. Loss of GATA6 dominance limited retention. [Duration comparison, same-cell outcomes and matched controls](ligand_plateau_duration_assessment.md)

**A ligand climb followed by a constant high plateau sustained both marker groups in 48/48 preparations through the final day.** A climb followed by a return to baseline gave 35/48 sustained episodes, but only 4/48 lasted a full day entirely after removal and 0/48 qualified throughout the final day. An immediate high step gave 2/48 sustained recoveries. Delaying the same step to the natural start of the climb or arrival at the plateau gave 32/48 and 38/48, respectively. [Matched timing controls, cutoff sensitivity and cell-level scoring](ligand_climb_plateau_assessment.md)

**The later ligand rise alone restored both marker groups for 24 hours in 48/48 four-change preparations.** Dip alone gave 0/48 and fixed ligand gave 3/48. Replaying the dip then the rise gave 48/48, with a median paired delay of 23 h relative to rise alone. The dip increased sustained recovery involving original marker-matched cells from 43/48 to 47/48 and shifted the endpoint toward NANOG dominance. [Segment definitions, paired timing and trajectory figure](ligand_dip_rise_assessment.md)

**Delayed four-change recovery depended on the shared ligand time course in paired clamp tests.** Starting at +72 h, replay of each preparation's own ligand trajectory reproduced 48/48 sustained recoveries, with first returns at a median +145 h after withdrawal. With ligand fixed at its +72 h level, 17/48 became mixed at least once and 3/48 sustained both groups for 24 h. A constant matched to the mean ligand input to ERK gave 3/48 sustained recoveries. The two constants yielded opposite endpoint biases (721/768 NANOG-dominant versus 705/768 GATA6-dominant). [Recovery times, cell counts and replay checks](four_change_recovery_ligand_assessment.md)

**The four-change preparations recovered both marker groups after the 72-hour follow-up had ended.** After withdrawal at 40 h, all 48 histories regained two cells of each state between +117 and +164 h (median +145 h). At +336 h, 47/48 had at least two original cells of each type in their starting bands, although 310/558 original GATA6 tags then expressed NANOG dominance. In the three-change set, 312/313 NANOG and 268/320 GATA6 tags in band at +72 h were back in band at +336 h. Only 160 and one, respectively, stayed there at every hourly reading during the extension. [Longitudinal results, recovery times and cell IDs](long_kinetics_withdrawal_assessment.md)

**The three-change set retained both original marker groups after withdrawal at 40 hours in 47/48 histories.** At +72 h, 313/340 originally NANOG-dominant and 320/400 originally GATA6-dominant cells were back in their starting bands. The two-change set retained at least two original cells of each group in 27/47 initially mixed histories. The four-change set did so in 0/48, compared with 44/48 under maintained kinetics. After withdrawal at 24 h the corresponding counts for the three-, two- and four-change sets were 38/43, 24/30 and 3/48. [Hourly trajectories, paired controls and cell IDs](subset_kinetics_withdrawal_assessment.md)

**Two of the 18 kinetic changes advanced coexistence of NANOG- and GATA6-dominant cells.** Across 48 fresh 16-cell preparations, changing `Kin2` and `vsn1` produced at least two cells of each state in 27 preparations near 24 h and 47 near 40 h. The full switch gave 2 and 48. Adding `Kag2` to the pair gave 43 and 48. A different four-change set gave 48 at both deadlines and every intervening reading, with a GATA6-skewed composition. The selected sets still missed the 8 h GATA6 benchmark on the assumed clock. [All 18 contributions, confirmation and numerical checks](candidate1_subsets_assessment.md)

**The primary kinetic switch brought GATA6 forward but missed the observed commitment speed.** Halving the GATA6 threshold for repressing NANOG produced GATA6-dominant cells in 10/24 histories at the last sample before 24 h, versus 0/24 with unchanged kinetics. None had two of each state at that sample, although all 24 did at settlement. The transition from 23% to 90% resolved took 51 h. An alternative 18-parameter switch produced two of each state in 3/24 histories near 24 h and 24/24 near 40 h. No arm produced a GATA6-dominant cell by the experimental 8 h benchmark on the assumed clock. [Registered study, controls and direct counts](commitment_speed_assessment.md)

**The fixed circuit missed the movies’ improvement in fate prediction from hour 16 to hour 20.** At the primary age and clock, zero GATA6-dominant cells appeared by either movie endpoint among 384 cells in 24 preparations. The waiting gains among initially biased cells were +0.00007 and −0.00027, versus +0.0571 and +0.0493 in NG-1 and NG-2. Both marker states later coexisted in 22/24 preparations. Starting at the older age recovered both classes, but most resolved cells already had their eventual profile at hour 16. [Matched circuit results, clocks and audit](circuit_four_hour_marker_prediction_assessment.md)

**A single hour-20 marker reading had the lowest terminal-fate prediction error in both long movies.** Among hour-16 cells with opposing NANOG and GATA6, snapshot / four-hour mean / hour-20 Brier errors were 0.250 / 0.216 / 0.193 in NG-1 and 0.249 / 0.210 / 0.200 in NG-2. The four-hour mean corrected one NG-2 prediction and changed no NG-1 calls. The initially opposed NG-2 cohort had only epiblast outcomes. The wider cohorts included both fates and also favored hour 20 alone. Both movies had been examined previously. [Matched predictions and timing controls](four_hour_marker_prediction_assessment.md)

**Hour-16 reporter bias had mixed outcomes in the held-out long embryo NG-1.** Two of four daughters from NANOG-biased mothers sustained the corresponding profile over hours 35–39 and received epiblast labels. Zero of four daughters from GATA6-biased mothers sustained the matching late profile, although two received primitive endoderm labels. One NANOG-biased mother produced a daughter of each annotated fate. The four mothers and limited reporter calibration were insufficient to establish reliable two-way prediction. NG-1 has now been opened for this test. [Lineages, comparison embryo and calibration](hour16_opposition_assessment.md)

**Changes in histone brightness did not explain the cell-to-cell ordering of marker increases.** Across 10 eligible NG-5 founders and nine NG-7 founders, histone log change correlated −0.30 and −0.37 with average NANOG/GATA6 log change. At the 1.5-fold cutoff, the equal-embryo fraction rising in both markers was 20.6% before normalization and 28.1% after division by raw histone. The estimate depended strongly on the assumed histone background. The preceding formation test found NG-7 borderline for two opposing marker groups. [Histone and formation results](histone_marker_change_assessment.md)

**In NG-2, profiles could disappear briefly and return within the same lineage.** Using reference cells from other founders in that embryo, none of three newly single-marker branches at hour 16 or the one branch at hour 20 retained its profile at every reading over the next four hours. The hour-20 cell returned to NANOG-high/GATA6-low for three readings and had a terminal epiblast label. The primary rule recovered 7/12 epiblast and 6/6 primitive endoderm labels. [Traces and calibration check](lineage_heldout_persistence_assessment.md)

**Neither of the two NG-5 single-marker calls persisted past the next hourly reading.** Both branches met the joint NANOG-high/GATA6-low rule at the 16-hour landmark and lost it at hour 17. NG-7 ended at hour 16 with seven qualifying branches. All three labelled NG-4 epiblast nuclei scored both-high under the NG-2 scale, and neither test embryo supplied both local reference populations. These results describe reporter profiles under the transferred calibration. [Traces and calibration check](joint_marker_followup_assessment.md)

**The independent 16-hour check reproduced the marker movement at all nine reporter gains.** Recalculating circuit noise at each gain reproduced all 162 shared measurements in the same two embryos. The excess of threshold crossings held at eight of nine settings, up from seven under the original fixed limit. The evidence for greater movement survives both scoring rules. Stable single-marker identity remains unmeasured. [Independent check](calibrated_formation_check_assessment.md)

**Markers moved farther in the two 16-hour movies than in the fixed circuit.** Across 20 founders with eventual inner-cell-mass descendants, the embryo-weighted mean absolute change in NANOG–GATA6 contrast was 0.599. The circuit upper reference was 0.268 at the registered clock. All nine reporter gain combinations exceeded it. The difference in threshold crossings held in seven of nine settings. Only one of the two embryos crossed in both directions at the nominal calibration. [Formation results and lineage recount](formation_and_erk_results.md#how-far-did-the-two-markers-move-in-16-hours)

**Repeated first-hour ERK readings helped predict later GATA6 expression.** Across 22 held-out embryos, ERK time above the median improved log loss by 0.0203 nats over a typical single reading and 0.0152 over a typical spaced pair. The gain over the mean of all 13 readings was 0.0091 (95% paired embryo interval −0.0023 to 0.0211). The GATA6-only endpoint remained uncertain. [ERK results and stage comparisons](formation_and_erk_results.md#how-many-erk-readings-were-needed-to-predict-later-gata6-staining)

**Initially double-positive cells yielded no single-positive endpoints in the early movie-timed circuit test.** At model age 10, 319 of 323 initially coexpressing cells remained double-positive at minute 115 and four were outside the marker bands. No enrolled cell was single-positive at the endpoint at ages 20, 30 or 40 either, using the same 24 preparations and nominal clock. The duration advantage is unestimable for this cohort. Including all starting classes at age 10 favored the first ERK reading over duration by 0.084 nats per cell. [Assessment and clock controls](early_circuit_erk_assessment.md) · [Independent verification](../archive/study-reviews/2026-11-23-early-circuit-erk/audit.json)

**The fixed circuit missed the movies’ first-hour ERK duration advantage.** Across 24 held-out preparations, replacing the first ERK rank with time above the median worsened log loss by 0.109 nats for any GATA6 and by 0.022 for GATA6-only versus all others. Movie gains were +0.041 and +0.016 nats, with the latter uncertain. In the circuit, 349/377 scored cells stayed on the same side of the ERK median, compared with 122/280 in the movies. [Matched comparison and figure](circuit_sustained_erk_assessment.md) · [Independent verification](../archive/study-reviews/2026-11-23-circuit-sustained-erk/audit.json)

**First-hour ERK duration predicted endpoint GATA6 staining better than one early reading.** Among 280 linked ICM cells in 22 held-out mouse embryos, time above the embryo’s ERK median improved log loss by 0.041 nats (95% paired embryo interval 0.011 to 0.074). Within-embryo ranking rose from 62.0% to 71.9%. A minute-60 reading alone ranked 66.3% correctly. The primary positive class includes double-positive cells. For GATA6-only versus all other cells the gain was smaller and uncertain. The movies establish endpoint expression, with the time of GATA6 onset unobserved. [Assessment and figure](sustained_erk_gata6_assessment.md) · [Independent reconstruction](../archive/study-reviews/2026-11-23-sustained-erk-gata6/audit.json)

**Time near NANOG-high neighbors did not consistently predict sisters’ later GATA6 gains.** In three embryos, the sister with longer estimated exposure during hours 0–4 had a larger GATA6 change during hours 4–8 in 22/49 unequal-exposure pairs. Another 28 tied on exposure. Across all 77 pairs, the adjusted difference was −0.010 GATA6 interquartile ranges per extra hour. Random high labels and shuffled whole NANOG tracks produced estimates at least as positive in 57.3% and 55.2% of draws. [Assessment](sister_sustained_neighbor_assessment.md) · [Independent reconstruction](../archive/study-reviews/2026-11-23-sister-sustained-neighbor/audit.json)

**Initial proximity to a NANOG-high nucleus weakly predicted sisters’ later GATA6 changes.** The nearer sister had the larger eight-hour change in 42/77 pairs from three embryos. Adjusting for both daughters’ starting NANOG and GATA6 gave a nearer-sister advantage of 0.252 within-embryo GATA6 interquartile ranges. Randomly assigning high status to other nuclei at their observed positions produced an advantage at least as large in 38% of shuffles. The movies provide little evidence that the association is specific to NANOG-high neighbors. [Assessment and figure](sister_nanog_neighbor_assessment.md) · [Independent recount](../archive/study-reviews/2026-11-23-sister-nanog-neighbor/audit.json)

**Distance-matched sister comparison.** Among 60 sister families in three embryos, the equal-embryo fraction maintaining opposing NANOG/GATA6 ranks was 11.9% for sisters and 13.2% for birth-time- and distance-matched controls (−1.35 points). Before distance matching, birth-time controls for the same 94 focal daughters scored 13.9% (−2.04 points). Most of the reduction from the original −5.33-point gap came from which families and focal daughters had spatial matches. Tighter matching reversed the sign. [Assessment](sister_distance_match_assessment.md) · [Independent recount](../archive/study-reviews/2026-11-23-sister-distance-match/audit.json)

**Opposing marker rankings after division.** In three untreated movies, 7/77 sister pairs sustained higher NANOG and lower GATA6 in the same daughter for five consecutive hourly readings during eight hours. Birth-time-matched daughters from distinct recorded lineages met the same rule in 112/840 pairings. The equal-embryo rates were 8.9% and 14.3%, respectively (−5.3 percentage points). Two embryos showed fewer runs in sisters. At the eight-hour endpoint the gap was −1.2 points. These are relative marker rankings across three embryos. [Assessment and sensitivity checks](sister_marker_order_assessment.md) · [Independent raw-data recount](../archive/study-reviews/2026-11-23-sister-marker-order/audit.json)

**Stage-matched ICM and daughters.** At 32–33 cells, 34/71 ICM nuclei in five independently fixed embryos were double-positive. Late-stage reporter thresholds from NG-2 selected zero double-positive starting cells in two other movies after baseline rescaling, or six founders with exclusively eventual-ICM descendants under raw cutoff transfer. Of their 12 daughters, eight could be scored at eight hours. Four retained both markers across the preceding four hours, four changed profile and none sustained either single-positive profile. The qualified longitudinal ICM formation rate is unknown because starting compartment labels and a transferable detection threshold remain unavailable. [Assessment](icm_daughter_formation_assessment.md) · [Independent recount](../archive/study-reviews/2026-11-23-icm-daughter-formation/audit.json)

**Formation from initially double-positive cells.** At the 32-cell landmark, 2/31 cells in three untreated dual-reporter movies sustained NANOG-only from 6 or 9 h and 0/31 sustained GATA6-only. Two cells sustained GATA6-only transiently before leaving it. With the same 12-hour rule the fixed circuit gave 6/42 NANOG-only and 8/42 GATA6-only across 22 eligible preparations. Matching movie follow-up reduced the circuit’s equal-preparation GATA6-only fraction from 14.4% to 8.4%. The movie cohort lacks verified starting ICM membership and the marker thresholds are relative. [Assessment and controls](double_positive_formation_assessment.md) · [Independent recount](../archive/study-reviews/2026-11-23-double-positive-formation/audit.json)

**Stack z-position did not reliably distinguish persistent ERK reversals from transient reversals.** Among 11 embryos with both outcomes, the signed z-separation between GATA6-positive and NANOG-positive partners differed by −1.60 µm (54 persistent and 41 transient pairs, 95% embryo interval −7.25 to +4.04 µm, cell-level shuffle p = 0.6673). An exploratory comparison of initially reversed and initially circuit-ordered pairs gave +4.35 µm (17 embryos, interval −0.95 to +9.03). A shared depth association at onset remains unresolved. [Depth test, controls and figure](progenitor_erk_reversal_depth_assessment.md)

**Some embryo cell pairs maintained the opposite ERK ordering from the circuit across five images.** Of 130 pairs initially showing lower ERK in the eventual GATA6-positive cell, 57 from 12 embryos showed that ordering at every sampled time through minute 20. Persistence averaged 40.3% across the 17 informative embryos (95% interval 25.2–55.8%), compared with 17.8% when follow-up traces were shuffled within endpoint class and embryo. These persistent reversals accounted for 16.9% of all cross-class pairs with equal embryo weights. [Same-pair time course and controls](progenitor_erk_reversal_persistence_assessment.md)

**The fixed circuit overpredicted how strongly early ERK orders later single-positive marker states.** The GATA6-high cell had higher initial ERK in 123/123 simulated pairs from 10 of 24 preparations. The experimental ordering averaged 65.8% across 17 of 22 embryos. The gap was 34.2 percentage points under the declared clock and marker mapping. Both simulated cells already occupied their eventual bands at the first frame in 110 pairs. No pair began with both cells coexpressing and ended in opposing bands during this short window. [Circuit comparison and timing controls](progenitor_circuit_erk_order_assessment.md)

**A cell’s ERK rank in the first image modestly predicted its later marker class in intact mouse embryos.** Across 280 directly linked cells from 22 held-out embryos, adding rank to developmental stage increased accuracy from 40.7% to 43.5%. The log-loss gain was 0.0103 nats (within-embryo shuffle p = 0.008, descriptive embryo interval −0.0061 to +0.0260). GATA6-positive cells outranked NANOG-positive cells in 65.8% of cross-class pairs across 17 informative embryos. The forecast was fitted across embryos in the published dataset. [Held-out experimental comparison](progenitor_erk_rank_endpoint_assessment.md)

**Mouse blastocyst ERK reporter readings preserved cell ordering better than they established absolute precision.** In 12 early embryos, pairs of cells later classified as double-positive kept their order by ERK reporter signal five minutes later in 91.2% of comparisons (embryo-weighted). Apparent five-minute variability in reporter units was 5.86% in this group and 3.26% across four MEK-inhibited embryos. Absolute 2% precision in the simulation’s active ERK fraction remains uncalibrated. [Experimental reporter analysis](progenitor_erk_reporter_precision_assessment.md)

**A cell-matched ERK reading detected 80.6% of NANOG-high switches across 360 new simulated histories.** Of 1,180 initially double-positive cells, 232 switched after removal of two NANOG-high cells. The 95% history-bootstrap interval for detection was 77.9–83.1%, and five of ten prespecified groups of 36 histories reached 80%. All ten met the false-positive and early ligand-error criteria. The pooled false-positive rate was 8.8% with the ERK reading and 26.7% using markers and ligand alone. [Independent replication and paired controls](progenitor_erk_replication_assessment.md)

**One pre-depletion ERK activity reading per cell reduced false alarms, with a loss in switch detection.** At 2% CV in the markers, ligand and ERK, the false-positive rate fell from 30.1% to 8.9% and early ligand error from 3.39% to 1.93% across 36 simulated histories. Sensitivity fell from 96.2% to 82.3% (95% history-bootstrap interval 75.0–88.9%). The registered primary point-estimate criteria passed at 2% ERK CV and failed at 3%. [ERK reading test and shuffled control](progenitor_erk_reading_assessment.md)

**Providing exact simulated ERK gains removed 94.8% of false alarms at 2% measurement CV.** Across the same 36 histories and 16 repeat readings, false alarms fell from 496 to 26 and sensitivity rose from 96.2% to 98.9%. Correcting only the tag’s interpretation of the original ligand forecast left a 31.7% false-positive rate. Using exact gains both to generate and to interpret the signal lowered it to 1.58%. The forecast then passed the tested joint error levels through 5%. [Paired gain test and crossed readouts](progenitor_known_gain_assessment.md)

**The pre-depletion forecast met its accuracy criteria at 1% measurement CV and failed at 2%.** Across the same 36 histories and 126 tags, both levels detected 96.2% of NANOG-high switches. False-positive rates rose from 7.95% to 30.10%, and early ligand error rose from 1.39% to 3.39%. Marker-only perturbations produced more false alarms than ligand-only perturbations at both matched control levels. The error model uses hypothetical independent measurement noise. [Precision test and source controls](progenitor_snapshot_noise_assessment.md)

**A pre-depletion forecast detected all 23 NANOG-high switches in 36 fresh histories, with one false alarm.** Starting with intact NANOG, GATA6 and ligand concentrations, the reduced circuit predicted the first 100 units of ligand response with mean error 0.40% of starting ligand. Holding survivor secretion fixed gave 9.71% error. All 108 arms qualified after a tighter reference calculation for one history. The test used exact marker concentrations in adapted preparations. [Snapshot forecast, controls and numerical qualification](progenitor_snapshot_forecast_assessment.md)

**A prospectively fixed low-signal duration predicted NANOG-high switches in fresh preparations.** Across 36 independent 16-cell histories, 115 initially double-positive cells were followed. After NANOG-high depletion, a 16-unit duration rule caught all 23 switches and reduced false alarms from 23 to seven. Final input alone caught four switches. Final input correctly assigned all 115 endpoints after GATA6-high depletion and in the intact controls. The forecasts used the ligand waveform generated by each treated population. [Fresh-cohort forecasts and error counts](progenitor_fresh_forecast_assessment.md)

**After a 12-unit ligand reduction and restoration, all 23 tags were double-positive, and 12 from seven histories could replenish either missing marker state.** The other 11 tags from six histories responded only to GATA6-high loss. Every tag reproduced its own settled intact-tissue concentrations and depletion responses, including the same 12 two-way responders. The selected original double-positive starts had responded both ways in all 23 cases, and the earlier ERK-block starts in 16. [Paired functional rechallenge](progenitor_restored_state_rechallenge_assessment.md)

**Exposure duration determined which of three marker states persisted after intact ligand was restored.** For 23 initially GATA6-high cells from 13 histories, a 4-unit exposure to 75% ligand allowed all 23 to recover GATA6-high. At each tested duration from 10 through 13 units all 23 settled double-positive. At 22 units all 23 settled NANOG-high. The median cell-level transition brackets were 6.0625–6.125 and 15.9375–16 model units. All cells were still double-positive on both sides of the latter boundary when ligand was restored. [Timed restoration and cell-level intervals](progenitor_timed_ligand_restoration_assessment.md)

**Restoring intact ligand recovered the original GATA6-high state in all 17 intermediate cells from 12 histories.** After settling at 87.5% ligand, they regained the marker class a median of 1.5 model units after restoration and returned to their own four-component pre-reduction state. Four other tags remained GATA6-high throughout and two stayed NANOG-high. After settling at 75%, all 23 tags from 13 histories stayed NANOG-high upon restoration. [Matched restoration and reduced-dose controls](progenitor_ligand_restoration_assessment.md)

**Acquired GATA6-high cells lost their marker classification at a median ligand level between 89.06% and 89.45% of their own intact control.**
All 23 tags from 13 histories still exceeded the GATA6 cutoff immediately below their individual retention boundary, while NANOG had risen above its low cutoff. At 87.5% ligand, four remained GATA6-high, 17 fell outside the three marker classes and two became NANOG-high. At 75%, all 23 settled NANOG-high, as did their matched comparison copies. [Ligand-dose test and individual retention intervals](progenitor_ligand_retention_assessment.md)

**The acquired marker states persisted at a common intact-control ligand level. Complete ligand withdrawal drove every copy to NANOG-high.**
Among 23 post-pulse tags from 13 histories, all 23 GATA6-high endpoints and all 16 acquired NANOG-high endpoints survived the switch to the tag's intact-control level. The 16 tags retaining both states came from nine histories. The seven other NANOG-high-depletion copies stayed double-positive at that level. At zero ligand, all 138 copies from the original and post-pulse arms settled NANOG-high. [Paired ligand-withdrawal assessment](progenitor_ligand_withdrawal_assessment.md)

**Sixteen of 23 cells left double-positive by a one-unit ERK block could replenish either missing marker state.**
These tags came from nine of 13 histories. All 23 stayed double-positive in their intact controls and
reached GATA6-high after GATA6-high depletion. Seven stayed double-positive after NANOG-high depletion.
The same seven also lacked the NANOG-high response in age-matched intact preparations. The original
pre-depletion tags responded both ways in all 23 cases. Their age-matched unpulsed copies on the
GATA6-depletion trajectory remained GATA6-high under every signal.
[Rechallenge from five matched starting states](progenitor_double_positive_rechallenge_assessment.md)

**Three of 23 tagged cells recovered GATA6-high after a one-unit ERK block once their GATA6-high state had settled.**
None recovered at first marker crossing. The three late recoverers were cells 9 and 15 in history 0
and cell 11 in history 1, spanning two of 13 histories. All 23 settled NANOG-high after the
five-unit block at every stage. Replaying the same ligand waveform across stages preserved every
cell's outcome. [Challenges at first marker crossing and after settlement](progenitor_gata6_maturation_assessment.md)

**An opposing ERK pulse can interrupt an emerging GATA6-high response and, with longer exposure, redirect it to NANOG-high.**
Starting at each tag’s earliest successful higher-ligand exposure, all 23 unpulsed cells from 13 histories
settled GATA6-high. A one-unit block of ERK activation left all 23 double-positive through settlement.
After a five-unit pulse, all 23 reached NANOG-high only after native signaling resumed. At 0.01 units,
10 still reached GATA6-high and 13 settled double-positive. All 23 were double-positive when challenged.
[Paired pulse and withdrawal outcomes](progenitor_nanog_challenge_assessment.md)

**A finite period of higher ligand was sufficient for all 23 peer-removal responders to finish entering the GATA6-high state on the original ligand.**
Across 13 histories, 4/23 settled GATA6-high after a switch at time 20, 14/23 at time 30, and
23/23 at time 50. Each cell's earliest successful tested switch preceded its first marker crossing,
by a median of 4.64 model time units. All 23 individual switch intervals passed verification,
including a tighter solver check for one near-boundary path.
[Timed ligand withdrawal and cell-by-cell results](progenitor_ligand_switchback_assessment.md)

**Replaying the original ligand abolished the GATA6-high rescue in all 23 peer-removal responders.**
Across 13 histories, the same tagged cells supplied with the original tissue's ligand during
GATA6-high depletion stayed double-positive. All 23 reached GATA6-high on the peer-removal
ligand. By model time 100, removing peers had increased ligand by a median of 11.8% during this
challenge. The experiment identifies dependence on the ligand trajectory in the shared-pool
model. The duration of exposure needed for rescue remains open.
[Matched ligand replays after peer removal](progenitor_peer_ligand_replay_assessment.md)

**Removing other double-positive cells can give the same tagged cell both replenishment responses.**
With the tagged cell’s starting state and ERK gain fixed, 23/215 cells gained both responses when
all other double-positive cells were removed. In the subset with equal-size deletion controls,
20/201 responded both ways after removing double-positive peers versus 1/201 after removing
single-high peers. At a fixed size of 16 cells, replacing all double-positive peers with single-high
donors gave 16/215 two-way responders versus 0/215 with double-positive donors. Adding a
double-positive peer abolished the response in all four previously two-way-responsive singletons
with either donor. Adding a single-high cell also abolished it in those same four cells.
[Progenitor-number interventions](progenitor_number_assessment.md)

**An individual double-positive cell can replenish either missing marker state, but most successful
preparations recruited different cells.** With native ERK gains, 4/230 tagged cells stayed
double-positive in the intact control and reached the appropriate single-high state in each
depletion copy. Each was the only double-positive cell in its preparation. Of the 34 native
preparations with strict two-way replenishment, 4 contained such a cell and 30 required different
cell IDs. Different cells also accounted for 77–90% of successes in the four main ligand replay
comparisons. [Same-cell depletion traces](progenitor_same_cell_assessment.md)

**The double-positive gain advantage persists on identical ligand input.** Across 68 adapted
preparations from 24 histories, protecting the double-positive cells' own ERK gains improved
GATA6-high replenishment by 19.5 points on ligand from a protected source and 17.1 points on
ligand from the equal-count random control. Two-way success improved by 15.1 and 14.0 points.
Protected cells entered the GATA6-high state less often in the intact shams, giving a larger net
response to depletion. Two draws missed the full trajectory tolerance, but the endpoint contrasts
remain positive under adverse scoring of all three flagged draws. [Reciprocal ligand replay](progenitor_erk_ligand_replay_assessment.md)

**Protecting the ERK gains of initially double-positive cells gave the highest observed two-way
replenishment rate.** With the removal cells' gains fixed in every arm, success was 38.1% for
double-positive protection, 31.4% for NANOG-high protection, 28.4% for GATA6-high protection and
19.8% for removal cells alone (68 eligible preparations, 24 parent histories). Double-positive
protection exceeded equal-count random protection by 13.7 percentage points (adjusted interval
4.3 to 22.6). It outperformed GATA6-high protection, while its lead over NANOG-high protection
remained uncertain. [Class-specific gain protection](progenitor_erk_class_protection_assessment.md)

**Two-way replenishment depends on which starting marker classes carry the ERK sensitivities.**
Across 68 eligible adapted preparations from 24 parent histories, the native assignment succeeded in
34/68 (50.0%). Shuffling all gains gave 14.8% success. Fixing the gains of the four cells designated
for removal gave 19.8% when the remaining gains were freely shuffled and 47.7% when they were
shuffled within starting marker classes. The latter comparison preserves the gain distribution after
either depletion. Its paired difference was 27.9 percentage points (95% history-cluster interval
15.8 to 39.0). [Gain reassignment assay](progenitor_erk_shuffle_assessment.md)

**The three flagged ERK preparations and their controls settled by time 2,600.**
One tracked double-positive cell became GATA6-high late. Its preparation still failed the reciprocal
NANOG challenge. Replacing the affected rows preserved two-way replenishment in 12/59 versus 1/59
original preparations and 34/68 versus 0/68 adapted preparations (variable versus mean-matched
uniform gain). The median paired gains in original proportion-gap closure were 60.8 and 34.8 points
for original GATA6 and NANOG depletions, and 0 and 54.4 points for the adapted depletions.
Other preparations retain their screened time-600 endpoints. [Settling follow-up](progenitor_matched_erk_settling_assessment.md)

**Variable ERK sensitivity increases two-way replenishment at 600 model units from matched starting cells.**
Variable versus survivor-mean-matched uniform sensitivity produced sham-adjusted two-way responses
in 12/59 versus 1/59 original preparations and 34/68 versus 0/68 adapted preparations. For adapted
starts, the median paired gain in original proportion-gap closure was 54 percentage points after
NANOG-high loss and zero after GATA6-high loss. Three trajectories missed a final-window stability
criterion. [Matched starting-state comparison and qualification](progenitor_matched_erk_assessment.md)

**Double-positive cells can replenish either depleted marker state in a shared-ligand population.**
After separate two-cell removals from the same preparation, 34/68 eligible preparations with
variable ERK sensitivity and 0/59 with identical kinetics replenished both depleted states.
The median fraction of the single-high proportion gap closed was about 54% in each direction
with variable sensitivity and zero with identical kinetics. The 72 preparations reuse 24 noise
histories at three spreads. The variable arm also relaxed to a different composition before
depletion. [Matched depletion tests and full-composition scores](progenitor_repair_recovery.md)

**Opposite within-cell marker orders fit the same late-pulse and vehicle endpoints.**
The example simulations change only the intermediate state of initially GATA6-only
converters, conserving lineage mass and reproducing all three experimental class means.
In the fixed regulatory circuit, moving both detection thresholds from 50% to 75% of
their reference ranges reverses the observed order. [Simulation and threshold sensitivity](late_marker_order_assessment.md)

**The common-start time course does not identify the order of NANOG gain and GATA6 loss in individual cells.**
At E3.25, 77.5% of ICM cells already expressed both markers on average. After eight hours
of inhibition, all 134 cells in five treated embryos expressed NANOG alone. Baseline and
endpoint cells came from different embryos. [Age-matched time course and live-reporter evidence](common_start_marker_order_assessment.md)

**A rate model calibrated on the late four-hour pulse clears GATA6 too quickly at two hours.**
Across seven embryos, 76 of 156 inner-cell-mass cells remained GATA6-positive, including
35 that also expressed NANOG. The forecast was 32 and 17 cells. It underestimated the
embryo-weighted fractions by 28.8 and 12.8 percentage points. All four comparators also
missed the joint criterion. [Two-hour held-out marker test](late_two_hour_pulse_assessment.md)

**The same four-hour inhibition produces a larger late marker response in mouse ICM.**
Across 42 embryos in the matched four groups from Bessonnard et al., the late-minus-early
effect was +36.7 percentage points for NANOG positivity and −48.1 for GATA6 positivity.
A two-interval population rule forecast both late effects within four points and tied a
complete-conversion comparator. Continuous fluorescence shifts and the hours-based
regulatory-circuit prediction remain unresolved. [Experimental benchmark](stage_inhibition_pulse_assessment.md)

The separately registered [window-source withdrawal study](identity_window_withdrawal_assessment.md)
continues the four patterned shared-pool endpoints with full endogenous ligand
dynamics. All 72 paths pass the registered numerical screens and the
[independent saved-data recount](../archive/study-reviews/2026-11-20-identity-window-hold/withdrawal_assessment.md).
At both 600 and 1200 model-time units, held-source controls retain the
G-high/coexpressing profiles. Abrupt and 100-unit withdrawal instead retain
the original G-high cells while converting the original coexpressing group
to N-dominant according to the earlier G−N rule. Alternating preparations
finish 8 G/8 N, long preparations 5 G/11 N; small matched 1% perturbations
give the same counts. Two representative source-free endpoints are locally
stable by finite-difference full coupled Jacobians. The 72 paths are nested
within four constructed profiles on one graph, not independent embryos; the
original parent has incomplete historical dependency/output provenance. The
retained endogenous pool can support collective memory, so this does not
demonstrate cell-autonomous identity, development, or robustness to stronger
challenges. The maximum ligand-budget residual, 8.22e-10, is below but close
to the registered 1e-9 gate.

The [window-hold identity study](identity_window_hold_assessment.md) completed
72 full-ligand integrations on a fixed 16-cell network. At source 0.00516,
four spatially nonuniform receptor perturbations produce a G-high versus
coexpressing split in both solvers for the shared-pool model, while the tested
ring cases do not. The preregistered mixed G/N criterion is **not met**: both
chemical profiles are classified G. Uniform and common-profile controls at
this source differ in contrast between BDF and Radau, even though their
registered type counts agree. Describing every seeded case as split, or the
result as solver-independent spontaneous fate emergence, would overstate the
evidence. The window was chosen after the preceding ramp, the split readout
was identified after inspection, and its independence from the maintained
source remains untested. The [independent saved-data recount](../archive/study-reviews/2026-11-20-identity-window-hold/assessment.md)
reconstructed all 72 time grids, initial seeds, outcomes and sampled ligand
balances; its maximum normalized budget residual was 2.63e-10. Full
finite-difference Jacobians confirm the local stability of selected endpoints
under the held source. The original registration omitted a transitive model
dependency, runtime versions and output hashes, so launch-to-audit provenance
cannot be established in full; the budget check uses solver-saved production
and loss and was not a preregistered gate.

The [centroid small-load study](centroid_small_load_assessment.md) completed ten
paths at two clocks. At F=0.5, the path reached t=32 without satisfying the
declared rest criterion. At F=1, 2 and 4, mesh-quality guards ended both
clocks early; rest or release at t=32 is unresolved. Estimated relaxation
times and suggested peeling thresholds are post-hoc hypotheses, not measured
asymptotic states. Friction, loading and material parameters are uncalibrated.
The earlier centroid report's claimed tenfold cost difference compares a force
with an energy per area and is not a valid energetic comparison; see its
[dimensional correction](centroid_load_release_assessment.md).

The subsequently completed [remeshed centroid-load panel](centroid_remesh_release_assessment.md)
reports ten paths, including an F24 release bracket and longer contact
shrinkage than the earlier mesh allowed. Its report identifies a runner
defect: near-release refinement can discard an attempted remap, notably in
F4. Therefore the producer's reported remap counts and near-release outcome
need independent reconstruction; no threshold or continuous event certificate
is established. F4 did not reach the declared horizon, so its later release
status is unresolved, not a negative result. The original outputs and
forecast remain unchanged. The [independent saved-data audit](centroid_remesh_release_v1_independent_audit.md)
verified the listed pins, parent prefixes and reported sampled budgets, and
identified 181/362 affected F4 and 43/87 affected pre-release F24 remaps at
the coarse/fine clocks. This is not an independent full trajectory replay.
The [corrected comparison](centroid_remesh_release_v2_protocol.json) is
registered separately and awaits preflight and execution.

The matched [modest-load relaxation pilot](modest_load_relaxation_assessment.md)
and [t=1/4 continuation](modest_load_relaxation_continuation_assessment.md)
probe a single 16-sector shared-shape doublet with force 32 and a no-load
control. The pilot passed independent audit; all four continuation paths pass
producer gates and independent audits. The audit checks saved time, energy and
work accounting at every step and independently reconstructs mechanics and
geometry on a declared stride, boundaries and near-release samples. In the fine
loaded path sampled reaction fell from 13.7619 at the start of the plateau to 13.4133 at t=1/4; shape RMS
speed fell from 0.2651 to 0.2039. No sampled reaction reached the predeclared
near-release screen, but positive samples are not continuous event certificates.
The shape was still moving, the model held the contact bonded and the friction
length remains uncalibrated. No release, transport across an opening, physical
rate or spatial convergence is established.

The [higher ligand-source ramp](identity_high_source_ramp_assessment.md)
tests fixed 16-cell shared-pool and ring preparations with full ligand
dynamics and fixed kinetics. Actual ligand crossed the value of a prior
fixed-input single-cell fold, but the state was too far from that branch to
establish a dynamic fold crossing. No tested small seed produced sustained
anticorrelated G/N contrast; the common response returned near its starting
state after source withdrawal. The initial complete panel failed its 1e-9
ligand-budget gate (1.16946e-9). A separately registered tighter-tolerance
repeat passed that unchanged gate (1.20776e-10) and independent saved-array
and readout audits; the original failure remains. This is a fixed chemical
assay, not autonomous biological identity or development from a zygote.

The independently audited [mesh-reaction sampling diagnostic](mesh_reaction_sampling_assessment.md)
replays 1,792 intervals from 12 bonded paths and identifies every interval as
unresolved for lack of a continuous trajectory enclosure; all stored reaction
samples are positive and fine-clock endpoint differences are at most 2.94e-8.
Frozen-mesh synthetic controls expose crossings and grazing that three samples
miss. An expanded independent KKT reconstruction passes 142 checks with
maximum reaction difference 5.16e-13; its process was single-threaded but did
not impose the 6 GiB VMS cap used by the producer. This is a sample-based
screen, not a certified bound or a deformable opening.

The separately registered [fixed-iteration midpoint panel](fixed_iteration_midpoint_assessment.md)
uses exactly two Newton updates per volume retraction. Independent replay
reconstructs 3,584 earlier saved trials, and the new moving panel passes
266/266 independent checks across 12 bonded paths and 1,792 steps. Its maximum
work–energy residual is 1.14449e-7 against 1e-6; old/new endpoints differ by
at most 6.30e-14 model lengths. This is local and fixed-bond qualification of
the new method, not a retroactive pass of the earlier strict iteration-count
audit or a contact-opening result.

The independently checked [event-bound availability screen](mesh_event_availability_assessment.md)
marks all 1,792 saved intervals unresolved because no validated continuous
trajectory enclosure is available. Sampled positive reactions do not rule
out between-frame crossings. Its illustrative scalar counterexample is not a
physical mechanics trajectory; the helper remains unconnected to the mesh
integrator and does not certify events.

The [same-load projected-midpoint follow-up](deformable_gap_midpoint_assessment.md)
tests 12 bonded trajectories at three clocks; all producer gates pass and
loaded energy residuals decrease on refinement. Independent reconstruction
passes 251 of 254 checks, with its strict overall audit failed because exact
Newton iteration-count metadata differ on three paths. A supplemental
diagnostic reproduces the producer's recorded stopping decisions and finds
independent coordinates within 8.2e-14; the original strict failures remain.
The 32-sector endpoint differences show a roughly fourfold refinement ratio,
while 16-sector differences are below the declared order-resolution floor.
No opening or open-phase transport was exercised. The separate
[event certification controls](contact_event_certification_controls.md) are
conditional on continuous-trajectory bounds not yet available for the mesh,
and are not integrated into the physical solver.

The [deforming shared-shape gap pilot](deformable_shared_gap_assessment.md)
adds a nonnegative scalar gap to a deforming shared reference mesh and uses a
new two-shell/rim friction assumption. Its independent static checks pass, but
all four prescribed-load paths remain bonded and fail opening and the 1e-6
energy-budget screen; finer-clock residuals are 2.29e-4 and 2.47e-4 for
16/32 sectors. Independent saved-frame audit reconstructs all eight cases and
935 checks. Open-phase transport, topology maps and event localization were
not exercised; exact-boundary and potentially multiple roots require separate
tests. Post-result starting-state reaction thresholds are exploratory, not a
calibration or observed transition. This constrained shared-shape pilot does
not qualify general free-cell detachment, remeshing or development.

The independently audited [loaded deformable fixed-bond precursor](deformable_loaded_contact_assessment.md)
uses the consistent metric with volume-constrained shells, moving rim, a
prescribed nodal force and one-way tracer exchange. The original two coarse
loaded paths fail their 1e-6 energy budget. The separately registered finer
follow-up passes 1,139 independent checks with loaded residuals 3.23e-7 and
4.05e-7, preserving the earlier failure. At the finer clock the matched
fractional interface-area responses are -1.28865e-5 and -8.62854e-6; their
49.35% difference barely passes the 50% finite screen. The loading changes
with mesh sampling, the collision checker is shared and topology stays fixed;
this does not qualify general deformable detachment, remeshing or development.

The independently audited [reduced cohesive loading test](cohesive_rigid_contact_assessment.md)
evolves a single nonnegative gap coordinate for rigid doublets with an
uncalibrated cohesive potential, prescribed loading and finite well-mixed
medium. The original 45-case panel fails energy-budget and reference gates;
an independently reviewed, separately registered finer-clock 30-case follow-up
passes the unchanged gates and 633 independent checks. The load-driven gap
opens at t=0.5 and recloses near t=3.25444; its maximum is about 1.54944 model
length units. Force and drag both scale with area so identical gap trajectories
across meshes are built in, not spatial convergence. The direct contact
conductance switches discontinuously on opening. This is not progressive peel,
resolved fluid mechanics, deformable-cell topology discovery or calibration.

The independently audited [prescribed contact-event map](consistent_metric_contact_event_assessment.md)
duplicates and separates actual doublet shell meshes and later restores their
connectivity, with a finite donor bulk and lumped film on opening and a
conservative return on closing. All 36 corrected-run cases and 4,921 audit
checks pass; direct flux across the open gap is zero and the maximum total
amount drift is 2.35e-15. The first run failed report serialization and remains
preserved; its separately reviewed correction changes no numerical gates or
model. Rigid movements and event times are imposed, event work is energy-jump
bookkeeping and the medium is lumped. The time-step checks test a
piecewise-constant semigroup and event accounting, not mechanically resolved
opening, changing-geometry convergence or biological development.

The independently audited [consistent-metric passive transport replay](consistent_metric_transport_bridge_assessment.md)
uses measured interface areas and volumes on all 12 audited moving fixed-bond
doublet paths. Conservative midpoint exchange, Radau and independent
integrating-factor quadrature agree; the independent saved-frame audit passes
800 checks. At the finer mechanics clock, distorted versus fixed-area shifts
are +2.782e-8, +3.791e-8 and +4.593e-8 on 16/32/64 meshes. Control shifts at
32/64 fall below the declared 1e-9 floor; they are unresolved, not zero. This
short, one-way passive-tracer replay uses an uncalibrated permeability and no
medium, opening, topology change, reaction, ligand dynamics or feedback; it
does not qualify changing-contact free-vertex mechanics or biological signals.

The independently audited [consistent-metric matched-clock screen](rim_consistent_metric_matched_clock_assessment.md)
uses common, distinct 1/8192 and 1/16384 timesteps across 16/32/64 sectors;
two 64-sector paths are audited reuses. All registered time, adjacent spatial,
branch, clock and sampled-frame gates pass. At the finer clock responses are
-9.158645e-5, -1.190936e-4 and -1.417017e-4, and adjacent differences are
30.034% and 18.983% of the smaller response against the 50% bound. Independent
reconstruction checked 12 trajectories, 1,152 steps and 1,164 frames. This
targeted test followed observed failures; it is a finite-level fixed-contact
screen rather than a proof of continuum convergence, friction calibration or
qualified developmental coupling. The previous failed screens remain intact.

The [consistent surface-plus-rim friction metric screen](rim_consistent_metric_assessment.md)
passes its independently reconstructed six-start static and subdivision
pullback checks. All twelve moving paths reach their horizon; independent
audit verifies 274 accepted steps and 286 saved frames, but four paths fail
their prescribed-clock gates through backtracking. Raw 16-to-32 and 32-to-64
shape-response ratios are 30.19%/30.11% and 18.74%/18.86% respectively, below
the nominal 50% bound, but neither spatial comparison qualifies under the
registered protocol; 32 and 64 also use different requested timesteps. These
exploratory ratios do not erase previous failures, prove convergence, or
qualify uncalibrated mechanics for chemistry or developmental coupling.

The independently audited [restricted-motion comparison](rim_line_friction_restricted_motion_assessment.md)
uses a full projected fine metric and confines the subdivided surface and its
volume corrections to the coarse prolongation subspace. At 1/4096 the coarse,
restricted and unrestricted shape responses are -5.86671e-5, -7.90691e-5
and -9.25860e-5. The ordered increments -2.04020e-5 and -1.35169e-5 both
exceed the prespecified 25% screening floor and are stable across the two
clocks. Independent reconstruction passes four new paths and 96 steps. These
finite-time increments depend on the order and evolving paths; they are not
unique causal fractions, and they do not repair the independent-mesh spatial
failure or calibrate friction. Chemistry and developmental coupling remain
unqualified.

The independently audited [matched-clock comparison](rim_line_friction_matched_clock_assessment.md)
uses 1/2048 and 1/4096 for the original 16-sector, exact-facet nested and
independently generated 32-sector paths. All same-mesh time screens pass,
but the 16-to-32 response differs by 55.923% and 55.910% of the smaller
effect, exceeding the registered 50% spatial limit. At 1/4096 the responses
are -5.8667e-5, -9.2586e-5 and -9.1468e-5. The time-stable nested-minus-16
increment is above the 25% screen and the independent32-minus-nested
increment is below it. This post-result-informed, path-dependent diagnostic
is not a unique causal attribution: subdivision changes the velocity space
and effective metric, and independent32 also changes the represented geometry
and connectivity. All 12 new/reused paths and 288 steps were audited; the
uncalibrated fixed-contact model is not qualified for developmental coupling.

The separately registered [nested finer-time check](rim_line_friction_nested_finer_time_assessment.md)
compares the same nested starts at 1/2048 and 1/4096. Distinct accepted clocks,
response and energy screens pass, with fractional energy-loss differences
6.756e-7 (control) and 6.682e-7 (shape) against the 1e-6 limit. Independent
frame-by-frame reconstruction passes, including interface quality at every
sampled frame; an earlier audit had only checked that quality at the start.
This finite-horizon same-mesh time result does not undo previous time failures,
resolve the 16-to-32 spatial gate, or establish physical calibration. The
prior coarse and independent-32 comparisons also use a different timestep.

The independently audited [exact-facet nested-geometry diagnostic](rim_line_friction_nested_geometry_assessment.md)
preserves the 16-sector surface and volumes under triangle subdivision. At the
same refined metric, allowing all fine-mesh velocity directions increases
instantaneous dissipation from 0.004942 to 1.938002 (control) and from
0.009280 to 1.934833 (shape). The first moving panel fails its distinct-clock
and energy comparisons. A separately registered finer-clock follow-up passes
the response and distinct-clock comparisons, but its fractional energy-loss
differences, 1.359e-6 and 1.344e-6, exceed the 1e-6 tolerance. Therefore the
moving decomposition remains unqualified and the prior spatial failure remains
open. This is a manufactured fixed-contact test using uncalibrated friction,
not evidence of biological mechanics or a qualified chemistry coupling.

The [finite contact-line friction screen](rim_line_friction_moving_assessment.md)
keeps the surface energy and forces and adds a fixed, uncalibrated rim-drag
metric. Independent checks pass for 18 static cases and 12 moving paths (240
accepted steps). The specified moving model reduces shape-response mesh
sensitivity, but the 16→32 comparison differs by 55.9–56.0% of the smaller
effect, above the registered 50% limit; 32→64 passes at 33.2–33.3%. The
overall gate fails. A first moving attempt was intentionally interrupted for
a reporting correction and is preserved. This single manufactured fixed-
contact test does not establish convergence, biological calibration or
qualification for chemistry coupling.

The independently audited [64-sector separated-clock follow-up](rim_n64_clock_assessment.md)
completes eight paths using distinct full accepted steps 1/4096 and 1/8192.
The shape-response contrast differs by 0.0531% of its smaller magnitude across
the clocks, and the resolved combined and interaction contrasts also pass
the registered temporal screen. Uniform-volume effect remains below the
1e-6 floor. All 384 accepted states and saved force arrays pass independent
reconstruction. This tests one mesh in time and does not reverse the failed
spatial mesh gate or qualify chemical-mechanical integration.

The post-result [static patch-boundary force counterfactual](rim_line_load_counterfactual_assessment.md)
subtracts the discrete line loads and recomputes the global volume projection
without moving the cells. On 16/32/64 meshes, the shape–control initial area
rates change from −0.010981/−0.022698/−0.045145 to
−0.000678/−0.000564/−0.000479. Both individual rates also change dramatically,
so this altered force field is not a physical correction or finite-time proof.
Independent force/rate reconstruction passes, but its first absolute ratio
check fails for the three small-denominator volume contrasts; a separate
scale-aware diagnostic passes and does not erase that failure.

In a post-result, independently audited [affine-cap Young-force diagnostic](rim_affine_young_exploratory_assessment.md),
the volume-preserving shape change tilts the cap and produces a nonzero
continuum contact-line residual of 0.0375236 per model length; control and
uniform-volume changes have zero residual in this idealized calculation.
The measured shape-minus-control facet conormal contrasts approach that value
across the three separately sampled meshes. This supports a line-force
interpretation of the initial sensitivity but does not prove the mechanism of
the complete finite-time mesh response or qualify developmental mechanics.

The independently audited [saved-frame force localization](rim_localization_assessment.md)
reconstructs all 12 prior paths and nine paired contrasts. At the initial
shape/control comparison, the changing free-surface and shared-interface
energy gradients make large opposing contributions; the direct inverse-mass
change is small in this particular algebraic split. Nearly all interface-area
rate is assigned to the near-rim band, but this is structurally expected for
the approximately planar interface: its interior area gradient is near zero.
The decomposition is not a selective-force experiment or a spatial-convergence
proof. The genuinely separated-clock follow-up is a separate study.

The independently audited [shape–volume three-mesh follow-up](rim_cap_shape_volume_assessment.md)
completed 24 paths and 182 steps. At requested dt=1/1024, the volume-preserving
shape effects on fractional contact-area change were −8.55e-5, −1.756e-4 and
−3.414e-4 at 16, 32 and 64 rim sectors; both adjacent signal-relative mesh
comparisons fail. Combined shape–volume effects likewise fail; uniform-volume
effects lie below the registered 1e-6 response floor and are unresolved. At
64 sectors the control and volume clock pairs partly share actual accepted
steps, so their apparent timestep agreement is limited. All framewise path
checks and independent reconstruction pass, but nodal-force arrays requested
by the protocol were not saved and had to be reconstructed from states. This
one manufactured fixed-contact fixture does not qualify the mechanics for
coupling or establish biological shape behavior.

The [short moving balanced-cap screen](rim_moving_balanced_cap_assessment.md)
replaces the disk fan by a conforming triangular-lattice interface and applies
a matched 5% axial shape-and-volume perturbation. All eight paths pass their
individual and absolute comparison checks, but both predeclared signal-relative
mesh gates fail: the contact-area response differs by about 105% of the smaller
effect, versus the 50% limit. Independent reconstruction checks all 48 steps.
The original two polyhedral resolutions have differing initial geometry and
targets, and the one fixed-bond manufactured fixture cannot establish a
convergence rate or qualify moving contacts for chemistry integration.

The [smooth-shell dynamic screen](smooth_shell_dynamic_refinement_assessment.md)
passes its three-resolution/two-clock gates and independent 288-step audit for
one short, volume-matched single-shell preparation. Its absolute energy-loss
tolerance exceeds the observed change, and endpoint quadrupoles include initial
tessellation differences; it is not a contact or biological validation. The
separate [static rim-force controls](rim_young_force_assessment.md) and their
independent audit show decreasing discrete mismatch on analytically balanced
projected caps; lowering interface tension on the saved faceted doublet does
not balance its existing geometry or eliminate subdivision sensitivity. The
disk-fan meshes are not shown to be shape-regular, and no moving contact is
qualified by these screens.

The [static force and friction diagnostic](rim_force_metric_assessment.md)
reconstructs the initial mesh effect. For the saved doublet, dissipation is
0.260498 on the coarse mesh, 0.351474 on the prolonged coarse subspace with
the fine metric, and 2.461787 on the full fine mesh. Exact energy/volume
gradient and mass pullbacks pass. Controlled faceted and smooth-reference
sequences behave differently, with geometry correspondence and scope detailed
in the assessment; no dynamic or continuum qualification follows. The
registered doublet directional-difference gate failed narrowly at its one
float64 step. A separately registered wider-precision diagnostic and an
independent audit support cancellation but do not retroactively pass that gate.

The [same-start timestep refinement](rim_same_start_refinement_assessment.md)
passed on one fixed remeshed doublet through time 0.25: three distinct accepted
step sizes gave decreasing pointwise differences at all five common clocks,
and an independent audit checked all 448 accepted states. The separate
[nested-mesh test](rim_uniform_refinement_assessment.md) failed its energy
agreement screen despite individual-path gates passing. Its two meshes had
the same represented initial surface but different accepted timestep
schedules; a 9.45-fold difference in their initial discrete dissipation
rates shows sensitivity before stepping without identifying its cause. A
[post-result clock refinement](rim_uniform_refinement_clock_assessment.md)
then passes the within-mesh time checks on both meshes but still fails the
unchanged between-mesh energy gate at both finer caps (normalized differences
0.00060015 and 0.00059944 versus a 0.0001 limit). The independent audit
reconstructs all 96 accepted frames. This isolates a persistent sensitivity
over the tested clocks, not its physical or numerical cause.
Neither test qualifies contact changes, division, transport, biological
calibration or coupling to identity.

The [coupled-population mode/ramp study](identity_mode_ramp_assessment.md)
found decay of the tested tiny spatial perturbations, with no sustained
anticorrelated G/N contrast in the fixed 16-cell shared or ring model under
either the source-free control or the imposed-source ramp. One coexpressing
branch was sampled, not an exhaustive bifurcation map. The original full run
failed its ligand-budget gate; a separately registered tenfold-tighter repeat
passed the unchanged gates and an independent audit. The warning in the
original remains unexplained. These deterministic chemical tests have no
division, physical motion or claim of biological identity.

The [independent-seed stochastic robustness check](identity_noise_independent_robustness_assessment.md)
repeats the shared-pool perturbations at the single uncalibrated noise level
Ω=300 using 32 new chemical preparations. At time 300, N-cell removal yields
2.621 ± 0.152 more N-dominant surviving cells per preparation than the same
cells untouched (29 common eligible preparations); adding four N-dominant
copies yields 4.250 ± 0.601 more newly G-dominant hosts than adding four
coactive copies (32 preparations). Errors are paired standard errors; both
directions hold at both timesteps. One removal eligibility decision changes
across steps; all declared numerical/integrity gates pass. Negative-state
projection is applied but not counted, so clipping-rate sensitivity remains
unassessed. These are new stochastic seeds, not zygotes or developmental
histories; no physical motion, division, empirical lineage or signal
calibration is established.

The [unseen four-cell mechanics preparation](free_four_cell_unseen_assessment.md)
passes all revised criteria on six paths at three meshes and two timesteps.
The structural review reproduces the complete six-case/three-pair decision,
and a separate sampled surface comparison meets the prior transient and
endpoint comparators. A later independent audit checks saved mechanics and
all 32 mesh maps; its 18 floating-point collision flags are shared-vertex-only
under a separate exact calculation on the stored coordinates. The original
raw rim criterion still fails on all six paths; the original full-speed
criterion fails on both finer meshes. These are one engineered fixed-topology
preparation, not contact-rearrangement, physical-division or biological validation.

The [manufactured curved-contact benchmark](curved_contact_manufactured_assessment.md)
passes 36 passive-transport cases, 18 controls and 33 sampled meshes with
independent saved-data checks. Its contact–gap–contact motion is prescribed
in two disconnected doublets; it does not qualify free-tissue mechanics.
The limiting-contact mesh-quality probe exposes a remaining topology gap.

In the associated [high-tension pilot](curved_contact_manufactured_assessment.md),
two force-driven, fixed-bond paths stop at the mesh-quality guard with a
still-positive contact area after an approximately 98.2% reduction. Their
saved paths and carried clocks were independently audited. This exploratory
single-mesh result is not contact detachment or collision qualification.

The [coordinated rim-strip retriangulation](rim_strip_retriangulation_assessment.md)
raises minimum quality from 0.0500 to 0.2454 in both stopped endpoints while
passing its declared static surface, energy, volume and sampled-intersection
checks. A subsequent short fixed-bond continuation advances each remeshed
state by 0.125 time units; both original-mesh controls stop at time zero on
the quality guard. The positive remesh energy jump is accounted separately
from the ensuing energy decrease. Independent saved-frame reviews pass, but
the comparison does not establish timestep/mesh convergence, continuous-time
collision safety, detachment or a physical contact-rearrangement law.

The [moving-contact follow-up](identity_integration_battery_assessment.md)
is complete and independently audited: 32 paths, 345,741 reader checks and
one engineered fixed-volume four-cell preparation. All four selected G/N
profiles retain their late bands and regenerate in all paths. Under full
feedback, fixed versus evolving chemical contacts differs by 0.01529 in
normalized G/N, above the declared 0.01 floor; the tension/adhesion and added
polarity contrasts are 0.001677 and 0.000928. All are within-preparation
comparisons; no new developmental history, formation or physical division
is added.

The [unequal-partition follow-up](identity_integration_battery_assessment.md)
completes 288 paths / 576 segments with 10,129 producer checks and 120,346
independent checks passing. With fixed 45%/55% capacities and opposing
35%/65% G and 55%/45% N amount fractions, both selected profiles retain and
regenerate in **6/6 reused preparations per context**. All source-clock and
solver categorical decisions agree. Local G proximity is still 5/6: the same
preparation 4 reaches 0.011996 against the 0.01 limit, versus 0.011650 after
copying. These are conditional selected-family outcomes, not new chemical
preparations, histories or physical divisions. The failed
[free-surface ALE candidate](free_multicell_spatial_repair_assessment.md) leaves
physical division and fresh zygote development gated.

The [conditional-memory, established-birth and reverse-cue battery](identity_next_assessment.md)
is complete, independently audited and read-only verified. It reuses the same
24 second-cohort chemical preparations; inheritance uses the fixed first six
IDs, without success selection. Under either sham- or pulse-origin donor's
evolving receptor-input history, selected G/N descendants retain distinct
strict profiles and regenerate in **24/24 per context**. Receiver physical
ligand continues but has no reception edge; donor dynamics are one-way. This
supports intracellular choice conditional on these histories, not signal
independence. At the later **64→128 birth at 225**, selected G and instructed N
have already passed establishment and regeneration. Every origin/context/arm
retains and regenerates in **6/6** preparations. Native local G has no-birth
profile fidelity in **5/6**, with preparation 4 exceeding the 0.01 limit
(maximum 0.01165); its strict G band remains. Matched donor support gives 6/6
proximity. Reciprocal instruction switches the prefix-selected N target to G
in **24/24 shared and local**. After withdrawal, regenerated G persists in
**24/24 shared, 21/24 local**; local 13/15/17 are mixed or unresolved, with
**zero registered N recovery**. No mixed outcome is relabeled as recovery.
All selected categories agree across both source clocks and both solvers.
The 1,440 paths / 2,496 recipient segments finish in 1,045.92 s. All 39
preflight tests, 47,569 producer gates and 227,952 independent
checks pass; 41 files remain frozen. The 589.78-s read-only
repeat reproduces the audit and rejects both private count alterations,
binding every raw case and per-case receipt; all four parents remain unchanged.
No new chemical preparation, zygote, physical division or empirical prediction
is added. The [external gates](identity_next_external_gates.md) retain four
missing experimental mapping inputs and the failed general free multicell
mechanics criteria; component regressions do not remove those failures.

The [independent growing-cohort repeat](independent_growing_identity_assessment.md)
is complete, qualified and read-only verified. Twenty-four new chemical
realizations use the same kinetics, dose, targets, clocks and observation rules;
no new zygote history is added. Pre-cue opposing formation is **11/24 shared
undivided, 22/24 shared growing, 1/24 local undivided and 16/24 local growing**,
with identical IDs at both steps. Target availability is 20/24/5/24; verified
instruction and persistent regenerated N are **20/24/4/24**, with zero raw or
full G recovery. Sham19 in local undivided becomes Other and remains reported.
Every verified switch persists (20/20, 24/24, 4/4, 24/24), reproducing the first
cohort's qualitative response; formation yields remain variable and unpooled.
The local growing all-24 yield contrast +0.8333 (SE 0.0777) and interaction
+0.6667 (SE 0.1153) resolve operationally but include availability/sham effects.
Two shared-growing and seven local-growing prefix band entries differ across
steps; maximum normalized window-mean G/N differences are 0.0363 and 0.588.
Selected-target categories/effect decisions agree, not exact all-cell paths.
All 61 source checks, 43 tests, 22,214 producer gates and 412,746 independent
checks pass; 27 files are frozen. All 768 paths / 2,304 segments finish in
500.75 s. Four BDF warnings retain an unknown cause despite finite saved states
and passed solver gates. The 330.05-s audit repeat, both exact false-count
rejections and unchanged three-parent inventories pass. Persistent instructed
N does not locate all memory within individual cells; endogenous environments
can change after switching. Established-N inheritance, biological identity,
spatial organization and moving 3D development remain outside this assay.

The [growth-and-instruction comparison](growing_identity_challenge_assessment.md)
is complete, independently qualified and read-only verified. Same 24 maternal
chemical streams, unchanged kinetics, full endogenous ligand; zero new zygote
histories. Fine-step pre-cue opposing-capacity formation is **12/24 shared
undivided, 23/24 shared growing, 1/24 local undivided and 19/24 local growing**;
the coarse local-growing count is 20/24. Prefix target availability is
21/24, 24/24, 8/24 and 24/24. Verified instruction and regenerated N persistence
are 21/24, 24/24, 6/24 and 24/24, with zero raw or full G recovery. Every verified
switch persists; local-undivided shams 6 and 12 also lose G, so their responses
do not establish causal instruction. The local growing yield contrast +0.75
(SE 0.0903) and interaction +0.625 (SE 0.1175) resolve operationally, but combine
target opportunity and sham stability, rather than isolating memory improvement.
Local-growing has 12 prefix band discrepancies and maximum normalized window-mean
G/N difference 0.955; selected-target response/effect decisions agree across
clocks/solvers. Pre-cue formation conjunction is not post-cue whole-tissue pattern
survival. Division during instruction is not established-N inheritance; local
alignment (22/24 growing) does not identify causal neighbor adoption. All 43
tests, 48 source checks, 22,214 producer gates and 412,668 independent checks
pass. All 768 paths / 2,304 segments complete in 524.84 s; 27 files are frozen.
Three BDF warnings have an unresolved cause despite finite saved accepted/sampled
states and passed solver gates. Read-only audit repeat, both exact falsified
counts and unchanged parent inventories pass. An unchanged independent chemical
cohort follows; conditional state memory remains distinct from autonomous
biological identity.

The [signal-history and recovery-factorial comparison](identity_feedback_recovery_assessment.md)
is complete, independently qualified and read-only verified. The audit repeat
is identical except for elapsed time; both exact false-count challenges are
rejected with original artifacts unchanged. Same 24 chemical preparations,
fixed kinetics, zero new zygote
histories. Crossed signal histories give retained opposition in **15/24**
versus **13/24 closed shared**, **0/24 fixed input**, at both timesteps.
Cross-minus-closed +0.0833, pair-cluster SE 0.1036, is unresolved; cross-minus-fixed
+0.625, SE 0.125, resolves. There are 12 independent pair clusters. Self replay
and donor anchoring validate implementation. Cross endpoint N/G/C/Other is
160/81/143/0 at h, 160/80/144/0 at 2h. One cell differs at three windows,
with maximum normalized window-mean G/N discrepancy 0.707; acceptance remains aggregate.
Prefix-only recovery eligibility is eight G families in seven preparations,
no N. Restoration gives **4/8 regenerated returns, 3/7 eligible preparation
successes**, with or without birth; maintained rewiring gives zero. Conditional
restoration +3/7, SE 0.2020, narrowly meets the fixed operational rule;
unconditional +3/24, SE 0.0690, does not. Birth and interaction vectors are
zero for this registered outcome, not proof of no continuous-state effect.
Five families recover their band; one misses sham proximity. No eligible
origin had adopted strict N at challenge end, so this is recovery after G
profile loss rather than reversal of an opposing identity. All 31 tests,
252 source checks and 497,193 independent checks pass. The 576 paths / 1,152
segments finish with solver path/window differences 2.47e-8 / 1.16e-8 and
budget errors below 1.4e-14; two recorded BDF warnings have an unresolved
cause, with all accepted and sampled states finite. Close the fixed comparisons
without tuning; growing-population challenge precedes an independent cohort.

The [combined communication comparison is complete and qualified](communication_identity_assessment.md).
Both parts reuse the same 24 chemical preparations and fixed kinetics, with
zero new histories or divisions. Retained noisy opposition is **13/24 shared,
2/24 local, 0/24 autocrine and 0/24 fixed-input** at both source timesteps;
all noise-off cells remain C. Final N/G/C/Other counts are 146/58/180/0,
154/11/207/12, 2/0/382/0 and 363/0/21/0, respectively. Shared-minus-fixed and
shared-minus-autocrine effects are +0.5417±0.1039 paired SE; shared-minus-local
is +0.4583±0.1039. These resolve by the operational rule, not a significance
test. Local-minus-autocrine +0.0833±0.0576 remains unresolved. Under native
undivided local reception, 6/50 stable G and 142/143 stable N origins retain
and regenerate; replacing receptor input with the same local donor's mean
gives 50/50 and 143/143, while a 0.056 floor gives 50/50 and 142/143.
The floor acts for all 200 continuation units, so it does not isolate an
early transient from a continuing receptor-input deficit.
Both interventions protect the 44 otherwise lost G origins and restore the
preparation conjunction from 0/24 to its source-eligible ceiling 13/24
(+0.5417±0.1039 paired SE), with no source-clock or solver disagreement.
Mean replay converts all 180 source C cells to G: final N/G/C/Other is
146/238/0/0. Floor replay gives 145/62/177/0, with only 3/180 C→G;
shared replay preserves all 180 C and gives 146/58/180/0. Native/shared replay
agreement is numerical validation, not replication. The receivers' physical
local secretion, decay and exchange continue, but mean/floor reception is
externally driven. These controls identify harmful low-input support as a
causal leverage point; they do not identify an exact dynamic fold, prove a
closed local-network attractor or establish inheritance. The shared–fixed
formation contrast also changes temporal input history. Intracellular
multistability remains an assumption. All 49 preflight tests, 51 source-only
checks, 298 formation gates, 18 causal gates and 543,456 independent checks
pass; 28 source files and all three parent inventories remain frozen.
Producer runtime is 475.56 s for 16 formation batches, eight deterministic
adaptive references and 384 paired paths/1,920 segments. Causal path/window
errors are 3.77e-8/7.24e-9; gene/ligand budgets ≤8.93e-15/6.70e-15.
Formation timestep acceptance is aggregate: three intermediate autocrine
band mismatches and maximum individual normalized G/N differences up to
0.18506 remain archived. No exact cellwise path-convergence claim follows.
Close both registered comparisons without dose/seed/kinetic rescue.

The [endogenous-support follow-up is complete and qualified](endogenous_identity_assessment.md).
Reuse all 24 raw fresh endpoints, both source clocks and unchanged kinetics;
zero new chemical preparations or zygote histories. All 784 paths / 3,920
segments finish in 533.94 s. The full formation, regeneration and two-division
inheritance conjunction passes in **13/24 common and shared-endogenous**
preparations, **0/24 local and rewired**. Shared support has no supplied
receptor input; all 143 stable N and 50 stable G source families retain,
regenerate and inherit in both count arms. Secretion produces approximately
16.5 transfer ligand amounts; passive initial ligand stock is bounded by
6.83e-8 of its initial amount. Shared divided actual post-last-birth production
is approximately G 67.55–82.45 / N 67.50–82.50 birth amounts over 125–200,
separate from cumulative inherited counters. All 180 coexpressing mothers
remain C under shared/common, and canonical naive controls are C at every readout.
Local regenerated retention N/G is 142/6 undivided, 141/11 divided; inheritance
142/6 and 141/2, respectively, out of 143 N and 50 G origins. Rewired values
are retention 142/0 and 140/2; inheritance 142/0 and 140/0. Both clocks and
solvers agree on all flags. These are nested family counts, not new replicates.
Among local-stable G families, 6/6 undivided are effectively challenged by
rewiring and none recover late; 8/11 divided are effectively challenged and
4/8 recover both their original G band and local-reference GNRE distance≤.01
at 150/200. This descriptive late recovery fails the registered return flag,
which also requires retention at exposure time100. Do not report zero return
flags as zero recovery or count already-unstable local origins as causal losses.
Effective N return is 20/21 undivided and 15/17 divided. Both source clocks and
both solvers agree on the descriptive late recovery; the second division
follows restoration, so restoration-only recovery is not isolated. Rewiring is isospectral
and changes chemical-state alignment with neighbors, not physical movement
or supported eigenvalues. All 29 preflight tests, 729 source-only checks,
15,704 producer checks, 723,872 independent checks and 21 numerical gates pass.
Path/window errors 2.04e-8/3.90e-9; gene/ligand/combined budgets ≤1.32e-14/
1.03e-14/6.29e-14. All 19 frozen files and the parent inventory remain preserved.
This supports choice memory under population-generated support, not
isolated-cell ligand independence, complete differentiation or a new stable
local-network attractor certificate. Close the fixed battery without rescue.

The [fresh formation-to-inheritance battery is complete and qualified](fresh_identity_assessment.md).
All 24 new chemical preparations start with sixteen identical coexpressing
progenitors; no successful G/N targets are selected for transfer. **13/24** meet
the full registered formation, same-input memory, effective adverse challenge,
return and two-division criterion at both source clocks and both solvers.
Opposing counts at source times 100/150/200 are 13/15/15; retained opposition
is 13/24 and matched noise-off 0/24. Stable origins are 143 N and 50 G among
all 384 mothers. Every applicable descendant of those origins retains,
regenerates, inherits and returns under all three tested common receptor inputs,
both undivided and 16→32→64 arms. G-low and N-high displacements are 0.02699
and 0.01876, exceeding 0.01; canonical naive controls follow low to N and high
to G. Inputs are identical for all origins, unlike the older opposite-gain pulse.
Primary fine-source Radau maximum late mother GN RMS is 7.94e-5, return GNRE
2.05e-8 and common-root distance 3.18e-12. Divided least-descendant cumulative
production is at least 167.79 allocated transfer-origin amounts, including
inherited pre-birth production allocations. Separately subtracting those
allocations at the last birth gives 67.50–82.50 actual post-birth dominant-marker
amounts newly produced over the final 75 units; passive old-stock fraction is
bounded by 2.68e-33 under modeled unit losses.
Eleven preparation failures lack sufficient stable G origins, not retention
among eligible origins. The 180 coexpressing mothers remain plastic: common
input retains coexpression, low/high instruct N/G. Do not describe conditional
193/384-origin memory as complete tissue differentiation. Thirty-three preflight
tests, 74 source-only checks, 7,107 producer checks, 459,862 independent checks
and 18 numerical gates pass for 588 adaptive paths/2,352 segments; total
496.74 s includes formation and summary. Solver path/window 4.62e-9/1.89e-9,
gene/ligand budgets 1.74e-14/2.27e-14; no categorical disagreements. Read-only
repeat and false-count rejection pass; all 21 frozen scientific files and
pinned parent inventories remain unchanged. Supports autonomy of regulatory
state choice under three supplied input values and two prescribed splits,
not signal-independent self-sufficiency, complete resolution, new biological
lineages, a zygote cohort or physical movement. Endogenous ligand evolves but
does not determine reception after transfer. Shared communication necessity
for formation is not isolated. Close the fixed battery without a rescue sweep.

The [division-memory battery is complete and qualified](division_memory_assessment.md).
All selected G/N descendants retain and regenerate their ancestral profile and
meet mother-agreement criteria in 24/24 reused preparations through one prescribed
32→64 split, with full local ligand dynamics. Both inherited sources and both
solvers agree. Local divided dominant production is 134–171 post-event initial
amounts, late mother GN RMS at most 0.02630 <0.05 and pulse–sham GNRE return
distance at most 8.57e−6 <0.01. Common-input descendants also return to certified
intracellular roots. Strongest joint counts are 24/24 common and 21/24 local:
local preparations 11/16/19 have unresolved challenge contrast while retaining
memory. Individual G-family displacement resolves in 21/24 local preparations;
N-family displacement resolves in none. N partition recovery is positive, but
effective N signaling-challenge recovery is not established. Opposite pulse
gains test adverse challenge, not response differences to the same stimulus.
All 768 trajectories/3,072 segments finish in 338.58 s; 18 preflight tests,
4,624 producer checks, 456,063 independent checks and 14 independent numerical
gates pass. Path error 8.12e−8, window error 3.34e−8, regulatory/ligand budgets
5.89e−15/4.87e−14; zero solver decisions differ. Audit repeat and false-count
rejection pass; both parent inventories (543/2,356 files) remain unchanged.
Only descendants of two preselected mothers are assessed for identity, not
all 64 cells. Zero new independent histories or physical movement/mechanics.
This supports conditional heritable regulatory memory through one graph split,
not signal-independent identity, new multistability theory or biological lineage
function. Close the fixed battery without outcome-dependent expansion.

The [isolated-cell intrinsic-memory battery is complete and qualified](intrinsic_memory_assessment.md).
All 24 preselected G/N preparation pairs reach different stable roots under
identical supplied receptor input and recover after a 10% progenitor mix,
R/E reset and weak common pulse. Origin-specific pulse contrast is 0.030813
against the fixed 0.01 floor; both profiles return. Native dominant-marker
production is approximately 183–203 initial amounts by 200, with passive
initial-stock fraction bounded by 1.38e−87 under the modeled linear losses.
Both inherited sources and both solvers agree on all categorical outcomes.
Autocrine, blocked and no-autoactivation contexts each have 0/24 paired memory
and 24/24 native pairs converging to a common stable root. Band loss in the
ablation alone is capacity-confounded; continuous merging is the evidence.
Its pulse-return flag is 0/24 because unperceived ligand remains outside the
full-state settling limit, although G/N/R/E returns; this is not reprogramming.
All 2,304 cases/6,912 segments finish in 371.78 s, with 20 preflight tests,
6,926 producer gates, 365,148 independent checks and ten independent numerical
gates passing. Path error 3.01e−9, window error 1.61e−10, relative budget
7.35e−15. Read-only audit repeat and false positive-count rejection pass.
Same 24 reused chemical preparations, selected formed pairs, zero new histories,
no mechanics/division. This supports conditional cell-intrinsic regulatory
memory and G/N-encoded recovery under supplied input, not closed-cell
self-sufficiency, new multistability theory, population-wide lineage resolution
or autonomous biological identity. Close the fixed battery.

The [localized instruction/withdrawal accuracy confirmation is complete and qualified](local_profile_challenge_assessment.md).
Both cue directions effectively switch their common target in 24/24 reused
preparations, with stable matched shams and sustained held controls. Withdrawal
recovers the original profile in 0/24 in either direction. G→N remains opposite
at both later windows in 24/24; N→G in 16/24, with 2/24 coexpressing and 6/24
Other (eight unresolved, not additional groups). Both inherited source clocks
and both solvers agree on selected target outcomes. Unforced neighbors still
change chemically: final indirect band changes occur in 12/24 low and 15/24
high preparations. Nonselected cell 8 in preparation 11 remains source-sensitive, with
maximum all-cell G/N difference 0.944709; common-target robustness does not
qualify exact cell selection. The original 480-case run completed but failed
its 1e−6 path gate at 2.227873e−6 and remains immutable. One separately registered
full 480-case repeat at tighter tolerances passes all 1,935 producer gates,
28,986 independent checks and 1,935 reconstructed gates after 23 overlapping
preflight tests. Refined path error 1.03468e−8, window error 5.29834e−10,
budget 5.02484e−14; no old/new categorical or joint-response decisions change.
Audit repeat and false recovery-count challenge pass; the original 519-file
inventory remains verified. Same 24 reused preparations, fixed 32-compartment
ring, no ongoing division/mechanics/new histories. This is finite-window
regulatory plasticity, not autonomous identity or irreversible commitment.
The older 16-cell/shared-pool global assay is not a matched localization control.
Close this assay and its numerical confirmation without further expansion.

The [division noise/transport factorial is complete and qualified](division_mechanism_assessment.md).
All 53 preflight tests, 176 producer numerical gates, 2,079 independent checks
and 176 reconstructed gates pass. Four divided arms retain opposition in
22/24 geometric/capacity, 11/24 geometric/unit, 11/24 parent-rate/capacity and
0/24 parent-rate/unit preparations at both steps. All are formation-eligible;
there are no pre-event maintenance cases. Four simple effects are +45.83
percentage points (paired SE 10.39 or 12.01), all resolved. Interaction
0.00±14.74 points is unresolved; no additivity/independence conclusion.
Final-only opposition is 24/20/17/1, not the retention endpoint. No primary
capacity-based timestep disagreements occur, but 16 individual band entries
differ, including strict N/G versus coexpression alternatives. All 24 preparations in every arm
retain some coexpression. Three new continuations reuse exact time-50 prefixes;
the baseline is reused by hash. Parent-rate control preserves copied mother
transport on a non-geometric graph; unit noise reduces copied-state family
variance to 0.505. Both specified interventions contribute, without isolating
biological cytokinesis. Eight reused/lifted BDF/Radau rows qualify the drifts
without new adaptive solves; parent deterministic lift error is 5.04e−16.
Same 24 reused preparations, zero new histories. Close this factorial; no
extra noise, topology, event-time or seed sweep launched.

The [local/shared formation-during-division study is complete and qualified](growing_local_formation_assessment.md).
All 278 producer gates, 2,976 independent checks and 278 reconstructed numerical
gates pass after 56 preflight tests. Local retained capacity-opposition is
22/24 divided versus 1/24 undivided, with no pre-existing local opposition and
no eligible maintenance cases. Reused shared controls remain 24/24 versus
17/24. The local division gain is +87.50±6.90 percentage points SE; the
interaction is +58.33±11.91 points, both resolved at both steps. Local minus
shared divided is −8.33±5.76 points, unresolved rather than equivalent.
All preparation-level decisions agree across timesteps; one daughter instead
selects opposite N/G profiles at 150/200. Exact cell-level selection remains
unresolved. Coexpression remains in all 24 local preparations and occupies
21.95% of final divided capacity. Conservative ligand amounts and event maps
pass; the uniform root has no growing mode in either local mesh. Division
changes noise and transport discretization together. The coarsest alternating
heat-flow pair has order 1.046, preserved in the pre-outcome receipt; finer
pairs approach second order, without a regulatory spatial-convergence claim.
Same 24 reused preparations, zero new histories or 3D mechanics. Close this
matrix; a separate mechanism control is needed before assigning the gain.

The [formation-during-division study is complete and qualified](growing_profile_formation_assessment.md).
All 109 producer gates, 888 independent checks and 109 reconstructed numerical
gates pass after 52 preflight tests. Retained capacity-opposition is 24/24
divided versus 17/24 undivided at both steps, with no categorical disagreements.
Both arms maintain the five pre-existing-window patterns; among 19 initially
non-opposing preparations, new retained formation is 19/19 versus 12/19.
The paired effect is +29.17±9.48 percentage points SE, resolved under the fixed
rule. Coexpression occupies 14.08% versus 38.54% of final capacity and remains
in 20/24 divided preparations. The split conserves total capacity and ligand
amount while increasing daughter concentration fluctuations; the homogeneous
root stays linearly stable. This supports conditional formation across an
imposed stochastic division, not a new linear instability, autonomous identity
or fresh-zygote development. Same 24 reused preparations, zero new histories.
Close this bounded comparison; no further event/noise sweep was launched.

The [conservative profile-partition pilot is complete and qualified](profile_partition_assessment.md).
All 144 continuations, 3,532 producer gates, 9,395 independent checks and
3,532 reconstructed numerical gates pass after 44 preflight tests. All 384
maternal families meet the defined source-band/distance retention criterion
in every arm; both daughters retain it after either split. All 20 source-opposing
preparations persist, with all 24 the primary denominator. The mature source
at 200 has 20 eligible cases, distinct from earlier three-mark retention 17/24.
Equal G/N/R amounts in unequal capacities cause +11.11%/−9.09% concentration
changes and an average 5.78% initial secretion increase. Maximum normalized
daughter-window distance from undivided is 0.0006284. Per-mother amounts,
every-daughter copied controls, full ligand budgets and BDF/Radau agreement
pass. This is robustness of already formed partial profiles to one imposed
partition, not autonomous inheritance, emergence during division or new zygote
development. Same 24 reused preparations. Close mature partition tests.

The [formation-feedback control is complete and qualified](formation_feedback_control_assessment.md).
All 53 producer gates, 319 independent checks and 54 independent numerical
checks pass after 47 combined preflight tests. Intact retains opposing patterns
in 17/24 preparations; baseline-matched constant secretion and constant direct
self-activation each retain 0/24, with final nested N/G/coactive counts of
147/89/148, 358/0/26 and 0/0/384, respectively. Both paired retention effects
are +0.7083±0.09478 SE and resolved at both steps. Every band and retention
decision agrees across steps; the coarse intact arm exactly replays parent
fine. The interventions have distinct consequences and change drift/noise
away from the initial root. This supports cooperation of the defined feedback
ingredients in this regime, not universal necessity, genetic-knockout effects
or complete lineage identity. Same 24 reused preparations; no new histories.

The [formed-profile challenge is complete and qualified](formed_profile_challenge_assessment.md).
All 240 trajectories, 495 numerical gates and 5,339 independent checks pass
after 40 preflight tests. Low/high receptor instruction switches all 89/147
eligible source G/N targets, respectively; maintained controls sustain these
responses. Withdrawal does not restore the original allocation at both later
readouts, and no target retains the opposite band at both. All 384 nested cells
are coexpressing by elapsed 150, while sham retains every source band. Every
preparation is retained, with source G in 22/24 and source N in 24/24. Endpoints
are still moving; this is a bounded global-instruction result, not proof of a
final attractor, irreversible erasure or autonomous memory. Same 24 reused
preparations, zero new zygote histories. Close the pulse battery.

The [separate crossover accuracy check is complete and qualified](progenitor_crossover_accuracy_assessment.md).
All 456 numerical gates and 1,429 independent checks pass at steps
0.000625/0.00125. Full sampled reference-path errors are 0.0007500/0.0015089,
below the unchanged 0.002 limit. The new coarse arm reproduces old fine
fields, averages and inherited counters bitwise. All 144 adaptive references
are reused without new integration. The same 24 preparations retain opposing
patterns in 17/24 shared, 3/24 ring and 0/24 degree-six continuations; G-profile
conversion and retained N profiles are unchanged. BDF/Radau agree on all
cell-band and context-effect decisions. No new condition, fit or history is
introduced. The original failed coarse-step study remains unqualified.

The [original common-state crossover completed with a numerical failure](progenitor_transport_crossover_assessment.md).
It is **provisional, not an accepted qualified claim**: 164/165 numerical
checks and all 1,303 independent reconstruction checks pass. The coarse
transient reference error is 0.003054 versus the 0.002 limit; original arrays,
registration and failed result are preserved. All 24 preparations start from
the same fine shared-pool donor per preparation at 100. Of 17 source opposing
patterns, shared/ring/degree-six continuation retains 17/3/0. All 147 source N
cells retain N; ring redirects 44/66 G cells to coactive and 11/66 to N, and
degree six redirects all 66 to coactive. This is asymmetric context sensitivity,
not erasure of every chemical difference. Both Euler steps and BDF/Radau agree
on every cell band and registered effect decision, without overriding the
failed path gate. Same 24 reused random preparations, zero new zygote histories.
Close this bounded study; any transient-accuracy follow-up needs its own
registration, without expanding the science parameters.

The [coexpressing-progenitor formation study is complete and qualified](progenitor_formation_assessment.md).
All 51 numerical and 688 independent checks pass after 17 preflight and
3 supplemental synthetic tests. No initial cell occupies either strict N/G
band; initial G/N/R means are exactly matched. Larger initial heterogeneity
alone produces N/coactive mixtures in all 24 preparations per context. Stronger
tested fluctuations, withdrawn at 100, yield retained opposing N/G patterns
in 17/24,19/24,18/24 shared-pool cases, versus ring 1/24,2/24,5/24 and degree
six zero. All retained-preparation and effect decisions agree across steps.
Coexpressing cells remain substantial; only one of the strongest-spread
shared/Omega100 preparations fully resolves into N/G by 200. A post-outcome
comparison places every shared-pool endpoint near a previously computed stable
state, without fitting or new root searches. This supports conditional basin
selection, not complete biological differentiation or autonomous identity.
Same 24 random preparations are paired across conditions; zero new zygote
histories. The next bounded question is a common-state transport crossover,
not another noise/source sweep or immediate division.

The [coupled identity state map is complete and qualified](identity_state_map_assessment.md).
All 8 numerical, 68 independent and 394 coverage/pairing checks pass after
29 tests. Reference coefficients support stable self-consistent opposing
profiles, including 8/8 N/G, while the endogenous coexpressing population is
also stable. Thus existence is established numerically; formation from that
progenitor is unresolved. Four folds are distinguished from activity-band
crossings. All 384 reused endpoint conditions lie near stable coupled roots;
both timesteps converge to the same roots. Enclosed native/restored pairs
remain distinct in 15/24 and 14/24 preparations at inherited labels 300/100;
one-sided counts are 0/24 and 1/24. This qualifies network multistability,
not autonomous identity or natural development. Root discovery is finite: six
reference mixture cases differ between seed panels. The source-archive-only
first-attempt failure is preserved; corrected replay reproduces all scientific
root files exactly. No fitting, held-out data, new histories or integration
expansion. Close the source matrix; identify a progenitor exit mechanism next.

The [matched host-secretion feedback study is complete and qualified](host_secretion_feedback_assessment.md).
All 19 numerical gates and 382 independent checks pass after 32 preflight
tests. With identical transplanted host/tissue/ligand starts, restoring host
q(N) changes enclosed G-dominant counts at 300 from source-replay 17/24 and
14/24 to zero (inherited scales 300/100). Outside-N counts remain 15/24 and
14/24; all fourteen original departures at each scale remain outside N at
both 250/300. The initially G-dominant subset retains mean normalized g/n
0.796/0.113 and 0.790/0.119, close to but outside the original strict band.
Thus the source intervention changes the profile without erasing strong G bias.
Other is a residual classification, not an emergent fate. Post-outcome rate
diagnostics show tiny own production and compensating neighbor ligand inflow.
Both timesteps agree on every endpoint band/effect flag; source mapping, parent
replay, conservation and provenance pass. Same 24 reused paired families, no
new developmental histories or autonomous identity claim. Close this matrix;
native/restored states are candidates for coexisting network equilibria, pending
root/residual and full chemical–ligand stability analysis.

The [fixed-midpoint input-window study is complete and qualified](noise_input_window_assessment.md).
All 19 numerical gates and 1,751 independent checks pass after 21 preflight
tests. At 300, enclosed host losses (scales 300/100) are 19/24 and 13/24 under
full-noisy input, zero under noise-free input, 17/24 and 14/24 with early-only
input, and 8/24 and 1/24 with late-only input. Early versus late resolves at
both scales under the fixed paired rule. Both restricted windows receive
100 units of noisy input. Early-only is read after a 100-unit noise-free chase;
late-only is still on exposure. All 14 early-only enclosed probes outside N
at the switch are outside at the final readout at each scale, with G-dominant
final departures. Both steps agree on every individual band and contrast
decision; parent/control replay and pre-switch shams are exact, budgets pass.
All manifested/pinned hashes and figure reviewed. These are conditional probes
that cannot change the ligand-reference host's secretion, not autonomous or
fully coupled tissue memory. No pure variance or pre-/post-donor-transition
separation is identified. Same 24 paired reused preparations, zero new histories.
Close the window matrix; its matched host-secretion feedback follow-up is
reported above.

The [exploratory saved-data timing analysis is complete](noise_transition_timing_assessment.md).
Ten manufactured tests and all 17,924 independent reconstruction checks pass;
zero new integrations or developmental histories. Across the same 24 paired
preparations, noise-free probes depart before noisy donors in 12/24 at each
noise scale, with zero primary reverse pairs; other pairs are censored or
overlapping. Early input-divergence order depends on the marker. The later
input drop below its starting value follows donor departure in all 17/17 and
23/23 jointly observed primary pairs (seven and one censored). This distinguishes
early input differences from later secretion-feedback-associated decline,
without proving causal initiation or excluding earlier donor feedback.
Six primary event times differ across timesteps by up to nine units; sensitivity
settings include one presence disagreement and a 44-unit marker discrepancy.
Joint interval unions retain these uncertainties; exact onset timing is not
qualified. All manifested files/hashes verified and figures inspected. Close
the analysis; its registered early-only versus late-only replay follow-up is
reported above.

The [host-noise/live-input crossover is complete and qualified](noise_host_input_cross_assessment.md).
All 16 numerical gates and 630 independent reconstruction checks pass. Enclosed
host losses at scales 300/100 are 17/24 and 23/24 with both noisy input and host
noise; 19/24 and 13/24 with noisy input but host noise off; 23/24 and 24/24 with
noise-free input and host noise on; and zero when both are noise-free. Both
steps agree on individual bands and all contrast decisions. Reference and
diagonal controls are exact; ligand budgets, all hashes and figure review pass.
The off-diagonal probes are conditional responses without feedback into their
input, and often become G-dominant, unlike the mostly coactive natural noisy
references. Noisy histories include donor-host feedback and changes in mean
and drift, so this does not isolate neighbor noise or input variance. These
are the same 24 reused preparations, zero new developmental histories. Close
the matrix; the saved input/donor/probe timing follow-up is reported above.

The [enclosure noise/input mechanism study is complete and qualified](noise_enclosure_mechanism_assessment.md).
All 16 numerical gates and 233 independent reconstruction checks pass. With
ongoing system noise, enclosed hosts leave N dominance in 17/24 (noise scale
300) and 23/24 (100); after global noise withdrawal all remain N-dominant.
One-sided input prevents the enclosed response, while enclosed input transfers
it to a one-sided host. Both steps agree; parent and self-replay are exact and
ligand budgets pass. Perfect donor tracking follows from identical initial
host state, receptor input and driving noise under the imposed equations; it is
not an independent prediction. Global noise withdrawal also changes input
history, leaving host-noise versus ligand-noise contributions unresolved.
Most losses lead to coactivity. This is conditional system-noise-dependent
context sensitivity in 24 reused preparations, not biological identity,
indefinite stability, new developmental histories or proportion homeostasis.

The [stochastic enclosure numerical check is complete](noise_enclosure_numerics_assessment.md).
All 37 fixed gates and 718 independent reconstruction checks pass. Enclosed
hosts leave the N-dominant band in 17/24 (noise scale 300) and 23/24 (100), with
zero losses in untouched, one-sided and coactive-neighbor controls. Individual
final host bands agree at all three clipped steps and under finest-step
reflection. Maximum finest-clip fraction/mean host G/N differences are
0.002315/0.000321; reflection sensitivity is comparably small. Historical replay
is exact and ligand budgets pass. Hashes and figure were reviewed. These are
24 reused stochastic preparations, zero new developmental histories, and a
conditional check from fixed time-100 starts; stochastic formation, calibrated
noise, general switching rates, biological identity and proportion homeostasis
remain outside this qualification. Most affected hosts become coactive.

The [persistent-cue removal study is complete and qualified](persistent_removal_assessment.md).
Selective N-dominant removal recruits stable new N-dominant survivors in 10/12
preparations with gains retained versus 1/12 with gains withdrawn, from matched
maintained-cue time 100 states. Mean per-family replacement is 32.92% versus
1.39%; nearest-count fraction restoration occurs in only 1/12 versus 0/12.
Untouched and matched coactive-removal controls produce no new N cells. Two
coactive-removal nearest-count passes involve unchanged counts and rounding,
not active recovery. All 170 new integrations, 3,603 numerical gates and 17,434
independent checks pass; 131 focused preflight tests passed. All manifested and
pinned hashes were rechecked and the figure inspected. Twelve paired random
families add zero developmental histories. This supports cue-dependent partial
recruitment, not reliable proportion regulation or autonomous identity.

The [matched cue-timing comparison is qualified](cue_timing_assessment.md).
Shared 3% formation falls 12/12→1/12 after uniform preconditioning; local 3% falls
2/12→0/12. At 10%, shared formation stays 12/12 but N-dominant fraction drops
33.85%→21.88%; local formation falls 12/12→8/12. The same gains, kinetics,
ten-unit pulse and ninety-unit post-pulse window are matched. All 3,216 gates
and 16,801 corrected independent checks pass, with 116 focused tests. A reader's
preparation handle shadowed its centered-cue array; the original failed audit
is preserved and a separate corrected report qualifies unchanged data with
zero reintegration. These are twelve paired random families, no fresh histories,
no universal threshold, biological identity, proportion-restoration or 3D claim.

A [post-hoc cue-to-state diagnostic](formation_gain_assessment.md), prompted by
the evening review, explains most shared-pool selection using the fixed gain
cut below 0.975: 101/120 exact preparation counts, 25/2,112 cell errors, and no
lowest-gain rank violations in 106 N-containing preparations. The similar weak-cue
fractions across sizes largely follow the imposed cue tail. These are known
outcomes and review-supplied cuts, not independent prediction or a universal
threshold. The local 0.938 cut has 38/2,112 errors. No new integration is added.
The withdrawal-only removal recommendation is superseded by the registered
[matched cue-timing comparison](cue_timing_assessment.md), now complete and
qualified under the separate corrected reader. The separate persistent-cue
removal follow-up is now qualified and summarized above.

The [cell-number comparison is complete and qualified](formation_size_assessment.md).
At a 3% reception cue, shared formation is 11/12, 12/12 and 12/12 across n8,16,32,
versus local 1/12, 2/12 and 6/12. Every formed weak-cue local preparation has
exactly one N-dominant cell. Shared mean N-dominant fractions are 16.67%, 18.75%
and 19.79%, with the rest coactive; similar fractions alone do not establish
proportion regulation. Strong-cue composition varies with size despite nearly
universal formation. All 4,524 numerical gates and 24,128 independent checks pass.
The matrix evaluates 600 segments (400 new, 200 referenced) and twelve paired
random preparation families, not new developmental histories. This tests fixed
population size, not grid refinement, division, inheritance or 3D shape. The
composition perturbation follow-up is now complete; its limited recruitment
result is summarized above.

The [random-heterogeneity formation matrix is qualified after a bounded accuracy
refinement](formation_refinement_assessment.md). At 3% reception heterogeneity,
shared formation is 12/12 versus local 2/12, with a shared mean 18.75%
N-dominant/81.25% coactive composition. Four new segments refine only the one
transiently discrepant condition; all other 580 segments are reused. All 4,388
numerical gates and 24,417 independent checks pass, with every outcome and
population summary unchanged. The [original failed matrix](random_formation_assessment.md)
is preserved and not retroactively qualified. This adds zero developmental
histories; composition is amplitude-sensitive, while biological fates, size
robustness and proportion regulation remain unestablished.

The [qualified opposing-input withdrawal assay](opposing_input_withdrawal_assessment.md)
shows finite-window regulatory history dependence on one engineered 32-node
post-cleavage ring. Both selected daughters retain reversed G/N profiles after
natural inputs are restored for 90 model-time units, with matched maintained,
native and sham controls. All solver/orientation classifications agree; 600
numerical gates and 2,770 independent checks pass. Profile adjustment and an
untargeted-cell response of 0.324 preclude interpreting this as unchanged or
cell-autonomous identity. This adds zero developmental histories, no moving
geometry and no calibrated experimental cue. Target-versus-background state
crossing remains open.

The [four-class observation audit](four_class_attainability_assessment.md)
does not distinguish the current decreasing stationary-locus illustration from
the comparator's three found roots by attainable high/low class combinations:
both permit DP or DN, but never both together with common noiseless cuts.
Exact rectangular label reconstruction passes 9/9 starting and 24/26 endpoint
embryos, but fails for the pooled endpoint cohort. These are four reused
experimental litters and zero new simulated histories. Model units, the joint
classifier law, observation uncertainty and stationarity of the measured
populations remain unresolved; this is not a biological model rejection or
successful experimental prediction. Circuit comparison stays blocked.

The [physical-contact input assessment](contact_physics_assessment.md) separates
the human static interfacial calibration from mouse destructive rupture data.
Across 88 doublets and fourteen unverified source-ID groups, the radius relation
has mean omitted-group absolute force error 15.430 nN, compared with 21.566 nN
for a constant reference and 18.629 nN for an area relation. This retrospective
diagnostic adds zero developmental histories. All raw rows are retained despite
cached-summary discrepancies; source groups are not verified independent embryos.
Independent calculations agree, but dynamic contact/medium closure remains
unqualified and no physical-law or biological prediction acceptance is claimed.

The [completed passive contact-recovery assay](contact_recovery_assessment.md)
has **numerical acceptance after a preserved audit correction**, with 14 paths
and ten paired epoch comparisons passing. The radius correction compares native
per-step extrema with the same representation in saved checkpoints; physical
thresholds are unchanged. Undisturbed tangent/overlap preparations agree within
the registered common-state limits at t=21. Compression/separation remove only
74.2–79.4% of the displacement error by that time: all eight recovery paths and
the stationary-bound-pair screen fail. High-phase interiors remain intact and
negative excess pair energy is resolved, supporting bounded partial restoration.
This adds no developmental history, experimental contact law or shape-axis claim.
The original failed audit is not overwritten or retroactively relabeled.

The [independent surface/contact-tension prototype](surface_contact_tension_assessment.md)
accepts 24 axisymmetric paths, 12 timestep pairs and six mesh comparisons.
Increasing free-surface tension at fixed contact tension produces larger
cap-angle proxies and smaller separations with intact interiors. The 2x/4x
branches pass stationary/common-state screens; the 1x branch fails. This
supplied-doublet result supports controlled compaction in a new constitutive
model, not spontaneous axis formation, developmental-backend acceptance or
experimental calibration. A preserved JSON export failure was recovered from
saved fields without reintegration. It adds zero developmental histories.

The [full-3D candidate audit](surface_contact_3d_assessment.md) passes eight
paths, four timestep pairs, four axisymmetric-reference comparisons and eight
saved-endpoint CPU/GPU checks. The 2x branch increases the measured cap-angle
proxy by about 48.9 degrees and reduces separation by about 20.2%, with intact
interiors, late-window stationarity and return after the supplied elliptic
deformation. The baseline also returns but remains nonstationary. This is a
single-grid synthetic-doublet capability, not general stability, spontaneous
axis formation or experimental calibration. It adds zero developmental histories.

The [Cartesian mesh refinement](surface_contact_mesh_assessment.md) passes all
four refined 2x paths, two timestep pairs and four coarse/refined comparisons.
Stationarity, intact interiors and elliptic return persist at spacing 0.0105;
maximum late-window mesh discrepancies are 0.033021 degrees in mean angle,
8.614e-5 in separation / radius and 0.003622 in the interpolated phase field.
All four saved-endpoint CPU/GPU and exact-restart checks pass. This supports
bounded two-mesh robustness of the synthetic doublet, not a formal convergence
order, experimental calibration or a new axis. It adds zero histories.

The [experimental doublet/contact calibration](doublet_calibration_assessment.md)
passes all four mechanical paths at the data-derived tension ratio and all twelve
contact mesh/timestep comparisons across 132 late fields. Finest endpoint angle
is 141.69477 degrees versus the sharp prediction 140.38296 degrees. Shared inputs
between tension inference and angle measurement prevent independent biological
validation. Conservative exchange passes, but sharp-contact calibration fails:
the manufactured radius-0.2 fine-grid overlap area is 33.47% too large and retains
64.69% across a one-width physical gap. Neither geometric rim passes all gap/area
gates. Developmental integration remains blocked; zero histories are added.

The [pairwise material/contact reference](interface_contact_reference_assessment.md)
passes a bounded CPU constitutive screen with independent pair tensions:
twelve planar energy checks, eight short relaxations and four timestep pairs.
Extra phases remain zero when absent and seeded peaks decrease about 4%.
Four sharp junctions pass independent force balance; these are reference targets,
not diffuse-junction results. All 32 supplied planar-face contact fixtures pass
after a documented zero-flux metric correction; the original failed report is
preserved. Positive gaps have exactly zero direct exchange, but extracting such
faces from diffuse developmental fields remains unsolved. Zero histories are
added; no developmental integration, sorting or identity claim is qualified.

The [moving asymmetric junction](moving_junction_assessment.md) completes all
eight paths and passes four timestep/four mesh comparisons, but no path passes
full physical qualification. Junction motion and final position pass; angle
errors remain 8.87–9.19 degrees (limit 5), with 3.09–3.20 degrees of radial
readout disagreement (limit 2). Unseeded paths are stationary and keep the
fourth phase exactly absent. Seeded paths increase its peak about 7.7-fold to
0.00765–0.00768 and fail both extra-phase and late-stationarity gates. This
does not establish a new cell/domain or a biological outcome. Zero histories
are added. The subsequent [saved-field diagnostics](junction_diagnostics_assessment.md)
verify energy-lowering fourth-phase insertions in all 24 prescribed probes;
removing the extra phase raises energy in all four seeded endpoints. Independent
tangents agree with sharp angles within 0.47–0.52 degrees in the band resolved
for all 24 states; farther bands resolve only on the fine grid or not at all.
This diagnoses much of the radial error as a measurement-origin effect, while
leaving a genuine local energy-lowering direction. It is not a full stability
spectrum and does not overturn the original failure.
The [four-phase barrier screen](junction_barrier_assessment.md) preserves binary
energy/forces in all 84 fixtures. At tested strengths 1, 3, 10 and 30, all 24
broad probes pass and all four seeded removals lower energy. However, all twelve
unseeded states retain negative local derivatives at every strength; the
strongest setting has unresolved two-amplitude local checks, not a pass.
No coefficient clears the registered local screen or is selected for moving
validation. This is a bounded constitutive rejection, not a biological result;
zero histories are added.
The [ternary-overlap candidate](junction_ternary_assessment.md) subsequently selects
alpha=1 as the smallest tested strength passing broad energy/rate probes, local
energy and instantaneous-growth conditions, seeded removal and binary/planar
controls. All 84 binary fixtures retain exact energy, active force and velocity.
A supplemental 70-digit audit confirms positive derivatives at the twelve weakest
points after the original finite-step estimate gave misleading signs within its
absolute tolerance. All 49 tests pass and both reports reproduce exactly. The
candidate changes active junction motion by up to 9.516 model fraction units per
model time, so its relaxed angles and dynamical stability remain unqualified.
This establishes eligibility for a moving material test, not a qualified mechanics
replacement or new biological result; zero developmental histories are added.


The [subsequent moving ternary qualification](moving_ternary_stable_assessment.md)
completes all eight paths but rejects dynamic qualification. Eight individual
numerical checks and four mesh comparisons pass; both fine-grid timestep pairs
fail the field tolerance, and no path passes stationarity. Tangent/position and
initial extra-phase decay checks pass, but high precision confirms negative local
insertion slopes on all ten late fine-grid unseeded states, with positive local
growth coefficients. This is a limitation of the evolved candidate material,
not a roundoff-only sign error or a new biological result. The report reproduces
exactly, 81 pins verify, and 70 tests pass. Zero developmental histories are added;
production integration remains blocked. Earlier frozen-screen acceptance is
retained with its original scope.


The [completed local reseeding challenge](junction_local_challenge_assessment.md)
accepts short-time 2.66–2.69-fold amplification on both fine-grid saved states,
with matched sham, clock and amplitude agreement. All 18 paths and nine clock
pairs pass; the coarse control decays but its two amplitude comparisons fail
(about 30% normalized-gain difference versus 5%). The panel remains partly
unqualified. Gradient flux is the dominant negative energy-slope contribution
at the fine-grid challenge sites. The report, endpoint references and initial
decomposition reproduce exactly; 99 pins verify and 76 tests pass. This is
conditional small-perturbation amplification on inherited discrete fields, not
parent-trajectory repair, spatial convergence, macroscopic phase formation or
new biological evidence. Zero developmental histories are added.


The [fixed-profile spatial refinement](junction_profile_refinement_assessment.md)
qualifies 24 frozen cases and all six profile/radius comparisons. The specified
smooth insertions have positive energy slopes and negative weighted initial
growth on both reconstructed source fields and the planar reference. Finest
slopes agree with independently integrated continuous variations within 0.056%.
An additive matched diagnostic finds positive slopes after either widening the
insertion on the original field or smoothing the field at the original voxel.
The original single-voxel amplification remains valid: these checks do not
establish full moving-grid convergence or global material stability. All 107
pins verify; registered report and saved fields reproduce exactly; 83 tests pass.
Zero histories are added and developmental integration remains blocked.

The [completed local-defect recovery](junction_defect_recovery_assessment.md)
accepts no recurrence at the selected site or elsewhere in the treated inner
region over 0.1 model time after smoothing. Original insertions amplify
2.664–2.689-fold; smoothed insertions retain only 0.010204–0.010218 of their initial
amount. All 24 paths, 12 timestep pairs and eight amplitude comparisons pass;
129 pins verify, all 504 saved-field readouts reproduce, endpoint references
pass again and 87 tests pass. Seven susceptible sites remain outside the treated
region at the endpoint. This is a local state-intervention result on two parent
clock versions, not global repair, moving spatial convergence or independent
biological replication. Zero histories are added; production mechanics is unchanged.

The [completed whole-generation recovery](whole_generation_memory_recovery_assessment.md)
accepts **aggregate formation during a 32-to-64 division wave in one reused
history, 1203**. Both complete division paths, eight new references and the
division audit pass, with accepted no-division controls reused by hash.
All 32 starting mothers divide once. Primary coexistence starts at 17.55
and confirms at 18.60 during active furrows, with ten births in the interval;
strict/loose thresholds also pass full overlap at both clocks. Onset matches
no division. Endpoints are 32 N-high/32 G-high; every daughter's endpoint
class matches its undivided maternal counterpart. At primary thresholds,
40 eligible daughters retain their mother's class at both delayed readouts,
while 24 daughters come from intermediate mothers. These retention counts
remain descriptive: four transient daughter classifications disagree between
clocks, leaving the individual-cell trajectory gate failed despite continuous
log error 0.009720. The tissue becomes 6.45% rounder and sister-excluded Moran I
increases, without establishing sorting, an additional axis or autonomous
identity. No new history is added. The [first interrupted attempt](whole_generation_formation_assessment.md)
remains operationally failed and is not retroactively repaired.

The [independent whole-wave replication in history 1202](whole_generation_history1202_assessment.md)
also accepts formation during 32-to-64 cleavage at all thresholds and both
clocks, using the same fixed schedule as 1203. Primary onset/confirmation are
18.30/19.35 with eleven intervening births, matching no division at 0.15
resolution. Endpoints are 30 N-high/34 G-high; every daughter matches its
undivided maternal counterpart. Four transient categorical disagreements keep
whole-cell and daughter trajectory gates failed despite homologous log error
0.007601. Primary delayed retention is descriptively 24/24 eligible daughters
at both lags; forty daughters have intermediate mothers. Axis ratio decreases
11.39% and sister-excluded Moran I rises from -0.19233 to +0.16471. A separate
post hoc comparison on the same 32 maternal families retains an increase to
+0.08275 after excluding the same original sister-family relations; 1203
shows the same direction. These are two independent existing histories, not
a population rate or autonomous identity. Causal feedback-driven sorting and
a new axis remain unestablished. Two new GPU paths/eight references and the
hash-reused matched controls pass aggregate audits; maximum matched solver/
online-reference errors are 1.85e-6/3.74e-6. Old cellwise exclusions remain
failed and the original outputs are unchanged.

The [common-entry division-feedback comparison](division_feedback_assessment.md)
resolves a positive material-feedback contribution to family-level contact
correlation in **one reused history1202**. All arms inherit the same t=16.2
developmental state, with polarity tension zero. At the refined clock, division
increases family Moran I from-0.192326 to+0.082753 with feedback, and from
-0.253935 to-0.058197 after withdrawal. The registered interaction is
+0.079217/+0.079340 across clocks, exceeding0.01; conservative timestep/solver
uncertainties are0.000208226/2.2780e-8. Primary onset/confirmation stay18.30/19.35
and all endpoint assignments agree at every threshold. Both wave arms end30:34
and become rounder. Four new paths/16 new references, exact entry/probe checks
and both aggregate audits pass. New individual-trajectory gates remain failed:
no-division homologous error0.013625 plus four label discrepancies; wave error
0.007606 plus three discrepancies. No sorting, new axis or autonomous inheritance
claim follows. The original coordinator completed integrations then failed JSON
serialization; the [separate accepted recovery](../archive/study-reviews/2026-11-06-division-feedback/review.json)
uses unchanged pinned audit equations/gates, preserves the failed status and
independently reconstructs the primary measurement. Production outputs and
the historical machine-readable ledger remain unchanged. Replication of this
intervention in 1203 is now complete, as summarized below.

The [completed history 1203 replication](division_feedback_history1203_assessment.md)
passes both aggregate branch audits, all 16 new CPU references and the registered
factorial assessment. The interaction is +0.0598255/+0.0600525, above the 0.01
threshold at both clocks; conservative timestep/solver uncertainties are
0.000400772/1.65230e-8. Explicit double sums independently reproduce all eight
online and 32 ON/OFF reference endpoint metrics. This repeats the direction in
two existing intervention backgrounds, 1202/1203, without adding fresh zygotes
or establishing a population rate. Primary onset/confirmation stay 17.55/18.60
in every arm; endpoint allocations are 16:16 without division and 32:32 after
division, with identical ON/OFF address-level categories at all thresholds.
Both wave arms become rounder, without sorting or a new axis. All 22 production
replay/original-arithmetic probes and the exact resumed-backend overlap pass.
Individual-cell trajectory qualification remains false in both OFF branches
and the reused ON wave because of transient categorical disagreements; only
ON/no-division qualifies. The explicit acceleration/resumption and conservative
prefix mechanical bounds remain recorded. The service completed successfully;
the historical machine-readable snapshot and interrupted outputs are unchanged.
No additional run is launched by review.

The [accepted endpoint decomposition](contact_organization_decomposition_assessment.md)
separates that feedback-by-division interaction into contact weights and family
chemical values on the same 32 families and original sister mask. At the refined
clock, weights contribute +0.0795450/+0.0604181 in histories 1202/1203; chemical
values contribute -0.0002046/-0.0003656. Fine-clock results agree, and both
weight interactions clear the unchanged 0.01/fivefold-uncertainty screen. The
dominant shared-edge terms are +0.0825364/+0.0593068; gained/lost terms remain
below the floor. This is normalized conductance redistribution, including
normalization effects of support changes, not proof of physical sorting or
causal mediation. All 174 pinned inputs, 16 endpoints and 128 reference pairs
pass independent reconstruction within 1.42e-14; eleven synthetic tests pass.
No new trajectory, history or repair of old individual-cell exclusions is added.

The [completed post-division context assay](daughter_context_assessment.md)
accepts all 52 paired frozen contexts in the same reused history 1203.
After reciprocal N/G state replacement, all 64 daughters and all 32 undivided
counterparts retain the transferred donor profile through twelve units,
at every threshold and both source clocks, with resolved continuous nearness.
The 520 integrations are numerical variants, not independent histories.
Maximum solver/source-clock log errors are 2.72e-9/0.003842; native and sham
paths are bitwise identical. All daughter-minus-mother raw nearness changes
are positive, but native class separation differs too, so this is not proof
that division strengthens memory. A separate post hoc local calculation places
all checked ligand inputs inside the bistable interval 2.08812–5.17455.
The test establishes state persistence in permissive, adapting contexts,
not a response to a unique opposing instruction or ligand-independent
identity. Previous full moving-trajectory failures remain excluded.

The [completed finite instructive-cue assay](sustained_cue_assessment.md)
accepts 80 integrations/eight paired contexts in that same reused history.
All 96 targeted profiles switch under high or low extracellular ligand outside
the local coexistence interval, supplied by a finite evolving reservoir. After
withdrawal, 34/48 high-cue targets and 2/48 low-cue targets satisfy the registered
opposite-profile final-unit readout. These are not uninterrupted-retention or
steady-state counts: a separate post hoc check shows every target passes through
intermediate expression during recovery, and substantial motion in expression
continues at the endpoint. Thus permissive state persistence coexists with
instructive reprogrammability; neither autonomous identity nor irreversible
commitment follows. Maximum solver/source-clock log errors are 5.93e-8/0.007971;
native/sham arrays agree exactly. No new developmental history or moving-shape
evidence is added, and old trajectory exclusions are unchanged.

The [completed post-cue equilibrium diagnostic](cue_equilibria_assessment.md)
finds an unstable intermediate equilibrium with 31/63 growing modes in the
32/64-cell networks. All 40 declared local saved-trajectory checks agree with
the full tangent dynamics at 1.00–1.52% error; only one nested arm (32-cell high
cue) meets the stricter net-growth criterion over the chosen window. Post-cue
endpoints have order-one relative rates and are far from the endpoint-seeded
roots. Native controls are within 1.18e-7 log concentration of stable roots,
but also fail the strict 1e-8 stationarity criterion. All 64 candidate roots
pass residual checks; one of six paired root-selection comparisons remains
unresolved (64-cell high cue selects different saddles). A stable opposite
assignment exists in the 32-cell network, without showing that recovery reaches
it. This bounds the interpretation to instruction and active reorganization;
no settled memory rate, eventual basin, new history or moving-shape evidence
is established. Original finite-window cue results and trajectory exclusions
are unchanged.

Current kinetic limitation: the [accepted basal-production/saturation screen](kinetics_robustness_assessment.md)
shows that the fixed-neighbor low branch can disappear at finite coupling.
Historical no-fold/weak-supply observations apply to their original zero-basal
equations. They do not establish a kinetics-independent cellular memory mechanism.
This new screen uses three existing fresh histories and does not revalidate
the old whole-tissue trajectories below.

For current transport robustness, the [accepted moving comparison](moving_contact_law_assessment.md)
retains inherited patterns under both contact laws while near-uniform moving
starts fail to form in one selected fresh-origin history (1103). The membrane
law's initial frozen growing mode disappears during motion. This is a scoped
carry-qualified result on mature tissue, not a revalidation of the historical
cohort, a population rate or proof of full coupled stability.

For the current shape question, the [accepted moving-mechanics comparison](moving_mechanics_assessment.md)
finds no passing sorting or additional-shape outcome in three existing mature
histories over sixty units, using adhesion, polarity and combined interventions
with passive controls. All 24 trajectories and twelve timestep pairs pass.
Chemical heterogeneity and contact reweighting persist; one threshold-defined
contact loss is reproducible at both clocks, with no gained contact. This is a
bounded negative result at the tested settings, not a population rate or proof
that mechanochemical sorting is impossible. It does not revalidate the older
shape observations below.

The [completed16-to-32 pilot](inheritance_pilot_assessment.md) adds a scoped
post-pattern division result in **one existing feedback-off history1101**.
Chemical contrast survives;20/32daughters retain their mother's relative role,
11switch and one is unresolved at the registered0.1threshold, versus16/16retained
without division. Zero/standard partition noise share the late outcome.
Retention falls to15/32at the stricter0.2threshold; frozen postdivision controls
retain19/32. All six paths and timestep comparisons pass a separate saved-data
audit. This establishes partial chemical-role retention, not autonomous lineage
identity, a population rate, or ongoing formation during proliferation.

The [finite extracellular regulatory comparison](extracellular_regulation_assessment.md)
has partial scoped numerical acceptance on the same three frozen histories:
579/580 population pairs pass, with one source-clock trajectory excluded.
Some early composition improvement survives broader conservative transport and
slower response times in each history; selected mature recovery remains in two.
Weaker transport often leaves intermediate profiles, and 94/580 outcome
classifications depend on thresholds. These are continuously active N/G/F
comparators, separate from the live GM model and the historical evidence below.
They establish neither a universal composition-restoring mechanism nor cell
identity, and do not repair earlier excluded comparisons.

The [retained-space comparison](retained_space_assessment.md) qualifies that
interpretation: mature recovery under broader transport disappears when
extracellular space is retained after removal. Some early recovery persists,
but not across every timing/history panel. All 552 new paired comparisons
and thirteen baseline replays pass; the original parent failure stays excluded.
Continuous expression measurements expose changes hidden by unchanged
composition counts. Retained versus initially cleared ligand selects different
locally stable endpoints in eight nested early contexts in histories 1101/1102;
the remaining 268 converge to the same endpoint. These results identify
dependence on the extracellular intervention convention, not autonomous identity
or a universal mechanism of proportion regulation.

The [clearance/route separation](extracellular_mechanism_assessment.md) adds a
qualified mechanistic result in the mature, broader-transport, fast-response
sample. All 72 new pairs and three replays pass on the same three histories.
Removing only vacant-site decay restores four selective recoveries in history
1101; indirect routes alone remove two in history 1103. History 1102 has one
categorical restoration, where the deleted-space endpoint already showed
continuous improvement but an unresolved binary profile. Full zero-decay and
stationary-reduced route models reach the same occupied-cell endpoints in all
36 contexts. Thus both clearance and routes can matter, without a universal
direction across histories. Early/slower-response generality and physiological
clearance remain untested; no new identity or developmental claim follows.

The [clearance-split test](clearance_split_assessment.md) accepts all 108 new
paired comparisons and nine replays on the same three mature histories.
Extracellular degradation and cell-associated uptake are now explicit; their
matched splits yield exactly the same intact equations and are unidentifiable
from those trajectories. At extracellular fractions 0.25/0.5/0.75, history 1101
has 2/0/0 categorical recoveries among eight selective removals per setting;
1102 and 1103 have none. History 1102 has one small continuous improvement at
0.75 despite unchanged categorical outcome. These results restrict generality
of removal-induced recovery without selecting a physiological clearance law.
Coupling this regulatory model to physical extracellular geometry remains open.

The [amount-kernel qualification](extracellular_amount_assessment.md) is accepted
as a numerical prerequisite. Fifty-four frozen source-path replays, nested in
the same three histories, reproduce the accepted concentration equations.
Direct kernel comparisons with analytical references, independent concentration
equations and event-budget audits pass. Closed-exchange ligand drift is below
1.5e-15, and halving the prescribed-geometry timestep reduces concentration
error by approximately four; the finest error is 2.39e-5, below 0.001.
The coarsest step exceeds that absolute target. Ninety focused tests pass.
Acceptance covers the declared volume changes, remaps and division rule;
it does not validate phase-field extracellular reconstruction, chemical feedback
onto mechanics or biological inheritance. No new histories or identity claims
are added.

The [recorded 16-to-32 regulatory replay](extracellular_geometry_replay_assessment.md)
is **not qualified as a moving study**. On one reused history, its conservation,
independent concentration reference and frozen-equivalence controls pass. Both
patterned-start finest-step errors exceed 0.001 (0.00121/0.00132); snapshot
downsampling errors exceed 0.01 for near-uniform and patterned starts
(0.0883/0.0326). Original source-clock comparisons pass. Apparent chemical
responses and final profile counts therefore remain descriptive, not new
developmental or identity claims. Its failure is not retroactively repaired
by the separate follow-up below; physical extracellular closure remains an
assumption.

The [event-resolved regulatory replay](extracellular_geometry_refinement_assessment.md)
has bounded numerical acceptance on **one reused history, 1101**. Both GPU
recordings reproduce all original observations, divisions and endpoints exactly.
All twelve CPU jobs and the separate concentration/budget audit pass. The
largest finest-step error is 7.90e-5 against 0.001; 0.075/0.15 snapshot differences
are 0.00514/0.00377 against 0.01. Coarser 0.15/0.3 differences remain above 0.01.
The original CPU attempt stopped on interpolation roundoff; its files are
preserved, and all CPU paths were regenerated with convex graph interpolation.
No equation, preparation, horizon or acceptance limit was changed.

Over the twelve-unit 16-to-32 window, all 32 patterned-start daughters retain
their initial maternal N/G profile class, at both source clocks and all three
threshold settings. Near-uniform moving starts yield 16 N-high/16 G-high
profiles. Their division-only control yields 18/14 at the primary thresholds,
but 16/14 plus two intermediates at the stricter setting. Expression amplitudes
still depend on geometry. These are conditional regulatory-profile results on
prescribed mechanics, not autonomous identity, a population inheritance rate,
or formation from a zygote under the regulatory equations. The earlier GM
inheritance experiment used different kinetics and a longer follow-up; this is
not a matched claim of improved inheritance over that experiment.

The [online regulatory integration review](online_regulation_review.md) records
**partial numerical acceptance**, on the same history 1101 and twelve-unit
16-to-32 window. Both patterned-start branches pass all gates; all 32 daughters
retain their initial maternal N/G profile class at the endpoint, across both
mechanical clocks, both chemistry substeps, both independent solvers and all
three profile thresholds. These are nested checks, not independent histories.
Both near-uniform branches fail the independent Radau–BDF agreement limit:
3.79e-5/8.50e-5 against 1e-5. Their consistent final 16/16 classification remains
descriptive. Exact mechanics reproduction, conservation and online timestep
checks pass, but do not repair this reference-consistency failure. The overall
online adapter was unqualified at that review; the subsequent reference-method
acceptance is recorded below. No new identity or developmental claim
is added, and the original assessment remains unchanged.

The [native-boundary CPU reference follow-up](online_reference_check_review.md)
also remains failed under its predeclared combined criteria. All eight cases
complete; the four tighter-tolerance solver pairs pass, but both original-
tolerance near-uniform pairs and their BDF tolerance comparisons exceed 1e-5.
Radau tolerance sensitivity is below 7e-10, whereas BDF reaches 2.93e-5.
All sixteen reference paths pass positivity, conservation, division and
online-reference agreement; final cellwise profiles agree throughout. This
isolates residual numerical sensitivity in BDF without qualifying the full
adapter or adding biological evidence. No old failure is overwritten.

The [independent amount-reference audit](online_amount_reference_review.md)
now accepts the **bounded online regulatory window** under a separately
specified reference method. All eight clock/preparation/tolerance cases and
sixteen reference trajectories pass. Maximum solver disagreement is 3.61e-7,
amount/concentration disagreement 2.97e-7 and tolerance sensitivity 2.66e-7,
against 1e-5. Maximum online/reference error is 6.88e-6 against 0.001, and
ligand-budget residual 8.50e-15 against 1e-8. Both tolerance levels and all
cases are included. The same history-1101 twelve-unit window yields 16/16
near-uniform profiles and 32/32 patterned-start maternal profile retention;
all numerical paths agree cellwise at all three thresholds. No new history
or autonomous-identity claim is added. The new regulatory circuit still does
not influence mechanics. The two prior failed audits and the first amount
attempt's division-map reconstruction failure remain preserved. Exact map
matching repairs execution without changing equations or acceptance limits.

The [completed regulatory daughter-response assay](daughter_response_final_review.md)
has bounded numerical acceptance in **one reused history, 1101**, with four
no-division GPU controls and 144 frozen cases. All primary response comparisons
remain below the registered 0.01 size floor: daughter state-transfer effects
0.00168–0.00229, undivided-mother effects 0.00405–0.00641, and native
daughter-minus-mother effects 0.00332–0.00658. Small reproducible differences
do not establish equivalence or a positive behavioral outcome. Transferred
daughter profiles persist through twelve units, whereas a transferred high-N
state in the selected G-high mother relaxes to an intermediate profile at the
primary thresholds; the combined branch's classification depends on the high-N
cutoff. This separates expression-state retention from the pulse-response
criterion and identifies developmental-context dependence. It does not isolate
division, prove autonomous identity, or add independent histories. The original
dispatch failure remains preserved; only its separately validated recovery
completes the comparison.

The [completed common-ligand control](common_ligand_assessment.md), with its
[separate saved-array audit](common_ligand_review.json), isolates initial-state
and imposed-input contributions over twelve units in the same **history 1101**.
All eight paired-clock context comparisons retain continuous state separation
under identical ligand input (endpoint log-ratio differences 10.335–10.974).
All eight fixed-state mother/daughter input comparisons exceed the separate
0.01 criterion with consistent signs; the sign depends on recipient context.
For the selected G-high context, identical N-high starts give mother-input
endpoints N=7.072/7.215 versus daughter-input 8.229/8.342 (feedback off/combined).
The mother endpoints are intermediate at primary thresholds but high at the
looser 0.75 cutoff; numerical classifications agree at each threshold. This is
finite-window, externally supported state dependence, not autonomous identity,
stable-attractor proof, isolated division causality or additional histories.
The prior negative pulse criterion remains unchanged. All numerical gates pass
in the separately pinned sampling recovery; the original roundoff-level
dense-budget exactness failure is retained.

The [fresh regulatory reference confirmation](fresh_regulatory_reference_confirmation_assessment.md)
accepts **aggregate measurements in one new history, 1201, with feedback off**,
for the one-to-32-cell, t=0–24 trajectory. All 28 refined reference comparisons
pass the unchanged 1e-5 criterion (maximum 4.182e-6), with the full passing
fine-geometry ladder and original aggregate timestep checks reused. The separate
audit verifies 206 files. The original pilot and earlier reference-ladder failures
remain preserved. Both clocks finish with 16 N-high and 16 G-high profiles from
an initially homogeneous preparation, without supplied high/low categories or
regulatory partition noise. Primary coexistence starts at t=18.15, after the
final division near t=15.35. Every dividing mother is intermediate; there are
zero eligible inheritance observations. Individual-cell trajectories remain
unqualified despite aggregate agreement. The bounded small-input comparison is reported below; matched mechanical
branches are now assessed below; independent histories remain open. This does not establish polarity
causality, autonomous identity, sorting or a population rate.

The [completed tiny-input sensitivity assay](fresh_regulatory_tiny_input_assessment.md)
adds **resolved aggregate chemical sensitivity in the same fresh history 1201**,
with feedback off. One relative 1e-6, amount-conserving N redistribution after
the first division changes SD(log N) by up to 0.02861/0.02877 and the
log-concentration distribution by 0.05580/0.05588 at the two geometry clocks.
Both exceed the registered 0.01 floor and fivefold uncertainty criterion.
All 24 solver/tolerance comparisons and eight aggregate clock checks pass after
the separately verified memory recovery; the earlier OOM record is preserved.
Final 16:16 profiles and lineage assignments are unchanged in all sixteen
reference records and at all thresholds. No onset shift meets its registered
0.30 floor. Transient cell-specific assignment changes fail agreement between
geometry clocks and remain descriptive; every mother is unresolved at division.
This is one-history, one-input sensitivity with preserved endpoint categories,
not general identity robustness, inheritance, polarity causality or proof that
numerical noise caused the unperturbed pattern. No historical claim below is
retroactively revalidated.

The [completed fresh regulatory mechanics comparison](fresh_regulatory_mechanics_assessment.md)
adds three aggregate-qualified feedback branches in the same **history 1201**.
All six trajectories and 24 references pass; feedback-off is reused. Primary
onset and endpoint 16:16 profile assignments agree across every condition.
Polarity decreases endpoint conductance by about 9.5%, combined feedback by
about 8.5%, and material feedback increases it by about 1%. All axis-ratio
changes are below 0.2%; Moran I remains negative without sister contacts.
Contact remodeling therefore does not suppress formation at these settings.
No broad sorting, new axis, individual-cell trajectory qualification or
inheritance is established. These are not additional independent histories
or revalidation of older mature-reset mechanisms.

The [second fresh regulatory history](fresh_regulatory_history1202_assessment.md)
adds one independent history, **1202**, with eight aggregate-qualified paths,
32 CPU references and four passing audits. Every condition/clock ends with
15 N-high/17 G-high profiles and the same final lineage assignments across
conditions. Primary onset is t=18.30 throughout. Polarity reduces refined-clock
conductance by 9.1544%; combined feedback reduces it by 8.4686%. Axis changes
remain below 0.322%, and Moran I without sisters remains negative. Together
with history 1201, these are two independent regulatory histories with contact
remodeling and preserved profile formation at the tested settings. All 48
solver comparisons pass, maximum 2.0502e-6 against 1e-5. Individual-cell
trajectories still fail the stricter qualification, and all mothers divide
while intermediate, so zero inheritance observations are eligible. No new
sorting, biological identity or generalization of older GM mechanisms follows.
The third history's separately audited evidence is summarized below.

The [third fresh regulatory history](fresh_regulatory_history1203_assessment.md)
closes the reserved cohort with eight aggregate-qualified paths, 32 CPU
references and four passing audits. Every condition ends with the same 16:16
assignments, while polarity reduces conductance by 8.5795% and combined
feedback by 6.3987%. Maximum solver log error is 9.12e-7. Only material
feedback passes the extra individual-cell trajectory qualification; all
dividing mothers remain intermediate. Across **three independent histories
1201–1203**, profiles form in every condition, polarity decreases conductance
by 8.6–9.5%, and additional axis-ratio effects remain below 0.62%. Material
feedback increases correlation excluding sisters throughout, but becomes
positive only in 1203. No broad sorting, inheritance or autonomous identity
claim follows. The separately registered [two-family division
pilot](post_pattern_division.md) reuses 1203; launch is not a result.

The [completed regulatory post-pattern division
pilot](post_pattern_division_assessment.md) qualifies **conditional retention
through one actual division** in two selected families from existing history
1203, material feedback. Both N-high daughters and both G-high daughters retain
their maternal profile at the registered delayed readouts (t=26.25 and 28.35),
at all three thresholds and both clocks, with no censored selected daughters.
The matched no-division mothers retain their profiles. All four paths,
sixteen independent references, twenty-four solver comparisons and both branch
audits pass; selected-daughter homologous log error is 0.000460 against 0.01.
Concentrations change despite retained labels. Axis ratio decreases by 0.536%
relative to no division, while sister-excluded Moran I changes by only 0.001963.
One reused history, two families and four nested daughters provide no population
rate, general sorting, new tissue axis or autonomous-identity evidence. Profile
formation during ongoing proliferation and multigeneration inheritance are
not tested by that post-pattern assay. The review verifies all 229 pinned files and reconstructs the
delayed observations without modifying production arrays or launching a study.

The [completed sparse-division formation
pilot](formation_division_assessment.md) demonstrates the registered primary
overlap in reused history 1203, material feedback: coexistence starts at
t=17.55 and is confirmed at 18.60 during active cytokinesis, with one actual
birth between them. Both clocks and the no-division control have identical
observed formation times. At the stricter threshold confirmation follows the
last birth; full overlap is threshold-dependent. All four daughters resolve
to G-high at both delayed readouts from primary-threshold intermediate mothers,
giving **zero eligible primary retention observations**. All four paths,
sixteen references, twenty-four solver comparisons and both branch audits
pass aggregate gates; selected-daughter log error is 0.005153 against 0.01.
The whole-branch categorical trajectory gate remains failed: lineage `11100`
differs between clocks at t=18.00. Endpoint axis ratio changes by -0.173%,
and sister-excluded Moran I by +0.003587. Two prescribed mitoses in one reused
history establish neither sustained proliferation nor broad sorting,
autonomous identity or a new axis. The read-only review verifies all 250
pinned files and independently reconstructs timing and delayed observations.

The [completed history-1202 sparse-division
replication](formation_division_history1202_assessment.md) passes primary
formation overlap at both clocks, onset t=18.30 and confirmation t=19.35,
with one actual birth between them and no observed timing shift versus no
division. The schedule uses the preceding pilot's offsets from known baseline
onset. The stricter threshold misses full overlap: onset falls between furrows
and confirmation follows the last birth. Two daughters resolve to N-high and
two to G-high at both delayed readouts; both mothers remain intermediate at
the primary threshold, giving zero eligible primary retention observations.
Four paths, sixteen references, twenty-four solver comparisons and two branch
audits pass aggregate gates. Selected-daughter trajectories qualify, log error
0.001165; whole-tissue individual-cell qualification remains failed, log error
0.012580 and two transient label disagreements. Axis ratio falls by 1.104%;
sister-excluded Moran I rises by 0.059399 but remains negative. All thirty
unselected cells keep their matched no-division endpoint profiles. The
read-only review verifies 254 pinned files (13.02 GB). This extends primary
sparse-division overlap to **two existing independent histories, 1202/1203**;
it supplies no new zygote history, population success rate, sustained-
proliferation result, autonomous identity or additional tissue axis.

## Historical evidence snapshot

Evidence snapshot: 2026-10-04T00:06:48.974327+00:00.

**Replication unit: developmental history.** The core attribute-model evidence represents **three distinct histories (7, 8, 9)**, reused across experiments. Cells, graphs, branches, pulses, perturbation seeds, and timestep/backend repeats are nested measurements. Do not sum histories across rows or report intervention fractions as population success probabilities.

Initiation, maintenance, and context sensitivity are separate claims. Numerical acceptance is separate from a scientific outcome; failed gates and unsettled states remain evidence. The history column counts registered attribute-model histories. The historical fate-model developmental-refinement row uses one separate history with five nested numerical repeats; analytic reference problems have no developmental history.

## Phase-update precision audit

Claim audit: 2026-10-04T18:53:27.098150+00:00. The evidence snapshot below retains its original date and decisions. **All curated biological results use no-carry moving paths or inherit their graphs/states. They are not broadly carry-validated.**

At fixed timestep, carry versus no carry changes maximum log concentration by **0.06656638** (dt=0.001875) and **0.10427398** (dt=0.0009375). Old-method timestep passes do not bound this change. Matching final contrast in one case does not establish matching trajectories or robustness of other claims.

**Outcome-level claims:** retained as original-method observations and candidates for revalidation. None is certified insensitive to carry merely because it is categorical. Signs and threshold classifications require margins as well as matched reruns.

| Study | Outcome-level claim | Carry disposition |
|---|---|---|
| `initiation` | Formation versus suppression in the paired zygote history. | Revalidation pending. |
| `polarity-components` | Which mechanical components permit or suppress formation. | Revalidation pending. |
| `moving-maintenance` | Developed contrast survives the switch to full coupling in histories 7–9. | Revalidation pending. |
| `frozen-coexistence` | Uniform and patterned states coexist locally on each tested endpoint graph. | Revalidation pending. |
| `original-frozen-recovery` | Perturbed states recover; strong contrast is retained on the original no-feedback graph. | Revalidation pending. |
| `all-pair-exchange` | Return/reorganization/likeness classifications for chemical transplants. | Revalidation pending. |
| `common-environment` | Tested isolation releases erase differences; reservoir conditions admit multiple stable states. | Revalidation pending. |
| `finite-reservoir` | Some finite-reservoir regimes sustain differences; others lose them. | Revalidation pending. |
| `frozen-exchange-response` | Exchanged-cell response is nearer the donor reference on the tested graphs. | Revalidation pending. |
| `moving-exchange-response` | Donor-nearer response sign and reorganization after exchange in histories 7–9. | Revalidation pending. |
| `neighbor-context` | Conservative neighbor averaging shifts the recipient; state/response classifications change. | Revalidation pending. |
| `delayed-pulses` | The two selected immediate nonrecoveries recover after settling. | Revalidation pending. |
| `parameter-robustness` (later study; outside original 22) | Formation/maintenance and endpoint coexistence classifications at the three tested parameter points. | Revalidation pending. |
| `polarity-robustness` (later study; outside original 22) | History-9 formation at zero directional tension; developed-pattern persistence across sampled contrasts. | Revalidation pending. |

**Trajectory-level claims:** the quantities below are computed with the original method, including those in reports whose own numerical gates passed. Recompute on carry trajectories before using them as current-method quantitative evidence.

| Study | Original-method quantities requiring rederivation |
|---|---|
| `initiation` | Developmental contrast curves, onset, and late contrast magnitudes. |
| `polarity-components` | Component response amplitudes, formation times, and geometric trajectories. |
| `homogeneous-spectrum` | Developmental spectral-band exits, modal growth, and counterfactual geometric attribution. |
| `moving-maintenance` | Contrast minima, concentration paths, cell-association correlations, and response timing. |
| `frozen-coexistence` | Equilibrium concentrations, eigenvalues, and recovery errors/times. |
| `original-frozen-recovery` | Endpoint contrast, relaxation paths, and recovery times. |
| `all-pair-exchange` | Distances to transferred states, response amplitudes, and the 48/48 split of 96 informative cases. |
| `common-environment` | Concentrations, response sizes, release times, and regime boundaries. |
| `finite-reservoir` | Reservoir/chemical trajectories, transition times, and quantitative regime boundaries. |
| `frozen-exchange-response` | Waveform distances, donor-nearer margins, pulse amplitudes, and settling/recovery times. |
| `moving-exchange-response` | Response amplitudes, waveform distances, recovery times, and cell concentration paths. |
| `neighbor-context` | Mixing ratios, late-state shifts, waveform distances, and 11/36 and 46/72 intervention counts. |
| `delayed-pulses` | Delay-dependent recovery times, pulse amplitudes and amount-matched dose factors. |
| `parameter-robustness` (later study) | Spectral crossing times, conductance/area decline percentages, correlations, shape changes, and history-9 frozen/moving contrast ratio 262.1. |
| `polarity-robustness` (later study) | Onsets, spectral crossings, conductance declines, concentration paths and contrast magnitudes. |

Counts derived from classifications (for example 48/48, 11/36 or 46/72) also need recalculation; they are not protected by their categorical source. The history-9 **262.1-fold** frozen/moving contrast ratio remains an **old-method** result. Its small moving denominator makes quantitative revalidation particularly important.

### Frozen assays and upstream dependence

Frozen chemical ODE integration has no moving phase update. Independent-solver agreement and local stability remain evidence **conditional on the original graphs and chemical preparations**. To generalize these findings to carry mechanics, generate carry endpoints/states and repeat the original assays there. An additional frozen-ODE tolerance check on the same old inputs cannot test this dependence.

A carry continuation from a stored t=90 or t=150 state still inherits no-carry development. It tests the continuation conditional on that state. Fresh carry development and cleavage qualification are required for zygote-to-organization claims.

### Numerical and reference claims

| Study | What the recorded decision establishes | Carry action |
|---|---|---|
| `gpu-validation` | CPU/GPU agreement qualifies the tested no-carry implementation, not carry insensitivity. | Keep original backend comparisons; require context gates for carry and do not infer long-horizon equivalence from a short prefix. |
| `mature-timestep` | Old-method timestep passes do not bound carry/no-carry method-change errors. | Repeat the selected mature response/retention refinement with carry after matched preparations. |
| `survival-timestep` | The recorded t=90–150 pass applies only to the old accumulation method. | Repeat carry maintenance refinement and separate continuation accuracy from upstream developmental accuracy. |
| `conservative-reference` | Manufactured regular-grid transport convergence; no moving phase accumulation. | No phase-carry rerun is required for this controlled operator convergence test. |
| `geometric-closure` | Controlled geometric closure tests, not a carry-dependent moving trajectory. | Retain the declared flat passes and general-geometry failures; carry does not repair conductance closure. |
| `positive-skew-prototype` | Separate prescribed conservative-positive flux reference patches. | Retain prototype scope; a reference pass does not promote the prototype into live simulations. |
| `boundary-skew-prototype` | Separate prescribed boundary-corrected flux reference patches. | Retain prototype scope; no live-backend substitution. |
| `historical-development-refinement` | The historical full-development gate failed; later carry continuation passes do not accept it. | Retain the original failure. A new carry developmental gate would be a separate result. |
| `cleavage-measurement` | Diagnostic calibration resolves a measurement problem, not phase accumulation or developmental convergence. | Retain analytic measurement calibration; full moving cleavage/development still needs its own carry validation. |

### Completed carry evidence and revalidation order

One existing history (9), mature t=150–390, near-uniform start, chi=0, D_b/D_a=27.5; three timestep paths, persistent formation and actual frozen-endpoint coexistence. Initial development still used no carry.

The [completed formation comparison](phase_carry_formation.md) and [three-timestep qualification](phase_carry_convergence.md) support that limited case. Neither replaces the original ledger rows, adds a history, or validates the 262.1-fold comparison at its different contrast/window. Three existing carry endpoints supporting coexistence do not revalidate all six older graphs or the reservoir/exchange studies.

1. Finish and assess the already-running [matched carry polarity controls](phase_carry_polarity.md): three histories, near-uniform starts, chi=0/0.35, two timesteps. Keep numerical acceptance separate from initiation/suppression outcomes.
2. Repeat three-history carry maintenance and actual-endpoint coexistence; then matched moving exchange/sham/pulse assays, reporting donor-nearer margins and response amplitudes.
3. Rebuild frozen neighbor, exchange and reservoir preparations from carry endpoints; retain perturbations and report outcomes, margins, counts and trajectories separately.
4. Recompute parameter/polarity quantitative mechanisms with carry: matched moving/frozen ratios, spectra, crossing/onset times and conductance changes. Remaining contrasts, developed starts and fresh developmental histories need separate gates.

No new science is launched by this audit. Do not expand the parameter map or treat original-method passes as carry-insensitivity evidence. The [machine-readable audit](results_ledger.json) records the dependency and required rerun for every curated entry plus the two later robustness studies.

## Initiation

| Study | Attribute histories | Evidence and current conclusion | Validation in original record |
|---|---:|---|---|
| `initiation` | 1 | No-feedback development produces strong chemical contrast; full coupling suppresses it in the paired zygote comparison. [attribute-development/comparison.json](../outputs/attribute-development/comparison.json) | quality_pass |
| `polarity-components` | 1 | Polar mechanics alone suppresses initiation; removing its mechanical contribution from tension+adhesion restores formation on the matched geometry. [feedback-long/comparison.json](../outputs/feedback-long/comparison.json), [feedback-polarity-ablation/comparison.json](../outputs/feedback-polarity-ablation/comparison.json) | quality_pass |
| `homogeneous-spectrum` | 1 | The direct branch loses graph-supported homogeneous instability during development. [feedback-spectrum/spectra.json](../outputs/feedback-spectrum/spectra.json), [feedback-spectrum/counterfactuals.json](../outputs/feedback-spectrum/counterfactuals.json) | descriptive_spectral_analysis |

- **initiation:** One paired history; formation contrast is not a discrete identity or shape-causality result.
- **polarity-components:** One mature geometry, two prepared chemical families, twelve continuations; chemical modulation of polarity remains active.
- **homogeneous-spectrum:** Instantaneous frozen-graph linearization; not a nonlinear-maintenance or moving-system stability proof.

## Maintenance

| Study | Attribute histories | Evidence and current conclusion | Validation in original record |
|---|---:|---|---|
| `moving-maintenance` | 3 | All three histories retain developed chemical contrast and cell association after switching full coupling on; paired keep-off controls also retain it. [feedback-survival-validation/summary.json](../outputs/feedback-survival-validation/summary.json), [feedback-survival/comparison.json](../outputs/feedback-survival/comparison.json), [survival/comparison.json](../outputs/feedback-survival-validation/seed-8/survival/comparison.json), [survival/comparison.json](../outputs/feedback-survival-validation/seed-9/survival/comparison.json) | quality_pass |
| `frozen-coexistence` | 3 | Both endpoint graphs in each of the three histories support locally stable uniform and patterned chemical states. [feedback-endpoint-bistability/results.json](../outputs/feedback-endpoint-bistability/results.json), [feedback-endpoint-bistability-seed-8/results.json](../outputs/feedback-endpoint-bistability-seed-8/results.json), [feedback-endpoint-bistability-seed-9/results.json](../outputs/feedback-endpoint-bistability-seed-9/results.json) | chemical_acceptance_pass |
| `original-frozen-recovery` | 1 | Small perturbations recover on both original graphs; only the no-feedback graph retains strong chemical contrast. [attribute-persistence/results.json](../outputs/attribute-persistence/results.json) | tolerance_and_recovery_pass |

- **moving-maintenance:** Finite horizon t=90-150 after the 16-cell cap; not direct-feedback formation, continued division, or inherited identity.
- **frozen-coexistence:** Six graphs and 252 nested starts are not independent histories; no full moving-system stability or bifurcation classification.
- **original-frozen-recovery:** Two graphs from one paired history; recovery of uniform chemistry is not differentiation.

## Context

| Study | Attribute histories | Evidence and current conclusion | Validation in original record |
|---|---:|---|---|
| `all-pair-exchange` | 1 | Among 96 informative chemical transplants, half return and half reorganize; none meets transferred-concentration likeness. [attribute-exchange/results.json](../outputs/attribute-exchange/results.json), [attribute-exchange/assessment.json](../outputs/attribute-exchange/assessment.json) | tolerance_pass |
| `common-environment` | 1 | Isolation erases differences in the tested releases; common reservoir exchange can support multiple stable chemical states. [attribute-common-environment/results.json](../outputs/attribute-common-environment/results.json) | independent_checks_pass |
| `finite-reservoir` | 1 | An evolving finite reservoir can support differences; formation and release depend on exchange regime. [attribute-finite-reservoir/results.json](../outputs/attribute-finite-reservoir/results.json), [attribute-finite-reservoir/summary.json](../outputs/attribute-finite-reservoir/summary.json) | qualified_with_retained_failures |
| `frozen-exchange-response` | 3 | Exchanged-cell responses favor the donor reference on both endpoint graphs in each history. [cell-response-exchange/results.json](../outputs/cell-response-exchange/results.json), [cell-response-exchange/assessment.json](../outputs/cell-response-exchange/assessment.json) | independent_solver_and_settling_pass |
| `moving-exchange-response` | 3 | Each history has eight donor-nearer moving response comparisons; exchanged chemistry reorganizes rather than retaining transferred values unchanged. [cell-exchange-response-moving/comparison.json](../outputs/cell-exchange-response-moving/comparison.json), [exchange-response-histories/comparison.json](../outputs/exchange-response-histories/comparison.json) | completed_quality_and_backend_checks |
| `neighbor-context` | 3 | Conservative neighbor averaging shifts the fresh low-state recipient in all three histories; broader challenges alter late states and pulse responses. [neighbor-context/results.json](../outputs/neighbor-context/results.json), [neighbor-context/summary.json](../outputs/neighbor-context/summary.json) | independent_solver_and_sham_pass |
| `delayed-pulses` | 1 | Both selected seed-8 immediate-pulse nonrecoveries recover when challenged after settling, under percentage and original-amount controls; alternative endpoints also resist these pulses. [neighbor-context-delayed/results.json](../outputs/neighbor-context-delayed/results.json) | independent_solver_and_control_pass |

- **all-pair-exchange:** 120 pairs within one fixed graph; post-run endpoint stability is exploratory, not independent replication.
- **common-environment:** 2256 sampled cell states descend from one history; fixed reservoirs supply external support. An initial strength-4 tolerance failure is retained; further refinement passes, with one selected independent Radau check per arm.
- **finite-reservoir:** Original strong-release numerical failure, unstable symmetric endpoints, and an unsettled follow-up remain exceptions; not new developmental histories.
- **frozen-exchange-response:** 48 reference comparisons nested in three histories; donor-nearer is not unchanged transfer or autonomous identity.
- **moving-exchange-response:** Prepared mature patterned basins; 24 comparisons reuse the same three histories, not new formation or population-frequency evidence.
- **neighbor-context:** 36 challenges and 72 comparisons nested in three histories; immediate pulses occur during reorganization; geometry is frozen.
- **delayed-pulses:** Post-selected follow-up of two cases in one reused history; 24 pulses are not a replication rate, a measured delay window, or moving-context evidence.

## Numerical

| Study | Attribute histories | Evidence and current conclusion | Validation in original record |
|---|---:|---|---|
| `gpu-validation` | 1 | Four full accepted mature CPU/GPU control/pulse replays pass; additional contexts are checked before scientific use. [gpu-backend-validation/comparison.json](../outputs/gpu-backend-validation/comparison.json) | backend_pass |
| `mature-timestep` | 2 | Both existing histories pass mature exchange/retention and selected same-state response timestep halving; classifications and sampled recoveries agree. [exchange-response-histories-refined/refinement.json](../outputs/exchange-response-histories-refined/refinement.json) | refinement_pass |
| `survival-timestep` | 1 | The paired t=90-150 seed-7 maintenance continuation passes timestep halving. [feedback-survival-validation/refinement.json](../outputs/feedback-survival-validation/refinement.json) | pass |
| `conservative-reference` | 0 | Conservative volume-weighted transport converges on the controlled regular reference; random-walk scaling does not give fixed physical diffusivity. [live-transport-validation-complete/report.json](../outputs/live-transport-validation-complete/report.json) | pass |
| `geometric-closure` | 0 | Flat orthogonal reference checks pass; all three declared general-geometry closure checks fail. [geometry-transport-validation/comparison.json](../outputs/geometry-transport-validation/comparison.json) | fail |
| `positive-skew-prototype` | 0 | The separate conservative-positive flux prototype passes its specified patches. [positive-skew-flux/comparison.json](../outputs/positive-skew-flux/comparison.json) | pass |
| `boundary-skew-prototype` | 0 | The separate corrected-boundary prototype passes its prescribed patches. [skew-boundary-correction/comparison.json](../outputs/skew-boundary-correction/comparison.json) | pass |
| `historical-development-refinement` | 0 | The historical full-development refinement completes five cases but fails the combined predeclared gate. [development-refinement/comparison.json](../outputs/development-refinement/comparison.json) | fail |
| `cleavage-measurement` | 0 | A separate calibrated diagnostic resolves the cleavage measurement failure without rewriting the original failed screen. [cleavage-measurement/comparison.json](../outputs/cleavage-measurement/comparison.json) | pass |

- **gpu-validation:** Backend agreement in the tested mature regime, not an extra history, developmental convergence, or GPU division validation.
- **mature-timestep:** 18 repeated continuations, four full backend replays, ten context checks; no new history, spatial convergence, or refined development.
- **survival-timestep:** Same physical starts; no validation of preceding cleavage.
- **conservative-reference:** Regular reference does not validate diffuse-contact conductance closure.
- **geometric-closure:** Curvature, diffuse gaps, and nonorthogonal flux remain physical approximation limits.
- **positive-skew-prototype:** Not coupled to live mechanics; does not repair the current conductance approximation.
- **boundary-skew-prototype:** Not live-integrated; no general moving-tissue acceptance.
- **historical-development-refinement:** Historical fate model; not three new attribute-model histories, and no full-development acceptance transferred.
- **cleavage-measurement:** Controlled analytic cleavage, not full developmental or sharp-interface convergence.

## History-level context assessment

| History | State shifts / challenges | Response shifts / comparisons | Fresh recipient conservative-mixing ratio |
|---|---:|---:|---:|
| 7 | 4 / 12 | 17 / 24 | 0.342 |
| 8 | 4 / 12 | 15 / 24 | 0.321 |
| 9 | 3 / 12 | 14 / 24 | 0.583 |

The counts describe nested interventions within each history. The conservative recipient shift repeats across all three histories. Both immediate-pulse nonrecoveries are in history 8; its delayed follow-up is selected and does not add a fourth history.

## Unsupported claims and decisions

- Chemical differences and donor-nearer responses do not establish autonomous cell types, a prescribed type count, or biological function.
- Frozen chemical local stability is not full moving-system stability. A finite-horizon recovery is not permanent memory or inheritance.
- Mature continuation timestep/backend passes do not replace the failed historical developmental gate or establish attribute-development spatial convergence.
- Conservative exchange does not resolve the failed general geometric conductance closure. Passed flux prototypes are not silently substituted into live results.
- Polarity-dependent initiation suppression has one matched geometry; necessity is conditional on the tested coefficient set. The chemical multiplier remains active.

## Reproduce and verify the audited consolidation

Run `python -m embryo.results_ledger` to deliberately refresh the snapshot and `python -m embryo.results_ledger --verify` to check its current evidence/source hashes. Refreshing records report values; it does not rerun assays or strengthen their inference. [Machine-readable ledger](results_ledger.json) contains study IDs, explicit history IDs, details, SHA-256 evidence hashes, and the complete output-directory inventory. Uncurated folders and caches are not promoted to accepted studies by their names or completion status.

No scientific output is changed by the audit. Before expansion, revalidate the claims listed above with carry. Run `python -m embryo.precision_claim_audit --verify` for the additional claim/dependency and original-record preservation checks. A ledger refresh that changes curated claims requires a new audit baseline; it cannot silently reuse these labels.
