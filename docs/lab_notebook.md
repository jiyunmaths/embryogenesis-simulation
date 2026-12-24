# Lab notebook

This is the entry point for **dated run status, interim observations, execution decisions and operational history**. The [README](../README.md) presents the model, supported claims and open failures. The [results ledger](results_ledger.md) preserves its separately audited claim snapshot; a notebook entry does not promote a result to scientific acceptance.

## Entries

**17 December 2026.** Completed the four cavity-withdrawal panels. At the same 150 pL cap, retaining ligand reduced NANOG and increased GATA6 beyond the untreated repeat range in both histories at both steps. Proportional withdrawal raised NANOG. Its endpoint GATA6 effect was negative at both steps in 1501 and switched sign with the step in 1502. All numerical checks passed and the strict restart tests failed. Registered and launched the follow-up that replays each proportional withdrawal's absolute ligand losses on the native cavity growth trajectory from the same t = 17 checkpoint. Short matched replays at both steps applied every loss at the recorded phase and left the native water ledger unchanged. [Completed comparison](../output/coupled-lead-cavity-withdrawal-v1/step_comparison.json) · [Ligand-only protocol](coupled_lead_cavity_ligand_only_protocol.md) · [Launch log](../output/coupled-lead-cavity-ligand-only-v1/launch.log)

**17 December 2026.** Registered and launched the cavity-withdrawal control in histories 1501 and 1502 at steps 0.0625 and 0.03125. Each panel uses one uninterrupted control and two untreated restarts from its t = 17 checkpoint before either deflation arm. Both deflation arms cap the cavity at 150 pL through t = 20. One withdraws lumen ligand in proportion to fluid loss, and the other retains it during withdrawal. A short restart check reproduced the archived sham and verified matched cavity volumes and closed water and ligand budgets in both deflations. The 1501 half-step panel reused its verified t = 17 state with 10 eligible unresolved, cavity-facing inner roots. A single low-priority GPU worker began its first sham. [Protocol](coupled_lead_cavity_withdrawal_protocol.md) · [Registration](../output/coupled-lead-cavity-withdrawal-v1/registration.json) · [Run log](../output/coupled-lead-cavity-withdrawal-v1/launch.log)

**17 December 2026.** Completed the late-stage Saiz MEK inhibition contest in history 1501. All three full-model runs passed the registered endpoint and conservation checks. After the joint prediction lock, the mean absolute arm errors were 5.87, 8.34 and 9.86 percentage points for the full model, core circuit and duration baseline. Their treatment-effect errors were 6.21, 3.10 and 16.18 points, respectively. One duplicate observation changed the ordering of the full model and duration baseline on the primary R4 effect error. The two-stage rankings survived deduplication. Launched the same control and inhibition branches from fresh zygotes in histories 1502–1505 at step 0.0625. The original source hashes, simulation settings and comparators were pinned. The new histories test sensitivity to simulated development using the same experimental cohort. [Original score](../output/late-meki-contest-v1/score.json) · [Replication protocol](late_meki_replication_protocol.md) · [Run log](../output/late-meki-contest-replication-v1/launch.log)

**16 December 2026.** Registered the late-stage Saiz MEK inhibition prediction contest for 13 R4 and eight R6 embryos. The duration baseline was fitted on the four open calibration litters and frozen. The reduced NANOG–GATA6 circuit with a shared dynamic FGF4 pool also froze its forecasts. BDF and finer-step Radau agreed on every arm fraction, and the largest early calibration error was 22.2 percentage points against the historical 10-point margin. The full 3D model resumed the matched history 1501 checkpoint at time 17 and step 0.0625. It reached time 18.0625 on the common untreated trajectory. The full forecast comprises one untreated continuation and two MEK inhibition branches. The stage clocks and endpoint scoring rules are pinned. The joint scorer checks all three control and treatment forecast sets before reading held-out marker outcomes. A synthetic end-to-end test verified that missing or altered predictions stop scoring before the reader. [Protocol](late_meki_contest_protocol.md) · [Registration](../output/late-meki-contest-v1/registration.json) · [Run log](../output/late-meki-contest-v1/launch.log)

**16 December 2026.** Registered the fixed-cohort ICM cavity perturbation in histories 1501 and 1502 at steps 0.0625 and 0.03125. All four branches passed short three-dimensional restart and conservation checks at both steps. The archived-input pulse screen at time 17 tracked 11 and 12 unresolved cavity-facing inner cells through time 17.5. The +0.1 pulse raised mean normalized GATA6 by 0.088 and 0.086 without changing marker labels. This acute screen inferred its ligand input from rounded archived concentrations. The untreated half-step GPU run in 1501 captured its 64-cell checkpoint at time 17 with a 208.88 pL cavity and 10 eligible cells, then continued recording the untreated ligand trajectory. The developmental interventions await the parent refinement. [Protocol](coupled_lead_cavity_icm_protocol.md) · [Smoke audit](../output/coupled-lead-cavity-icm-v1/smoke_summary.json) · [Pulse scores](../output/coupled-lead-cavity-icm-v1/pulse/summary.json) · [Checkpoint status](../output/coupled-lead-cavity-icm-v1/1501-0.0625/status.json)

**16 December 2026.** Recounted the five qualified fine-step cavity-growth pairs and tested signal timing on their saved trajectories. Only 0.2–4.2% of the absolute signal difference occurred in unresolved cell intervals in the four histories with unchanged endpoints, compared with 24.8% in 1313. Identical +0.1 input pulses switched 28 profiles early and two late in 1313, and zero in either window in 1311. In 1313 the early signal replay and an intracellular-state handoff at time 10.75 converged on the same 16 switches, covering the ten native targets plus six others. The interval-end slow 1313 sham missed six endpoint calls, so the whole native effect remains unresolved. [Protocol](cavity_growth_saved_response_protocol.md) · [Assessment](cavity_growth_saved_response_assessment.md)

**16 December 2026.** Completed the matched cavity-volume comparison in 1401 and 1402. All 12 primary arms and four full-filling repeats qualified and passed the independent recount. Sustained exposure required at least 1 µm² of exterior area on the same descendant for a full model time unit. Four ~199 pL holds had zero qualifying episodes. Three of four 350 pL arms developed new sustained exposure after the plateau began, each at a cleavage refit. First onset during full filling spanned approximately 292–335 pL, and both finer full-filling repeats produced earlier qualifying episodes than their originals. In 1401 a larger, 10 µm² event in the same descendant near 334 pL reproduced across both steps and both repeats. [Assessment](mouse_blastocyst_exposure_volume_assessment.md)

**15 December 2026.** Repeated the 64→128 divisions in frozen histories 1401 and 1402 with volume held at each arm's first 64-cell cavity size, about 198.5–198.6 pL. Both control and ERK arms passed the hold and numerical checks through time 25.625. Of the original inner families fully covered at the hold start, 7/8 and 7/8 in 1401 and 5/5 and 6/6 in 1402 showed new exposure. Every original family had an inside descendant at the endpoint. Both daughters retained the maternal call at every saved reading for all 28 NANOG-high and 26 GATA6-high original-lineage mothers, including 36 covered mothers whose daughters showed exposure in the first saved unit after division. The recreated starting states match the filling trajectories in volume, with some differences in cell coverage and profiles. [Assessment](mouse_blastocyst_64_128_hold_assessment.md)

**14 December 2026.** Extended frozen histories 1401 and 1402 from the original 32-cell checkpoints, saving complete new states at time 20. All four reach 128 cells and qualify through time 25.625. Replays preserve schedules, model ICM masks and cavity volume through time 20, with differences in individual marker and inside calls. Every original inner family has at least one sampled exposure. At the endpoint, descendants inside number 27/36 and 30/36 in 1401 and 24/32 and 22/32 in 1402 (control and ERK). Both daughters retain the maternal profile at every saved reading for all 187 resolved mothers in the final division wave, including all 50 in the original inner families. Every arm retains one dominant cavity through the final window, with small sampled surface openings. [Assessment](mouse_blastocyst_frozen_128_assessment.md)

**14 December 2026.** Froze the executable hybrid and tested fresh histories 1401 and 1402 from zygotes, with matched faster-clock and live ERK arms. All four reach 88 cells and pass the numerical checks. At 64–89 cells ERK raises ICM GATA6-high by 0.60 pp in 1401 and lowers it by 0.76 pp in 1402. The pairs agree on ICM membership. Both marker profiles persist in the stage and all four arms form a dominant cavity. ERK reduces fully inside endpoint counts from 22 to 18 and 20 to 17, respectively. Sampled exterior cavities occur in two arms during the final unit and both 1401 arms have an earlier wet-lens crossing. [Assessment](mouse_blastocyst_fresh_erk_assessment.md)

**14 December 2026.** Tested both directions of live ERK coupling in hybrid histories 1313 and 1314. From each shared state at time 9.25, both arms evolve ligand and ERK while only the source of the marker-dependent mechanical drive varies. Live drive changes the cavity offset during development by up to 10.8–11.0% of the envelope radius. Cavity volume and envelope axis ratio are nearly identical within each pair. At time 20 the fully inside count stays at 16 in 1313 and falls from 25 to 22 in 1314. On the same ICM masks, 12 of 696 and 6 of 668 marker observations differ. Reciprocal ligand replays reproduce every donor label. Both live-ligand arms lose the GATA6-high gain previously seen under fixed ligand. [Assessment](mouse_blastocyst_erk_bidirectional_assessment.md)

**14 December 2026.** Repeated the ERK accumulation test in faster hybrid histories 1313 and 1314, recording the native per-cell ligand curve within every step from the zygote to 88 cells. At 64–89 cells the same-input replay raises ICM GATA6-high by 7.79 and 9.76 percentage points, respectively, while lowering NANOG-high. The strictly inside cohort agrees in both histories. The fraction passing the normalized coexpression proxy falls. All 9,888 native labels reproduce with maximum absolute marker error 5.06 × 10⁻⁶. Radau and DOP853 agree on all labels in both branches. The comparison fixes ligand, divisions and ICM masks. [Assessment](mouse_blastocyst_hybrid_erk_assessment.md)

**14 December 2026.** Compared the faster marker clock with an added ERK-exposure state on the same dense ligand recording in history 1313. At 64–89 cells the extra state reduces whole-embryo GATA6-high calls from 67.50% to 60.65%, with NANOG-high unchanged. All scored inside cells remain GATA6-high, with zero to two inside cells per frame. At withdrawal after equal ligand interruptions started at 64 and 80 cells, the GATA6 drop is 55% and 67% smaller. The mean differences largely disappear after another half unit. Radau, DOP853 and both interpolants agree on labels across all six comparisons. Full native concentration replay misses the original strict error gate and interval-end reconstructions fail for later stages and the other histories. The newer hybrid's ICM balance remains open. [Assessment](mouse_blastocyst_erk_exposure_assessment.md)

**14 December 2026.** Separated the first wet cleavage, growth refit, enclosure correction and energy relaxation in 1314. Eight matched arms crossed native or local daughter placement with full filling or a volume hold from (t=9.5) to (t=9.75) at both timesteps. Native cleavage exposes both daughters immediately. Local placement preserves birth coverage. Relaxation creates a first exterior face during the hold at both steps, while cavity water stays at 2.506 pL and no enclosure correction occurs at the exposure. The faces at the finer timestep are much smaller. The short hold gives no consistent improvement in original-lineage coverage through the next cut. [Assessment](mouse_blastocyst_post_cleavage_growth_assessment.md)

**14 December 2026.** Tested native, delayed and local-placement cleavage from two saved wet checkpoints at two timesteps. Native division exposes undivided original inner cell `01111` in 1313. It stays covered through the pump-on delay and becomes exposed at the delayed cut. In 1314 the native first cut exposes both daughters of a covered mother, which also becomes exposed during the delay before division. Two dry inner families first lose coverage during the second native refit in 1314. Local daughter placement eliminates newly exposed cells in both cohorts at the immediate cut fits and reduces the first contact change from about 9–11% to about 1%. At time 11 the original inner census is mixed. All 12 branches pass numerical and sampled containment checks. [Assessment](mouse_blastocyst_cleavage_causality_assessment.md)

**14 December 2026.** Replayed the first two wet cleavages in histories 1313 and 1314 from exact checkpoints at time 9.5. Both same-clock restarts reproduce the native coverage and marker calls and pass the numerical checks. At half the timestep with the same nominal relaxation rate, the same five of 12 and three of eight original dry inner families stay fully covered through time 11. End coverage stays at eight of 13 and five of 11 descendants. The separate recount of 25 saved trajectories puts sustained NANOG-high and GATA6-high coexistence at 64–80 cells under the faster hybrid clock and 104–120 with the old coarse hybrid clock. The faster model remains NANOG-heavy at 64–89 cells relative to the open mouse census. [Cleavage replay](mouse_blastocyst_cleavage_replay_assessment.md) · [Marker recount](mouse_blastocyst_marker_timing_assessment.md)

**14 December 2026.** Completed eight full-filling replays of histories 1313 and 1314 with one pinned source snapshot. All pass the solver checks through time 27 and retain one enclosed cavity across the 128-cell window. Only the coarse 1314 control flags a pre-move crossing. Its paired clearance arm redirects the opening and clears the flag. The fine control clears it at the original contact. Clearance leaves all four first-64-cell counts unchanged. Refinement changes 1313 from 13 to 12 inside and 1314 from 11 to 13. All eight have at least one late frame with a fragmented inner group. At about 450 pL, the 1314 control falls from 25 inside and 24 connected at 0.125 to 10 inside and seven connected at 0.0625. The audit verifies the source manifest, saved traces and matched division schedules. [Assessment](mouse_blastocyst_paired_assessment.md) · [Protocol](mouse_blastocyst_paired_protocol.md)

**13–14 December 2026.** Screened new surface potentials, cleavage rules, pumping schedules and NANOG/GATA6 reaction clocks from the zygote under full filling. Apical spreading with tangential cleavage raises the first 64-cell count from 4 and 7 to 17 and 15 in 1313 and 1314. The finer replays give 12 in both, and the gains are inconsistent in 1311 and 1312. The live mouse imaging reference is about 22. Adding continuous ICM cohesion in 1314 gives 22 connected inside cells at 448.35 pL, up from 11 inside and a largest group of six, and passes sampled containment. With cohesion and a state-dependent reaction clock, 1313 and 1314 both reach 128 cells with one cavity and both marker profiles. At time 27, largest inner components are 8 of 16 inside and 28 of 28 respectively, with separately scored ICM-class counts of 25 and 37. Both pass water and ligand checks. 1314 has one pre-move lens flag and the two saved adaptive runs carry different runner hashes. The geometry, molecular census and modeled marker timing are exploratory. [Assessment](mouse_blastocyst_mechanics_assessment.md) · [Protocol](mouse_blastocyst_mechanics_campaign.md) · [Experimental anchors](mouse_blastocyst_targets.md)

**13 December 2026.** Stopped the matched full-filling growth-step and relaxation experiment at the user's request. In 1314 near 205.8 pL, the reference and smaller growth steps retained two fully covered original families, and faster relaxation retained three. Near 271.6 pL, none of the three arms retained a fully covered family. The last saved frames reach 368.65 pL with smaller growth steps and 372.12 pL with faster relaxation, with two original descendants inside in each and no fully covered families. The 450 pL comparison was not reached and 1313 did not start. The data drive retains both partial traces under `inner-retention-growth-relax-v1`. [Protocol](inner_retention_growth_relax_protocol.md)

**13 December 2026.** Replayed full and half filling in histories 1313 and 1314 and measured each original inner descendant's exterior area after cleavage, growth refitting, cavity repositioning and relaxation. All four runs reproduce the saved trajectories through time 27. Under full filling, cleavage refits start 15 of 20 first sustained family losses, including two transitions in undivided cells. Both full-rate histories lose all fully covered cells before 128. At time 27, half filling retains 21/48 and 15/32 original descendants inside and two fully covered families per history. Both rates in 1313 have a maximum of one pre-move wet-lens crossing and zero saved crossings, failing stricter containment. Both rates in 1314 pass. [Assessment](inner_surface_stage_assessment.md)

**5 December 2026.** Separated hydraulic wetness from reporting in a shared-pressure maintenance replay of 1314. All seven clocks from 0.005 to 0.000078125 reached t=48 without the old wet/dry chattering and kept the same enclosed compartment above 80%. At the finest step its minimum share was 85.42% and endpoint 92.47%. Reporting-cutoff controls gave identical saved physical outputs and final water/salt arrays. All ledgers closed with zero native slit rejections and exterior wet crossings. The finest-pair cavity trajectories differed by at most 0.0641 percentage points, but non-monotonic full-state errors failed the stronger convergence gate. A coarse coupling audit found negligible cavity gain, no filled final drainage links, and an inherited pumping area only 0.0273% of its cap footprint. This supports numerical maintenance of a retained compartment, not new coalescence or a qualified physical cavity interface. The wetting, source and common pressure laws are declared uncalibrated constitutive changes; only shared-report outputs are scored. [Assessment](../archive/study-reviews/2026-12-05-continuous-hydraulic-wetness/assessment.md)

**5 December 2026.** Traced the common-state 1314 hydraulic replay and tested event-aligned substeps. All four instrumented fixed-clock trajectories reproduced their prior complete outputs exactly. After t=43.5, first film opening and donor activation lagged by exactly one and two hydraulic steps, exposing per-call capture propagation. Conservatively settling instantaneous capture took at most seven zero-time iterations with no external input. Four aligned branches then stopped at wet/dry chattering around t=44.0002–44.2326, including a halved event tolerance; none reached t=48. Two-sided saved-state probes showed positive free-water drift below the 0.001 cutoff and negative drift above it. The sign pattern remained when the local computed donor source was withheld. Rollback fixtures and partial water/salt/film budgets passed. Cavity dominance at t=48 remains unassessed under alignment; the next requirement is a hydraulic wetting/pressure law separated from the bulk-pocket scoring cutoff. [Assessment](../archive/study-reviews/2026-12-05-event-aligned-hydraulics/assessment.md)

**5 December 2026.** Restarted persistent-compartment 1314 at one common t=43 state and replayed the same moving geometry and recorded biochemical inputs through t=48. The 0.005 baseline exactly reproduced 1000 reference microsteps and its endpoint. The six hydraulic clocks 0.005, 0.0025, 0.00125, 0.000625, 0.0003125 and 0.00015625 had minimum dominant shares of 85.46%, 76.97%, 69.10%, 85.46%, 85.46% and 85.46%. The three finest passed the same-cavity maintenance gate, but the final two endpoints differed by 2.38 percentage points, so quantitative convergence remains open. Every branch retained the same independent cavity after t=43.5, with zero slit rejections or wet exterior crossings and closed ledgers. In the failing intervals it retained about 2.00 pL; water accumulating elsewhere lowered its share. This conditional replay does not establish zygote-to-cavity formation or resolve the earlier finer-development failure. [Assessment](../archive/study-reviews/2026-12-05-common-state-hydraulic-refinement/assessment.md)

**5 December 2026.** Gave wet pockets persistent spatial compartment identities after their supporting contact disappears in moving history 1314, while retaining finite film water, the water-constrained slit solver and strong donor-only supply. Both runs completed through t=48 with zero slit rejections, zero wet exterior crossings and closed water/salt ledgers. Only the coarse timestep passed the same-cavity t=43–48 gate, with at least 85.46% in one compartment and 86.40% at t=48. It retained about 2.004 pL at contact loss t=43.5 rather than dispersing it. The refined run retained two independent compartments but ended with seven wet regions and a leading share of 28.80%. Identity, reappearing-contact separation, advection and positive-storage slit fixtures passed. Outer-envelope containment uses inherited cap walls and force/pumping proxies; explicit lumen-wall deformation and cell–liquid excluded volume remain unmodeled. This is not a cross-timestep cavity success. [Assessment](../archive/study-reviews/2026-12-05-persistent-cavity-compartments/assessment.md)

**5 December 2026.** Restored moving geometry in history 1314 with the constrained native slit solver and strong donor-only source through t=48. Both clocks completed with zero slit rejections and zero exterior wet crossings, but neither passed t=43–48. The largest shares at t=48 were 43.82% and 47.44%. The coarse run passed t=37–42 before its dominant pocket contact disappeared at t=43.5, dispersing about 2.00 pL among 20 contacts. The refined run remained below 51%. Eight requests replayed successfully with their saved live geometries. The contact-attached representation and its remap law limit the physical interpretation of cavity loss. [Assessment](../archive/study-reviews/2026-12-05-moving-constrained-donor-supply/assessment.md)

**5 December 2026.** Replaced permanent native slit rejection with a water-constrained opening projection in the fixed-contact strong donor-supply experiment. Both corrected runs had zero slit rejections and closed budgets. The original t=37–42 window passed only at the coarse step. A registered extension through t=48 reproduced the first 42 time units and gave minimum enclosed dominant shares of 95.12% and 90.26% over t=43–48, with no wet exterior crossing. The constraint activated 9 and 503 times. Eight saved failed requests reproduced their infeasibility and passed with constrained openings at both bisection resolutions. The source supplied 26.74 and 24.77 pL cumulatively by t=48. [Assessment](../archive/study-reviews/2026-12-05-volume-constrained-slits/assessment.md)

**5 December 2026.** Combined fixed t=18 contact geometry with donor-only supply in history 1314 at both clocks. Replacing net film export alone left minimum late shares of 36.10% and 60.87%. Replacing concurrent native losses as well produced persistent enclosed dominance at 91.62% and 96.13% minimum shares through t=37–42. These stronger runs recorded two and six native slit rejections for insufficient water, so they missed full qualification despite sustained dominance. Contact geometry stayed fixed and the external, native and film water and salt ledgers closed. [Assessment](../archive/study-reviews/2026-12-05-fixed-contact-donor-supply/assessment.md)

**5 December 2026.** Replaced only the net water exported through pressure-driven films by current donor pockets in live history 1314. Full replacement raised gross dry-junction transport from 0.147 and 0.284 pL to 2.916 and 2.409 pL, but the largest pocket finished at 43.18% and 56.84%. The bath ledger recorded net water loss under full replacement despite the greater flow. A stronger donor-only maintenance control briefly reached 83.74% on the coarse clock before the supporting contact disappeared and conservative remapping dispersed its water. No replenishment arm passed the late single-cavity gate. [Assessment](../archive/study-reviews/2026-12-05-donor-only-replenishment/assessment.md)

**5 December 2026.** Crossed frozen contact geometry and fixed film pressures in history 1314 with finite film water. Freezing geometry raised gross dry-relay exchange from 0.147 to 0.270 pL and from 0.284 to 0.471 pL. Fixing film pressures while geometry moved reduced exchange to 0.0137 and 0.0325 pL, also supported when only the original wet heads were held. No finite-water arm passed the late cavity gate. In the matched one-unit fixed-geometry and fixed-head diagnostic, replenishing bulk inventory raised relay flow from 0.00335 and 0.01252 pL to 1.983 and 1.228 pL, with external inflow explicitly accounted. [Assessment](../archive/study-reviews/2026-12-05-film-geometry-pressure-controls/assessment.md)

**5 December 2026.** Removed prescribed 100 nm support from the charged sparse-route runs in history 1314. The pressure-driven wetting and closure law opened films and carried flow through dry junctions. None of the six live branches at 0.5×, 1× or 1.5× the closing-load proxy passed the t=37–42 single-cavity gate. The half-load pair finished at 38.98% and 69.16% dominant shares. At nominal load dry relays moved 0.147 and 0.284 pL gross despite repeated wetting. Dry-start fixtures with fixed geometry and pressure conducted strongly, showing that entry was possible under stable heads. [Assessment](../archive/study-reviews/2026-12-05-unsupported-film-drainage/assessment.md)

**5 December 2026.** Limited live 100 nm drainage to eight or sixteen adaptive routes in history 1314 and withdrew the water and solute needed to fill each strip from the bulk pockets. Eight routes held at most 0.048–0.057 pL in films and still produced a single enclosed cavity containing at least 95.27% and 95.38% of all liquid over t=37–42 at the two timesteps. Sixteen routes also passed at both timesteps. Charging delayed sustained dominance relative to the matched zero-storage controls and shifted when the first dominant contact disappeared. The runs retain the assumed aperture support and adaptive routing rule. [Assessment](../archive/study-reviews/2026-12-05-sparse-film-drainage/assessment.md)

**4 December 2026.** Tested parallel liquid paths in live history 1314 at the physical curvature estimate. The original 100 nm runs passed the late dominance score after contact remapping discarded a dominant pocket. With conservative contact remapping, 100 nm with dry relays produced one enclosed pocket with more than 99.5% of all water at t=36 at both resolutions. The refined run reached the 80% threshold at t=34.105, so only the coarse run passed the registered t=31–36 window. Extending the matched 100 nm comparison to t=42 gave minimum shares of 99.55% and 99.65% through t=37–42, versus final shares of 25.67% and 41.47% with wet-to-wet strips that closed after drainage. The 20 nm and 50 nm arms missed the original persistence gate. The live result assumes supported, filled strips with negligible water storage. [Assessment](../archive/study-reviews/2026-12-04-parallel-physical-drainage/assessment.md)

**4 December 2026.** Estimated physical curvature from nominal 1314 pocket sizes and a literature-anchored working wall tension. At 0.5 mN/m the median Laplace contributions were 153 and 136 Pa at t=18 and t=24. The nominal model curvature coefficient matched this scale under the stated units, while 4× would correspond to about 2 mN/m. A two-port dry-junction fixture through the same empty site at both times showed 0.270 and 0.0457 pL of tagged delivery with a supported 100 nm gap. A 1 Pa excess closing load reduced this to 0.00381 and 0.000160 pL. The actual post-drainage aperture and holding load remain unmeasured. [Assessment](../archive/study-reviews/2026-12-04-physical-curvature-dry-junction/assessment.md)

**4 December 2026.** Added finite, conservatively charged liquid films to live history 1314 with 4× curvature and active pumping. Thin films transiently conducted through drained sites and reached up to six shared edges. In all four branches the films held 67.5–80.2% of final water and the largest bulk pocket held about 0.12%. Neither gap produced one persistent enclosed cavity. A corrected flow recorder reproduced both earlier completed trajectories. [Assessment](../archive/study-reviews/2026-12-04-live-contact-films/assessment.md)

**4 December 2026.** Ran history 1314 live from a dry zygote at both established clocks, with native pumping, identity–mechanics feedback and a pressure-matched 4× curvature switch at t=18. Both runs ended at t=36 with four enclosed, separate pockets. The leading shares were 44.5% and 34.3%. Even when scoring resolved water-filled necks through below-cutoff sites, the longest path joined just two pockets across one edge. The earlier shared-resistance replay's 99.9% single-pocket result therefore depended on liquid paths the live slit model did not produce. [Assessment](../archive/study-reviews/2026-12-04-live-curvature-cavity/assessment.md)

**4 December 2026.** Constrained the successful all-pairs transport control to finite shared contacts. In 1314 at 4× curvature, the shortest passing tested reach was four shared edges, sustaining at least 85.5% in one pocket across both hydraulic settings. Solving resistance on a shared contact network gave about 99.9% in a single pocket at the weaker tested conductance. The same network and pressure change transferred to 1315 with about 99.7% in a single pocket, though exterior crossings failed containment. The physical merger score remained false and the paths are assumed liquid films. [Assessment](../archive/study-reviews/2026-12-04-pocket-drainage-reach/assessment.md)

**4 December 2026.** Audited pressure feedback on history 1314's retained drainage path. After t=18, linked pairs had no restoring positive slope sum, and the local paths disappeared with several surviving pockets. Matching restart pressures and increasing curvature fourfold raised the leading pocket share from 32.5% to 53.7%. With ideal all-pairs transport the nominal law left three near-equal pockets, while 4× curvature yielded one winner holding 99.9% through t=31–36 at both hydraulic settings. The ideal transport result did not pass the physical merger rule or advance to a live run. [Assessment](../archive/study-reviews/2026-12-04-pocket-pressure-feedback/assessment.md)

**4 December 2026.** Compared wet-only and retained ideal bridges on the archived geometries with continued pumping or active secretion switched off at t=18. In history 1314, retained bridges carried water through drained sites, reducing final wet pockets from nine to six with the pump on and raising the leading share from about 24% to 32.5%. Turning off pumping reduced the final leading share and removed exterior crossings in 1315. Retained sites in 1315 carried no through-flow between wet pockets. None of the 16 cases reached sustained enclosed dominance. [Assessment](../archive/study-reviews/2026-12-04-pocket-drainage-persistence/assessment.md)

**4 December 2026.** Added ideal hydraulic links between all enclosed wet neighbors in the archived geometries of histories 1314 and 1315. In 1314 up to ten pockets could exchange water and final wet counts fell from 13 to 9–10. The strongest links reduced the leading pocket's final share from 28.7% to 23.6%. History 1315 remained limited to two linked pockets and a leading share around 59%. None of the 16 runs reached sustained dominance, and no wet pockets remained linked at t=36. [Assessment](../archive/study-reviews/2026-12-04-wet-pocket-connectivity/assessment.md)

**4 December 2026.** Replayed histories 1314 and 1315 with six pressure-to-displacement compliances and two hydraulic settings. At 4× compliance two slits in 1314 overlapped for 2.52–2.71 model units and joined separate pocket pairs. At 6× the same three edges were rejected for insufficient water to fill their necks on both hydraulic settings. Across all 24 runs, no connected group exceeded two pockets and no run reached sustained enclosed dominance. The largest gaps were comparable to the assumed slit length, limiting the physical interpretation of the transfer estimates. [Assessment](../archive/study-reviews/2026-12-04-pocket-opening-strength/assessment.md)

**4 December 2026.** Replayed the archived cell and contact geometries of histories 1314 and 1315 at four slit closing times and two hydraulic settings. A 64-fold increase in the closing time constant modestly extended one local passage. None of the 16 runs joined three pockets or formed a persistent enclosed cavity. Up to ten enclosed wet pockets in 1314 were linked by shared contacts if aperture restrictions were ignored. That wet-neighbor group reached only two pockets in 1315. No condition advanced to a live test. [Assessment](../archive/study-reviews/2026-12-04-pocket-slow-closure/assessment.md)

**4 December 2026.** Enabled the same elastic slit rule when the first neighboring pockets became wet and compared it with matched activation at t=18 in histories 1314 and 1315. At the 0.5 coupling step, two slits in early-opening 1314 overlapped for 0.04 model units and joined separate pairs. At the 0.25 step there was no overlap. Across all eight runs, no connected group exceeded two wet pockets, the endpoint leading share remained below 60%, and no run formed a persistent enclosed cavity. Early opening changed endpoint share by less than 0.009 percentage points and preserved the endpoint labels and daughter-retention scores in all four timing pairs. [Assessment](../archive/study-reviews/2026-12-04-early-pocket-necks/assessment.md)

**4 December 2026.** Enabled pressure opening on every eligible wet shared edge from t=18 in both fully coupled histories and at both clocks. A newly selected pair in 1314 transferred water at both numerical settings, with openings lasting 2.76 and 6.96 model units. In 1315 a flowing pair appeared only on the original clock. At most one qualifying aperture was open at a time, and each run ended with separate pockets and a largest share below 60%. The all-edge solve conserved shared neck storage, and marker profiles and daughter retention matched the fixed-rim comparison. [Assessment](../archive/study-reviews/2026-12-04-all-pocket-necks/assessment.md)

**4 December 2026.** Restored the pressure-loaded target junction in eight moving zygote runs through t=36. Both original-clock histories transferred and retained donor water after local opening, while the fixed-rim controls stayed closed. At the finer clock 1314's selected contacts no longer shared a finite edge, and 1315's receiving pocket was dry when the intervention began. The local transfer result therefore depends on the wetted contact geometry inherited at t=18. The marker labels and tracked daughter inheritance matched within each pair, and all arms fell short of persistent enclosed cavity formation. [Assessment](../archive/study-reviews/2026-12-04-moving-pocket-neck/assessment.md)

**4 December 2026.** Replayed the closest t=18 pocket pairs in histories 1314 and 1315 with an elastic seam loaded from the already-wet walls. At original 0.80% free swelling, the nominal pressure-driven mode opened an enclosed slit in both histories, while fixed walls stayed closed. The recipients retained about 88% and 59% of their tagged transferred water at t=30 and remained larger than the fixed-wall controls. The stiffer wall passed only in 1314. The paired results agreed at both timesteps and quantify local retained transfer on fixed embryo geometry. [Assessment](../archive/study-reviews/2026-12-04-pocket-pressure-opening/assessment.md)

**4 December 2026.** Screened 35°, 40°, and 45° cap angles against 0.50%, 0.65%, and 0.80% free swelling on two recovered 64-cell snapshots and a prescribed developmental geometry replay in each of histories 1314 and 1315. Across 54 paired hydraulic-clock comparisons, every slit passed exactly zero fluid. Reducing free swelling to 0.50% kept every screened branch enclosed and raised history 1315's largest share to 76.4%, while its largest pocket itself shrank from 0.503% to 0.436% of dry embryo volume in the 45° replay. The closest 35° pair in 1314 would require about 0.002 embryo radii of uniform gap opening to meet the geometric thresholds. No candidate qualified for developmental reruns. [Assessment](../archive/study-reviews/2026-12-04-zygote-pocket-angle-screen/assessment.md)

**4 December 2026.** Ran 16 trajectories starting from fresh zygotes in two matched developmental histories, with native ligand, marker-dependent surface forces and pocket pressures, and geometry-dependent ligand exchange and capacity. Both full-feedback histories produced mixed N/G inner profiles before water entered any pocket. Both daughters kept their resolved mother's profile in 6/6 eligible families, and all 128 endpoint descendant labels agreed after refining the complete feedback clock. Pump-off controls stayed dry with the same labels. The largest pockets stayed below 60% of added water at the primary endpoint. The stronger whole-body elongation in history 1315 was transient under refinement and accompanied by an exterior crossing. [Assessment](../archive/study-reviews/2026-12-04-zygote-closed-loop/assessment.md)

**4 December 2026.** Replayed the enclosed merger in history 1311 from t=16. With the original instant pressure pooling, the opening passed the common geometric threshold until approximately t=17.82. Finite flow on fixed contacts shortened that to t=16.52. A pressure-loaded elastic wall opened a neck with about ten times the peak cross-sectional area and extended the connection to t=16.78, while driving water out of the smaller lobe. Blocking the added slit flow delayed loss of the qualified connection to t=17.03. Neither finite-flow arm stayed connected through t=30. The nominal area and transfer passed two spatial and time refinements. [Assessment](../archive/study-reviews/2026-12-04-zygote-merger-neck/assessment.md)

**4 December 2026.** Started three independent microlumen simulations from dry zygotes. Under concentrated core demand and the assumed resource-sensitive adhesion law, all three began filling before the last cleavage. A pair in history 1311 formed one enclosed 3D fluid component at model time 16.40 on both timesteps and separated again by 18.5. Each primary history ended with three separate pockets, with the largest holding 42.7–45.6% of added water. Greater expansion allowance increased the number of surviving compartments, and removing confinement produced outward crossings. None of the 30 condition-by-history comparisons passed sustained 80% enclosed dominance on either timestep. [Assessment](../archive/study-reviews/2026-12-04-zygote-cavity-merger/assessment.md)

**4 December 2026.** A synthetic shared envelope pressure restored single-cavity dominance with pumping active. At stiffness 30 and no free expansion above starting water, 12/12 passed at each pump strength, with final total water 3.3% above start. Allowing 10% or 25% free expansion left two wet pockets even at stiffness 100. The analytical equal-pair turnover is at 7.04% above starting inventory. Flooring the local pressure before adding envelope load removed dominance, while flooring the combined pressure preserved it at stiffness 30. No image inputs were used. [Shared confinement test](../archive/study-reviews/2026-12-04-envelope-limited-competition/assessment.md)

**4 December 2026.** Retained active osmolyte pumping and bath water exchange in the synthetic connected-pocket test. None of 144 seeded supply-on formation runs reached dominance. The matched sealed formation control gave 12/12 winners. Restoring supply after the same sealed dominance let all winners grow and remain dominant, reaching 1.93 times their sealed volume with no visible regrowth of dry pockets. A pressure-floor sensitivity preserved both outcomes. The fixed-domain model permits large water gains, so it does not establish that those volumes fit within tissue. [Pumped competition results](../archive/study-reviews/2026-12-04-pumped-bridge-competition/assessment.md)

**4 December 2026.** In the synthetic closed 12-pocket fixture at curvature ratio 10, persistent nearest-neighbor fluid bridges allowed a single survivor. Fully persistent bridges at normalized conductance 0.3 passed 12/12 by time 300, while conductance 0.01 required the longer window to reach 12/12. In all 36 paired weak closing-bridge controls the three pools remained isolated through time 3000. At ratio 4, persistent bridges still left three connected wet pockets. The exact-symmetry rerun solved for relative junction pressure and stayed equal. No images entered the test. [Bridge competition and verification](../archive/study-reviews/2026-12-04-persistent-bridge-competition/assessment.md)

**4 December 2026.** A sealed 12-pocket competition test separated early instability from single-cavity dominance. The original increasing pressure-volume law erased 0.2% differences. Curvature amplified them, but the nearest-neighbor graph left three disconnected pockets at strong curvature. All-to-all exchange with curvature ratios 10 and 16 selected a single survivor in 12/12 seeds at each setting. The extended high-curvature conditions were uncalibrated sensitivities. No image inputs were used. [Competition, analytical threshold and checks](../archive/study-reviews/2026-12-04-connected-pocket-competition/assessment.md)

**4 December 2026.** Radial-load test at fixed supply. Rising uptake supplied a nonzero opening-load interval at 0.70 radii in 6/432 scenarios, all core-concentrated, and at 0.77 radii in 0/432. A peripheral-first event at 0.69 radii passed both fixed-demand and coupling-off controls in a narrow annular-load range, 0.398–0.399. The peak load was 0.99953 against healthy adhesion 1. The resource-dependent pump filled the first pocket to 0.145 model volume. Shifting the ring outward removed the outcome. The calculation used a synthetic sphere. [Radial load results](../archive/study-reviews/2026-12-04-radial-load-cavitation/assessment.md)

**4 December 2026.** With external supply fixed and oxygen uptake anchored to morula and blastocyst measurements, no internal junction opened in 216 uniform-demand scenarios. The core-concentrated sensitivity opened in 30/216, always first at the center, and no tested contact beyond 0.4 embryo radii opened. With resource-dependent pumping in the upper core case the center briefly inflated and drained, while the 0.4-radius contact retained fluid. The model used a synthetic sphere and no image input. [Demand-driven opening, thresholds and solver verification](../archive/study-reviews/2026-12-04-demand-driven-cavitation/assessment.md)

**4 December 2026.** Began the model-only depletion-triggered cavitation test on a synthetic sphere. An assumed resource-sensitive adhesion law let moderate oxygen/nutrient depletion open a contact, followed by water entry when osmotic head became positive. With resource-dependent pumping, severe depletion opened a contact earlier without inflation. The pump-off and adhesion-uncoupled controls separated the two phases. All 12 equivalent sites opened together under moderate depletion and weak threshold noise changed timing without producing dominance. No images entered this calculation. [Model, supply map and numerical audit](../archive/study-reviews/2026-12-04-depletion-triggered-cavitation/assessment.md)

**4 December 2026.** Holding total uptake capacity fixed on the hour-4 September e1 geometry preserved a small near-cavity resource benefit. At moderate demand, moving uptake nearby or spreading it broadly gave oxygen gains of 0.21 or 0.31 percentage points of bath concentration. The two glucose gains were 0.12–0.25 and 0.23–0.35 points across the representative transfer sweep. At low glucose transfer the 10th-percentile concentration fell despite a higher mean. Relocation accounted for most of the effect. The next embryo remained unopened. [Matched-demand test and numerical verification](../archive/study-reviews/2026-12-04-cavity-matched-demand/assessment.md)

**4 December 2026.** In the last resolved cavity-negative e1 stack at 2.5 h, the predicted passive resource field put the later cavity sector among the most depleted. Only 1/256 sectors were more depleted, and only 2/256 were deeper below the embryo surface. After comparing tissue at matching depths, 245/256 sectors were more depleted. No registered comparison passed the location rule. This contrasts with the earlier small transport benefit of an existing cavity in the same embryo. The next embryo remained unopened. [Pre-cavity location test](../archive/study-reviews/2026-12-04-precavity-resource-location/assessment.md)

**4 December 2026.** In a fixed hour-4 September e1 geometry, the observed cavity increased simulated near-cavity oxygen concentration by 0.37 percentage points of bath concentration and glucose by 0.28–0.47 points at moderate assumed demand. An inert fill with unchanged diffusivity explained 0.35 points through reduced local consumption alone. Larger gains required a substantially depleted control. These were transport scenarios on a spatial proxy for inner cells, with no concentration measurements from e1. The next embryo remained unopened. [Resource-delivery comparison and verification](../archive/study-reviews/2026-12-04-cavity-resource-delivery/assessment.md)

**4 December 2026.** In the previously exposed September e1 embryo, the outer cortex above the cavity moved 0.46 µm inward from hour 3 to hour 4. Its opposite moved 2.86 µm outward and the median of 96 matched regions moved 1.49 µm outward. Only six regions moved farther inward. The contrast arose during the second half-hour. The above-minus-opposite difference exceeded the 2 µm imaging scale, while the above-minus-median difference was 1.95 µm. The next embryo remained unopened. [Regional measurements, figure and checks](../archive/study-reviews/2026-12-04-regional-cortex-motion/assessment.md)

**4 December 2026.** In September e1, the gap measured directly between the cavity and the local outer cortex was 9.21, 9.74 and 9.27 µm at hours 3, 3.5 and 4. The fixed hour-3 region widened by 0.13 µm over the hour. In normalized coordinates, cortex motion accounted for 5.59 of the 6.98 percentage points of inward cavity-edge displacement. The original percentile edge gave 0.99 µm of apparent physical widening. No qualifying measurement resolved a 2 µm widening. The faintest cortical threshold reached the image boundary at hour 4 and was excluded. The next embryo remained unopened. [Local cortex measurements, sections and checks](../archive/study-reviews/2026-12-04-local-cavity-cortex/assessment.md)

**4 December 2026.** The outer edge of the same September e1 cavity moved inward by 6.98% of the embryo radius between hours 3 and 4. Adding this to the 10.95% growth estimate predicted 17.93% inward versus 17.43% observed. The remaining overshoot was 0.51%. Matching the spherical growth rule to the measured 99th-percentile edge instead left 0.79% additional inward displacement. One embryo contributed, and the next embryo remained unopened. [Moving-edge assessment and checks](../archive/study-reviews/2026-12-04-moving-cavity-edge/assessment.md)

**4 December 2026.** In three complete stacks from September e1, the same enclosed cavity moved inward by 0.174 embryo radii from hour 3 to hour 4. Growth at a fixed relative outer tip predicted 0.110. The excess remained positive and below the registered 0.10-radius margin for every starting footprint from 1.50 to 2.40 µm, all tested lens shapes and all three segmentation thresholds. The half-hour sign was sensitive to segmentation. One previously exposed embryo contributed. The independent embryo stayed unopened. [Tracked images, size sensitivity and verification](../archive/study-reviews/2026-12-04-enclosed-cavity-growth/assessment.md)

**4 December 2026.** Reviewed the first 3D frame of all four September calibration embryos without detector overlays. No enclosed natural pocket met the single-reader outline criteria, so native recovery remains unmeasured. In an independently drawn control, the frozen detector recovered 7/8 planted pockets and 3/4 pairs. Across all 3,168 distinct starting configurations it recovered 44.9% of larger pockets, 29.6% of smaller pockets and 21.6% of pairs. The next embryo remains unopened. [First-frame assessment, example images and reader packet](../archive/study-reviews/2026-12-04-first-frame-outlines/assessment.md)

**4 December 2026.** Tested known pocket crossings and stable-order controls on time-ordered stacks from four September calibration embryos. No radius, axial thickness and spacing combination met the per-embryo tracking and timing criteria at one-minute or half-hour sampling (0/66 at each cadence). The best one-minute side-by-side configuration, 4 µm radius, 8 µm full thickness and 2 µm edge gap, recovered 2/12, 2/12, 10/12 and 12/12 known crossings. In unaltered one-minute frames, three overlapping search windows tracked the same pair without a verified crossover. No evaluation embryo was opened. [Assessment and size–spacing map](../archive/study-reviews/2026-12-04-paired-pocket-observation/assessment.md) · [Frozen observation rule](../archive/study-reviews/2026-12-04-paired-pocket-observation/frozen_observation_rule.json)

**4 December 2026.** Starting at the 303,823-element mesh that passed the 1 Pa flow test, halved the maximum width and depth spans twice under the four outer port-edge triangles. 4/4 signed wall reactions passed both refinements (largest changes 2.19% and 0.41%). Direct stress and wall reaction agreed within 5% on 4/4 finest patches (largest discrepancy 0.79%). The earlier joint-mesh force estimates still differ on the same surfaces. Physical closure remains untested. [Patch forces, methods and checks](../archive/study-reviews/2026-12-04-transverse-lip/assessment.md)

**4 December 2026.** On the saved t=16 slit under 1 Pa, 12/16 matched wall patches changed their signed normal reaction by less than 5% on both final axial, transverse and through-gap refinements. The outstanding patches lie on the roof and floor of the outer port edges at both ends. The worst changes over the two steps were 6.73% and 6.19%. On the final mesh the direct stress and weak reaction agreed within 5% on 4/16 patches. [Patch maps, force table and controls](../archive/study-reviews/2026-12-04-wall-traction/assessment.md)

**4 December 2026.** On the same saved t=16 slit with frozen walls and a 1 Pa head, refinement along the two pressure-drop regions changed flow by +8.40%, +5.06%, +3.96% and +2.56%. The last two met the strict 5% test. A broader 303,823-element refinement gave +4.935% and 1.2843 × 10⁻¹² µm³/s. All 48 interior sections agreed with the port flow to within 0.000005% on that mesh. Local pressure extrema remained sensitive, so the result qualifies an integrated flow comparison only. Moving-wall traction and closure remain open. [Assessment and figure](../archive/study-reviews/2026-12-04-axial-slit/assessment.md) · [Independent checks](../archive/study-reviews/2026-12-04-axial-slit/verification.json)

**4 December 2026.** Tested a divergence-conforming 3D Stokes solver on the saved t=16 junction and repeated unloading on two finer contact-line meshes. On identical halfway sections the worst flow discrepancy fell from 682.7% to 0.000817%. Refining the fluid alone changed the predicted port rate from 3e-13 to 1e-12 µm³/s and did not converge. In both freely refined wall runs, one wet sample remained at each end. The finest endpoint stayed connected but did not resolve a finite opening or establish closure. The new solver was used for stationary pressure probes. [Assessment and figure](../archive/study-reviews/2026-12-04-conservative-slit/assessment.md) · [Numerical checks](../archive/study-reviews/2026-12-04-conservative-slit/verification.json)

**3 December 2026.** Repeated unloading of the supported three-cell junction to 16 synthetic seconds with exact swept-volume accounting and nested refinement at both ends. All four chamber budgets passed (worst discrepancy 4.8e-11 µm³). Independently cut interior sections failed the cumulative-volume check on every mesh and the stationary pressure check from the 8 s probe. One wet sample remained at each end on every mesh. Refining from ×2 to ×3 reduced endpoint conductance 6.9-fold. Physical closure and late drainage remain unresolved. [Assessment and figure](../archive/study-reviews/2026-12-03-swept-neck/assessment.md) · [Numerical checks](../archive/study-reviews/2026-12-03-swept-neck/verification.json)

**3 December 2026.** Continued the supported three-cell junction after unloading with moving-wall contact and a stationary pressure probe. At 7.6 synthetic seconds the two refined meshes showed local contact with 1.41–1.42% of initial conductance. 3/3 short checks met the independent chamber budget. First contact at exactly 7.5 s differed by mesh. All four original runs retained a wet path and exterior seal through 16 s. None made a positive-area dry patch. Their longer water budgets failed, and the late aperture spanned only one transverse sample at each end. Simultaneous changes in width and height explain the summed early chamber discrepancy. Local axial flux still needs validation. [Assessment and figure](../archive/study-reviews/2026-12-03-local-contact/assessment.md) · [Matched short checks](../archive/study-reviews/2026-12-03-local-contact/near_comparison.json)

**3 December 2026.** Released the rim of a wet three-cell junction at second 2 and coupled finite chamber pressures and no-slip 3D flow directly to the moving walls. Pressure alone let the rim reach the exterior between 3.325 and 3.350 synthetic seconds with 3.333 µm³ still in the smaller chamber. Adding an elastic outer tissue kept at least 0.276 µm of dry margin and 1.657 µm³ in either chamber through unloading at second 7, without a hard rim stop. At 7.425 s the fine direct trace still had an open center and an intact seal. One inlet-edge vertex would overlap on its next step. The target of 7.5 s did not qualify across meshes. Equal-pressure neck opening drew water from both chambers. The axial model missed the unloading pressure by 12.1%. [Full assessment and figure](../archive/study-reviews/2026-12-03-pressure-wall/assessment.md) · [Checks and comparisons](../archive/study-reviews/2026-12-03-pressure-wall/verification.json)

**3 December 2026.** Tested mobile wall and rim vertices at a supported three-cell junction. The unconstrained rim crossed the exterior by 2.950 synthetic seconds and the donor became negative by 5.875 s. Halving the clock did not remove either failure. A separate rigid-stop diagnostic kept the donor above 2.286 µm³ and transferred 2.047 µm³ net versus 0.821 µm³ with pinned rims. Its thin-gap conductance exceeded a local Stokes reference by 19.5%. A public metadata screen did not establish an early two-pocket calibration movie with the required axial sampling and measured optics. Biological replays remain gated. [Assessment and figure](../archive/study-reviews/2026-12-03-mobile-rim/assessment.md) · [Imaging sources](../archive/study-reviews/2026-12-03-mobile-rim/imaging_screen.md)

**3 December 2026.** Tested whether we can measure the initial fluid pockets and simulate a known opening. On early stacks from four exposed September embryos, only 413/864 known-lens insertions met the joint radius and depth tolerances, even with lateral location and orientation supplied. In the supported three-cell test, a single mobile wall mode opened to 0.450 µm, reclosed 0.832 synthetic seconds after unloading, and gave a fine open-neck conductance within 0.243% of the analytic value. Blocked and zero-head controls transferred zero water. These checks qualify the constrained fixture. Starting sizes remain bounded, the free contact rim remains unqualified, and no embryo opening replay was launched. [Assessment, figure and replication files](../archive/study-reviews/2026-12-03-shape-readiness/assessment.md) · [Revised shape roadmap](blastocyst_shape_roadmap.md)

**3 December 2026.** Compared merger on contact with merger disabled in seven archived 64-cell tissues at slow exchange. With 1% starting water, new contacts occurred in 7/7 histories and the median ten-hour leading share rose from 0.35% to 18.59% with uniform pumping and from 1.70% to 20.10% with variable pumping. Neither arm reached sustained 80%. A 2.357 µm starting footprint gave dominance in 7/7 and 6/7, but every dominant group included modeled lobes extending beyond the fixed outer wall. The result supports hydraulic connectivity under that size assumption. It does not establish a contained blastocoel. All 56 matched comparisons passed their numerical checks. [Assessment and figure](../archive/study-reviews/2026-12-03-pocket-merger/assessment.md) · [Per-history results](../archive/study-reviews/2026-12-03-pocket-merger/tables.md)

**3 December 2026.** Tested whether unequal local water supply selects a cavity in seven archived 64-cell tissues. All 504 paired comparisons passed the numerical checks. No history reached sustained 80% dominance by four or ten hours under any tested condition. At the primary conductance, stronger pumping and random cell strengths made one of the three most strongly supplied contacts the ten-hour leader in every repeat (16/16 in each history). It held only 1.15–3.02% of the water. Contact transfer still accounted for up to 47% of a leader’s gain in the low-conductance panel. Outer-cell enrichment placed the leader outside the median contact radius in only 1/7 histories. Pocket merger remains untested. [Assessment and figure](../archive/study-reviews/2026-12-03-inflow-selection/assessment.md) · [All nine forecasts](../archive/study-reviews/2026-12-03-inflow-selection/tables.md)

**3 December 2026.** Transferred the movie-constrained conductance scenarios to seven archived 64-cell tissues. Total water rose 3.64–12.98-fold by the ten-hour readout, yet no history selected a pocket holding 80%. Marker-dependent tension changed the leading contact in all seven. At the primary conductance the qualified four-hour native/off exterior axis-ratio difference was −0.0010 to +0.0020. No primary native ten-hour finite-load shape qualified. [Tissue shape and matched identity controls](../archive/study-reviews/2026-12-03-tissue-shape-transfer/assessment.md)

**3 December 2026.** Tested the frozen e2 junction on five unused e4 stacks through minute 35. A still led after the predicted minute-4.23 crossover. On the later B track, the error in average growth rate was 0.195 pL/min for the junction, 0.186 for no change and 0.039 for continuing the early rate. Loss of A at the imaging boundary leaves the actual crossover and later paired rate unresolved. A separate, 52-stack Dumortier screen yielded no pair under the registered 3D enclosure rule. [Independent junction forecast](../archive/study-reviews/2026-12-03-junction-transfer/assessment.md)

**3 December 2026.** Replayed the same fitted e2 state at +30 with donor pressure and external water supply varied independently. Restoring the original drive left A gaining water on average. Holding A at an actual 50 Pa produced net drainage, but A refilled once B's pressure rose above 50 Pa. Raising B's supply from 0.325 to 0.432 pL/min brought its growth into the segmentation range in the fixed-pressure arm. A then lost only 0.020 pL/min against 0.108 measured. Independent public tracer and probe data support local fluid transport and a pressurized blastocoel. The e2 pressure difference and direction of flow between its pockets remain unmeasured. [Matched continuations and public evidence](../archive/study-reviews/2026-12-03-e2-pressure-supply/assessment.md)

**3 December 2026.** Connected the finite-donor junction model to neighboring pocket B in the November e2 movie. With peeling and no external supply, A shrank at 0.169 pL/min and B overtook it at +16.00 minutes. B grew at 0.169 pL/min against 0.482 measured. Supplying the observed pair gain and fitting B's stiffness to A's shrinkage reconstructed both +5 to +30 rates and put the crossover at +11.27. From +30 to +60, that same model refilled A at 0.132 pL/min while the movie showed continued loss at 0.108 pL/min. [Assessment and volume trajectories](../archive/study-reviews/2026-12-03-e2-junction-pair/assessment.md)

**3 December 2026.** Tested the frozen e2 two-pocket hydraulic fit on four previously unused minute-spaced readings in November embryo e4. Both pockets remained measurable. At the primary threshold the hydraulic forecast had 0.683 pL mean absolute error versus 0.353 for first-minute linear extrapolation. A was still larger at minute 5. The predicted 5.54-minute crossover was beyond the burst. A separate 12-stack screen of Dumortier embryo 180124_e8 found no eligible pair under its locked observation rule. [Independent forecast assessment](../archive/study-reviews/2026-12-03-independent-pocket-forecast/assessment.md)

**3 December 2026.** A pressure-loaded cell contact with finite donor water delivered 0.13 pL through fixed walls, 0.47 pL with bonded-film thickening and 4.75 pL with peeling in 25 minutes. The e2 donor lost 3.91 pL (3.12–4.54 across segmentations). A five-minute load plateau delivered 2.13 pL despite reaching the rim. The primary clocks and meshes passed, and six stationary Stokes spot checks reproduced the changing geometries’ total conductance to within 1.1%. Pressure, adhesion and outlet aperture remain unmeasured in the embryo. [Junction-opening assessment](../archive/study-reviews/2026-12-03-junction-opening/assessment.md)

**3 December 2026.** Restored the matched starting sizes at contacts 73–98 and 77–97 individually and together in the same 16 shuffled backgrounds of history 1303. Both together reproduced the original delay in 0/16 at either deadline. At 1× every double-restoration placement reached dominance by 33.6 (median 19.9 versus the area-ranked 71.6), and all passed by time 360 at 0.350× or less (area-ranked 0.550×). One of the two contacts led in 13/16 at time 36, but they never occupied the top two positions together. The single-contact arms missed time 36 in 1/16 and 2/16; neither recreated the long-window delay. [Paired assessment](../archive/study-reviews/2026-12-03-fixed-competitor-sizes/assessment.md) · [Threshold distributions](../archive/study-reviews/2026-12-03-fixed-competitor-sizes/competitor_thresholds.png)

**3 December 2026.** Shuffled the matched starting pocket volumes 16 times within each of seven fixed hydraulic networks. History 1303’s median required conductance was 0.700× by time 36 and 0.275× by time 360, with the same long-window median in every history. Thirteen of its 16 placements reached dominance by time 36 through 1×, and all 16 beat its area-ranked long-window threshold of 0.550×. The registered comparison with the six other networks gave 0.459 (95% interval 0.305–0.612) at 36 and 0.545 (0.403–0.686) at 360, where 0.5 indicates no directional tendency. All 112 placements and the independent boundary checks completed. [Assessment](../archive/study-reviews/2026-12-02-shuffled-pocket-sizes/assessment.md) · [Threshold distributions](../archive/study-reviews/2026-12-02-shuffled-pocket-sizes/shuffled_thresholds.png)

**2 December 2026.** Completed Stage 6 fresh dividing-zygote (`1 → 32 → 64`-cell) cavitation and three-objective `N/G/F` coupling feasibility cohort (`blastocyst-dividing-zygote-cavitation-v1`, `3` new histories `h1308–h1310`, `8` matched arms, CPU only, `35m 29s`, `202.6 MB` peak RSS, `256/256` checks passed, `24/24` fine trajectories independently verified, `56/56` blastocyst unit tests passing). Conductance-independent findings: outer tight-junction sealing (`S_TJ ≥ 0.65`, driven purely by outer-surface exposure) emerged at `t_seal = 7.0` in `3/3` histories and was required for retention (`unsealed_tj_ko` `final_f_cav = 0.0003` vs. `0.244–0.256` sealed); developmental milestones ordered `t_seal (7.0) < t_inflate (10.0–11.0; 13.0 reduced) < t_commit (15.0)` in `15/15` sealed cavity runs; unbroken `1 → 64` `AmountRegulatoryNetwork` dynamics (`0` added chemical noise, unchanged archived `h1301` constants) cleanly split `12–14` enclosed `ICM` cells (`0` intermediates across all three threshold bands, `100%` `32 → 64` resolved-mother daughter retention and sister concordance). In the new `slit_conductance_null` arm (`2.15 × 10⁻⁶ × assumed`), all `3/3` pre-run forecasts held (Brier `0.0375`): total water matched (`final_f_cav = 0.2560`), but `0/3` histories reached dominance (`162–173` distributed pockets, max share `1.05%–1.28%`), confirming that single-cavity dominance (`t_dominant = 7.5–8.0`) is conditional on the assumed conductance `G_CONDUIT_HYD = 120`. Conditional on that assumed conductance, all `15/15` 3D cavity trajectories maintained `0.0` outer-wall leakage (`lumen_wall_fraction ≤ 10⁻⁸`) across every epoch, and live `two_way_coupled` `N/G` wetting enriched `GATA6-high` (`PrE`) on the blastocoel roof (`63.5% ± 12.1%`) over both `hydraulics_only` (`42.3% ± 19.5%`, `3/3` histories, `d_z = 1.80`, `N = 5` for `80%` power) and `two_way_shuffled` (`45.8% ± 12.9%`, `3/3` histories, `d_z = 1.72`, `N = 5`), whereas `luminal_fgf_pool` damped pericellular `F` CV without changing `N/G` proportions (`N = 26` for bulk `G_high` share shift). [Stage 6 assessment](blastocyst_dividing_zygote_cavitation_assessment.md) · [Protocol](blastocyst_dividing_zygote_cavitation_protocol.md)

**2 December 2026.** Matched the starting pocket-volume distribution across seven fixed 64-cell networks while preserving each pocket’s contact-area rank. By model time 360, history 1303 first sustained 80% dominance at 0.550× conductance (native 0.425×), compared with 0.150–0.200× in the other six. It missed time 36 at all 37 settings. At original conductance, two pockets in 1303 still held 50.8% and 48.2% at time 36, and dominance moved from time 49.0 to 71.6. Three long-window BDF comparisons needed tighter tolerances. LSODA confirmed the threshold boundaries. [Matched-size assessment](../archive/study-reviews/2026-12-02-matched-pocket-sizes/assessment.md) · [Thresholds and timing figure](../archive/study-reviews/2026-12-02-matched-pocket-sizes/paired_thresholds.png)

**2 December 2026.** Tested 37 conductances from 0.100× to 1.000× in each of the seven archived 64-cell tissues. By model time 36, the lowest passing conductance for sustained 80% cavity dominance ranged from 0.400× to 0.525× in six histories. History 1303 missed at every setting. By time 360, six histories passed at 0.175× or 0.200× and 1303 first passed at 0.425×. Both BDF tolerances agreed on all 518 outcomes, and LSODA confirmed all 27 boundary checks. [Per-history thresholds and onsets](../archive/study-reviews/2026-12-02-intermediate-conductance/assessment.md) · [Full conductance grid](../archive/study-reviews/2026-12-02-intermediate-conductance/dominance_grid.png)

**2 December 2026.** The conductance ladder was independently replayed on the seven archived 64-cell tissues. With the area-dependent radius seed, 6/7 histories reached sustained 80% cavity dominance by time 36 at original conductance and 7/7 by time 360. At 0.1× and every lower tested conductance, 0/7 reached dominance at either horizon. At the two rigid-slit settings the largest pocket retained only 0.300–0.315% at time 360. All 98 seeded replays reproduced the registered dominance timing. In the supplementary equal-start control, fine BDF produced a dominant pocket in 1301 at the original conductance while coarse BDF and LSODA preserved equal shares. [Conductance ladder and uniform control](../archive/study-reviews/2026-12-02-conductance-ladder/assessment.md) · [Seven-history figure](../archive/study-reviews/2026-12-02-conductance-ladder/conductance_ladder.png)

**2 December 2026.** All 31 ten-second stacks from the final e2 burst contained the same two traceable pockets at three segmentation thresholds. At the primary threshold A went from gaining 0.053 pL/min in the first half to losing 0.226 in the second. B’s growth rose from 0.490 to 0.683 pL/min. Under the assumed water supply to A, inferred A-to-B transfer increased between halves at every threshold. The inferred external supply to B fell at two thresholds and rose at the third. Constant reductions fitted to the two endpoints missed A’s temporary expansion and gave no improvement over straight-line interpolation on joint error. One burst from one embryo was assessed. [Final e2 burst assessment](blastocyst_e2_final_burst_assessment.md) · [Numerical audit](../archive/study-reviews/2026-12-02-e2-final-burst/audit.json)

**2 December 2026.** In November e2, A lost 0.157 pL/min as B gained 0.482 pL/min during the crossover interval. A fitted narrowing A–B path (25.25× initial nominal conductance), enhanced B water supply and lower B tension reproduced the sampled volumes, four long-interval rates and a crossover at +16.52 min. Uniform material properties preserved the original rank at all direct path strengths. Two further stacks tested the frozen fit. Both changes matched over +30–35 min, while A drained and B grew more slowly than predicted over +60–65 min. [Drainage rates, fitted model and frozen image check](blastocyst_e2_drainage_assessment.md)

**2 December 2026.** Tracked e1 and e4 across 32 corrected November stacks and simulated the e2 pocket competition. The late same-pocket shifts were −0.027 and −0.365 visible-tissue radii versus −0.043 and −0.378 predicted from growth. The full tracks were interrupted by bottom-plane contact in e1 and loss of the original measurable leader in e4. At nominal conductance, 16× local pumping made the smaller e2 pocket overtake at +14.55 min but drove its one-hour volume to 116.21 pL versus 32.24 observed. None of 216 hydraulic scenarios reproduced both volume trajectories. [Assessment](blastocyst_same_pocket_hydraulics_assessment.md)

**2 December 2026.** In the November e2 mouse embryo, two visible fluid pockets exchanged volume rank. At 08:35 the earlier leader measured 10.40 pL and the other pocket 2.73 pL. At 09:05 they measured 6.10 and 16.05 pL, respectively. Across those same frames the largest-pocket centroid appeared to move 0.147 visible-tissue radii inward while the original leader moved 0.053 radii outward. Two extra stacks narrowed the exchange to 08:40–09:05 at all three thresholds. The second pocket gained 29.51 pL over an hour, nearly four times the original leader's net loss. A separate five-minute burst shows why the onset track has a gap. The dark cavity region connects to the image exterior in all three sampled stacks. [Pocket tracking and image overlays](blastocyst_e2_pocket_tracking_assessment.md)

**2 December 2026.** Conditional on measured cavity growth, a sphere expanding inward from a fixed outer tip estimated the centroid better than a fixed center in all four ≥15 pL visible-tissue trajectories. The directly measured outer edge stayed within 0.10 radii of its initial radial position in three. In November e2 it moved inward by 0.169 radii. One fully imaged early control agreed before its 9.31 pL peak. The additional Mashiko field has 493 times but only a 16 µm transmitted-light slab, leaving whole-embryo movement unresolved. [Cavity expansion and field coverage](blastocyst_cavity_expansion_assessment.md)

**2 December 2026.** In an independent 46-hour mouse embryo movie, the blastocoel shifted inward relative to the visible tissue at all three registered segmentation thresholds. Primary eccentricity fell from 0.544 to 0.127, below the predicted peak interval of 0.15–0.55. All 34 stacks reached the right-hand image boundary, leaving 0/1 whole-embryo trajectories evaluable. The final frame contained a visible cavity that the segmentation missed. [Full-depth movie assessment](blastocyst_full_depth_mouse_assessment.md)

**2 December 2026.** In a controlled clipping test using the e1, e2 and e4 November acquisition schedules, no stationary cavity met the inward-migration rule (20/27 evaluable), and all 27 moving controls did. The greatest apparent inward shift for a stationary cavity was 0.026 radii. On one fully imaged September embryo the three cropping schedules preserved the direction of its early 0.174-radius shift. A finer microscope-origin sensitivity achieved area matches on all three schedules. [Clipping assessment](blastocyst_clipping_assessment.md)

**2 December 2026.** Executed the two-phase Stage 5 frozen-parameter blastocyst prediction and held-out validation (`lock` prior to downloading evaluation files, SHA-256 `18584dd7...`, `337/337` numerical/conservation checks at `308.6 MB` peak RSS; `score` at `204.1 MB` peak RSS). Constrained the `mMyh9` cortical-tension multiplier independently from `Fig S6/Tension.xlsx` (`(-)/(+)` blebbistatin ratio `0.375`, `95%` CI `[0.260, 0.517]`), locking primary `α_γ = 0.55` (`sensitivity {0.38, 0.55, 0.70}`) with all Stage 4a hydraulic parameters untouched. On unilateral `50:50` clonal `mMyh9 / WT` chimeras (`histories 1301–1307`), the locked model predicted `92.86%` altered-half steering (`[82.14%, 92.86%]` across `α_γ`; `100%` `mMyh9–mMyh9` winning contacts) vs. `50.00%` side-blind `WT / WT` geometry; unblinding retrospective `mMyh9Chimeras.xlsx` (`n = 28` `mMyh9/mG`, `n = 25` `mTmG/mG` sham) gave `28/28` (`100.0%`, Wilson CI `[87.9%, 100.0%]`) on clone-size-normalized cavity-pole (`Mural TE` vs. `Polar TE + ICM`) dipole and `83.9%` midpoint / `88.0%` untied (`[70.0%, 95.8%]`) on raw unadjusted `Mural TE` majority (`mTmG/mG` sham: `58.0%` midpoint, `52.0%` strict), passing both predeclared chimera gates (`3.8×–7.0×` smaller error than geometry). In `MOESM21_ESM.xlsx` ([Schliffka et al., 2024](https://doi.org/10.1038/s41556-024-01501-z)), `FS5` confirmed `83.9%` suppression of active inverse-bleb pumping under `500 µM` and `1 mM` Ouabain (`9/13 → 1/9`) without continuous pL volume columns, and `FS7B` recorded microscopic host–graft bleb polarity rather than macroscopic 8-cell graft blastocoel hemispheres (our locked 8-cell `WT`-on-`mMyh9` simulation selected `mMyh9` host contacts in `100%` of runs via a local proximal drainage halo around the stiff `WT` patch). On the `64` previously unopened November `S-BIAD1193` stacks (`201123_e1, e2, e4, e5`) at `τ = 1.8`, all-burst onset passed in `4/4` embryos (`0.666–0.753`) and apparent inward shift relative to the visible cortex passed in `3/3` qualifying embryos (`−0.292, −0.381` and `−0.369` deposited / `−0.386` position-corrected), whereas enforcing full-embryo `z`-coverage upfront left `1/64` bursts (pre-cavitation) and `0/4` evaluable whole-embryo migration trajectories; pooled burst-level `≥ 80%` dominance missed the locked `90%` floor by one burst (`20/23 = 86.96%`; `97.66%` mean share, `100%` endpoint dominance) as `201123_e2` (`72.5% → 91.9%`) and `201123_e4` (`75.8% → 100%`) captured transient two-cavity coarsening intermediates. [Stage 5 assessment](blastocyst_stage5_prediction_assessment.md) · [Protocol](blastocyst_stage5_prediction_protocol.md) · [November continuity and coverage assessment](blastocyst_november_continuity_assessment.md)

**2 December 2026.** Two November bursts deposited under e4 match e5 by acquisition position, cadence and 3D fluorescence continuity. Both image comparisons recovered 24/24 uncontested assignments. Correcting the two labels preserves the all-burst inward-shift result in e1, e2 and e4. The full-imaging criterion retains one of 64 bursts, before a detectable cavity, leaving 0/4 embryos evaluable for whole-embryo migration. [November continuity and coverage assessment](blastocyst_november_continuity_assessment.md)

**1 December 2026.** Coupled 65-compartment moving-seed 3D blastocoel inflation (`64` blastomeres + `1` Stage 4a-seeded fluid cavity expanding from `2%` to `25%` of blastocyst volume, plus `0%` static and `12.5%` reduced-inflation controls) to conservative `AmountRegulatoryNetwork` (`N, G, F`) dynamics inside the independently defined `10–14`-cell `ICM` across all seven archived endpoints (`histories 1301–1307`, `0.0%` initial marker bias, `t ∈ [0, 36]`, `275 MB` peak RSS via cell-by-cell `.npz` streaming; November `S-BIAD1193` embryos unopened). Every `ICM` split cleanly without a cavity (`mean 5.14 N_high / 6.71 G_high`, `0` intermediates across all three threshold bands, `7/7` persistent commitments at `mean t_commit = 13.14`), and inflating an apically insulating cavity (`12.5%` or `25%`) preserved `N/G` proportions (`5.29 / 6.57` and `5.43 / 6.29`) while cleaving `48–61` contacts and migrating inward (`eccentricity 0.487 → 0.273` one-way, `0.235` two-way). Under the strict outer-envelope containment gate (`lumen_wall_fraction ≤ 10⁻⁸` at all six epochs), `4/7` buried-seed histories (`h1302, h1304, h1305, h1306`, `75/75` checks each; plus `h1301` in `5/6` cavity arms) stayed `100%` enclosed (`0.0` wall contact), whereas rim-exposed `TE–TE` seeds in `h1303` and `h1307` touched `1.26–2.37%` of the outer wall at early epochs (`532/565` total checks passed; `100%` of numerical, conservation, and `Radau`/`BDF` commitment checks passed, `33` containment failures). Live two-way `N/G` wetting and homotypic adhesion enriched `G_high` (`PrE`) on the blastocoel roof (`70.7% ± 10.1%` on contained-4; `67.8% ± 8.4%` across all-7), beating one-way insulating inflation (`62.0%` / `54.2%`) and cyclic-derangement shuffled mechanics (`57.4%` / `56.6%`) in `4/4` contained and `7/7` total histories, whereas symmetric passive `F` exchange with an unseeded swelling lumen (`θ_lum = 0` or `0.5`) inverted sorting (`32.5%` and `25.8%` on contained-4; `32.5%` and `24.8%` on all-7). [Assessment](blastocyst_moving_lumen_icm_assessment.md) · [Protocol](blastocyst_moving_lumen_icm_protocol.md)

**1 December 2026.** Reconstructed volume-matched 64-cell Laguerre/power contact foams across all seven archived endpoints (`histories 1301–1307`, plus `1307` `plus`/`minus`), resolving 10–14 enclosed inner cells, 166–191 strictly buried contacts, and 715–744 Plateau-border segments per embryo (`r = 0.730–0.817` against archived chemical conductances) and passing all 588 Stage 2 six-pocket patch checks. Across the full ~330-contact 3D embryo networks with outer tight junctions sealed and passive three-cell Plateau-border conduits open, 6/7 histories coarsened `±1%` contact-area-seeded pockets into one dominant off-center cavity (`98.98–98.99%` share, eccentricity `0.220–0.715 R_env` vs. exterior axis excess `0.091–0.185`). Unsealed outer rims drained 99% of lumen water (`0` open pockets), while pinching off three-cell junctions when two-cell faces drained stranded 16–20 isolated pockets (`8.15–11.58%` max share). In `history 1307` (`zero`, `plus`, `minus`), `N/G`-modulated cortical tension spontaneously broke symmetry from `0%`-bias equal volumes and overrode the `+1%` geometric winner (`[98, 113]` → `[83, 84]`), shifting the 3D cavity centroid by `1.35–1.40 R_env` toward the softer `G`-enriched contact. All 241 whole-embryo and topology checks passed. [Assessment](blastocyst_power_network_assessment.md) · [Protocol](blastocyst_power_network_protocol.md)

**1 December 2026.** Screened all four September development movies in BioStudies `S-BIAD1193` (`200907_e4`, `200909_e1`, `200909_e2`, `200909_e3`; 62 raw OME-TIFF stacks total, keeping all four November `201123_*` embryos unopened). `200909_e1` stayed clear of both `z = 0` and `z = 40` across its first 10 bursts (`0.0–4.5 h`) and resolved an enclosed 3D blastocoel across all three thresholds (`1.5, 1.8, 2.1`) from `3.0–7.5 h` (`2,188 → 63,259 µm³` at `τ = 1.8`), migrating from peripheral eccentricity `0.769` at onset to `0.292` at peak inflation. `200909_e2` resolved 11 enclosed bursts (`2.5–7.5 h`, `1,089 → 36,940 µm³`, onset eccentricity `0.746`) including a `6.5 h` contraction and `7.0–7.5 h` re-inflation. `200909_e3` remained pre-cavitation until a `318 µm³` candidate at `6.5 h`. Global dark-core thresholds never resolved `≥ 2` enclosed pockets `≥ 250 µm³` simultaneously on `2 µm`-spaced, `30 min` stacks. All 190 checks passed. [Assessment](blastocyst_september_screen_assessment.md) · [Protocol](blastocyst_september_screen_protocol.md)

**1 December 2026.** Scaled branch lubrication mobility to physically bounded water-to-cortex fluidity (`Λ ∈ {1, 10³, 10⁴, 3 × 10⁴}`) and added transmembrane solute pumping and residual cleft films in the three-cell shared-wall prism over `t ∈ [0, 36]`. At `Λ = 3 × 10⁴`, the compliant exterior (`1.08`) drove a `±1%` initial imbalance to `84.94%` single-pocket share (`82.30%` without residual film), crossing sustained `≥ 80%` dominance at `t = 32.5` (`33.0` without film), whereas closed hard-port drainage stranded `18.3%` in each loser (`63.43%` winner; `77.82%` with film). Every stiffer-exterior (`0.62`) and fixed-rim preparation equalized to `33.33–33.34%`. All 548 checks passed across `Radau`, `BDF` and `48 × 32` closed 3D cell meshes. [Assessment](blastocyst_pumped_shared_cells_assessment.md) · [Protocol](blastocyst_pumped_shared_cells_protocol.md)

**30 November 2026.** Screened Dumortier et al. microlumen drainage against passive slit flow. Figure 1B gives about −0.15 µm²/min for a shrinking multicellular pocket and +2.10 µm²/min for the blastocoel over the same 60 minutes. They are area traces without a confirmed hydraulic pair. Measured growth on a separate archived five-minute series and checked neighboring sections. The journal did not serve the five-second Movie 6. The literature gap range provides plausible passive capacity under some pressure and depth assumptions. The event-specific transfer remains unresolved. [Assessment](dumortier_drainage_assessment.md)

**30 November 2026.** Tested hydraulic competition in a three-cell prism with shared deformable walls. A compliant exterior let the initial volume contrast grow 1.99-fold over 20,000 model units. The same contrast fell to 0.77 of its starting value with the stiffer exterior. The compliant largest pocket gained only 0.336 percentage points, with all three paths still open. The equal, blocked and cyclic controls passed, along with 121 registered checks. [Assessment](blastocyst_shared_cells_assessment.md) · [Protocol](blastocyst_shared_cells_protocol.md)

**30 November 2026.** Coupled fluid exchange and wall motion in a sealed assembly of three model doublets. At initially open contacts, fixed rims nearly erased a 1% volume bias. Mobile rims amplified it over longer times. A left-favoring bias led to right-passage closure with 52.92% in the left pocket by time 20,000. Reversing the bias led to 73.94% in the middle when the left pocket hit the registered small-volume stop. A constricted mobile passage reopened by time 0.177. All 152 numerical checks passed. [Assessment](blastocyst_coupled_pockets_assessment.md) · [Protocol](blastocyst_coupled_pockets_protocol.md)

**30 November 2026.** Tested pressure loading and release on a moving spherical-cap doublet. The low pulse formed a lens short of the outlet. Both strong pulses opened a gap of about 0.032 and closed before full release. Extending the pulse increased transfer 4.46-fold at nearly the same peak gap. Even holding the load through t = 36 supplied about 0.008% of the integrated conductance required for one surviving pocket to hold 80% of the retained water. All 61 checks passed. [Assessment](blastocyst_pressurized_doublet_assessment.md) · [Protocol](blastocyst_pressurized_doublet_protocol.md)

**30 November 2026.** Resolved flow between the two surviving pockets of the vented six-pocket preparation with a three-dimensional Stokes solver. A narrow residual slit restored flow toward the larger pocket in both saved states, increasing its retained share by 0.00253 / 0.00255 percentage points over 12 model units with the bath sealed. The plug carried zero flow. Resealing the vent stopped exterior loss while internal transfer continued. The narrow duct passed the analytical check after refining to eight cells across its height. [Assessment](blastocyst_residual_channel_assessment.md) · [Protocol](blastocyst_residual_channel_protocol.md)

**30 November 2026.** In a sealed six-pocket contact network, one pocket held 99.17% of the water and reversing the initial radius bias exchanged the winner. Opening one vent lost 1.81–2.19% of the initial water and left two pockets isolated once their last connecting channel closed. Blocking exchange eliminated gain at every surviving site. All 86 numerical checks passed. None of seven archived 64-cell endpoints supplied a consistently buried contact across the registered thresholds and bath-connectivity rules. [Assessment](blastocyst_contact_network_assessment.md) · [Protocol](blastocyst_contact_network_protocol.md)

**30 November 2026.** The first blastocyst CPU panel passed 47/47 hydraulic checks. With a 1% initial radius difference, pressure-driven transfer reduced the smaller pocket to half its original volume at the independently predicted time of 3.45779844. The worked public movie spans 16 half-hour observations of one mouse embryo. Five central-section cavity areas were traceable. At 3.5 h the enclosed cavity core measured 24.5–28.8 pL across three segmentation cutoffs. The first z-plane cut the tissue at all 16 times, limiting whole-embryo shape scoring. Four November embryos remain reserved. [Assessment](blastocyst_first_tests_assessment.md) · [Protocol](blastocyst_first_tests_protocol.md)

**30 November 2026.** All five tension-belt trajectories finished at t = 30. The two imposed belts increased axial RMS length by 0.1870% and 0.2202% from entry at t = 28.5. Their leads over the strongest matched controls were 0.0506 and 0.0916 percentage points, below the registered 0.10-point margin. At the first release sample, their leads over native were −0.00065 and +0.00596 points. At t = 30 the differences from the strongest controls were −0.00036 and +0.00297 points. Cell-center spread changed little relative to native during forcing. Coordinating existing scalar cortical tensions produced a small, reversible tissue response in this one 64-cell history. All 205 observations passed numerical screens and the directional scores were independently reconstructed from the saved covariances. [Completed comparison](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-tension-belt-v1/comparison.json) · [Protocol](zygote_tension_belt_protocol.md)

**30 November 2026.** Registered and launched a tension-belt challenge on the audited 64-cell zero-cue endpoint of history 1307. The five arms share the same entry phase fields and adhesion matrix. Two perpendicular equatorial belts redistribute existing scalar tensions among exposed cells. Native, exposure-matched shuffled and uniform maps supply the controls. Both belts raise equatorial relative to polar tension by 43.2% of the native mean, while each exposed-shell-weighted mean differs from native by less than 0.015%. Forcing ends at t = 28.5 and all arms then return to the native map through t = 30. The comparison scores actual length along each imposed axis separately from narrowing across it. [Protocol](zygote_tension_belt_protocol.md) · [Registered assignments](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-tension-belt-v1/assignments.json) · [Run status](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-tension-belt-v1/status.json)

**30 November 2026.** Registered the zygote-to-tissue pilot in fresh history 1307. The initial GPU run passed first cleavage at t = 2.994375. A separate feedback-on smoke test exposed a restriction to unmodulated adhesion in the compact workspace, so the first launch was stopped ahead of the feedback branches. The revised tiled workspace matched the dense force outputs in six 2-, 32- and 64-cell fixtures, with and without active rings. The modulated update also advanced the actual two-cell pilot checkpoint. Restarted from the zygote on the GTX 1080 Ti and queued the independent chemistry and paired shape audit. The experiment follows zero and reflected weak cues in matched feedback-on and feedback-off tissues through 64 cells and t = 27. [Protocol](zygote_to_tissue_protocol.md) · [First launch](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-to-tissue-v1/registration.json) · [Live status](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-to-tissue-v2/status.json)

**30 November 2026.** Completed the three feedback-off shape replays from t = 21.0 to t = 23.85. All 117 samples matched the archived addresses, volumes, conductances and chemistry. Across nine matched endpoint branches, gain 0.25 lowered the median N-high cell axis ratio by 0.0153–0.0192 and raised the median G-high ratio by 0.0362–0.0467. The tissue ratio rose by only 0.00005–0.00153 and its long axis rotated by less than 0.52°. Local changes at shared interfaces can alter cell shape and contacts with little change in the combined occupied region. The intermediate feedback-on shapes remain unavailable. [Paired shape and tension feedback assessment](fresh_division_tension_feedback_assessment.md)

**30 November 2026.** Completed all four live 3D removals through t = 31.5 with 60 cells per branch. Both chemistry steps agreed. The same two intermediate mothers in history 1305 replenished the depleted profile in the live and recorded-geometry runs, bringing the target shares within 0.90 percentage points of the undepleted sham. Histories 1304 and 1306 had no recruitment in either removal. Live geometry added endpoint contacts in three cases without changing the recruitment calls. [Live-removal assessment](fresh_live_ablation_assessment.md)

**29 November 2026.** Registered feedback-off shape replays for histories 1301–1303 from t = 21.0 through t = 23.85 on the original GPUs. All three starting checkpoints matched the archived control volumes, conductances and chemistry. The queue gives the live-removal branches priority. The replay will save tissue shape every 0.075 time units and compare same-address cell shape at the endpoint. [Replay protocol](fresh_division_control_shape_replay_protocol.md) · [Run status](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-division-control-shape-replay-v1/status.json)

**29 November 2026.** Finalized the matched-schedule holdout in histories 1304–1306. Separatrix proximity ranked 27/31 pairs correctly within depletions and 266/285 pooled, ahead of all three locked primary scores. All five recruits came from 1305 and had $|d|\leq0.110$. The eight candidates in 1304 and 1306 whose sham lacked the target profile in at least one daughter had $|d|\geq0.281$, and none recruited. Both chemistry steps agreed. [Holdout assessment](fresh_depletion_matched_schedule_assessment.md)

**29 November 2026.** Completed the two-step CPU chemistry audit for all nine NANOG-dependent tension branches. Every endpoint label matched its control by address (576/576), both founders contained both profiles at the endpoint, and both daughters retained their maternal profile in all 157 resolved feedback families. Contact-conductance matrices changed by 5.3–9.4%. N-high to G-high contact share increased in eight branches, giving no evidence of endpoint sorting. Recovered tissue axis ratios were 1.071–1.082 at the feedback endpoints. The feedback-off phase-field checkpoints available that day stopped at t = 21.0. The 30 November replay supplies the matched endpoint shapes. [Final feedback assessment](fresh_division_tension_feedback_assessment.md)

**29 November 2026.** Registered four matched live-removal cases. Began reconstructing the intervention states for histories 1305 and 1304 and queued the 1306 reconstruction. The GPU preflight on a saved 32-cell tissue verified excision, conservative surviving dynamics, and exact checkpoint restoration. The scoring replay reproduced the archived 1305 G-high recorded-geometry response at both chemistry steps. The first actual live removal must finish and pass its two-step comparison before the remaining removal cases run. [Pilot protocol](fresh_live_ablation_protocol.md) · [Run registration](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-live-ablation-v1/registration.json)

**29 November 2026.** Registered separatrix proximity `-abs(d)` as a separate secondary analysis of the 1304–1306 holdout before candidate forecasts and depletion outcomes were available. The scorer will use the primary birth-through-t = 31.5 outcome and compare all four scores on the shared candidate set. The primary registration and pinned code were verified unchanged. [Secondary registration](fresh_depletion_proximity_secondary_protocol.md)

**29 November 2026.** Registered a new depletion holdout in fresh zygote histories 1304–1306 with the original division schedule through t = 31.5. The coordinator queues geometry until a GPU is idle and then runs the frozen three-score comparison at both chemistry steps. The original history 1301 replay reproduced every selection-frame and endpoint label in preflight. [Protocol](fresh_depletion_matched_schedule_protocol.md) · [Run status](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-depletion-matched-schedule-v1/status.json)

**29 November 2026.** Froze saddle-distance scores before two-cell depletion in held-out 3e-5 cue replays of histories 1202 and 1203. None of the 49 candidates across seven eligible depletions met the G-high or N-high retention criterion from birth, so the primary ranking was unevaluable. Four mothers replenished after birth. In that exploratory endpoint ranking, early ligand change gave 22/29 correct within-depletion comparisons and starting marker balance and saddle distance each gave 14/29. Both chemistry steps agreed. [Assessment](fresh_depletion_saddle_holdout_assessment.md)

**29 November 2026.** At the interim snapshot, all 192 endpoint labels matched across the first three completed tension-feedback branches, and all 60 resolved families retained the maternal profile in both daughters. The final nine-branch audit supersedes these interim counts. [Final feedback assessment](fresh_division_tension_feedback_assessment.md)

**29 November 2026.** In intact 3e-5 cue replays, two-cell depletions recruited four intermediate mothers in 21 eligible conditions. Early ligand change ranked responders ahead of comparable nonresponders in 9/16 within-depletion pairs among mothers whose sham daughters lacked the target profile. Starting NANOG/GATA6 balance ranked all 16 pairs correctly in that group. Every response replaced two daughters and brought the depleted profile's share closer to sham than deletion alone. Both chemistry steps agreed. [Assessment](fresh_intact_depletion_assessment.md)

**29 November 2026.** Replayed intact exchange from first cleavage at three intermediate NANOG cue doses in both directions. Both founders formed N-high and G-high profiles and stayed mixed through the 32→64 division wave in 6/6 conditions at 2e-5, 6/6 at 3e-5, and 3/6 at 4e-5. Where 4e-5 failed, the founder that lost NANOG stayed entirely G-high. Both chemistry steps and the archived controls agreed. [Assessment](fresh_intact_intermediate_cue_assessment.md)

**29 November 2026.** Reset NANOG or GATA6 to the one-cell value at each mother's earliest confirmed ligand handoff. Either reset eliminated G-high at birth in all three families. No NANOG-reset daughter ended G-high. Four of six GATA6-reset daughters entered G-high after birth and retained it through t = 31.5. No-reset, double-reset and timestep controls agreed. [Assessment](fresh_lineage_ligand_prefix_reset_assessment.md)

**29 November 2026.** Shortened the early two-cell ligand rise in the same three responsive families. The earliest durations that gave two G-high daughters at birth and through t = 31.5 at both chemistry steps were 0.4200 for `11101`, 0.5300 for `10010`, and 0.2050 for `01011`. These used 21.9%, 38.3%, and 10.1% of the full early excess exposure. All three families could reach G-high by the endpoint at the immediately preceding cutoff, although the daughters were intermediate at birth at the coarser step. [Assessment](fresh_lineage_ligand_prefix_assessment.md)

**29 November 2026.** Split the two-cell depletion ligand trajectory at the maternal crossover. The early rise alone and the full trajectory produced G-high in all six daughters from birth through t = 31.5. The later decline alone produced six N-high daughters throughout. The early-only replay returned to the one-cell signal 2.84–5.65 time units before birth. Both chemistry steps agreed. [Assessment](fresh_lineage_depletion_ligand_segments_assessment.md)

**29 November 2026.** Replayed the sensed ligand from one G-high removal in each of the three mothers recruited only by a two-cell removal, and in both daughters. The replay eliminated G-high recruitment in all three families. All six daughters finished N-high, matching their one-cell controls. The two-cell signal briefly rose above the one-cell signal in the mothers and was lower in every daughter. Both chemistry steps and all self-replay controls agreed. [Assessment](fresh_lineage_depletion_ligand_assessment.md)

**29 November 2026.** Compared matched one- and two-cell depletions in 20 eligible lineage-by-profile conditions. Intermediate-mother recruitment increased from 1/11 to 4/11 for G-high loss and stayed at 2/9 for N-high loss. Doubling the dose brought the endpoint share closer to the sham in 4/20 conditions and increased the mean discrepancy from 3.33 to 5.98 percentage points. Both chemistry steps agreed. [Assessment](fresh_lineage_double_depletion_assessment.md)

**29 November 2026.** Removed one N-high or one G-high cell while intermediate cells remained in 11 matched first-cleavage lineage contexts. Three interventions recruited an intermediate mother whose daughters restored the missing headcount. Only one intervention moved the depleted profile's share closer to the matched sham fraction. [Assessment](fresh_lineage_compensation_assessment.md)

**29 November 2026.** Added the isolated GATA6 gap to the two failed NANOG-gap starts while preserving intact marker means and ligand. Both cases formed and maintained mixed lineages through division. Lineage 1 ended with 4 N-high cells in history 1302 and 2 in 1303, compared with zero in the matched NANOG-only controls. [Assessment](fresh_lineage_gata6_gap_addback_assessment.md)

**29 November 2026.** Gave intact embryos the isolated two-cell NANOG gap at t = 3.99375 while preserving intact mean NANOG, GATA6 and ligand. Both lineages stayed mixed through division in four of six conditions. For the cue favoring lineage 0 in histories 1302 and 1303, lineage 1 remained entirely G-high. Both chemistry steps agreed. [Assessment](fresh_lineage_nanog_gap_assessment.md)

**29 November 2026.** Reset one species at a time to its intact two-cell value at the earliest common reconnection, t = 3.99375. Resetting NANOG eliminated the mixture in all six conditions, resetting GATA6 eliminated it in three, and resetting ligand preserved it in all six. Brief isolation reduced the intercellular NANOG gap to 24–37% of the intact gap. [Assessment](fresh_lineage_early_reset_assessment.md)

**29 November 2026.** Scanned earlier reconnection times for the two first-cleavage lineages. The earliest common passing time was t = 3.99375, while every tissue still had two cells. All six history-by-cue conditions later formed both profiles in both lineages and stayed mixed through t = 31.5. One sample earlier, lineage 1 in history 1303 remained entirely G-high under the cue favoring lineage 0. [Assessment](fresh_lineage_reconnection_timing_assessment.md)

**29 November 2026.** Restored cross-lineage exchange at t = 24 after both isolated lineages had formed mixed profiles. The mixture persisted at every assessed step through the 32-to-64 division wave in all three histories and both cue directions. Every endpoint label matched the continuously blocked control, and both daughters of all 188 resolved t = 24 mothers carried the maternal profile at birth and at t = 31.5. [Assessment](fresh_lineage_reconnection_assessment.md)

**29 November 2026.** Blocked ligand exchange between the first-cleavage lineages from the first division in histories 1301–1303. With both strong cue directions, each lineage produced both marker profiles by t = 24 and retained the mixture at t = 31.5. The intact controls stayed pure by founder and the exchange-off controls stayed intermediate. Cue reversal gave identical lineage-blocked maps. [Assessment](fresh_lineage_isolation_assessment.md)

**29 November 2026.** Reset NANOG or GATA6 separately at t = 21.39375 in the eight mothers that were intermediate when native signaling resumed. With native ligand, resetting NANOG eliminated inheritance of the neighbor-selected profile in all eight families. Resetting GATA6 preserved it in four, including all three G-high outcomes and one of five N-high outcomes. Controls and both chemistry steps agreed. [Assessment](fresh_neighbor_signal_marker_reset_assessment.md)

**29 November 2026.** Moved the native-signaling return earlier for the same 20 neighbor-redirected families. The earliest return giving both daughters the new profile at birth and through t = 31.5 was t = 21.39375 across both ligand controls. Carrying the crossed ligand allowed a return one geometry sample earlier, at t = 21.384375. Eight mothers were still intermediate at the common handoff. [Assessment](fresh_neighbor_signal_earliest_return_assessment.md)

**29 November 2026.** Restored native signaling at t = 24 in the 20 neighbor-redirected cells. Every mother kept the switched profile until division, and both daughters retained it through t = 31.5. The outcome held with crossed ligand amounts or a reset to native local ligand at t = 24. The matched unmodified families kept the opposite profiles. [Assessment](fresh_neighbor_signal_switchback_assessment.md)

**29 November 2026.** Changed only the incoming neighbor ligand history of matched developing cells in histories 1301–1303. At t = 24 this reversed 20 N-high/G-high assignments across the nine zero and weak cue conditions. Removing exchange left all cells intermediate. Pooled exchange preserved the mixture within both first-cleavage lineages under zero and weak cues. Both crossed and pooled exposure preserved all strong-cue lineage assignments. [Assessment](fresh_neighbor_signal_formation_assessment.md)

**29 November 2026.** Scanned 52–55% sham ligand at the same integrated extra exposure as the 60%/0.96-unit pulse. The first passing strength across all archived states was 54.687% for 1.521294 model time units. Daughter `100011` still settled N-high at 54.686% in one variant. The original refined, halved-step states passed at 53.167%. [Assessment](zygote_partial_sham_matched_threshold_assessment.md)

**29 November 2026.** Matched the integrated ligand exposure above 45.6% to the 60% pulse held for 0.96 model time units. A 55% pulse held for 1.470638 units still let all 64 daughters settle G-high. A 52% pulse held for 2.16 units let 63 settle G-high, with daughter `100011` settling N-high across all variants. [Assessment](zygote_partial_sham_matched_exposure_assessment.md)

**29 November 2026.** Repeated the fixed-volume pulse at 52%, 55% and 60% of each daughter's t = 36 sham ligand. The shortest holds across variants were 2.70, 1.46 and 0.96 model time units before returning to 45.6%. All 64 daughters settled G-high at each passing duration. Daughter `100011` still settled N-high in at least one start when each hold was 0.01 unit shorter. [Assessment](zygote_partial_sham_pulse_strength_assessment.md)

**29 November 2026.** Held ligand at 51.012% beginning from the same t = 36 states, then returned it to 45.6% at fixed volume. A 13.38-unit hold was the shortest on the 0.01-unit grid that kept all 64 daughters G-high and let them settle there across every saved start. The original refined, halved-step states needed 3.98 units. Daughter `100011` set both thresholds. [Assessment](zygote_partial_sham_terminal_duration_assessment.md)

**29 November 2026.** Bracketed the held-ligand thresholds from the original 45.6% t = 36 states. Daughter `100011` set the common threshold in every variant. All 64 settled G-high at a shared fraction of 51.012% across all saved starts. The refined-clock, halved-step original states needed 50.731%. At the preceding dose grid point for each variant, `100011` still settled N-high. [Assessment](zygote_partial_sham_terminal_dose_assessment.md)

**29 November 2026.** Continued all 64 daughters from the 45.6% partial-sham t = 36 state with each daughter's ligand and volume held at its final values. The same three daughters (`100011`, `001110`, and `000111`) left G-high between t = 36.70 and 43.35 and settled N-high. The other 61 stayed G-high. The outcome agreed across clocks, source steps, original and reduced starts, and DOP853 and BDF. The three eventual switchers started on the N-high side of their respective fixed-ligand saddles. [Assessment](zygote_partial_sham_terminal_hold_assessment.md)

**29 November 2026.** Replayed the 45.5% and 45.6% partial-sham assays using only NANOG and GATA6 amount equations with prescribed ligand and volume histories. Both clocks and both chemistry steps recovered the same four daughters that lose G-high at 45.5% and full retention through t = 36 at 45.6%. Clipping dips below the fixed-input fold or removing continuous dilution preserved the same four exits at 45.5%. [Assessment](zygote_partial_sham_two_variable_assessment.md)

**29 November 2026.** Launched the tension-only feedback extension for the same three early-wave histories and all three cue conditions. The workers first reproduce the prior 32-cell state at t = 16.2. Each cue condition then drives its own moving geometry with NANOG-dependent cortical tension at gain 0.25. Adhesion, polarity modulation, endogenous ligand kinetics and scheduled division times retain the control settings. [Protocol](fresh_division_tension_feedback_protocol.md) · [Run registration](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-division-tension-feedback-v1/registration.json)

**29 November 2026.** Moved the 32-to-64-cell division wave 7.65 model time units earlier in histories 1301–1303. N-high and G-high profiles emerged during active cytokinesis in all nine cue conditions and coexisted among daughters through t = 23.85. Both daughters retained the pre-birth profile in 156/156 resolved families. Both resolved into the same band in 127/132 intermediate-origin families. At the same age, 286/288 daughter pairs matched their original lineage address in the late-wave controls. Paired chemistry timesteps agreed on family outcomes. Mechanics remained independent of marker levels. [Assessment](fresh_division_during_formation_assessment.md)

**28 November 2026.** Halved the G-to-N inhibition slope at the uniform zygote state while matching N production there. The nine weakened developmental arms stayed intermediate under endogenous ligand through t = 31.5. Weakening after formation at common ligand 4.5 eliminated N-high retention even without a pulse. After an opposing pulse, all 149 G-high families and no N-high families recovered and passed their profile to both daughters. The original circuit recovered in all 136 N-high and 149 G-high families. [Assessment](fresh_g_inhibition_assessment.md)

**28 November 2026.** In fresh histories 1301–1303, matched fractional volume changes kept all zero-cue cells intermediate through t = 31.5 under the original moving contact conductances and birth maps. Native dilution restored the earliest measured symmetry breaking and 28–31 of the original 32 assignments. Restoring dilution, ligand production and uptake reproduced every assignment. The two chemistry steps agreed at all three scored times across the 16 rate-term combinations. [Assessment](fresh_zero_cue_volume_assessment.md)

**28 November 2026.** Completed three fresh 120³ zygote histories with a weak localized +x cue, its reverse and zero cue. All nine arms formed N-high and G-high profiles under endogenous signaling. At t = 24 the cue reversal changed 4, 6 and 4 of 32 addresses by history. Both daughters retained their mother’s resolved profile in 32/32 families in each arm through t = 31.5. The independent replays agreed on daughter retention, with five earlier transient classification discrepancies. [Assessment](fresh_spatial_cue_inheritance_assessment.md)

**28 November 2026.** Pulsed one cue-selected mother at a time in independent moving histories 1202 and 1203. Every mother and both daughters kept the switched profile under fixed 4.5, replayed untreated ligand and their own endogenous ligand. All three arms gave 32/32 families per direction per history through t = 26.5. Both numerical clocks agreed at every scored milestone and no tracked member left its switched band at a completed chemistry step. [Assessment](zygote_single_mother_washout_assessment.md)

**28 November 2026.** Repeated the strong-pulse memory test in independent zygote histories 1202 and 1203 with continuous 3D mechanics and the same delayed division schedule. After ligand returned to 4.5, the mother and both daughters kept the switched profile in all 32 families per history and pulse direction through t = 26.5. Both mechanical timesteps and independent chemistry agreed on every label. [Assessment](zygote_common_input_continuous_assessment.md)

**28 November 2026.** Used three-unit ligand pulses to flip N-high and G-high mothers in histories 1202 and 1203. After restoring 4.5, the mother and both daughters kept the switched profile in 32/32 families per history and direction through t = 26.5. The matched replay paused 3D geometry for 2.5 units during the pulse and then resumed the recorded division wave. Both clocks and the adaptive marker reference agreed. [Assessment](zygote_common_input_switch_assessment.md)

**28 November 2026.** Replayed ligand pulse recovery on the recorded 3D division waves in independent zygote histories 1202 and 1203. At the same permissive perceived ligand of 4.5, every cue-selected N-high and G-high family inherited its original profile after both brief pulses. All daughter marker values were within 0.00917 log units of their matched shams at t = 24. Two mechanical timesteps and an adaptive marker reference agreed on every scored family. [Assessment](zygote_common_input_memory_assessment.md)

**28 November 2026.** Narrowed the interface from 0.085 to 0.070 on the 144³ grid. Granddaughter `1101010` stayed above the 0.5 core cutoff from birth through t = 38.55, with a minimum peak phase of 0.66790. All 64 divisions completed. At 45.7% matched untreated ligand, both chemistry timesteps found continuous G-high retention through t = 48 in 126/128 granddaughters and all four granddaughters in 30/32 families. The two exceptions first left the band after the division wave and remained outside it at t = 48. [Assessment](zygote_granddaughter_assessment.md#a-narrower-interface-on-the-144³-grid)

**27 November 2026.** Replayed the second division wave from t = 36 on a 144³ grid. Granddaughter `1101010` first fell below the 0.5 core cutoff at t = 38.494453125 and reached a peak phase of 0.49510 at t = 38.55. The tissue passed the boundary check. The failed core check ended the run before the conditional t = 48 ligand assay. [Assessment and measured trajectory](zygote_granddaughter_assessment.md#spatial-refinement-to-144³)

**27 November 2026.** Replayed the interrupted second division wave on the fine 120³ clock. At t = 38.55, granddaughter `1101010` had no voxel with φ ≥ 0.5. Its integrated volume was within 0.6% of its birth value and boundary occupancy remained below 6.4 × 10⁻⁸. At 45.7% of matched sham ligand, 32/32 families retained G-high through the last passing regular observation (t = 38.475) and through the saved seventh birth (t = 38.500078125), when the older granddaughter's core was already below cutoff. Both chemistry timesteps agreed. [Assessment and replay data](zygote_granddaughter_assessment.md)

**27 November 2026.** Extended the same 32 challenged families through a second division and to t = 48 in the equal-contact control. At 45.6% of the matched untreated ligand, 29 families and 122 granddaughters retained G-high. At 45.7%, all 32 families and all 128 granddaughters did. The undivided reference reproduced these concentrations. Launched the separate 120³ developmental continuation with actual contact remodeling. [Assessment](zygote_granddaughter_assessment.md) · [Protocol](zygote_granddaughter_protocol.md)

**27 November 2026.** Tested how much of the matched untreated ligand a single pulsed family needs to stay G-high through t = 36. All 32 families retained G-high at 45.6%. At 45.5%, four daughters in three families left G-high after their mothers had divided. Individual lowest passing fractions ranged from 42.8% to 45.6%. [Assessment](zygote_partial_sham_ligand_assessment.md) · [Protocol](zygote_partial_sham_ligand_protocol.md)

**27 November 2026.** Blocked ligand sensing in each pulsed mother and its daughters from t = 27. All 32 mothers pulsed into G-high regained N-high before division, while all 32 pulsed into N-high retained that profile. Every daughter was N-high through t = 36 on both mechanical clocks. An unpulsed sensing block also produced N-high daughters from either starting profile. [Assessment](zygote_ligand_sensing_off_assessment.md) · [Protocol](zygote_ligand_sensing_off_protocol.md)

**27 November 2026.** Replayed each untreated family's ligand in its pulsed counterpart from withdrawal through division. Both daughters retained G-high in 32/32 N-to-G challenges and N-high in 32/32 G-to-N challenges through t = 36. Their address-matched untreated counterparts kept the original profile under the same ligand input. Both mechanical clocks agreed across all 9,516 regular daughter readings per clock. [Assessment](zygote_sham_ligand_replay_assessment.md) · [Numerical checks](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-single-cell-sham-ligand-v1/comparison.json)

**27 November 2026.** Pulsed each t = 24 mother separately in both directions using the paired cue signs. All 32 N-high targets switched to G-high and all 32 G-high targets switched to N-high. Both daughters of every target retained the induced profile through t = 36 on both mechanical clocks. Untreated families kept their sham profiles. [Single-cell pulse assessment](zygote_single_cell_pulse_assessment.md)

**26 November 2026.** Challenged the profiles selected by the weaker polar zygote cue at mixing index 8. All 32 mothers switched by withdrawal in the simultaneous pulse. In the directional daughter-contact control, all 64 daughters retained the induced marker profile through t = 36. Both clocks and both solvers agreed. Started the matched 120³ continuation with progressive cytokinesis. [Protocol](zygote_profile_persistence_protocol.md) · [Results and running study](zygote_profile_persistence_assessment.md)

**26 November 2026.** Tested how much of a localized N fluctuation survives mixing in the zygote. In both fine runs, a residual daughter excess of about 0.0009% of mean daughter N steered all 32 descendants by t = 24. Every cell was still intermediate at the final division under this condition. A two-treatment dose crossover traced the earlier orientation difference to the recipient trajectory. [Protocol](zygote_cue_mixing_protocol.md) · [Assessment and figure](zygote_cue_mixing_assessment.md) · [Updating lineage results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1/overview.json)

**26 November 2026.** On the first three completed Part B trajectories, keeping observed changes in individual cell volumes between divisions recovered every terminal zero-cue lineage label. Keeping only the observed daughter fractions left all cells intermediate. The same study measures how much of a localized zygote cue actually reaches each first daughter. [Interventions](entry_cue_origin_protocol.md) · [Results and interpretation](entry_cue_origin_assessment.md) · [Updating lineage comparison](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-origin-v1/overview.json)

**26 November 2026.** Started Part B on the GTX 1080 Ti. Each 120³ geometry carries the zero-cue control and both signs of seven N redistributions through five synchronous cleavage waves. The aligned and oblique frames each run on two clocks. A separate 80³ screen on the GTX 1080 uses the same equations and birth gates. [Part B protocol](entry_cue_part_b.md) · [Screen findings and solver check](entry_cue_part_b_screen_assessment.md) · [Primary GPU status](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-part-b-v1/status.json)

**26 November 2026.** The first-cleavage cue now has paired, address-level readouts immediately after the final division and at t = 24. The independent full-ladder replay across histories 1201–1203 found a complete lineage reversal by t = 24 at ε = 0.0001, when all cells were still intermediate at cleavage. The four-worker reference campaign writes its validation decision on completion. [Two-time assessment](entry_cue_part_a_assessment.md)

**26 November 2026.** Redirected the cell identity study to a single early perturbation followed through cleavage from the zygote. Stopped the four-worker slow-noise formation run and its pending follow-up. Sixteen of the 68 batch archives had been written to the data drive and passed ZIP integrity checks. The study has no final score. The continuous-marker movie analysis had already completed. [Current research priority](plan.md) · [Entry-cue draft](entry_cue_protocol_DRAFT.md) · [Completed movie comparison](meki_continuous_change_assessment.md)

**21 November 2026.** Simulated opposite marker-crossing orders in cells starting GATA6-only. Both constructions matched the two-hour pulse and vehicle group means. The fixed regulatory circuit produced NANOG first under midpoint detection thresholds and GATA6 loss first under higher detection thresholds. [Simulation, figure and reproduction](late_marker_order_assessment.md)

**21 November 2026.** Recounted the E3.25 common-start inhibitor and age-matched vehicle time courses across 79 embryos. Different embryos were fixed at each time. Published live reporters show an early GATA6 response under continuous MEK inhibition, while event order in individual cells during the acute late pulse remains unresolved. [Source comparison and time course](common_start_marker_order_assessment.md)

**21 November 2026.** Recorded the two-hour late-pulse forecast before scoring seven embryos from Bessonnard Figure 4C. The model predicted 32 GATA6-positive cells, including 17 double-positive. An independent recount found 76 and 35, respectively. The forecasters all missed the joint marker criterion. [Assessment and reproduction](late_two_hour_pulse_assessment.md)

**21 November 2026.** Reconstructed the Bessonnard four-hour stage comparison from the
publisher's embryo-level counts. Recorded a [numerical forecast](../archive/study-reviews/2026-11-21-stage-inhibition-pulse/forecast.json)
before scoring the late treatment group and its vehicle. The original qualitative result
was known. [Assessment, source workbook and reproduction](stage_inhibition_pulse_assessment.md)

Corrected centroid remeshing launched, **20 November 2026**:
[protocol](centroid_remesh_release_v2_protocol.json),
[v1 saved-data audit](centroid_remesh_release_v1_independent_audit.md),
[v2 workflow](../benchmarks/centroid_remesh_v2_workflow.py), and
[post-run audit](../benchmarks/audit_centroid_remesh_v2_independent.py).
The original v1 panel already existed and was preserved. An initial detached
launcher exited before creating any simulation paths; its empty logs were
retained. The four registered F4/F24 matched-clock paths then started under
the persistent user service `embryo-remesh-v2-20261120.service`, with a
separate post-completion audit queued. Outputs and progress are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/centroid-remesh-release-v2-corrected/`.
Per-path checkpoints are diagnostic and are not qualified for restart. The
queued audit uses the same physics implementation for selected snapshot
checks; it is not a full independent trajectory replay or event certificate.
The study must be assessed after the four paths and audit complete.

Identity-window withdrawal completed, **20 November 2026**:
[protocol](identity_window_withdrawal_protocol.json),
[assessment](identity_window_withdrawal_assessment.md), and
[independent audit](../archive/study-reviews/2026-11-20-identity-window-hold/withdrawal_assessment.md).
All 72 paths completed and passed the fixed screens; source removal turns the
original coexpressing cells N-dominant while retaining G-high cells, whereas
held controls retain both original profiles. Two sampled source-free endpoints
are locally stable in the full coupled shared-ligand model. The test uses one
graph, four constructed profiles, small uniform perturbations and no division
or movement; it does not establish biological or cell-autonomous identity.
The parent study's incomplete historical provenance remains explicit.

Review and follow-up, **20 November 2026**: The source-dependent
[identity-window panel](identity_window_hold_assessment.md) and the
[small-load](centroid_small_load_assessment.md) and
[remeshed-load](centroid_remesh_release_assessment.md) mechanics panels were
completed outside the earlier ledger update. The identity study's registered
G/N mixed endpoint is negative; its exploratory G-high/coexpressing split
has undergone an [independent saved-data recount](../archive/study-reviews/2026-11-20-identity-window-hold/assessment.md)
with incomplete original dependency/output provenance, and requires a source
withdrawal challenge. Uniform and
common-profile contrast differs between solvers. The remeshed study's own
report identifies discarded remaps during near-release refinement; F4 stops
early and its later release outcome is unresolved. Preserve the original
registrations, runs and scoring. The [mechanics saved-data audit](centroid_remesh_release_v1_independent_audit.md)
confirms that the discarded-remap defect also affects F24. Separate corrected
follow-up is running; the [results ledger](results_ledger.md) states the
current evidence and unresolved gates.

Modest-load bonded relaxation pilot and continuation, **16 November 2026**:
[pilot protocol](modest_load_relaxation_protocol.md),
[pilot assessment](modest_load_relaxation_assessment.md),
[continuation protocol](modest_load_relaxation_continuation_protocol.md),
[continuation assessment](modest_load_relaxation_continuation_assessment.md),
[independent audit](../archive/study-reviews/2026-11-16-modest-load-continuation/independent-audit.json).
Four paths (load and control at each of two clocks) continued to t=1/4.
Producer and independent checks passed. The audit reconstructs forces,
retractions and embedding at stride 16, boundaries and near-release samples;
full saved time and energy/work accounting was checked. Sampled reaction
remained positive and the loaded shape was moving; this neither certifies
continuous event absence nor demonstrates detachment. Friction is uncalibrated.
The two output folders on data4 retain the original pilot and continuation.


Higher ligand-source full-dynamics ramp completed, **16 November 2026**:
[protocol](identity_high_source_ramp_protocol.json),
[refinement registration](identity_high_source_ramp_refinement_protocol.json),
[assessment](identity_high_source_ramp_assessment.md),
[launch receipt](identity_high_source_launch.md). A fixed circuit in 16-cell
shared-pool and ring contexts was tested with a source ramp and zero-source
control, six starting profiles and paired BDF/Radau solvers. In both contexts,
actual ligand crossed the prior fixed-input fold value at sampled times 58–60,
but the branch-proximity check was inconclusive; this does not establish a
fold of the evolving population. No tested small seed produced sustained
anticorrelated G/N contrast. The first complete 48-path/40-mode panel failed
its 1e-9 ligand-budget gate (1.16946e-9). The registered replay localized and
reproduced the error, and a separate full repeat with tenfold tighter
integration tolerances passed the unchanged gate (1.20776e-10) and independent
saved-array/readout audits. It is a post-result numerical qualification, not
a blind replication. All three distinct output folders and the initial failure
are retained on the designated data4 drive. The assay includes no physical
development, division, or biological identity claim.

Crossed input histories, later birth and reciprocal instruction completed,
**14 November 2026**:
[registration](identity_next_protocol.json), [frozen method](identity_next.md),
[assessment](identity_next_assessment.md),
[external input and mechanics gates](identity_next_external_gates.md).
The fixed battery reuses all 24 second-cohort chemical preparations, with the
first six IDs declared in advance for later-birth tests. Thirty-nine preflight
tests pass before 41 scientific files freeze. The first launch produces zero
scientific paths: its spawned worker cannot import threadpoolctl. Preserve its
root and error log. Install pinned threadpoolctl 3.6.0 in a separate temporary
runtime directory and qualify a real spawned worker's single-thread BLAS and
8-GiB address-space cap. Scientific source/configuration remain unchanged;
relaunch into a distinct output root. Four single-thread workers complete
1,440 paths / 2,496 recipient segments in 1,045.92 s; all 47,569 producer gates
pass. Independent reconstruction passes 227,952 checks in
340.38 s. The 589.78-s solve-free repeat is exact
apart from elapsed time, rejects both private false counts and preserves every
raw case, receipt, frozen source and all four sealed parent inventories.

Data remain under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-next-v1-relaunch1`.

At either evolving donor history, selected G and instructed N remain distinct
and regenerate in 24/24 preparations per context. The receiver keeps physical
ligand dynamics but reads the one-way donor's field; this is conditional
intracellular memory, not isolated-cell independence. Selected descendants
of both established profiles retain and regenerate through the later 64→128
split in 6/6 preparations in each context/arm. Native local G is close to
no-birth in 5/6; preparation 4 retains its band but reaches distance 0.01165,
above 0.01. Donor-matched birth retains proximity in 6/6. Reciprocal N→G
instruction is effective in 24/24 per context; regenerated G persists in 24/24
shared and 21/24 local, with no registered N return. Local 13/15/17 remain
mixed or unresolved. Clocks and solvers agree on these selected outcomes.
No dose, seed, horizon or kinetic rescue is added. Priorities 4–5 receive
bounded input/component checks (201 tests, 213 ordinal checks), not new
empirical prediction or full developmental qualification. Four experimental
mapping inputs remain absent; spatial rim-force, finer-mesh settling and one
angle-convergence gate remain failed. No new independent history, physical
3D division or biological-identity claim is made.

Exact independent chemical-cohort repeat completed, **14 November 2026**:
[registration](independent_growing_identity_protocol.json),
[method](independent_growing_identity.md),
[assessment](independent_growing_identity_assessment.md).
The parent growth-and-challenge archive closes at manifest
`e2cf45d638dc25628219b81bf1241929f9a711e25c2977ad3aabd5e6bc424a6e`
with 887 files plus the manifest. Six immutable parent pins are then added to
its prospective replication protocol, preserving all scientific settings and
all 16 previously declared new stream seeds. The new source-only precheck
passes 61 checks against three full parent inventories (662/680/888 unique
files); 43 manufactured tests pass before 27 files freeze. Four single-thread
memory-bounded workers finish all 768 paths / 2,304 segments in 500.75 s, with
22,214 producer gates and 412,746 independent checks passing. Pre-cue opposition
is 11/22/1/16 of 24; IDs agree at both source steps. Targets are 20/24/5/24;
verified switches and regenerated N persistence are 20/24/4/24, with zero raw
or full G recovery. Local-undivided sham19 becomes Other and is not counted as
verified instruction. The selected-state result repeats in both growing arms
(24/24 each), while formation opportunity varies. New-cell choices remain
unresolved where two shared-growing/seven local-growing prefix band entries
differ. All target response/effect decisions agree across clocks and solvers.
Four logged BDF warnings have an unresolved cause, with finite saved accepted/
sampled states. The 330.05-s read-only repeat is identical except for elapsed
time, both separate falsified counts are rejected, and original artifacts and
all parents are unchanged. Separate figures reuse the qualified marker/whisker
renderer and preserve the original renders and all parent figures. Cohorts
remain separate in the saved comparison; no pooling, new classification,
model integration, parameter rescue or biological-autonomy upgrade is added.
This adds 24 chemical realizations and zero 3D zygote histories. Close the four
requested comparisons; fuller autonomy, prior-established-state inheritance
and moving-tissue questions remain distinct.

Growth-and-instruction comparison completed, **14 November 2026**:
[registration](growing_identity_challenge_protocol.json),
[method](growing_identity_challenge.md),
[assessment](growing_identity_challenge_assessment.md).
A source-only 48-check precheck and 43 manufactured tests precede freezing
27 scientific files. Four single-thread memory-bounded workers finish 768
paths / 2,304 segments in 524.84 s; all 22,214 producer gates pass. Independent
saved-data reconstruction passes 412,668 checks. The 299.20-s read-only repeat
is identical except for elapsed time, both private false-count challenges are
rejected, and original data/parents remain unchanged. Fine-step pre-cue capacity
opposition is 12/23/1/19 of 24 across shared-undivided/shared-growing/local-
undivided/local-growing; the last is 20 at 2h. Target availability is 21/24/8/24;
verified switches and regenerated N persistence are 21/24/6/24. No raw or full
G recovery occurs. Two local-undivided sham failures are retained. All target
response/effect decisions agree across clocks/solvers, while 12 local-growing
prefix band entries disagree (maximum normalized window-mean G/N difference
0.955). These support aggregate formation and selected-target outcomes, not
all-cell trajectory convergence. Three BDF warnings retain an unknown cause;
all saved accepted/sampled states are finite. A presentation-only wrapper
preserves the original figures and frozen plotter while replacing unobserved
100–150 interpolation by markers/whiskers. No onset or mother-state-at-birth
claim follows from the five windows. Close the fixed dose/horizon and register
an exact independent chemical-stream repeat, preserving zero G recovery and
all risk sets. No new independent zygote history or 3D movement is claimed.

Signal-history replay and restoration-by-division recovery completed,
**14 November 2026**:
[registration](identity_feedback_recovery_protocol.json),
[method](identity_feedback_recovery.md),
[assessment](identity_feedback_recovery_assessment.md).
The source-only precheck verifies all 2,024 files across three parent
inventories and 192 exact saved prefix cases. Before any new outcome it fixes
eight at-risk G families in seven preparations, no N, and declares conditional
seven-preparation recovery effects primary with all-24 prevalence secondary.
All 252 source-only checks and 31 manufactured preflight tests pass; 32 files
freeze before production. Four single-thread CPU workers complete both stages
in 502.47 s. The 576 adaptive suffix paths / 1,152 segments and all numerical
gates complete. Two BDF difference-buffer warnings remain in the log; a
code-only diagnostic does not assign their cause, and all saved sampled and
accepted states pass explicit finite checks. Independent reconstruction passes
497,193 assertions. Cross replay retains opposition in 15/24 preparations
versus 13/24 closed shared and 0/24 fixed input; 12 pair clusters define
uncertainty. The crossed–closed contrast is unresolved. One crossed cell
differs across timesteps, with normalized window-mean G/N discrepancy up to 0.707, so
qualification is distributional. Contact restoration supports four of eight
eligible G-family returns and three of seven eligible preparations, identically
with/without birth, versus zero under maintained rewiring. The registered
conditional effect narrowly resolves; all-24 prevalence does not. These are
G-to-C/Other losses, not acquired N identities. No dose, waveform, seed or
horizon rescue is added. Read-only audit repeat is identical except for elapsed
time, both exact falsified-count challenges are rejected, and original artifacts
remain unchanged. Three qualified figures are rendered and final documentation
is reviewed for packaging under data4 `benchmarks/identity-feedback-recovery-v1`.

Communication formation and local-loss control battery completed and assessed,
**14 November 2026**:
[registration](communication_identity_protocol.json),
[method](communication_identity.md),
[assessment](communication_identity_assessment.md).
The 51-check source-only precheck initially exposed the older state-map
receipt schema; its explicit qualification branch was repaired before the
final precheck, preflight, source freeze and production. The initial failure
is preserved; no parent artifact or acceptance threshold changed. All 49
preflight tests pass. Twenty-eight scientific files are frozen, with the
three complete parent inventories verified (662/847/29 unique files).
Four single-thread CPU workers complete production in 475.56 s under the
fixed memory cap. All 298 formation and 18 causal gates, and 543,456
independent reconstruction checks pass. Shared implementation anchoring
precedes new contexts and leaves the parent shared result as scientific source.
The formation comparison gives retained noisy opposition 13/2/0/0 out of 24
for shared/local/autocrine/fixed input. Noise-off controls remain C. Shared
contrasts resolve; local versus autocrine does not. Native local continuation
retains 6/50 stable G origins; mean and 0.056-floor receptor replay each
protect all 50 and restore 13/24 eligible preparations. Mean replay converts
all 180 C sources to G, while the floor converts three. No new cohort,
zygote, movement or division occurs. Native/shared replay identities are
validation, and externally driven rescue is not a closed autonomous solution.
All categorical causal outcomes agree across source clocks and solvers;
aggregate formation qualification retains three intermediate autocrine band
differences. No extra rescue conditions are added. Outputs and immutable
receipts reside under data4 in `benchmarks/communication-identity-v1`.

Registered division noise/transport factorial completed and assessed,
**14 November 2026**:
[registration](division_mechanism_protocol.json),
[method](division_mechanism.md),
[assessment](division_mechanism_assessment.md).
All 53 combined preflight tests, 176 producer numerical gates, 2,079 independent
checks and 176 reconstructed gates pass. Twenty-two source files were frozen
before production. All 65 prior-study manifest files and ten source pins were
verified unchanged. Three new continuations resume the exact local time-50
prefix; the qualified geometric/capacity baseline is not reintegrated.
Synthetic replay matches the old implementation bitwise, and the independent
reader reconstructs the first resumed fine/coarse state/F/P/D update and RNG
draws, prefix counters, original amount origin and later noisy updates.
Four single-thread CPU workers finish stochastic batches in 249.42 seconds;
full producer including deterministic validation takes 405.90 seconds.
Eight reference rows are reused/lifted from qualified BDF/Radau trajectories,
with full augmented RHS checks and no new adaptive solves. Parent-rate Euler
copy error is 5.04e−16; geometric Euler replay is exact. Both starting spectra
have no growing mode. Pre-outcome auxiliary nullspace roundoff testing changed
an overly tight 1e−16 unit assertion to a norm-scaled epsilon bound; the
registered 1e−12 production limit and all scientific thresholds stayed fixed.
Retention is 22/11/11/0 out of 24 across geometric/capacity, geometric/unit,
parent-rate/capacity and parent-rate/unit. Four simple effects resolve;
interaction is 0±14.74 percentage points SE and unresolved. All preparations
are formation-eligible, none maintenance-eligible. Final-only opposition is
24/20/17/1. Primary capacity-based decisions agree across timesteps, but 16 band
entries include substantive alternative daughter profiles. Coexpression remains in
every preparation. Unit noise changes family variance; parent-rate transport
is a non-geometric control. Read-only audit repetition agrees and rejects an
inflated count in a temporary copy, with originals and frozen sources unchanged.
Actual figures pass visual QA. Same 24 reused chemical preparations, no new
histories or identity-calibration claim. Close the factorial without extra
conditions. Outputs are under data4 in `benchmarks/division-mechanism-v1`.

Local/shared formation through one prescribed 16→32 division completed and
assessed, **14 November 2026**:
[registration](growing_local_formation_protocol.json),
[method](growing_local_formation.md),
[assessment](growing_local_formation_assessment.md).
All 56 combined preflight tests, 278 producer gates, 2,976 independent checks
and 278 independently reconstructed numerical gates pass. All 22 source hashes
were frozen before production. Qualified shared arrays/references are reused
by pinned hashes; only local arms are newly integrated from time zero. Four
single-thread CPU workers complete stochastic production in 304.09 seconds;
the full producer including eight BDF/Radau references takes 515.32 seconds.
Local retained capacity-opposition is 22/24 divided versus 1/24 undivided;
all are newly formed relative to 40–50, with no eligible local maintenance
cases. Shared controls remain 24/24 versus 17/24. The local division gain and
interaction resolve; the local/shared divided contrast remains unresolved.
All preparation decisions agree across timesteps. One daughter instead selects
opposite N/G profiles at 150/200, so exact cellwise selection remains sensitive.
Coexpression remains in all local preparations. The pre-outcome uniform-root
spectrum has no growing mode in either mesh. Transport preflight preserved a
failed blanket all-pairs second-order expectation: the coarsest alternating
pair has order 1.046, followed by 1.902 and 2.003. No regulatory spatial mesh
independence is claimed. Read-only audit repetition agrees and detects a false
retained count in a temporary copy, with originals and frozen sources unchanged.
Two figures pass visual QA. Same 24 reused preparations, zero new histories.
The event combines capacity-dependent fluctuations and transport remeshing;
no pure-cleavage or autonomous-identity claim. Close this bounded matrix;
no extra seeds, noise settings or division rounds launched. Outputs remain
under data4 in `benchmarks/growing-local-formation-v1`.

Formation through one prescribed 16→32 division completed and assessed,
**14 November 2026**:
[registration](growing_profile_formation_protocol.json),
[method](growing_profile_formation.md),
[assessment](growing_profile_formation_assessment.md).
All 52 combined preflight tests, 109 producer gates, 888 independent checks and
109 reconstructed numerical gates pass. Frozen code and a pre-outcome spectral
receipt were archived before launch. Four single-thread CPU workers complete
the stochastic batches in 262.44 seconds; the full producer, including the
separate deterministic copy/reference validation, takes 440.24 seconds.
All 24 original coexpressing preparations are integrated from time zero with
the same maternal Gaussian streams; both undivided steps replay the previous
intact baseline exactly. Division follows the step ending 50, copying chemistry
into 0.45/0.55 capacities with capacity-scaled daughter noise through 100 and a
chase to 200. Prefix counters are inherited once, actual opportunity denominators
and per-capacity-class projections are retained, and ligand budgets continue.
Retained capacity-opposition is 24/24 divided versus 17/24 undivided. Both retain
all five pre-existing patterns; new retained formation is 19/19 versus 12/19.
Every categorical timestep decision agrees. The fixed paired effect rule passes.
Independent read-only repetition is identical; a false retained-count report is
detected in a temporary copy, with original artifacts unchanged. Two figures
pass visual QA. Coexpression remains in 20/24 divided preparations. The uniform
root remains linearly stable; the effect combines division with stronger
concentration fluctuations, not mechanical cytokinesis or autonomous identity.
Same 24 reused preparations, zero new histories. Close this matrix without
adding event times, noise amplitudes or division rounds. Outputs remain under
data4 in `benchmarks/growing-profile-formation-v1`.

Conservative mature-profile 16→32 pilot completed and assessed,
**14 November 2026**:
[registration](profile_partition_protocol.json),
[assessment](profile_partition_assessment.md).
All 144 continuations finish in 10.99 seconds on four single-thread workers.
Forty-four preflight tests, 3,532 producer gates, 9,395 independent checks and
3,532 independently reconstructed gates pass. Read-only repeat is identical;
a false family-retention count is detected in a temporary copy. Per-mother
amount and every-daughter copy gates were strengthened before launch to catch
errors hidden by global totals or family averages. Both division arms use
0.45/0.55 capacities, preserving scalar ligand amount, inherited counters and
the original amount reference. All 384 original families retain profiles at
both windows; all 20 mature source-opposing preparations persist. The equal
amount/unequal capacity perturbation raises initial secretion about 5.78%,
with maximum normalized daughter-window distance 0.0006284. Source 20/24
eligibility is distinct from earlier 17/24 three-mark retention. No new
histories, noisy formation, mechanics or biological inheritance claim. Close
this pilot; the next question is formation during division under declared
capacity-dependent noise and conservative transport mappings.

Baseline-matched formation-feedback comparison completed and assessed,
**14 November 2026**:
[registration](formation_feedback_control_protocol.json),
[assessment](formation_feedback_control_assessment.md).
Runtime 251.12 seconds on four single-thread workers; 47 combined preflight
tests, all 53 producer gates, 319 independent checks and 54 independent numerical
checks pass. Read-only repeat and temporary false-count detection pass;
immutable science artifacts remain unchanged. Intact retains 17/24 opposing
patterns, whereas both controls retain zero. Constant secretion yields mostly
N profiles (358 N/26 coactive), while constant self-activation yields all
384 coactive cells. Intact ends with 147 N/89 G/148 coactive; no preparation
fully resolves into N/G. Both steps agree on every band and retention flag.
Close the feedback matrix. A separate conservative 16→32 preparation is being
designed from the mature source states; it tests transmitted-profile robustness,
not autonomous inheritance or formation during division.

Formed-profile instruction–withdrawal assay completed and assessed,
**14 November 2026**:
[registration](formed_profile_challenge_protocol.json),
[assessment](formed_profile_challenge_assessment.md).
All 240 BDF/Radau trajectories (480 explicit segments) finish in 289.82 seconds
on four single-thread workers. Forty preflight tests, all 495 numerical gates
and 5,339 independent reconstruction checks pass. A read-only audit repeat
passes, and a false effective-count total in a temporary copy is detected.
Matched pulse/hold prefixes are bitwise identical, budgets continue through
withdrawal and no adaptive state is clipped. Low/high cues switch 89/89 and
147/147 eligible targets; held controls sustain the instruction. No target
recovers the original profile at both later readouts or stays opposite at both.
All cells become coexpressing by elapsed 150, whereas sham preserves all source
bands. The endpoints remain dynamic. Close this bounded pulse matrix without
cue escalation or a longer chase; proceed to the separately registered
formation/feedback control. Same 24 reused preparations, zero new histories.

Bounded common-state crossover timestep qualification completed,
**14 November 2026**:
[registration](progenitor_crossover_accuracy_protocol.json),
[assessment](progenitor_crossover_accuracy_assessment.md).
The same 24 initial states, three contexts and 100-unit horizon were rerun at
0.000625/0.00125; 144 existing adaptive references were reused by hash.
All 456 numerical gates and 1,429 independent checks pass. Errors are
0.0007500/0.0015089 against the unchanged 0.002 limit; new coarse reproduces
old fine bitwise for all six declared fields, averages and counters. Runtime
132.88 seconds. Fourteen preflight and fourteen supplemental tests pass,
read-only audit repeat passes, and a temporary-copy false retention count is
detected. Context outcomes remain 17/3/0 among 17 source patterns, with all 24
the primary denominator and zero new histories. The original failed study,
its thresholds, arrays and receipts remain unchanged. User authorized moving
to the separately registered instruction–withdrawal assay after this gate.

Common-donor progenitor transport crossover completed and assessed,
**13 November 2026**:
[registration](progenitor_transport_crossover_protocol.json),
[assessment](progenitor_transport_crossover_assessment.md).
All 24 source preparations were retained, including nonopposing donors. Exact
fine raw chemistry/ligand and inherited budgets at 100 seed shared/ring/degree-six
continuations at both steps; no further noise, motion or division. Runtime was
140.8 seconds, including 144 full BDF/Radau references on four CPU workers.
Twenty-three preflight tests passed. All 1,303 independent reconstruction checks
pass; 164/165 numerical gates pass. The coarse full-path reference error
0.003054 exceeds 0.002, so status is **completed/unqualified**, despite exact
shared replay and identical band/effect decisions across Euler/BDF/Radau.
Post-outcome saved-array diagnostics localize the transient failure to ring
preparations 7 and 23; no extra integrations or limit changes were made.
Provisional source-pattern retention is 17/3/0 (shared/ring/degree six) among
17 source patterns; all 24 remain the primary denominator. G profiles shift
mostly to coactivity under local communication, while source N profiles and
weaker donor-group separation persist. Figures carry a provisional banner.
A temporary-copy report corruption is detected; producer files remain unchanged.
This closes the registered comparison without biological identity claims or
an automatic follow-up launch.

Post-division context challenge completed and assessed,
**5 November 2026 at 09:09:50 EST**:
[assessment](daughter_context_assessment.md),
[read-only review](../archive/study-reviews/2026-11-05-daughter-context/review.json).
All 520 integrations, 104 source-clock contexts and 52 paired contexts pass
the declared numerical checks in **154.8 seconds** on eight CPU workers.
There are no failure files or excluded contexts. All 64 daughters and all
32 undivided counterparts retain the transferred donor profile after twelve
units, at every threshold, with resolved donor-nearer endpoint/late means.
Native/sham paths are bitwise identical. Five-variant/source-clock maximum
log discrepancies are 2.72e-9 / 0.003842; budget error is 4.27e-15. One BDF
warning is preserved, while accepted/sample states and independent references
pass. Numerical output occupies about 0.73 GB on data4.

Every daughter-minus-mother raw nearness comparison is positive and resolved,
but native class separation also differs; this does not isolate division or
prove stronger memory. Post hoc fixed-input analysis identifies a local
bistable interval S=2.08812–5.17455. All checked challenged-cell inputs stay
within it: 4.11382–4.83467 for undivided cells and 4.33949–4.74071 for daughters.
Opposite-profile sites have modest ligand differences, approximately 8.65%
and 3.04% median initially. Thus the challenge tests persistence in permissive
contexts, not a unique opposing instruction. The local calculation is not
full coupled-network stability analysis or an acceptance criterion.

The read-only review verifies 1,145 hashes and reconstructs all 192
target/source-clock readouts. Prior moving-trajectory exclusions remain
unchanged; one reused history is the replication unit. Close this exchange
test. A subsequent cue challenge must be designed to leave the coexistence
range for a declared duration; do not add stronger doses or another grid
automatically. No further test or new history is queued.

Post-division context challenge launched,
**5 November 2026 at 09:07:08 EST**:
[registered protocol](daughter_context.md),
[configuration](daughter_context_config.json),
[launch record](daughter_context_launch.json).
All **19 focused checks pass**, including independent concentration/Jacobian
comparisons, actual spawned workers, source-mutation rejection and a complete
synthetic seventy-integration assessment. Service
`embryo-whole-generation-context-h1203-20261105.service`, PID 1120715,
uses eight single-thread CPU workers under 48-GiB/no-swap limits, with a
12-GiB per-worker address-space ceiling. No moving-GPU path is added.

Use both t=24 source clocks of the audited 64-cell wave and the matched
32-cell no-division endpoints. All 64 daughters and all 32 undivided
counterparts enter deterministic opposite-profile pairs. Each reciprocal
N/G concentration exchange is a separate intervention; the other cells,
ligand amounts, geometry and capacities stay intact initially. The finite
ligand network evolves thereafter. Unequal-volume N/G amount changes are
recorded rather than described as conserved cell transplantation.

Native/sham plus all sixteen/thirty-two exchanges produce 104 source-clock
contexts and 520 integrations across four amount-solver variants and one
independent concentration reference. The fixed duration is twelve units.
Endpoint and late-window donor/recipient nearness require the declared effect
floor, source-clock and solver agreement. Numerical exclusions, intermediate
profiles and changed native reference states remain explicit. The prior
full moving-trajectory exclusion is retained; this test does not repair it.

New arrays/internal-step histories go to data4
`output/studies/whole-generation-context-h1203`. The 105-file protocol SHA256
is `5cb5df277f6cb9c1004e5145279419a8c1d1747a2074da61a3356a0b66ef2bc7`.
At 52.6 elapsed seconds, 256/520 integrations have completed with no failure
file. One SciPy BDF arithmetic warning is preserved in the log; final
acceptance still requires all saved-state, budget and independent-reference
checks. The separate saved-array audit is queued automatically. One reused
history remains the replication unit; no favorable outcome is assumed.

Whole-generation recovery completed and reviewed, **5 November 2026**:
[assessment](whole_generation_memory_recovery_assessment.md),
[read-only reconstruction](../archive/study-reviews/2026-11-05-whole-generation-completion/review.json).
The service exits successfully at **01:18:51 EST**, after **7 h 14 min 19 s**.
Both new full division paths, eight new CPU references, twelve new solver
comparisons and the division audit pass aggregate gates. Accepted no-division
controls contribute the reused two paths/eight references/twelve comparisons.
No recovery failure file is present. The interrupted first attempt is preserved.
The read-only review verifies 321 pinned artifacts (21.46 GB), reconstructs
all paths and endpoint axes, and rechecks the new native reference comparisons.

Memory qualification passed before scientific execution: both 32-cell entries
and count56 match the old adapter exactly for every checked step; full serial
restart/original-force probes pass. The actual 56-to-64 replay completes the
eight remaining births, reproduces four shared observations and completed
births exactly, and peaks at 6.69 GB allocated / 8.66 GB reserved against
11.71 GB device memory. Both scientific paths then restart at t=16.2.

All 32 starting mothers divide once; final births are near t=20.5003/20.5002,
within the 20.7 deadline. Primary coexistence starts at 17.55 and confirms at
18.60 during active cytokinesis, with ten births between them. Strict and
loose thresholds also pass full overlap at both clocks. All formation times
match no division. Endpoints contain 32 N-high/32 G-high cells at every
threshold; every daughter matches its undivided maternal counterpart's final
profile. The intervention is one supplied wave in reused history 1203.

All 128 delayed daughter records are observed, with matching maternal/child
labels at both clocks. At primary thresholds, 40 daughters from twenty
resolved mothers retain their class at both lags; 24 daughters come from
intermediate mothers and are not retention successes. Strict/loose eligibility
is 26/46 daughters. Whole-tissue and all-daughter trajectory qualification
**remain failed**: two sisters, 101000/101001, have four transient threshold
disagreements at t=21.30/21.75/22.05/22.65. Homologous log error is 0.009720,
below 0.01, but categorical agreement fails. Readout agreement does not repair
this gate; no autonomous inheritance/identity claim is promoted.

Endpoint axis ratio is 1.07207 versus 1.14601 without division, **6.45% lower**;
the aggregate becomes rounder. Moran I without sisters increases from 0.03762
to 0.32158. This does not isolate active sorting from division, clonal
duplication and contact remodeling, or establish an additional tissue axis.
Maximum solver/online-reference log errors are 9.17e-7 / 1.50e-6. The maximum
volume error is 2.739% and minimum equivalent radius 5.314 voxels. All eighteen
new scientific checkpoint probes pass. No new simulation or independent
history is launched by this review. Remaining scientific questions include
whole-wave replication and daughter-profile retention under changed context.

Whole-generation memory recovery launched,
**4 November 2026 at 18:04:20 EST**:
[fixed recovery protocol](whole_generation_memory_recovery.md),
[launch record](whole_generation_memory_recovery_launch.json).
All **43 focused CPU/GPU checks pass** on the idle GTX 1080 Ti. The new
`whole-generation-regulatory-memory-v2` adapter changes workspace lifetimes,
with unchanged step arithmetic and inherited birth operations; the original
adapter, checkpoints, failure and controls stay intact. Completed force
temporaries are released before birth, old workspaces before replacement,
and unused allocator cache at workspace allocation. A failed birth is not
serialized as a restart object.

Service `embryo-whole-generation-memory-h1203-20261104.service`, coordinator
PID 937820, starts with exact old/new eight-step state comparisons at both
32-cell entries and the 56-cell checkpoint, serial restart/force probes,
then an actual 56-to-64 capacity replay. The latter must reproduce the old
shared partial observations/births exactly, finish by the original deadline
and leave 512 MiB allocator headroom. Scientific execution is conditional on
all qualification gates passing. It then reruns the **two full division
paths from t=16.2**, retaining complete quality extrema/native histories,
and runs the eight missing chemistry references and original division audit.
The two accepted no-division paths/eight references are reused by hash.
No new history, scientific equation, precision or acceptance relaxation is
introduced. Data go to data4 `output/studies/whole-generation-formation-h1203-memory-recovery`.
The 223-file protocol SHA256 is
`cc88d8a408b06c36dac474ab58d68a2427f7ae2bc803ca1f5a112d71e3a97b23`.
At launch the service is active; qualification and scientific outcomes remain
pending. No additional history is queued.

At **18:08 EST**, both original 32-cell entry comparisons have passed exact
complete-state equality at every one of eight steps. The 56-cell comparison,
serial restart/force probes and actual remaining-birth capacity replay are
still pending. No scientific path or new result is accepted at this point.

Whole-generation formation pilot interrupted and reviewed,
**4 November 2026**:
[assessment](whole_generation_formation_assessment.md),
[read-only reconstruction](../archive/study-reviews/2026-11-04-whole-generation/review.json).
The service fails at **12:07:35 EST**, after **4 h 17 min 39 s**. Both
no-division paths, eight CPU references and twelve solver comparisons pass;
original full trajectories and endpoints reproduce exactly. The fine
division path completes 29 of 32 new births, reaching 61 cells, then runs
out of CUDA memory at t=20.30015625 during the attempted 61-to-62 birth.
The subsequent `Missing living addresses` error is a failed-state checkpoint
rejection after a partially mutated birth, not the initiating error. No
failure checkpoint exists. The refined division path, its chemistry
references, serial division checkpoint probes and division audit never run.
The read-only reconstruction verifies 213 pinned artifacts (5.54 GB).

The saved partial trajectory ends at t=20.25. Independently reconstructed
primary coexistence starts at 17.55 and confirms persistence at 18.60,
with both observations during active furrows and ten births between them.
Loose/strict intervals also overlap active cytokinesis. These are
single-clock observations, not accepted whole-generation formation. The
axis is 5.88% smaller than no division at the last common observation;
positive sister-excluded Moran I does not establish sorting or a new axis.
No daughter-retention or biological identity conclusion is promoted.

`count56.npz` at t=19.700390625 is the newest complete-state candidate,
newer than `latest.npz` at 19.2 with 50 cells. CPU schema/native-state checks
and live-state fingerprint matching pass; GPU restore/exact replay and
original-force validation remain missing. The successful synthetic
63-to-64 preflight used a fresh allocator and did not test repeated-birth
fragmentation. Next prerequisite is measured allocation repair and
actual-state recovery qualification before completing the missing paths
under unchanged scientific gates. This review edits no solver, overwrites
no production evidence and launches no recovery. One reused history remains
the replication unit.

Whole-generation formation pilot launched, **4 November 2026 at 07:49:50 EST**:
[fixed protocol](whole_generation_formation.md),
[launch record](whole_generation_formation_launch.json),
[preflight](../archive/study-runs/2026-11-04-whole-generation/preflight.json).
Service `embryo-whole-generation-h1203-20261104.service`, coordinator PID
821721, runs one GTX 1080 Ti path and two single-thread reference workers
under 48-GiB/no-swap service limits. All **63 focused CPU/GPU checks** pass,
including force agreement at every count 32 through 64, unchanged step/birth
equations and complete checkpoint schema. At both source clocks the declared
entry and eight-step no-division continuation exactly reproduce the original
fresh-regulatory solver. The serial full-checkpoint probe passes exact restart
and original-force comparisons; maximum effective-phase difference is 1.11e-16.

A synthetic full-grid capacity test completes a 63-to-64 birth and eight
subsequent steps with **8.943 GB peak GPU allocation**, retaining the old
force buffers during birth allocation. This is a memory/capacity reference,
not an accepted developmental trajectory or evidence of profile formation.
Validation compares complete states serially using lossless temporary phase
and carry snapshots. Successful scratch is removed; failed scratch is retained.
No scientific equation, precision, timestep or acceptance gate is changed.

Reuse the intact t=16.2, 32-cell material-feedback checkpoints of history
1203, already reconstructed and validated in the sparse-division experiment.
No new source reconstruction or independent zygote history is added. Select
every five-bit starting lineage, not a favorable subset. A fixed seed-1203064
permutation assigns all 32 due times from 16.5 to 19.6 at spacing 0.1, without
reading chemical state, geometry or onset. Daughters cannot redivide. Compare
with no further division at both original clocks through t=24; require all
32 new births by 20.7 without forcing cleavage or extending the window.
The intervention is one whole additional asynchronous generation, not
unrestricted proliferation or multigeneration inheritance.

Current scope: **four scientific GPU paths, sixteen independent CPU amount
references, twenty-four solver comparisons and two branch audits**. Source
validation runs first, then the no-division paths must pass and exactly
reproduce original full trajectories/native endpoints, normalizing only due
times, before the 32-to-64 arm begins. Record primary and secondary-threshold
formation overlap, all 128 delayed daughter observations with actual maternal
eligibility, whole-tissue/all-new-daughter qualification, and shape/organization.
No positive outcome is assumed and no successful-family subset will be selected.

New simulation data go to data4
`output/studies/whole-generation-formation-h1203`. Initial ETA **10–16 hours**
including controls, references and audits, to be updated from the first
completed division path. The final **141-file** manifest additionally pins
dynamically inherited reference equations/readers before service start;
this provenance finalization changes no preflight-tested physics or gates.
Protocol SHA256:
`e81244a65955b3e4ad148ff8540f1a16a16ff54e6b160793cfa4ee051e48d0c6`.
Startup is active in actual-source validation with no failure file; all
scientific paths and final acceptance remain pending. No further history is
queued.

History-1202 sparse-division formation replication completed and reviewed,
4 November 2026:
[assessment](formation_division_history1202_assessment.md),
[read-only saved-data reconstruction](../archive/study-reviews/2026-11-04-formation-division-1202/review.json).
The service exits successfully at **01:18:26 EST**, after **7 h 45 min 6 s**.
Both source preparations, all four scientific GPU paths, sixteen CPU
references, twenty-four solver comparisons and both branch audits complete
with aggregate acceptance. The read-only review verifies 254 pinned files
(13.02 GB) and reconstructs all four saved paths, timing and delayed daughter
classifications. The original no-division trajectories and full physical,
regulatory/native endpoint states reproduce exactly, normalizing only due
times. No production failure file is present.

Primary coexistence starts at t=18.30 and meets persistence at 19.35, during
the first and second furrows respectively. Actual births occur near 18.4501
and 19.5002, with one inside the onset-to-confirmation interval. Both clocks
and no-division controls give identical formation times at every threshold.
The stricter 0.15/0.85 threshold has onset 18.60 between furrows and confirms
at 19.65 after the final birth; retain the negative full-overlap outcome.

Mother `00000` gives two N-high daughters and `00010` two G-high daughters,
at both delayed readouts and all thresholds/clocks. Both mothers remain
intermediate at primary/strict thresholds before abscission, giving zero
eligible primary retention observations. At the looser threshold, two N-high
daughters are eligible and retained. All thirty unselected cells keep their
no-division endpoint classifications. Composition is 16:18 versus 15:17.

Selected-daughter trajectories pass, maximum log error 0.001165 against 0.01.
Whole-tissue qualification remains failed: division log error 0.012580 and
transient label disagreements for lineage `01100` at t=19.20 (looser) and
`10111` at t=22.65 (stricter). The no-division source retains its 0.013571
continuous discrepancy. These failures are not repaired by aggregate
acceptance. Endpoint axis ratio falls by 1.104%; Moran I without sisters
changes from -0.192326 to -0.132926, without establishing sorting or a new axis.

Primary overlap now has two existing independent developmental backgrounds,
1202/1203, using schedules aligned to known baseline onset. This is neither a
new zygote cohort nor sustained proliferation or autonomous identity. No new
simulation is launched or queued by this review. The next substantive gap
is continued division during formation rather than another selected-family
repeat; larger counts need adequate resolution, memory and method coverage.

Sparse cleavage-during-formation replication launched in history 1202,
3 November 2026 at **17:33:13 EST**:
[fixed protocol](formation_division_history1202.md),
[launch record](formation_division_history1202_launch.json),
[preflight](../archive/study-runs/2026-11-03-formation-division-1202/preflight.json).
Service `embryo-formation-division-h1202-20261103.service`, coordinator PID
666021, runs one GTX 1080 Ti path and two single-thread reference workers,
with 48-GiB/no-swap service limits. All **36 focused CPU/GPU checks** pass,
including inherited force calculations at counts 32/33/34, schedule-adapter
equivalence and complete checkpoint-schema checks. Both intact source
checkpoint probes at t=13.95 pass exact restart and original-force checks.

This tests a second independent developmental background already in the
1201–1203 cohort; it creates no new zygote history. Starting from the
unresolved t=16.2 entry, select nonsister mothers `00000` and `00010` by
lineage order, without later profiles. Their due times, 17.55 and 18.60,
retain the preceding pilot's offsets -0.75/+0.30 from the known baseline
primary onset (18.30). Compare with no further division through t=24.
The schedule is timing-aligned to existing baseline data, not a prospective
onset prediction, and will not be adjusted after results appear.

The source passes aggregate gates but fails individual-cell trajectory
qualification. Preserve that failure; formation, selected-daughter
qualification and whole-tissue individual trajectories remain separate
endpoints. No inherited identity is inferred from intermediate mothers.
Source reconstruction and actual-entry validation run first. The matched
no-division paths must then pass references/audit and exactly reproduce the
accepted original observations, full native state and occupied endpoint,
normalizing only due times, before the division arm starts. Complete scope:
**two source preparations, four scientific paths, sixteen CPU references,
twenty-four solver comparisons and two branch audits**.

New simulation data go to data4
`output/studies/formation-during-division-h1202`. Initial ETA **8–10 hours**
including preparations, references and audits, based on the preceding
7 h 42 min run. Protocol SHA256:
`851a8eda220deae80be1221f999f40f26ffba20ec41a05687fdbb807260d07e7`.
The 129-file production manifest pins all consumed inputs and inherited
adapters. An initial passing preflight was preserved and repeated after
finalizing that manifest; no scientific paths ran between validation attempts
and no numerical gates changed. This entry records launch, not a positive
scientific outcome; no larger cohort or sustained-proliferation arm is queued.

Startup verified at 17:33:58 EST: the fine source advances from t=13.95 to
14.0184375 (292 of 9,600 preparation steps), with no failure file. The service
is active with the registered 48-GiB/zero-swap limits and the intended GPU.
Actual-entry validation and all scientific paths/references/audits remain
pending; this progress is not a scientific result.

Sparse cleavage-during-formation pilot completed and reviewed, 3 November 2026:
[assessment](formation_division_assessment.md),
[read-only reconstruction](../archive/study-reviews/2026-11-03-formation-division/review.json).
The service exits successfully at **14:35:19 EST**, after **7 h 42 min 4 s**.
Both source preparations, four scientific GPU paths, sixteen CPU references,
twenty-four solver comparisons and two branch audits pass aggregate gates.
The review verifies all 250 pinned files (12.20 GB) and reconstructs the
registered outcomes without changing production arrays. No-division controls
exactly reproduce the accepted source observations and complete retained state,
normalizing only the declared due-time intervention.

Primary coexistence begins at t=17.55 and satisfies persistence at 18.60,
both during active cytokinesis, with a birth at about 17.7001 in between and
the final birth at about 18.7502. Timings match across clocks and with no
division at the 0.15 observation interval. The stricter threshold confirms
persistence at 19.05, after division; full temporal overlap is not
threshold-independent. All four selected daughters resolve to G-high at
both delayed readouts. Their mothers are intermediate at the primary
threshold before birth, leaving zero eligible primary inheritance observations.

Selected-daughter trajectories pass their separate gate, maximum log error
0.005153 against 0.01. The whole division branch still fails its categorical
trajectory gate: unselected lineage `11100` is intermediate in the fine run
and N-high in the refined run at t=18.00. This sole saved mismatch does not
qualify all individual transition times. Axis ratio changes by only -0.173%
relative to no division; sister-excluded Moran I increases by 0.003587.
This is one reused history with two prescribed mitoses, not an independent
cohort, sustained proliferation, autonomous identity or a new tissue axis.
No new simulation is launched or queued by this review.

Sparse cleavage-during-formation pilot launched, 3 November 2026 at 06:53:09 EST:
[fixed protocol](formation_division.md), [launch metadata](formation_division_launch.json),
[preflight](../archive/study-runs/2026-11-03-formation-division/preflight.json).
Service `embryo-formation-division-20261103.service` starts coordinator PID 597063, retaining the optimized
PyTorch/custom CUDA timestep and the 48-GiB/no-swap resource limits.

One reused history (1203 material feedback), no new independent history. The
entry is t=16.2 with 32 intermediate cells at all three thresholds. Lineages
`00000` and `00010` are selected lexicographically from nonsister unresolved
mothers, without using later profiles. Compare disabled further division with
fixed due times 16.8 and 17.85, allowing at most 34 cells. New daughters cannot
redivide. Continue to t=24, preserve complete amounts/corrections/budgets and
require both births by 20.7. Primary overlap requires sustained 0.2/0.8
coexistence onset and confirmation during active cytokinesis, before the last
new birth, at both clocks. Report other thresholds and negative/uninformative
outcomes without retiming the experiment.

All 25 focused checks pass, including inherited timestep/force/birth methods,
count-specific force tests, full checkpoint schema, independent reference
consistency, nonsister entry selection and timing classification. Both intact
active-generation-4 source checkpoints reproduce their saved observations and
pass exact restarted/uninterrupted and actual-state prefix probes. The 125-file
production manifest additionally pins the source occupied endpoints used by
the no-division reproduction gate; adding those inputs changed no equations,
code, tests or numerical outcomes. Protocol SHA256:
`ea7d703849e3cd336daf26ce3988374e939205be688974c046a8d3a3f4530226`.

The service first runs **two exact source reconstructions** from the accepted
t=13.8–13.95 checkpoints to16.2, followed by actual-entry original-versus-new
continuation and full checkpoint validation. These are preparation jobs, not
new scientific replicas. It then queues **four scientific GPU paths, sixteen
CPU references and two branch audits**, with one GPU path and two single-thread
reference workers. The no-division trajectory and full retained native state
must exactly reproduce the original accepted t=24 trajectory, normalizing only
the declared due-time intervention, before the staggered division arm begins.

Data go to data4 `output/studies/formation-during-division`. Initial estimate
**8–10 hours including preparation, references and audits**, conditional on
unchanged gates. A numerical pass need not imply successful overlap. This is
source preparation at launch; no new scientific outcome is accepted and no
larger cohort or 32-to-64 continuation is queued.

Source-reconstruction startup verified: the fine path advances beyond
t=14.1, with the first replayed observation matching the accepted source
exactly and all per-step physical checks passing. Actual t=16.2 validation
and scientific continuations remain queued behind both source preparations.
This is operational progress, not a new developmental result.

Post-pattern division pilot completed and reviewed, 3 November 2026:
[assessment](post_pattern_division_assessment.md),
[read-only saved-data reconstruction](../archive/study-reviews/2026-11-03-post-pattern-division/review.json).
The service exits successfully at 02:33:02 EST after 5 h 55 min 41 s.
All four GPU paths, sixteen CPU references, twenty-four solver comparisons
and both branch audits pass. The review verifies 229 pinned files (10.62 GB)
and reconstructs all four path summaries and delayed daughter readouts.
It matches the physical/chemical restart states exactly, allowing only the
declared due-time intervention at t=24; no production source or result changes.

Both selected mothers complete progressive cleavage near t=25.2001. All four
daughters retain maternal profiles at the registered t=26.25/28.35 readouts,
with matching labels at all three thresholds and both clocks. There are no
unresolved selected mothers or censored daughter observations; all daughter
labels remain stable through t=30. Maximum post-birth daughter clock log error
is 4.60e-4 against 0.01. Concentrations change relative to birth and matched
no-division mothers despite retained classes. Refined endpoint counts are
17:17 with division versus 16:16 without it. Axis ratio decreases by 0.536%;
Moran I excluding sisters changes by +0.001963, with little additional spatial
organization. This is one reused history (1203), two selected families and four
nested daughters: conditional profile retention across one division, with
autonomy, biological identity, ongoing-proliferation formation and generality
unestablished. No new simulation is launched and no next history is queued.

Post-pattern division pilot launched, 2 November 2026 at 20:37:18 EST:
[fixed protocol](post_pattern_division.md), [launch record](post_pattern_division_launch.json),
[preflight](../archive/study-runs/2026-11-03-post-pattern-division/preflight.json).
Service `embryo-post-pattern-division-20261103.service` runs coordinator PID 531034 under the existing
48-GiB/no-swap limits. One reused history, 1203 material feedback; no new
independent history. Select stable N-high lineage `00100` and G-high lineage
`00000`. Compare no division with two prescribed maternal divisions (32 to 34
cells), using both accepted clocks and continuing chemistry/mechanics from
24 to 30 without resetting states or cumulative budgets. The daughters do
not divide again. Record profiles one and three units after birth, alongside
matched no-division mothers; copied birth state alone is not retention.

All nineteen focused checks pass (seventeen GPU/CPU and two independent
reference-driver tests). The old adapter/count restrictions and force/update
equations remain unchanged. Both source clocks pass exact original-versus-new
continuation, complete native-history checkpoint roundtrip and force prefixes
(maximum effective-phase error 1.11e-16). The first preflight's scientific probes
passed but final hash packaging failed on a virtual PyTorch module path;
that attempt is preserved. A file-only metadata scan then permits the complete
preflight to pass without changing equations or gates. Production protocol
SHA256: `5e9367cb15b4337a92b71ddc3c8f422ef4ff031a38fd841fd500648fbebc1ea8`; 116 directly relevant pinned inputs/code files.

Run four GPU trajectories, sixteen independent Radau/BDF references and two
saved-data audits. The no-division pair/references/audit must pass before the
division arm starts. Both new cleavages must finish by 27 or stop without a
forced split or automatic extension. Outputs are on data4 under
`output/studies/fresh-regulatory-post-pattern-division`. Initial estimate is
5–7 hours including audits, conditional on physical/numerical gates. This
launch establishes no new retention or identity result; no larger cohort or
32-to-64 continuation is queued.

Production startup verified at 20:38:53 EST: the first no-division/fine
path passes its exact checkpoint/restart and original-force prefix (effective
phase error 1.11e-16), then reaches t=24.075703125 after 323 continuation
steps. Service remains active with no failure record. This is operational
progress, not a completed scientific outcome.

History 1203 completed and reviewed, 2 November 2026, 18:14:49 EST:
[assessment and cohort synthesis](fresh_regulatory_history1203_assessment.md).
All eight GPU paths, 32 CPU references and four branch audits pass aggregate
gates. Every condition ends with 16:16 profiles. Polarity reduces conductance
by 8.5795% without preventing formation; material feedback increases correlation
excluding sisters to +0.03762, but this is not broad sorting or a new axis.
Only the material branch passes the additional continuous and categorical
individual-cell trajectory gate. The reserved 1201–1203 cohort is closed;
profiles form after the final division in all three histories, so none supplies
an eligible resolved-mother inheritance observation. The next declared test
is the [two-family post-pattern division pilot](post_pattern_division.md),
using the qualified material branch of 1203 rather than another fresh history.

Reserved history 1203 launched, 1 November 2026 EST / 2 November UTC:
[protocol](fresh_regulatory_history1203.md),
[launch record](fresh_regulatory_history1203_launch.json),
[preflight](../archive/study-runs/2026-11-02-fresh-regulatory-1203/preflight.json).
At 20:21:32 EST (01:21:32 UTC), service
`embryo-fresh-regulatory-h1203-20261102.service` starts coordinator PID 326054.
This is the third and final reserved history: eight new GPU trajectories and
32 CPU references, with a fresh baseline and matched material, polarity and
combined conditions. One GPU path runs at a time; two single-thread CPU workers
perform the eight references after each pair, followed by an independent audit
before the next condition begins. No further history is queued.

All fourteen focused tests pass, including actual grid-120 starting states,
matched inputs within history 1203, distinct random states/cycle draws from
both 1201 and 1202, false-gate preservation and memory-bounded reference checks.
The complete accepted history-1202 polarity audit replays exactly apart from
its timestamp and auditor source hash. The scientific auditor and reference
worker are byte-identical to the preceding stage. The protocol pins 806
artifacts; a saved-protocol comparison confirms only output root and history
seed differ from the preceding model configurations. The launcher performs
the full file-integrity scans before handing work to the background service.

Data are saved under data4 `output/studies/fresh-regulatory-h1203`.
Retain the same PyTorch/custom CUDA backend, t=0–24 window, 32-cell cap,
timestep pair, physical and conservation checks, strict solver references and
48-GiB/zero-swap service limits. Initial runtime estimate is 22–26 hours including
references/audits, conditional on the gates passing, based on history 1202's
22.7-hour completion. No new outcome is accepted at launch. This replication
does not add divisions after profile formation or qualify biological identity.

The first control/fine trajectory passes its actual initial checkpoint probe:
exact restored/uninterrupted state, original-force agreement and independent
NumPy-force agreement, with maximum effective-phase discrepancy 1.11e-16.
Its first progress record reaches t=0.578671875 after 2,469 steps in thirty
seconds. The service is active, the GTX1080Ti is computing, and no failure file
is present. This is a successful startup check, not a completed trajectory or
an accepted scientific result.

History 1202 completed and independently reviewed, 1 November 2026 EST /
2 November UTC: [assessment](fresh_regulatory_history1202_assessment.md).
The coordinator finishes at 19:09:36 EST (00:09:36 UTC), with eight GPU paths,
32 CPU references and all four branch audits accepted at the aggregate level.
The review reproduces the summaries from 1,288 saved observations, verifies
156 small pinned files and checks branch/final report hashes. All 48 native
solver comparisons pass, maximum 2.0502e-6 against 1e-5.

All conditions preserve primary onset t=18.30 and the same final 15:17 lineage
assignments. Polarity reduces endpoint conductance by 9.15% and combined
feedback by 8.47%, while axis changes remain below 0.322%. Moran I without
sisters remains negative. Individual-cell trajectories remain unqualified;
all mothers divide while intermediate, leaving zero eligible inheritance
observations. The next authorized stage is the final reserved
[history 1203](fresh_regulatory_history1203.md), with a new baseline and the
same four conditions, two timesteps and branchwise audits. This paragraph
records the preceding completion, not a new history-1203 result.

Reserved history 1202 launched, 31 October 2026 EDT / 1 November UTC:
[protocol](fresh_regulatory_history1202.md),
[launch record](fresh_regulatory_history1202_launch.json),
[preflight](../archive/study-runs/2026-11-01-fresh-regulatory-1202/preflight.json).
At 21:28:48 EDT (01:28:48 UTC), service
`embryo-fresh-regulatory-h1202-20261101.service` starts coordinator PID 143236.
Eight new GPU trajectories and 32 CPU references are queued in control,
material, polarity and combined order. Each two-clock branch must pass eight
references and an independent audit before the next begins. This adds one
independent history; 1203 is not queued.

Fourteen focused tests pass, including unchanged configurations except seed,
matched actual grid-120 starting states across all branches/clocks, different
history-specific random inputs, failed-gate preservation and reference streaming.
The entire accepted history-1201 polarity audit replays exactly except its
timestamp and auditor source hash. All eight initial signatures are pinned and
rechecked by the live worker. The new protocol pins 530 artifacts; its baseline
starts from a fresh zygote, with no inherited geometry or chemical profile.

Use the same PyTorch/custom CUDA solver, parameters, timestep pair and t=0–24
window with the 32-cell cap. One GPU path and two CPU reference workers are
scheduled, with the existing memory limits. New arrays go to data4 under
`output/studies/fresh-regulatory-h1202`. The initial estimate is 21–24 hours
including references/audits, based on the preceding history and conditional
on passing checks. No new scientific outcome is accepted at launch.

The first control/fine trajectory passes its actual initial checkpoint probe:
exact restored/uninterrupted state, original-force agreement and independent
NumPy-force agreement, with maximum effective-phase discrepancy 1.11e-16.
The background service remains active and no failure file is present.

Fresh history-1201 mechanical comparison completed and reviewed,
31 October 2026: [assessment](fresh_regulatory_mechanics_assessment.md).
The continuation finishes at 23:14:40 UTC / 19:14:40 EDT, with all six feedback
paths and 24 references complete, including reused material runs. All three
independent branch audits grant aggregate acceptance. The reporting recovery
works; original failed attempts remain preserved. The review checks final
assessment/audit hashes and reproduces the main saved-array measurements across
966 observations. All 36 solver/tolerance comparisons pass, maximum 1.856e-6.

All conditions retain primary onset t=18.15 and the same final 16 N-high/16
G-high lineage assignments. Polarity reduces endpoint conductance by about
9.5%, combined feedback by about 8.5%; material feedback raises it about 1%.
Axis changes are below 0.2%, and Moran I remains negative without sister
contacts. The tested contact remodeling does not suppress formation in this
fresh regulatory history. Cell-specific trajectory qualification still fails;
all mothers divide while intermediate, so inheritance has no eligible cases.
The next bounded experiment is the reserved history 1202, with a new baseline
and all matched controls. History 1203 follows a separate assessment.

Polarity and combined controls resumed with validated audit serialization,
31 October 2026: [continuation protocol](fresh_regulatory_mechanics_continuation.md),
[launch](fresh_regulatory_mechanics_continuation_launch.json),
[preflight](../archive/study-runs/2026-10-31-fresh-regulatory-mechanics-continuation/preflight.json).
At 08:38:54 EDT, user service
`embryo-regulatory-mechanics-continuation-20261031.service` starts coordinator
PID 82543. Only the four previously unrun polarity/combined paths and sixteen
CPU references are queued; the two accepted material paths, eight material
references and feedback-off baseline are reused. All remain one history, 1201.
The original failed attempts and their pinned source files are preserved.

All nineteen targeted tests pass, including actual grid-120 starts for both
branches at both clocks, remaining-job inventory, memory-bounded reference
checks, false-gate preservation and output isolation. The complete material
audit replay exactly matches every accepted review field except its generation
timestamp. The scoped writer converts only NumPy scalars; the original scientific
auditor, equations, GPU backend and thresholds are unchanged. The new protocol
pins 384 artifacts. Each branch must pass its two trajectories, eight references
and independent audit before the next branch starts.
The first polarity/fine path passes its initial original-force, NumPy-force and
exact-restart checks, then reaches t=0.610078125 after 2,603 steps in its first
thirty-second progress record. No new path has completed at this launch check.

New output is on data4 under `output/studies/fresh-regulatory-mechanics-continuation`.
One GPU path runs at a time on the GTX1080Ti, followed by two fresh single-thread
CPU workers. Based on the completed material pair (98/193 minutes) and references,
the continuation initially estimates 11–13 hours including audits, conditional
on the gates passing. Independent histories 1202/1203 remain unqueued; no new
biological result is accepted at launch.

Material-feedback branch reviewed after the audit reporting failure,
31 October 2026: [assessment](fresh_regulatory_material_assessment.md),
[completed independent audit](../archive/study-reviews/2026-10-31-fresh-regulatory-material/review.json),
[output-only execution record](../archive/study-reviews/2026-10-31-fresh-regulatory-material/execution-record.json).
Both material GPU paths and all eight chemical references completed. The
coordinator stopped at 23:46:43 EDT on 30 October when a NumPy boolean could
not be serialized in `pairs/clock.json`; polarity and combined never started.
The full stage remains failed/incomplete at 2/6 paths and 8/24 references,
with no live workers. Its failed status, protocol, launch and log are preserved.

A separate read-only audit adapter converts NumPy scalars and redirects only
the two report destinations. The pinned scientific auditor and its gates are
unchanged. The audit passes all twelve native solver/tolerance comparisons
(maximum 1.856e-6 against 1e-5), the full aggregate mechanics-clock comparison,
and raw-array/birth/budget/provenance checks. It verifies 300 protocol/source
pins and 65 result artifacts. This grants scoped aggregate acceptance to the
finished material branch, not completion of the full study or qualification
of individual-cell trajectories (maximum homologous log discrepancy 0.03133).

In fresh history 1201, material feedback leaves primary onset at t=18.15 and
all final profile assignments at 16 N-high/16 G-high, matching feedback off.
Total conductance increases about 1.01%; endpoint axis ratio changes only
0.028–0.034%. Moran I increases but remains negative after excluding sister
contacts. The result supports modest contact reweighting, without demonstrated
broad sorting or an additional axis. All mothers remain intermediate at their
division, so there are no eligible inheritance observations. Next recover the
reporting/continuation step and run the remaining polarity and combined pairs;
this review launches no jobs and repeats no integrations.

Matched mechanical controls restarted after a signature serialization fix,
30 October 2026: [execution amendment](fresh_regulatory_mechanics_controls_restart.md),
[restart launch](fresh_regulatory_mechanics_restart_launch.json),
[preflight](../archive/study-runs/2026-10-30-fresh-regulatory-mechanics-restart/preflight.json).
The 18:24 launch stopped before integration: the new initial-state comparison
treated live integer lineage keys and saved JSON string keys as different.
At grid 120, every other signature field matches exactly, and serialization
normalization restores exact equality. The failed attempt, sources, protocol,
status and log are retained. No physical/numerical gate or model changed.

All 34 restart checks pass, including the regression and an actual grid-120
live-versus-saved baseline comparison. At 18:26:35 EDT,
`embryo-fresh-regulatory-mechanics-restart-20261030.service` starts coordinator
PID 33741, with the material/fine path first. The new protocol pins 300 artifacts,
including the failed attempt. All six GPU paths and twenty-four references
remain planned, with the original branch-by-branch audits and stopping gates.
The active output root is data4
`output/studies/fresh-regulatory-mechanics-controls-restart`.
The initial exact-restart, original-force and NumPy checks pass; the first
saved progress record reaches t=0.633046875 (2,701 steps) after thirty seconds.
The 16–20-hour initial runtime estimate remains conditional on all gates passing.

Matched fresh-regulatory mechanical controls launched, 30 October 2026:
[bounded protocol](fresh_regulatory_mechanics_controls.md),
[launch record](fresh_regulatory_mechanics_launch.json),
[preflight](../archive/study-runs/2026-10-30-fresh-regulatory-mechanics/preflight.json).
At 18:24 EDT, user service `embryo-fresh-regulatory-mechanics-20261030.service`
starts coordinator PID 33397. The pinned stage adds material, polarity and
combined branches in history 1201, each at dt=0.000234375 and 0.0001171875,
from the same unpatterned zygote to t=24 / 32 cells. The qualified feedback-off
pair is reused. This is one independent history; histories 1202/1203 are not
queued. The tiny-input assay remains closed.

All 32 focused preflight checks pass, including GPU feedback wiring, original
force/restart tests, streaming-reference checks and independent reconstruction
of the baseline observations and all 31 birth maps for both saved solvers.
The obsolete dense-reference workflow test is excluded explicitly; its
replacement is the accepted memory-bounded reference adapter. One preliminary
preflight caught a new audit array-shape mismatch; this was corrected before
the protocol was frozen. Production equations and previously pinned sources
remain unchanged. The final protocol pins 288 inputs/source artifacts.

Run one GPU path at a time on the GTX1080Ti. Each branch pair is followed by
eight independent Radau/BDF integrations with two fresh single-thread CPU
workers and a saved-array review before advancing to the next branch. The
complete stage has six new GPU paths and twenty-four new CPU references.
Original numerical/physical gates remain in force. All new data are under
data4 `output/studies/fresh-regulatory-mechanics-controls`; the service has
a 48-GiB aggregate memory limit and no swap. Prior baseline runtimes suggest
roughly 16–20 hours for the complete stage including references, conditional
on passing each branch's gates; this is an initial estimate, not a live-rate
forecast. No new scientific result is accepted at launch.

Tiny-input experiment complete: concentration sensitivity without an endpoint-profile change, 30 October 2026:
[assessment](fresh_regulatory_tiny_input_assessment.md),
[independent audit](fresh_regulatory_tiny_input_assessment.json),
[verified summary](../archive/study-reviews/2026-10-30-fresh-regulatory-tiny-input/completed-summary.json).
The six recovered integrations and both queued audits finish at 15:16:36 EDT,
about 22 minutes after restart. All ten new integrations and six reused
references are present; no workers remain. All 24 native-knot solver/tolerance
comparisons pass (maximum 3.863e-6 against 1e-5), as do all eight aggregate
geometry-clock comparisons. Recovery workers peak at 1.15 GiB for fine geometry
and 2.20 GiB for refined geometry. The original OOM records remain preserved.

The registered continuous sensitivity criteria pass in one fresh history, 1201,
with feedback off: peak SD(log N) changes are 0.028614/0.028775 and peak
log-distribution distances 0.055802/0.055881 for the two geometries, above the
0.01 floor and fivefold uncertainty requirement. All sixteen records retain
the same final 16 N-high/16 G-high profiles and lineage assignments at every
threshold. Primary onset stays t=18.15. The loose-threshold delay is 0.15,
below the fixed 0.30 floor; no onset effect is resolved. Transient cell-time
assignment changes do not agree across geometry clocks and remain descriptive.
There are zero eligible resolved mothers, so inheritance remains untested.

The saved-array audit verifies 267 files and the recovery audit 277; the current
review rechecks 103 consumed/provenance artifacts and reconstructs all
observation-level continuous effects. This supports bounded aggregate sensitivity,
not general identity, autonomous memory, polarity causality or a population rate.
Close the input assay. Next assess matched mechanical branches in history 1201,
then reserved independent histories; no new jobs are launched here.

Tiny-input recovery launched after exact execution validation, 30 October 2026:
[execution amendment](fresh_regulatory_tiny_input_recovery.md),
[launch](fresh_regulatory_tiny_input_recovery_launch.json),
[full-path validation](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input-recovery/validation.json).
At 14:54 EDT, user service `embryo-regulatory-tiny-memory-20261030.service`
starts coordinator PID 23562. Exactly six missing integrations are queued to
two single-thread CPU workers, each case in a fresh process. Four completed
new records and six reused baseline references remain unchanged. The four
interrupted partial folders and stale status are archived with hashes. All
new simulation/validation arrays reside on data4; the local validation path
is a symlink to that storage.

Two sources of memory growth were addressed: retention of whole-epoch internal
states/interpolants, and allocation retention in this installed NumPy 2.4.0
`diag` construction. A local probe retains 26,320,365 bytes after 10,000 original
calls versus 64 bytes for equivalent indexed diagonal assignment. A first
streaming-only validation was stopped and preserved when the additional growth
was detected. The final adapter retains all native outputs and checks every
accepted internal state, using the original equation bytecode with only that
scoped diagonal allocation substitution. No global NumPy or GPU code is changed.

All 29 focused tests pass. Complete fine-geometry tiny-input paths for both
Radau and BDF reproduce the original native arrays, samples, impulse, solver
counters and numerical checks exactly (maximum log difference zero). They
check 377,923 and 621,743 internal states respectively. Peak resident memory
is 1.1484 and 1.1482 GiB; runtimes are 531.7 and 256.5 seconds. These are
execution-equivalence checks, not new histories or a controlled speedup estimate.

The original 219 pins and scientific protocol remain unchanged. Recovery uses
a 24 GiB aggregate RAM limit and a 12 GiB per-worker virtual-memory limit;
reaching a limit fails execution rather than changing accuracy. After all six
cases finish, an additional provenance/internal-check audit precedes the
unchanged independent 16-record audit, including all 24 within-arm comparisons
and geometry-clock/effect-size checks. No sensitivity result is newly accepted,
and no next scientific study is queued.

Tiny-input study interrupted by global OOM; partial review, 30 October 2026:
[review](fresh_regulatory_tiny_input_interim_review.md),
[saved checks](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input/interim-review.json),
[kernel/service evidence](../archive/study-runs/2026-10-30-fresh-regulatory-tiny-input/oom-evidence.json).
Four of ten integrations complete before an OOM kill at 13:55:57–59 EDT.
The killed worker had about 15.4 GiB anonymous resident memory. The remaining
six references and full audit are absent; no study process remains. All 219
protocol pins and completed output hashes verify, and all thirteen available
native comparisons pass (maximum 3.863e-6; fine perturbed Radau/BDF 1.962e-7).

On the fine geometry, both tighter solvers preserve final 16:16 profiles and
cell assignments. Primary onset remains t=18.15; loose onset is delayed by 0.15,
below its registered 0.30 floor. Continuous concentrations change: final
SD(log N) decreases by 0.01836 and maximum distribution distance is 0.05580.
This is provisional within-geometry sensitivity, pending the missing tolerance
and geometry-clock checks. No resolved mothers or inheritance observations are
added. Recommend memory-bounded native sampling with accepted-step auditing,
validated against saved references, then only the six missing cases with fewer
workers/fresh processes. Pinned code and original output remain untouched;
this review does not relaunch the study or promote a ledger claim.

Fresh regulatory tiny-input control launched, 30 October 2026:
[fixed design](fresh_regulatory_tiny_input.md),
[launch](fresh_regulatory_tiny_input_launch.json).
At 13:33 EDT, user service `embryo-regulatory-tiny-input-20261030.service`
starts coordinator PID 11308 with four single-thread CPU workers. Ten new
integrations and six reused baseline references cross both recorded geometry
clocks, zero/tiny input, Radau/BDF and 1e-12/1e-13 tolerances. One 1e-6
mean-daughter-N amount moves from lineage 1 to lineage 0 immediately after the
first ordinary birth map. Geometry, G, ligand, budgets and capacities are
unchanged at the input; chemistry continues through all later divisions.

Mechanical feedback is off, so chemistry replay can reuse the native moving
geometry without another GPU run. This is the same history 1201, not a new
history or a frozen-geometry assay. Sixteen focused tests pass, including a
31-division synthetic workflow and rejection of a conserved but incorrectly
sized impulse by the independent auditor. Four actual-event concentration
checks pass on both saved geometries, maximum discrepancy 6.20e-14. The protocol
pins 219 files. All 24 within-arm reference comparisons, aggregate clock checks,
budget/birth/impulse reconstruction and effect-size assessment are queued in a
separate saved-array audit. Data go to data4 `studies/fresh-regulatory-tiny-input`.
No additional input, mechanical branch or independent history is automatically
queued; no manuscript or previous simulation files are changed.

Finer regulatory reference confirmation completed and reviewed, 30 October 2026:
[assessment](fresh_regulatory_reference_confirmation_assessment.md),
[independent audit](fresh_regulatory_reference_confirmation_assessment.json).
The resumed Radau solves and queued review finish at 12:40:46 EDT, after
16 min 17 s of resumed work. The service exits successfully. All 28 refined
reference comparisons pass, maximum 4.182e-6 against 1e-5; the finest new
Radau/BDF discrepancy is 1.278e-7. The audit verifies 206 files, and this review
rechecks audit/protocol/source hashes, completed BDF preservation and interrupted
artifacts. Reuse of the full passing fine-geometry ladder and original aggregate
mechanics checks permits scoped aggregate acceptance for history 1201 feedback
off. The original two failed studies remain unchanged.

Both clocks retain 16 N-high and 16 G-high endpoints. Primary profile coexistence
starts at t=18.15 and is confirmed at t=19.20, after the final division near
t=15.35. No mother has a resolved profile at division; inheritance has zero
eligible observations. Cell-specific trajectory agreement remains unqualified.
The next registered scientific control is the single 1e-6 amount-conserving N
redistribution at the first division, followed by matched branches and independent
histories. No new simulation or manuscript revision was made during this review.

Interrupted finer confirmation relaunched, 30 October 2026:
[resume scope](fresh_regulatory_reference_confirmation_resume.md),
[launch](fresh_regulatory_reference_confirmation_resume_launch.json).
At 12:24 EDT, user service
`embryo-regulatory-confirmation-resume-20261030.service` starts coordinator
PID 8557 with two single-thread CPU workers for only the missing Radau cases.
The two completed BDF cases are reused after hash checks. The resume preserves
the original protocol and all 192 pins, archives incomplete folders and stale
status, and records the preserved-file hashes separately. Six focused
confirmation checks pass before launch. Both missing integrations restart from
their prescribed initial state; tolerances, geometry and acceptance limits are
unchanged. The original 28 comparisons and independent audit are queued after
the solves. No GPU or additional scientific job is queued, and the service does
not retry failures automatically.

Finer CPU reference confirmation interrupted; partial review, 30 October 2026:
[review](fresh_regulatory_reference_confirmation_interim_review.md),
[saved-data checks](../archive/study-reviews/2026-10-30-fresh-regulatory-confirmation/interrupted-partial-review.json).
The coordinator and study workers are absent. Two BDF cases finish around
11:19 EDT; the two Radau cases have only progress through t=15.3531. No
exception or termination cause is recorded, and the saved running status is
stale. All 192 protocol pins and completed-array hashes verify. All fifteen
available comparisons among six references pass, maximum log discrepancy
4.18172e-6 against 1e-5. Thirteen comparisons and the final audit remain
outstanding. The new BDF references preserve 16:16 endpoints, primary onset
t=18.15 and zero eligible resolved maternal profiles at division. No final
acceptance or new scientific claim follows. Resume only the two missing
Radau cases with preserved partial artifacts, then complete the original
comparison/audit design. No simulation was relaunched by this review.

Finer CPU reference confirmation launched, 30 October 2026:
[fixed design](fresh_regulatory_reference_confirmation.md),
[launch](fresh_regulatory_reference_confirmation_launch.json).
PID 2287830 started at 11:12 EDT with four single-thread CPU workers. Four new
refined-geometry references at rtol=1e-13 / concentration-scaled atol=1e-15
cross Radau/BDF with the original two maximum steps. They will be compared
against the four existing 1e-12 references on every native knot; all 28 pairs
must pass the unchanged 1e-5 limit. The fine geometry's complete passing ladder
is reused by pinned evidence. Twenty-four focused tests pass; 192 files are
pinned before launch. New output is under data4
`studies/fresh-regulatory-reference-confirmation`.

The adapter changes only the worker's process-local output directory and restores
it on exit; equations and integration code remain unchanged. The separate
saved-array audit is automatically queued, including budget/event checks,
concentration/profile agreement and maternal profiles at division. No GPU or
cohort job follows automatically. Both original failed studies remain failed.
If this bounded confirmation fails, investigate geometry-interval integration
instead of automatically increasing precision again.

CPU reference recovery completed and reviewed, 30 October 2026:
[assessment](fresh_regulatory_reference_recovery_assessment.md),
[saved-array audit](fresh_regulatory_reference_recovery_assessment.json).
All sixteen integrations complete; the queued review ends at 11:01 EDT and
verifies 182 files. Individual positivity, budget, event and online checks pass.
The fixed ladder remains failed: 47/56 pairwise native-knot comparisons pass;
all nine failures involve the refined geometry's BDF references at rtol=1e-11.
The maximum step-sensitivity difference is 2.386e-5 against the unchanged 1e-5
limit. All six finest-level pairs per geometry pass, with maxima 5.971e-6 and
4.182e-6. This finest-only diagnostic does not retroactively accept the ladder.

All sixteen references preserve the corresponding GPU profile labels, 16:16
endpoints and onset times. Event samples confirm that all dividing mothers are
intermediate, leaving no eligible inheritance observations. Original GPU
cell-specific trajectory limitations remain. The next recommended bounded check
is four 1e-13/1e-15 CPU references on the refined geometry, compared with its
existing 1e-12 references and the same gates. No next test or GPU job was
launched during this review, and the manuscript's completed Results are unchanged.

Interrupted CPU reference ladder resumed, 30 October 2026:
[resume scope](fresh_regulatory_reference_resume.md),
[launch](fresh_regulatory_reference_resume_launch.json).
The earlier coordinator and workers were absent with twelve complete results
and four progress-only cases; no termination cause was recorded. PID 2282915
resumes the four refined-geometry, tighter-tolerance cases at 10:51 EDT with
four single-thread CPU workers. The twelve completed integrations are reused
after hash checks. Partial folders and stale status are archived before reruns;
the original pinned protocol and gates remain unchanged. The separate saved-data
review is queued after collection, including on numerical failure.

All 28 fine-geometry comparisons pass, maximum log discrepancy 6.832e-6. The
refined-geometry strict-tolerance BDF maximum-step comparison is already known
to fail at 2.386e-5 against 1e-5. The fixed recovery ladder therefore remains
unaccepted; completing its finest cases is diagnostic, not permission to drop
the failing setting. No GPU or new scientific cohort job is queued.

Fresh regulatory CPU reference recovery launched, 30 October 2026:
[fixed design](fresh_regulatory_reference_recovery.md),
[launch](fresh_regulatory_reference_recovery_launch.json).
PID 2261584 started at 09:29 EDT with four single-thread CPU workers. Sixteen
integrations cross both saved GPU geometries, Radau/BDF, tolerances
1e-11/1e-13 and 1e-12/1e-14, and maximum steps 0.01875/0.0046875. Every native
geometry sample and division map is retained. Eighteen focused numerical tests
pass, and the protocol pins 132 files. All new numerical output is under data4
`studies/fresh-regulatory-reference-recovery`; no GPU trajectory or cohort branch
is rerun. The original failure, 1e-5 solver/tolerance gate, 0.001 online gate and
all event/budget thresholds remain unchanged. A separate saved-array review is
required before accepting the recovery. The original cell-specific trajectory
limitation and absence of eligible inheritance observations remain in force.

Fresh regulatory pilot reviewed, 30 October 2026:
[assessment](fresh_regulatory_pilot_assessment.md),
[saved-data review](fresh_regulatory_pilot_assessment.json),
[provisional figure](../archive/study-reviews/2026-10-30-fresh-regulatory-pilot/pilot-review.png).
History 1201 feedback-off trajectories both finish t=24 with 32 cells and 31
completed divisions. The run ends at 03:57 EDT after 4 h 54 min with a failed
independent chemistry gate. All four Radau/BDF comparisons and all four
same-solver tolerance comparisons exceed 1e-5; the tighter solver differences
are 1.35e-5 and 2.32e-5. Aggregate GPU timestep checks and online conservation
pass. The separate review verifies 100 protocol pins and 146 files overall,
reconstructing reported measurements and native reference differences without
rerunning or changing the simulations. No scientific acceptance is granted.

Both provisional endpoints contain 16 N-high and 16 G-high cells at all three
thresholds. Primary sustained coexistence starts at t=18.15, after the last
division near t=15.35. All 62 daughter observations have intermediate mothers,
so there is no eligible inheritance comparison. Seven transient threshold
disagreements and maximum homologous log error 0.03252 preclude cell-specific
trajectory qualification. Raw endpoint Moran's I is +0.0593, but −0.2481 after
sister contacts are removed. The next step is a separately recorded CPU-only
reference recovery using the saved native geometry; no new GPU or cohort path
was launched during this review. Original failed outputs and protocol remain
untouched, and these observations are not promoted to manuscript Results.

Manuscript consolidated, 29 October 2026:
[source](../manuscript/sections.md), [PDF](../manuscript/main.pdf),
[editorial evidence check](../manuscript/current_evidence_verification.json),
[build validation](../manuscript/build_validation.json).
The revised abstract, methods, results and discussion distinguish three fresh
GM histories from mature-reset controls and regulatory assays reusing history
1101. They include the amount-based regulatory equations, inherited secretion
and uptake capacities, one-generation profile retention, the negative matched
pulse-response result and the common-ligand input/state comparison. Negative
sorting and additional-shape results and kinetic sensitivity remain explicit.
The fresh regulatory pilot is prospective and contributes no completed result.
Eighty-three editorial checks verify report tables, scope wording, citations and
figure copies against 52 pinned files; this is not a new raw-data audit or a
promotion of a scientific claim. The rebuilt 27-page PDF includes three figures
and 33 cited references. The previous manuscript is preserved in
`manuscript/archive/before-regulatory-update-2026-10-29/`; alternate introduction
drafts are unchanged. Simulation code and running jobs were not changed.

Fresh regulatory development pilot launched, 29 October 2026:
[registered design](fresh_regulatory_development.md),
[configuration](fresh_regulatory_config.json),
[launch](fresh_regulatory_launch.json),
[history inventory](fresh_regulatory_seed_inventory.json).
PID 2126898 started at 23:02:41 EDT on the dedicated GTX1080Ti. The coordinator
executes history 1201, feedback off, from one unpatterned cell to a cap of 32,
over the fixed interval t=0–24 at dt=0.000234375 and 0.0001171875. Regulation
runs continuously; daughter timers remain active; no chemical pattern or
partition noise is supplied. New data are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-pilot`.
The matched material, polarity and combined controls and histories 1202/1203
remain planned, not launched. The coordinator stops after the first paired pilot
and its independent native-geometry chemistry audits for a separate assessment.

The new named adapter reuses the existing Torch amount equations and CUDA
mechanics/geometry/polarity/furrow kernels. It removes the one-generation
restriction only in this adapter and keys lifetime/orientation draws to lineage
addresses, preserving matched random inputs across future controls. Historical
modules, protocols and their qualifications are unchanged. Forty-three focused
tests pass. A temporary 120-cubed fresh-state preflight has exact checkpoint
replay and effective-phase disagreement of 1.11e-16 against both the original
CUDA force and a NumPy mechanical step. An initial preflight reporting error
(passing Torch tensors to a NumPy reduction) was fixed and regression-tested
before freezing or launching production. These are bounded checks, not a claim
that the new developmental scope is already qualified.

The protocol pins 100 sources/inputs and records the numerical environment.
The inventory finds no use of 1201/1202/1203 in 598 accessible configuration,
protocol and launch files. The old data2 study path returns an I/O error and is
explicitly recorded as unverified; data4 is accessible with about 3.1 TiB free.
All subsequent formation, inheritance and shape interpretations await the
registered physical, numerical and saved-data checks. Profile coexistence is
not yet evidence of biological cell identity.

Common-ligand control completed and reviewed, 29 October 2026:
[design](common_ligand.md), [completed assessment](common_ligand_assessment.md),
[saved-array audit](common_ligand_review.json),
[recovery launch](common_ligand_recovery_launch.json).
Sixteen imposed ligand histories reuse history 1101, families 30/23, mother and
daughter environments, both mechanics branches and source clocks. Each drives
the same N-high and G-high starting pairs plus its own source-state validation.
The original preparation initially encountered metadata-hash lookup differences
and reused-data symlinks; these were corrected before protocol freezing. The
original execution then stopped after twelve seconds on exact dense-budget
reproduction, before accepting any scientific result. A diagnostic found equal
internal integration paths and concentrations, but three mother budget samples
differing by at most 3.55e-15 under a different interpolation matrix width.
That failed attempt is retained under `studies/common-ligand`.

The [separate sampling recovery](common_ligand_sampling_recovery.md), PID 2119306,
ran from 22:32:59 to 22:33:33 EDT in 33.8 seconds with eight one-thread CPU workers.
It restores original-grid interpolation batching without changing integration,
equations or scientific gates. All 496 integrations complete and all sixteen
cases pass. Twenty-one focused tests pass. The saved-data audit checks 67 pinned
inputs/source files and 32 output hashes; maximum solver, self-replay, input-grid,
interpolation and source-clock log discrepancies are respectively 4.22e-8,
1.53e-4, 1.31e-4, 1.10e-4 and 3.62e-5. New compact output is about 7.9 MB on data4.

All eight paired-clock common-input comparisons retain large continuous state
separation. All eight fixed-state input comparisons also pass, with a
recipient-dependent sign. In the G-high recipient context, identical N-high
starts end at N=7.072/7.215 with mother inputs and 8.229/8.342 with daughter inputs.
Mother profiles are intermediate at the primary threshold and N-high at the
looser threshold. Both intracellular starting state and ligand history matter
over twelve units. No ligand-free identity, stable attractor, division-specific
cause or new independent history is established. The previous negative
pulse-response result is unchanged. Close this bounded control; no further job
was launched. Fresh regulatory development and independent histories remain open.

Daughter-response recovery completed and reviewed, 29 October 2026:
[final saved-data review](daughter_response_final_review.md),
[review data](daughter_response_final_review.json).
Production completed at 22:02:31 America/New_York, after 19.2 minutes of recovery.
All four no-division GPU paths, two paired-clock comparisons, sixteen independent
control-reference integrations and 144 frozen cases / 576 adaptive integrations
pass their registered numerical gates. The failed original attempt is preserved.
The final review verifies 346 pinned inputs/sources and 465 unique file hashes,
recomputes both response screens and categorical outcomes from saved arrays,
and checks stored control diagnostics and native reference comparisons.

The primary outcome is negative under the fixed 0.01 effect floor: daughter
crossed-minus-native response magnitudes are 0.00168–0.00229; undivided-mother
effects 0.00405–0.00641; native daughter-minus-mother effects 0.00332–0.00658.
None of the eight comparisons in each set passes. Signs are timestep-consistent
and numerical uncertainties are much smaller; these are small reproducible
effects, not equivalence or a positive primary result.

Unpulsed transferred daughter profiles persist in both reciprocal recipient
contexts, both mechanics branches, both clocks and all thresholds. Undivided
mothers retain the transferred G-high profile, but transferred high N in the
G-high recipient relaxes to N=6.777 without feedback and 6.991 with combined
feedback, compared with daughter endpoints 8.229/8.342. Both mothers are
intermediate at the primary cutoff; the combined branch remains high at the
lower 0.75 cutoff. This is a continuous/context-sensitive difference, not a
complete return to G-high. The mother/daughter environments and cell numbers
differ, and ligand/neighbors remain active; division-specific causality and
autonomous identity are not established. One reused history, 1101; no new
developmental replicas. Close this bounded assay without an automatic stronger
pulse or moving challenge. A small common-ligand-input control is the next
mechanistic option; fresh regulatory development and independent histories remain
open. No new simulation was launched during this review.

Daughter-response recovery launched, 29 October 21:43:17 America/New_York:
[recovery design](daughter_response_recovery.md),
[launch metadata](daughter_response_recovery_launch.json).
The new importable worker entry points delegate to the original pinned audit
and response functions. Fifty-six focused tests pass, including real spawned
Radau/BDF reference and frozen-response solves with saved arrays exactly matching
serial execution, worker exception propagation, unchanged-protocol enforcement,
and rejection of altered reused files. No equations, kernels, thresholds,
solver settings, doses, selected families or horizons change.

PID 2107667 runs under `studies/daughter-response/worker-recovery` on data4.
The new protocol verifies 346 pinned inputs/sources and references 169 original
files without duplicating simulation arrays. It reuses all 72 daughter cases
and both completed no-feedback/no-division GPU paths. The original failed
attempt, status and logs remain intact. First finish the missing independent
reference checks; then run the two combined-feedback controls and their audits,
followed by the original 72-case mother screen and matched comparison. Eight
CPU workers use one BLAS thread each; full-grid GPU paths run sequentially on
the designated GTX1080Ti. The initial estimate is 20–35 minutes from launch,
conditional on all gates passing. Protocol SHA256:
`05f1b0ac12010dfaf4a3aa3450b078619427d7ea80c1fbe4da439ca054f7d1b8`.
Results remain pending; no additional scientific assay starts automatically.

At 21:43:53 the previously blocked no-feedback control reference audit completed:
all four clock/tolerance cases and both solver refinements pass. The largest
Radau/BDF log discrepancy is 3.49e-8 and tolerance discrepancy 3.22e-8, both
below the unchanged 1e-5 limit. The recovery advanced to the first combined-
feedback GPU preflight. This confirms dispatch recovery on the actual saved
controls, beyond the fixture tests; the full experiment is still pending.
At 21:44:41 the combined fine-clock control reached elapsed 0.75/12 with sixteen
cells and no division. Its original-force prefix agrees to 1.11e-16 in effective
phase and exactly in polarity/regulation; all sixteen restart steps agree
exactly. The process has advanced beyond preflight into the remaining simulation.

Daughter-response results reviewed, 29 October 2026:
[saved-data review](daughter_response_review.md), [audit data](daughter_response_review.json).
The coordinator stopped at 16:58:44 America/New_York with a multiprocessing
`PicklingError` before dispatching the first no-division pair's independent
reference solves. The dynamic audit module was not importable by the worker
serialization machinery. This is an execution failure, not a failed reference
comparison. Both no-feedback GPU controls reached t270 and pass their recorded
pair/restart checks; both combined-feedback controls and the mother screen
remain unstarted. The overall experiment is incomplete.

Read-only recomputation verifies 162 source/input pins and 247 unique file
hashes. All 72 daughter cases / 288 integrations pass saved-array numerical,
accounting, sham and endpoint-label checks. Maximum solver/tolerance log
discrepancy is 9.75e-9; source-clock discrepancy 1.38e-4; sampled relative ligand
budget residual 2.32e-15. Eight crossed-minus-native primary effects range in
magnitude from 0.00168 to 0.00229, below the registered 0.01 floor despite
consistent signs and much smaller numerical uncertainties. Zero of eight
qualifies as a resolved behavioral distinction under this dose/window. In the
unpulsed transfers, both donor profile classes persist in both recipient
contexts and mechanics branches at every saved time through twelve units,
across both clocks and all solver/threshold repeats. These observations remain
nested in history 1101 and do not establish cell autonomy or division-dependent
inheritance. Next: recover worker dispatch, reuse the verified completed data,
finish missing controls and the matched mother comparison with unchanged gates.
No new integrations or production recovery were launched during this review.

Daughter-response experiment launched, 29 October 16:40:23 America/New_York:
[registered design](daughter_response.md), [configuration](daughter_response_config.json),
[launch record](daughter_response_launch.json). The preceding checkpoint recovery
completed at 15:41:43 after 74.2 minutes: all four replays, twenty-four restores,
twenty sixteen-step continuation checks and 644 accepted observations pass.
A subsequent read-only review verified 140 source/input pins and 184 file hashes,
with exact saved geometry/event/observation reproduction.

The new assay asks whether inherited intracellular N/G states change responses
in matched initial surroundings. Pin history 1101 families 30 (N-high) and 23
(G-high), selected by the no-feedback refined reference class medians; always
use daughter side zero and the same mothers in undivided controls. Geometry,
ligand, neighbors and capacities initially match within each recipient. Native,
exact-copy sham and crossed N/G states receive zero or signed pulses equal to
20% of native local ligand amount. Subtract each state's own unpulsed trajectory
before measuring its response. Primary effects must exceed 0.01 and five times
numerical/source-clock discrepancies with consistent signs. No adaptive dose
sweep or extended horizon is authorized by this coordinator.

Eight CPU workers run the frozen daughter screen; four sequential GPU paths
prepare the matched no-division controls using the existing optimized PyTorch /
custom-CUDA backend. Only mother due times change. Those controls retain the
existing physical, paired-clock, reference-solver and accounting gates. Qualified
mother endpoints then receive the same frozen assay. Overall: 144 frozen cases,
576 adaptive solves, four GPU control paths; all are nested in one existing
history. Forty-eight focused tests pass. An actual combined/refined GPU prefix
matches original force calculations (largest effective-phase error 1.11e-16),
and sixteen resumed steps match uninterrupted state exactly.

PID 2046998 writes to `output/studies/daughter-response` on data4. Protocol hash
`5d969015b140ea89106886da70d1824f45a7d5615c1ada913daa137bd722bfda`;
162 pinned inputs/sources. Initial total estimate 45–75 minutes, conditional on
all gates passing and measured control speed. Scientific results are pending;
no moving challenge or new independent history is launched automatically.

At 16:41 the daughter screen completed all 72 cases / 288 integrations in about
33 seconds of worker time. Solver/tolerance discrepancy is 9.75e-9 in maximum
absolute log concentration; source-clock discrepancy is 1.38e-4. Exact shams and
all endpoint categorical comparisons pass. The eight primary crossed-minus-native
pulse effects have magnitudes 0.00168–0.00229, much greater than numerical
uncertainty but below the registered 0.01 size floor. None clears the primary
behavioral criterion under this fixed dose/window. In the unpulsed refined
paths, transferred N/G states retain the donor's profile class in both reciprocal
recipient positions and both mechanics contexts through twelve units. This
state-retention observation is distinct from the small pulse-response effects;
neither establishes cell autonomy. Full results await the undivided controls.
The first no-division GPU prefix/restart check passes; at 16:41:56 its fine-clock
control reaches elapsed 0.78/12 with sixteen cells and no division.

Regulatory checkpoint serialization recovery launched, 29 October 14:27:25
America/New_York: [recovery note](regulatory_checkpoint_recovery.md),
[launch metadata](regulatory_checkpoint_recovery_launch.json).
The original attempt stopped at t258, before any new step or checkpoint. The
only mismatched observation key was ancestry: Python tuples versus saved JSON
lists. Actual GPU initial-state values were otherwise identical. The recovery
wrapper converts only ancestry pairs to lists before the unchanged exact
comparison. A regression test confirms that reordered ancestry and a one-ULP
scalar difference still fail. All original source files, protocol and failure
evidence are preserved; the checkpoint implementation and numerical method did
not change. Thirty-eight focused tests plus the new regression test pass.

Recovery PID 2018034 writes to
`output/studies/regulatory-checkpoint/serialization-recovery` on data4. Its 140
pins include the original attempt. Protocol SHA256:
`96f6ecab24009ee3cfb1623e4199d4ca83300e8db650ed26c323d427a454a68e`.
The same four paths and twenty-four checkpoints remain pending, with an initial
75–90 minute forecast from the recovery launch. No scientific horizon, tolerance,
source preparation or response-test scope changed.

At 14:29:45 the first fine-clock control replay reached elapsed 1.725/12 with
four completed divisions. Save/restore points at 0.15, 0.6, 1.2 and 1.275 all
pass immediate byte equality and sixteen-step continuation equality, including
active rings and the first abscission. Accepted observation reproduction also
passes so far. The 32-cell and full-window checks remain pending.

Regulatory checkpoint qualification launched, 29 October 14:23:59 America/New_York:
[registered method](regulatory_checkpoint.md), [launch metadata](regulatory_checkpoint_launch.json).
PID 2017333 replays four accepted history-1101 paths: batched control and
combined-feedback patterned preparation, each at two clocks. Six save/restore
points per path span the feedback ramp, active cleavage, first abscission,
32-cell continuation and the complete t270 endpoint. Every nonfinal restart
must remain byte-identical to the uninterrupted path for sixteen steps. The
full replay must also reproduce accepted observations, events, native geometry
and endpoint phase/carry fields exactly. This is restart qualification and
endpoint production, not another scientific history or an extended horizon.

The new opt-in adapter inherits the accepted step and division methods unchanged;
all previously pinned sources remain intact. Thirty-eight focused tests pass,
including corruption/missing-state rejection and conservative division after
restore. A preliminary actual-GPU combined-feedback ramp checkpoint matches
uninterrupted mechanics and regulatory amounts/corrections exactly through eight
steps. Full path qualification is pending. The schema retains both chemistry
paths, all corrections and budgets, initial ligand, inherited capacities,
random streams, active rings and recorded geometry/events.

Protocol SHA256: `2a308213eb855a26362879c0b0db78bda8dff1e0f8038b67d997a3e1ae27862e`;
124 pinned inputs/sources. Durable outputs are on data4 under
`output/studies/regulatory-checkpoint`. Initial estimate 75–90 minutes, conditional
on equality/physical checks and storage throughput. The
[daughter-response protocol](daughter_response_draft.md) is a planning draft;
it retains reciprocal recipient contexts, native-copy shams and a distinct
matched no-division preparation. No daughter-response assay is launched by
this coordinator.

Regulatory-mechanics comparison completed and reviewed, 29 October:
[saved-data review](regulatory_mechanics_review.md),
[numeric evidence and hashes](regulatory_mechanics_review.json).
The coordinator finished at 13:23 America/New_York after 3 h 31 min. All twelve
GPU paths, six timestep pairs and sixty-four independent reference trajectories
pass. The review verifies 246 registered pins and 463 consumed hashes and
recomputes all saved organization scores exactly. Maximum Radau/BDF discrepancy
is 8.42e-7; reference tolerance discrepancy 7.85e-7; online/reference discrepancy
9.19e-6; coupled-clock log-concentration discrepancy 0.007180, below 0.01.
No observations or divisions are excluded.

Every branch reaches 32 cells. Endpoint labels agree cellwise across branches,
clocks, reference solvers and all three thresholds: near-uniform starts produce
16 N-high/16 G-high cells; patterned starts retain 32/32 maternal profiles,
giving 18/14 daughters. Regulatory material feedback increases family Moran I
by 0.066–0.083 compared with its matched control, including after sister edges
are removed. Fixed maternal-score effects also persist, supporting a real
contact-network effect. Family I remains negative; exploratory contact-support
analysis finds only limited edge changes. All branches become less elongated,
from axis ratio 1.43124 to 1.35696–1.36669. Polarity reduces endpoint conductance
by about 7% without preventing formation in this regulatory comparison.

Scoped numerical acceptance does not establish autonomous identity, tissue
sorting, a new axis or generality beyond reused history 1101. No new simulation
was launched during review. Next: regulatory checkpoint equivalence, followed
by a registered post-division response/common-context test; preserve the existing
bounded horizon and avoid an automatic stronger-coupling sweep.

Regulatory-mechanics factorial comparison launched, 29 October 09:52 America/New_York:
[design](regulatory_mechanics.md), [launch record](regulatory_mechanics_launch.json).
PID 1980043 starts actual-state and active-cleavage preflights before twelve
sequential GPU paths (six timestep pairs), all in reused history 1101 from
physical time 258 to 270. Cross N-dependent tension/adhesion (0 or 0.25/0.35)
with polarity contrast (0 or 0.35), using near-uniform and patterned chemical
starts. Uncoupled preparations share geometry; coupled preparations drive
separate paths. Polarity's chemical drive is fixed to one in every branch.
This is an explicit phenomenological coupling, not a fitted biological law.

Twenty-four focused CPU tests pass; two pre-existing opt-in CUDA unit tests
were skipped. The actual-state combined-patterned refined prefix matches the
original general force implementation exactly in visible phase, chemistry
and polarity; effective-phase discrepancy is 1.11e-16. A saved-data smoke test
of the independent amount audit passes, including Radau/BDF agreement 6.30e-8.
All registered preflights passed at 09:54:37: all 24 original-force probes
matched visible phase, regulatory chemistry and polarity exactly; maximum
effective-phase difference was 1.11e-16. Both clocks' initial/active passive
comparisons reproduced all nonpolarity states exactly. Perturbing legacy GM
left the combined branch's geometry, polarity and regulatory chemistry exact.
The first fine-clock control is running, reaching elapsed 0.85125/12 at
09:55:09 with the recorded physical and source-reproduction checks passing.
After each clock pair, eight CPU workers run independent amount references at
two tolerances. Any physical or numerical gate failure stops the queue; lack
of a scientific effect or delayed cleavage is retained as an outcome.

Protocol SHA256: `dd6c533ed4cb887f7b2f6e065dc1f208eefdfd2e4506754430178a2c1734c606`.
Outputs are under `output/studies/regulatory-mechanics` on data4. Initial
forecast is 3–4 hours, conditional on throughput and gates. No new scientific
claim or independent history is accepted at launch; this short intervention
cannot establish durable sorting, autonomous identity or a developmental axis.

Independent amount reference accepted, 29 October 08:47 America/New_York:
[protocol](online_amount_reference.md), [assessment](online_amount_reference_assessment.md),
[interpretation](online_amount_reference_review.md),
[execution recovery](online_amount_reference_recovery.md).
The first eight-worker attempt stopped in the refined-clock division-map
consistency check: direct calculation of the second daughter fraction differed
by 2.22e-16 from the saved complementary convention. Four fine-clock cases had
completed. All original outputs and failure logs are retained. The corrected
independent reconstruction computes the first fraction and its complement,
and now requires exact equality with the recorded map. No scientific limit,
equation, preparation or horizon changed. Twelve focused tests pass.

The recovery (PID 1972996) ran eight workers from 08:46 to 08:47, completing
all calculations and assessment in 55.1 seconds. It verifies 236 pinned files
and saves arrays under `online-regulation/amount-reference-recovery` on data4.
All eight cases and sixteen solver trajectories pass; maximum Radau/BDF
discrepancy is 3.61e-7, amount/concentration discrepancy 2.97e-7 and tolerance
refinement 2.66e-7, against 1e-5. Online chemistry differs by at most 6.88e-6
against 0.001; ligand accounting residual is 8.50e-15. Final classifications
agree cellwise across every solver/tolerance/threshold: near-uniform 16/16,
patterned 18/14 with 32/32 maternal profiles retained. Recovery changes against
the four completed original cases are at most 2.24e-7 in log amount.

This accepts the bounded history-1101 online window under the new reference
method, while keeping both prior completed audit failures intact. It supports
a reference-integration explanation for the numerical discrepancy; no GPU
mechanics or chemistry was changed or rerun. No feedback experiment is queued.
The next proposed scientific comparison adds a declared regulatory-to-mechanics
coupling with matched one-way controls and separately identified polarity effects.

Native-geometry CPU reference check completed, 29 October 07:11 America/New_York:
[protocol](online_reference_check.md), [assessment](online_reference_check_assessment.md),
[interpretation](online_reference_check_review.md).
Eight workers ran both preparations and mechanical clocks at two registered
tolerances, with Radau and BDF stopping at every native geometry boundary.
Six focused tests passed before launch. The coordinator (PID 1961938) ran from
07:09 to 07:11, completing calculation and assessment in 108.4 seconds. All
outputs are under `online-regulation/native-knot-reference` on data4; 161 pinned
source/input/reference hashes were verified. Original studies are unchanged.

All eight cases finished, but overall acceptance remains failed. Near-uniform
Radau/BDF discrepancies at original tolerance are 1.62e-5/3.26e-5; tighter
comparisons pass at 1.77e-6/3.32e-6. Radau tolerance sensitivity is below 7e-10;
BDF's near-uniform tolerance differences, 1.44e-5/2.93e-5, exceed the unchanged
1e-5 gate. All patterned comparisons, all sixteen conservation/event/online
agreement checks and all endpoint label comparisons pass. Maximum ligand
residual is 1.04e-11; maximum online-reference error is 3.28e-5. The observations
support a reference-integration explanation but do not prove a unique error
mechanism. SciPy's two difference-workspace warnings remain in the log.

No automatic finer run or feedback experiment was launched. The next proposed
check uses an independent amount reference within division epochs against the
stable knot-resolved Radau concentration path, avoiding dilution discontinuities
and thousands of BDF restarts. There is no need to rerun GPU mechanics.

Online regulatory integration completion reviewed, 29 October:
[review](online_regulation_review.md),
[original assessment](online_regulation_assessment.md),
[saved-data diagnostics](../archive/study-reviews/2026-10-28-online-regulation/diagnostics.json).
The pipeline completed on 28 October at 23:35 America/New_York: 32.1 minutes
for both live mechanical clocks, followed by a 53.1-second independent audit.
Both paths reproduce all 161 observations, sixteen division audits and complete
mechanical endpoints exactly. Online conservation, positivity and full/half
chemistry-step checks pass. There was no execution failure.

Overall scientific/numerical qualification remains failed: near-uniform
Radau–BDF discrepancies are 3.79e-5/8.50e-5, exceeding the registered 1e-5 gate.
Patterned branches pass all gates. A read-only diagnostic verifies 153 pinned
hashes and actual parent/daughter labels: patterned-start retention is 32/32
at the endpoint across both clocks, four numerical paths and all thresholds.
Near-uniform final labels agree cellwise at 16/16 but remain descriptive under
the failed trajectory gate. Both near-uniform discrepancies peak in cell 61's
G at elapsed 8.4; this does not identify the error's origin. Native volume-slope
knots crossed by the adaptive reference solvers are a candidate for a CPU-only
follow-up, not an established explanation. No gates or original sources were
changed, no GPU rerun is needed for that check, and no next test was launched.
This is one reused history with one-way geometry-to-regulation coupling.

Online regulatory integration registered and launched, 28 October 23:02
America/New_York: [protocol](online_regulation.md),
[configuration](online_regulation_config.json),
[launch record](online_regulation_launch.json).
The same history-1101 16-to-32 window now carries N/G/F amounts in float64
PyTorch while unchanged optimized CUDA mechanics produces geometry. Near-uniform
and patterned preparations, each with full/half chemistry-geometry updates,
share one mechanical trajectory per source clock. Realized division events
partition amounts and secretion/uptake capacities; no future daughter data
enter the live update. This is a one-way integration test, without regulatory
feedback onto mechanics, new histories or new identity claims.

The focused suite passes 116 tests; two opt-in CUDA component tests are skipped.
The actual CUDA preflight completes the accepted twelve-unit recorded path,
including all sixteen divisions, in 118.2 seconds. CPU/CUDA kernel discrepancy
is 1.78e-15. Full-step replay errors are 2.39e-5/2.25e-5; half-step errors are
6.85e-6/6.46e-6, below the registered 0.001 gate. Event amount error is 3.44e-16
and cumulative ligand accounting error 3.24e-16. The live stage is permitted
only after this preflight and still requires actual unchanged-mechanics checks.

Coordinator PID 1915214 uses the designated GTX 1080 Ti. New output is
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/online-regulation`.
It runs both mechanical clocks, saves compact native-step geometry, and queues
a separate Radau/BDF concentration/dilution audit and assessment. Original
checkpoints and prior studies are unchanged. No feedback experiment is queued;
live numerical acceptance remains pending. Source/input hashes and limits are
registered before execution. The experimental checkpoint writer is disabled
until a format that includes regulatory amounts/corrections is implemented.
The actual fine-clock eight-step comparison passes bitwise. At the first
minute, two realized divisions and nineteen common geometry observations match
the accepted trajectory; ligand-budget error is 3.13e-16. The early remaining
estimate is roughly 40–55 minutes including both clocks and the independent
audit, subject to the later 32-cell rate. This verifies startup, not completion.

Dense division-geometry refinement reviewed after CPU recovery, 28 October:
[assessment](extracellular_geometry_refinement_assessment.md),
[recovery protocol](extracellular_geometry_recovery.md),
[independent audit](../archive/study-reviews/2026-10-28-extracellular-geometry-refinement/review-recovery.json).
Both GPU paths finished in 26.7 minutes and reproduce all 82 original compact
observations, all 32 division audits and both complete endpoints exactly.
The queued CPU stage stopped in the stride-four diagnostics: slope-form
interpolation of a vanishing edge produced -8.67e-19 at its exact zero endpoint.
Ten cases completed in that attempt; all original files and failure logs remain.

Convex endpoint interpolation repairs that cancellation without conductance
clipping or equation changes. The regression test uses the actual failing edge;
110 tests pass, with two opt-in CUDA component tests skipped. All twelve CPU
jobs were regenerated under `chemistry-recovery` on data4 in 177.0 seconds;
the unchanged independent audit completed in 281.6 seconds. No GPU rerun or
duplicate full-field checkpoints were needed. Maximum change against the ten
previously completed cases is 7.94e-12 in log concentration. The recovery pins
the old attempt, corrected source and all unchanged scientific settings.

All registered checks pass. Maximum finest midpoint error is 7.90e-5;
0.075/0.15 snapshot discrepancies are 0.00514 and 0.00377. Independent
concentration error is 3.27e-8, event amount error 6.13e-16, continuous ligand
budget residual 3.25e-14, and frozen-equivalence error 1.20e-10. The coarser
0.15/0.3 discrepancies remain 0.0190/0.0111; measured event graphs at fixed
0.3 spacing change the near-uniform trajectory by 0.171 log units. Preserve
the original sparse-replay failure and the distinction between numerical
accuracy and physical extracellular closure.

In the one reused history, all 32 patterned-start daughters retain their initial
maternal profile class over twelve units, consistently across clocks and profile
thresholds. Near-uniform moving starts yield 16 N-high/16 G-high profiles.
Division-only controls yield 18/14 at primary thresholds, with two intermediates
under the stricter classification. Expression amplitudes still differ under
moving geometry. This is prescribed-geometry regulatory replay, not autonomous
identity or a new developmental history. Next is online amount-based chemistry
against this bounded reference before a declared feedback intervention. No new
scientific simulation was launched during this review; all review jobs are done.

Dense division-geometry refinement registered and launched, 28 October 20:49
America/New_York: [protocol](extracellular_geometry_refinement.md),
[configuration](extracellular_geometry_refinement_config.json),
[launch record](extracellular_geometry_refinement_launch.json).
Restore the accepted zero-noise history-1101 starts on their original two clocks,
record compact geometry every 0.075 units and both sides of all divisions,
and require exact old-observation/event/endpoint reproduction. The observer
uses unchanged optimized GPU mechanics, PyTorch arrays and custom CUDA kernels.
It does not write duplicate full-field checkpoints. New data stay on data4.

The initial registration stopped on the historical frozen CPU dispatcher's hash;
the first launcher consequently exited before simulation because no protocol
existed. The launch/log are retained. The archived and current digest/write
helper functions have identical syntax trees, and all GPU numerical sources
match. Registration now pins that narrowly documented helper exception and
the archived helper file. No physical or numerical gate changed. The successful
launch uses `geometry-run-registered.log` and collector PID 1900234.

The focused suite passes 108 tests; two opt-in CUDA component tests were skipped.
The actual GPU observer-versus-original eight-step comparison passes bitwise,
and the first eight division audits and common observations reproduce exactly.
Full-path/end-state reproduction is pending. After both clocks pass, the queued
CPU stage will run twelve jobs: moving/division-only references, finer midpoint
steps 0.01875/0.009375/0.0046875, and 0.075/0.15/0.3 snapshot comparisons with
measured event graphs. Independent concentration/budget review and a final
assessment follow automatically. Starting states, clearance split, horizon,
limits and the single-history scope remain fixed. The prior failed study stays
failed; no new scientific acceptance at launch.

Recorded 16-to-32 regulatory replay, 28 October 20:21–20:24 America/New_York:
[design](extracellular_geometry_replay.md),
[launch](extracellular_geometry_replay_launch.json),
[assessment and numerical figure](extracellular_geometry_replay_assessment.md),
[independent audit](../archive/study-reviews/2026-10-28-extracellular-geometry-replay/review.json).
One reused history (1101), first twelve units of the accepted zero-noise pilot;
two mechanics clocks, near-uniform/patterned chemical starts, moving/division-only
controls, and 0.3/0.6 snapshot-spacing references. Four CPU workers completed
ten jobs and 56 solver paths in 112.6 seconds; the separate concentration/budget
audit took 69.6 seconds. Ninety-five focused tests pass. Compact data occupy
12.0 MB on data4; no new GPU run, full-field copy or developmental history.

Conservation, independent concentration integration and frozen-control equivalence
pass. Maximum event molecule error is 5.15e-16; independent concentration error
2.14e-8; division-only versus frozen-16 error 2.40e-10. Selected source arrays
match their original review hashes. Parent regulatory exclusions remain excluded;
only qualified formation preparations were reused. Preparation explicitly accepts
the parent's partial scope, not all of its earlier perturbation cases.

The moving replay is **not qualified**. Patterned-start finest-step errors are
0.001213/0.001321 against 0.001; snapshot downsampling differences are
0.08834 (near-uniform) and 0.03264 (patterned) against 0.01. Original mechanics-clock
comparisons pass. All failed checks are retained; no tolerance, horizon, source
selection or timestep was changed after registration. Observed final profiles
remain descriptive. Next is denser compact geometry through division, including
event conductances, and separately finer chemical-geometry stepping before
coupling the circuit back to mechanics. All jobs are complete; no follow-up was
launched. Protocol SHA-256 starts `58a841583f63`; full provenance is in the report.

Extracellular amount bookkeeping qualified, 28 October 20:09–20:12
America/New_York: [registered design](extracellular_amount.md),
[launch record](extracellular_amount_launch.json),
[assessment](extracellular_amount_assessment.md),
[independent saved-data review](../archive/study-reviews/2026-10-28-extracellular-amount/review.json).
The reusable CPU kernel stores V*N, V*G and E*F, with cell-associated secretion
and uptake carried separately. Ninety focused tests pass. Fifty-four selected
frozen paths (27 source-clock pairs within histories 1101–1103) reproduce the
accepted frozen model over its full 240-unit horizon; maximum log discrepancy
is 1.27e-9. There are no new developmental histories.

Prescribed expansion, contraction, graph changes, remapping and unequal division
pass the analytical and independently implemented concentration references.
Closed ligand drift is 1.48e-15; event-budget error is 1.62e-16. Geometry-step
halving gives error ratios 3.94/3.98/4.00, with finest max-log error 2.39e-5
below 0.001. The coarsest step exceeds that absolute target and is not accepted
as a developmental timestep. The separate audit checks all 91 array files,
including event records, source/input hashes, profile labels and amount budgets.

The initial analytical reference generator used a direct matrix RHS. A separately
registered supplement calls the new kernel itself under those same conditions;
all four cases pass. One audit assertion was corrected to reproduce the exact
2.78e-17 amount/concentration arithmetic roundtrip at an event. No simulation
output or registered scientific gate changed; [review notes](../archive/study-reviews/2026-10-28-extracellular-amount/review_notes.md)
retain both corrections. Main run: 28.9 seconds with three CPU workers;
supplement: 6.3 seconds; output: 4.36 MB on data4. Protocol SHA-256 starts
`5746a7a49e37`; supplement protocol starts `3aa790b51d32`; full hashes are in
the assessment. All jobs for this qualification are complete. The next bounded
task is an existing-geometry replay with explicit extracellular capacities,
routes and division maps, a frozen control and clock refinement. Physical
extracellular reconstruction and coupled 3D development remain unqualified;
the live GPU model and prior clearance uncertainty are unchanged.

Separate extracellular degradation and cell uptake, 28 October 19:43–19:44
America/New_York; saved-data audit complete 19:44: [physical model and primary
experimental evidence](extracellular_clearance.md), [design](clearance_split.md),
[launch](clearance_split_launch.json), [assessment](clearance_split_assessment.md).
Three CPU workers completed 450 integrations in 43.4 seconds. All 108 new paired
comparisons and nine replays pass, along with 77 focused tests. The audit checks
225 saved paths, split loss budgets and 864 independent expression-distance LPs.
The first audit invocation preceded final summary creation; it ran successfully
after the worker process finished, without changing or rerunning the simulations.

The split is unidentifiable from intact frozen trajectories because their
vector fields are identical by construction. Intermediate extracellular fractions
0.25/0.5/0.75 leave 2/0/0 categorical recoveries in history 1101 and none in
1102/1103; one small continuous improvement remains in 1102 at 0.75. Three
continuous improvements and 105 movements farther occur across the new nested
cases. The relative loss contributions are not calibrated to embryos. Data
occupy 30.6 MB on data4. No GPU/default changes or new histories were made.
The study is complete; no further job was launched. Next is a small numerical
qualification of extracellular amount updates and secretion/uptake inheritance
under capacity changes, remapping and division, before moving integration.
Protocol SHA256 `f26edf656e77d9d19e4484e563ad1b53082337c7a18bf4326433e9b23564e2f0`.

Extracellular clearance versus transport routes, 28 October 19:30–19:31
America/New_York; audit complete 19:32: [design](extracellular_mechanism.md),
[launch](extracellular_mechanism_launch.json),
[assessment](extracellular_mechanism_assessment.md). Three CPU workers completed
36 matched mature removals with zero vacant decay and reduced-route controls,
three deletion replays and 294 integrations in 39.6 seconds. All 72 new paired
comparisons pass; the independent saved-data reconstruction checks 147 paths,
576 expression-distance LPs and 552 static operator comparisons. Sixty-one
focused tests pass. No GPU code, biological default, horizon or threshold changed.
A pre-registration attempt stopped on a reference-hash dictionary lookup; merging
the two reviewed array catalogs fixed it before a protocol or simulation was
created. No failed scientific comparison was retried or requalified.

Removing only vacant-site decay restores four selective mature recoveries in
history 1101; preserving indirect routes alone removes two in history 1103.
History 1102 gains one categorically resolved recovery where deletion already
showed continuous improvement with an unresolved profile. Zero-decay full and
reduced networks reach the same occupied-cell endpoint in all 36 contexts,
despite different transients. The controls use the fast-response setting only.
Data occupy 22.0 MB on data4; no new histories were generated. The study is
complete and no follow-up job was launched. Next: separate extracellular
clearance from cell-associated uptake and define changes to extracellular
capacity/routes before integration into moving development.
Protocol SHA256 `9e82d77d4f1bdfe9daa702ab9e48aba6ac17b8e5bd8f62cbdb9b5a85f0099535`.

Retained extracellular space, 28 October 18:24–18:27 America/New_York;
audit complete 18:29: [design](retained_space.md),
[launch](retained_space_launch.json), [assessment](retained_space_assessment.md).
Six CPU workers completed 276 matched removals with retained/initially cleared
space, thirteen baseline replays and 2,234 integrations in 194.5 seconds.
Fifty-three focused tests and the separate audit pass all 552 new paired
comparisons. The audit verifies 1,117 new path files and solves 9,056 independent
transport linear programs for the continuous expression metric. Its initial
default-precision LP comparison failed; tightening the independent optimizer
passes the unchanged assertion, with all simulation outputs/gates preserved
([precision note](../archive/study-reviews/2026-10-28-retained-space/audit_precision_note.md)).
The parent exclusion remains excluded. Broader-transport mature recovery
disappears when space remains; early recovery is conditional. Continuous
measurements reveal altered profiles behind unchanged high/low counts.
Residual ligand changes locally stable endpoints in eight early contexts,
two nested in history 1101 and six in 1102; 268 comparisons share their endpoint.
The new arrays/reports occupy 160.4 MB on data4, with no GPU changes or new
histories. No job remains active and no follow-up is launched. Next: a bounded
transport-balance analysis separating retained degradation capacity from
exchange-route changes before moving development.
Protocol SHA256 `7d5677b6a15d16c686ed3848735aa8aa7da8c53fcce490f10cd1185beb3bace5`.

Finite extracellular signaling, 28 October 17:57–18:01 America/New_York:
[protocol](extracellular_regulation.md), [launch](extracellular_regulation_launch.json),
[partial scoped assessment](extracellular_regulation_assessment.md). Six CPU
workers completed 24 families in 203.5 seconds: three existing frozen histories,
two transport ranges and four regulator/signal timing settings. Forty targeted
tests pass. The separate audit reconstructs all 1,324 saved path files and
accepts 579/580 population pairs; history-1101 extended/slow-regulator early
removal [18,21] exceeds the source-clock trajectory gate and remains excluded.
All formation/autocrine/sham numerical comparisons pass. Broader transport
supports some early composition improvement in every history and timing
setting, with selected mature recovery in histories 1101 and 1103. Eleven of
twelve weaker-transport families are stage/reference-ineligible despite chemical
heterogeneity. Of 42 unresolved primary cases, 41 have stable intermediate
profiles and one is also nonstationary; 94 cases change classification under
alternate thresholds. Output occupies 217.8 MB on data4; 2,544 solver integrations,
no GPU changes, no new histories and no job remains active. Next: retain the
extracellular space/ligand during removal and examine continuous profiles before
moving integration. No follow-up launched.
Protocol SHA256 `43e00f4544b4cf482c8775b46ea00255342788b98da94e7ecca797a4e13eca02`.

Regulatory comparator, 28 October 17:32–17:34 America/New_York:
[protocol](regulatory_comparator.md), [launch](regulatory_comparator_launch.json),
[partial scoped assessment](regulatory_comparator_assessment.md). Six CPU workers
completed the continuously active N/G/F comparator in 62.7 seconds: 516 population
paths plus formation, autocrine and challenge controls, 1,104 solver integrations.
Three existing mature graphs, contact/global reception and early/mature stages;
no new developmental histories or live-GPU changes. Thirty-six targeted tests and
a separate saved-data consistency audit pass. Five of six families pass all
numerical gates; one history-1101 mature contact addition [26,29] exceeds the
source-clock log gate (0.013788 > 0.01) and remains excluded. A separate
history-1102 endpoint is scientifically unsettled; two classifications depend
on stricter observational thresholds. Global reception shows some early
compensation in all three histories and no mature selective recovery. Contact
reception is heterogeneous, including mature switching. Opposing input switches
all N-high profiles. New arrays occupy 57.6 MB on data4. The next scientific
comparison is explicit conservative extracellular signaling/fast-timescale
sensitivity; no follow-up run was launched.
Protocol SHA256 `df73d44f981134b7f08bc01552bc95a858c315d790e7b95970bcdc72efc1fe6f`.

Population-regulation assay, 28 October 17:10–17:11 America/New_York:
[design](population_regulation.md), [launch](population_regulation_launch.json),
[scoped assessment](population_regulation_assessment.md). Three existing
histories, both source clocks and rho=0/0.01; 300 intervention/sham paths plus
12 baseline paths, each solved by Radau and BDF. Six CPU workers finished in
20.4 seconds; 18.1 MB stored on data4. Twenty-six targeted tests and separate
saved-data audit pass. All selected high/low removals preserve the displaced
composition; only specific high-addition cases in history 1101 restore it.
One balanced-addition case remains stationarity-unresolved. Chemical contrast
persists throughout. No new independent histories or biological identity claim;
next: an explicit progenitor/regulatory-model comparator on the same assay.
Protocol SHA256 `f74bbcdb0ca65adf53d9c6c772744dfa1d89edbe0a0d1b83955d5d8513d2e617`.
The original execution status is retained; acceptance is recorded separately.

Inheritance pilot launch check, 28 October 10:40 America/New_York: the first
zero-noise path has reached 32 cells by elapsed 3.6, with sixteen completed
divisions and connected daughters. Maximum event chemical-amount jump is
2.22e-16 and occupancy-volume jump is 1.20e-10. Initial and live-furrow
CPU/original-GPU comparisons and exact eight-step restart checks pass.
Maximum volume error so far is 1.843%, with no clipping. These are interim
execution checks; postdivision reference, paired clocks and long-window
inheritance conclusions remain pending.

| Entry date | Record | How to read it |
| --- | --- | --- |
| 2026-10-28, completed16:47 America/New_York | [16-to-32 inheritance assessment](inheritance_pilot_assessment.md), [saved-data audit](../archive/study-reviews/2026-10-28-inheritance-pilot/review.json) | All six paths, three short and three full-window timestep pairs pass in one existing feedback-off history1101. Separate62s audit verifies hashes, twelve raw-field checkpoints, ancestry/event amounts, paired errors, role counts and independent BDF frozen continuations. No-division retains16/16roles; dividing zero/standard-noise arms retain20/32, switch11 and leave1unresolved at0.1. At0.2, retention15/32 with9unresolved. Frozen postdivision controls retain19/32. Chemical contrast persists; partition noise changes transients but converges to the same endpoint. Six mothers retain both daughters, eight one, two neither. Coordinator6h13m31s; no computing time remains and no new job launched. Scoped chemical-role result, no biological identity or population inheritance rate. |
| 2026-10-28, 10:34 America/New_York | [16-to-32 inheritance pilot](inheritance_pilot.md), [launch](inheritance_pilot_launch.json), [log](../archive/study-launches/2026-10-28-inheritance-pilot/run.log) | Registered and launched one existing feedback-off history1101 at t258, with no-division, zero-partition-noise and standard-partition-noise controls at two timesteps. Exactly one imposed, staggered generation; original progressive cleavage and full120³ fields retained. All short12-unit gates precede extension to60; actual-state CPU/original-GPU probes and restart checks at initial/live-furrow/postdivision states. Automatic assessment compares source/predivision mother roles, late daughters, matched unrelated cells, permutation nulls and evolving versus frozen postdivision contexts.25 focused tests pass; numerical and scientific acceptance pending. Data4 output, dedicated GTX1080Ti; other jobs retained. No new independent history or biological identity claim. |
| 2026-10-28 | [Moving mechanics completed and assessed](moving_mechanics_assessment.md), [acceptance](moving_mechanics_assessment.json) | All 24 paths, twelve short pairs and twelve full-window pairs pass in three existing histories. Separate review verifies hashes, every final phase field, paired errors and scientific screens. No tested intervention passes sorting or extra-shape criteria; adhesion raises weighted I but it remains negative, and maximum final axis-ratio excess is 0.0071 versus 0.05 required. History1103 combined loses contact 21–28 at elapsed 50.1 at both clocks, without a gained contact. Chemistry remains heterogeneous. Original reporting failure retained; recovery finished 27 October 23:59:47 EDT. Scoped mature-backend comparison accepted; next priority is a 16-to-32 inheritance pilot. No next experiment launched. |
| 2026-10-27, 23:22 America/New_York | [Moving-mechanics partial assessment](moving_mechanics_partial_assessment.md), [reporting recovery](moving_mechanics_recovery.md), [launch](moving_mechanics_recovery_launch.json) | Original job stopped at 21:32 after its 23rd endpoint: NumPy contact indices were not JSON serializable. Two reporting conversions and a regression assertion pass 27 tests; numerical solver and gates unchanged. All 22 completed endpoint/history hashes checked; saved 23rd endpoint and exact replay verified. Original evidence retained, only final refined combined path resumed in separate recovery folder. Eleven full pairs pass; all-history adhesion comparisons show less-negative I but no sorting or qualifying extra axis. History1103 combined coarser path loses one threshold-defined contact; refined confirmation pending. Saved-observation metrics independently reproduce at roundoff. Approximate finish midnight EDT; no full-study acceptance yet. |
| 2026-10-27, 17:00 America/New_York | [Moving-mechanics interim review](lab_notebook/2026-10-27-moving-mechanics-interim-170000.md), [snapshot](lab_notebook/2026-10-27-moving-mechanics-interim-170000.json) | 13/24 full paths and 6/12 full-window pairs pass; all start and six-unit checks passed. History 1101 completes all conditions: adhesion makes weighted Moran's I less negative, but no durable neighbor changes or qualifying extra axis appear. History 1102 repeats this adhesion result; its remaining controls and history 1103 remain incomplete. Saved-observation metrics independently reproduce at roundoff. Active refined polarity path is at 36/60; approximately five hours remain, central finish 22:00 EDT (conditional 21:45–22:30). Interim evidence only; no new accepted claim. |
| 2026-10-27, 08:54 America/New_York | [Moving mechanics protocol](moving_mechanics.md), [launch record](moving_mechanics_launch.json), [log](../archive/study-launches/2026-10-27-moving-mechanics/run.log) | Launched three mature feedback-off histories with retained chemistry: passive, adhesion-only c_A=0.9, polarity-only chi=0.35 and their combination; c_gamma=0 throughout. Two same-start integration clocks give 24 paths. All actual-start CPU/original-GPU prefixes must pass, then all twelve six-unit pairs, before extension to 60 elapsed units. The separately tagged adapter keeps optimized spatial kernels and restores general PyTorch matrix adhesion; no existing CUDA/production sources changed. 27 focused tests pass; scientific/numerical acceptance is pending. Track original/current chemical scores, durable contacts, cutoff-sensitive topology, tissue covariance and persistent axes. Sources/code/config are pinned and numerical source snapshots retained. Data go to data4; no duplicate initial field checkpoints. |
| 2026-10-27 | [Mechanics/shape screen](mechanics_shape_screen_assessment.md), [registered design](mechanics_shape_screen.md), [saved-result audit](../archive/study-reviews/2026-10-27-mechanics-shape-screen/review.json) | Completed 288 local force-response evaluations in 190.6 s on CPU: 48 settings, three feedback-off histories at t=258, both source clocks. No new trajectories or surrogate. All source/derivative/positivity/clock gates pass; 12 focused tests pass. Adhesion raises contact-weight I in all histories; strong tension raises I but gives a large initial volume response and mixed shape effects. Registered selection gives c_gamma=0, c_A=0.9, chi=0.35 as the preferred modest-volume moving candidate, with positive but small elongation rates in all three histories. Separate audit checks hashes, raw-field shape covariance, saved-rate metrics and all clock comparisons. About 0.76 MB saved on data4. Next: bounded moving controls with variable adhesion, neighbor exchanges and persistent-axis measurements; the current constant-adhesion optimization is not eligible unchanged. No long job launched. |
| 2026-10-27 | [Moving contact-law assessment](moving_contact_law_assessment.md), [separate audit](../archive/study-reviews/2026-10-27-moving-contact-law/review.json), [figure](../archive/study-reviews/2026-10-27-moving-contact-law/moving-contact-law.png) | All 8 paths and 4 timestep pairs pass in one selected history (1103); finished 03:30 EDT after 15.79 h. Both moving near-uniform preparations fail to form under either law, while inherited patterns persist through 240 (refined final contrast 1.664 membrane, 1.810 distance). Membrane probe loses its last growing mode at elapsed 40.5, before frozen onset 137.5; inherited membrane loses it at 49.5 while retaining contrast. Probe conductance declines 30.8%/34.1% for membrane/distance; axis ratios decline only about 1%. Independent saved-data audit checks all histories/spectra/outcomes, hashes, ancestry and 24 raw-field checkpoint reconstructions; maximum transport discrepancy 6.67e-7, chemical timestep discrepancy 1.07e-6. Original pre-step reporting failure and the audit's summary-index lookup correction retained; no scientific gates changed. One mature conditional preparation, no new histories, no independent full-mechanics rerun or isolated passive/polarity mechanism. README and priorities updated; next is mechanics/shape, no new job launched. |
| 2026-10-26T19:11:32-04:00 | [Moving contact-law interim](lab_notebook/2026-10-26-moving-contact-law-interim-231132.json) | 3/8 paths complete; membrane inherited refined near200/240; about47.2% of prescribed steps complete, designated GPU active. Membrane near-uniform probes fail to form at both clocks: peak SD(log activator)0.000866, final about5.5e-9. Last supported growing mode disappears at elapsed40.5 and remains absent, versus frozen onset137.5; conductance falls30.8%. The inherited pattern persists through240 in the completed fine path (final SD1.664), and remains strong in the refined continuation. Completed initiation pair passes; inherited partial chemical-log discrepancy<9e-7. No clipping, volume error<=1.053%; independent compact spectra/conservation checks pass. Distance controls unstarted. Remaining estimate8.4h, range7.5–9.5h, finish October27 about03:33EDT (02:42–04:42), excluding final review. One selected mature history; full assessment and separation of passive/polarity/dilution mechanisms pending. |
| 2026-10-26 | [Moving contact-law reporting recovery](moving_contact_law_recovery.md), [saved-state audit](../archive/study-reviews/2026-10-26-moving-contact-law/startup_review.json), [relaunch](moving_contact_law_recovery.json) | All8 actual-start CPU/GPU prefixes and exact restarts pass; maximum chemical-log error1.55e-8 and transport error4.04e-7. Original coordinator stopped before its first step because its report omitted the volume_projection_max accumulator. Original failure/protocol/source retained. Separate one-field reporting adapter,2 regression tests, exact unchanged failure-checkpoint proof, and independent saved-preparation audit pass. Relaunched15:42UTC in a new data4 recovery directory, reusing qualified states without copies. Same8 paths,240-unit horizon, two clocks and numerical gates; full-window results/review pending. |
| 2026-10-26 | [Moving contact-law design](moving_contact_law.md), [configuration](moving_contact_law_config.json), [launch](moving_contact_law_launch.json) | History1103 polarity at t258; membrane/distance laws crossed with uniform-probe/inherited starts; identical source at dt0.001875/0.0009375,240 elapsed units. Eight paths, one selected history, no new histories. Fixed reference length0.6292316671875782. New parameterized moving runner and transport-only adapter inherit the optimized mechanical step unchanged and keep the separate polarity graph. Forty-five focused tests pass. Launched15:32UTC with all eight CPU/GPU prefixes and exact restart checks gating long runs; source/calibration/backend hashes registered. Data4 outputs; scientific acceptance and full-window review pending. |
| 2026-10-26 | [Frozen contact-law comparison accepted](contact_law_comparison_assessment.md), [design](contact_law_comparison.md), [independent audit](../archive/study-reviews/2026-10-26-contact-law-comparison/review.json) | Three fresh histories, four nested contexts, two source clocks; one pooled initial trace calibration, reference length0.629231667. All144 spectra,192 paired Radau/BDF trajectories and96 independent DOP853 repeats pass. Both laws support early formation and mature retention in12/12 refined contexts. Mature near-uniform probes form in2/12 distance-law versus7/12 membrane contexts by240. History1103 polarity/full regain growing modes; polarity forms by137.5, full remains below threshold despite positive growth. Two early membrane probes remain relaxing at240; no extensions. The first audit's duplicate t78 log lookup was corrected without changing results/gates, with original audit code retained. Production94.9s, completed audit38.4s, no full-field reads/copies. Current live law unchanged; next qualify targeted moving comparison on the optimized backend. |
| 2026-10-26 | [Early cell-role predictors completed](cell_role_predictors_assessment.md), [fixed analysis specification](cell_role_predictors.md), [separate audit](../archive/study-reviews/2026-10-26-cell-role-predictors/review.json) | Reused three fresh histories, four contexts and both clocks. Predictors at t18; outcomes t54–78 and t234–258; whole-history held-out fits. Nine single geometry/polarity/spectral attributes have amplitude R² near zero. A scaled initial-chemistry/full-graph forecast has formation R²0.338/0.377/0.384 and balanced role accuracy92.3%/100%/78.1% for histories1101/1102/1103. Initial chemistry alone is better in amplitude R² for1101; no scalar attribute consistently improves it across all histories. Sisters grow more dissimilar; compensating daughter noise is an existing confound, not identity inheritance. Seven tests and independent reconstruction of264 fitted comparisons pass; all role classifications agree between clocks. About138s CPU analysis/audit, no new simulations, no full-field copies. Derived data on data4. README/plan updated; next is transport interpretation, not another predictor grid. |
| 2026-10-26 | [Full-network continuation accepted](network_continuation_assessment.md), [weak-coupling argument](network_weak_coupling.md), [exception confirmation](network_continuation_confirmation.md) | All192 traces,96 arclength pairs,48 source-clock pairs and72 Radau/BDF integration checks pass. Both native/exchanged patterns persist at rho=0.01 in12/12 refined contexts. Finite folds occur on every tracked branch; at rho=0.001,s=0.01 all native starts become uniform, while exchanged starts reach alternative stable patterns in history1102 off and history1103 off/tension-adhesion. All3 exceptions pass coarse-source replay and12 signed perturbation returns. Three existing histories, zero new histories. CPU continuation42.7s, main audit170.4s, confirmation23.5s. Proof for a fixed finite graph rules out nonuniform positive steady states at sufficiently weak coupling with positive basal production; does not exclude oscillations or supply a numerical threshold. README/model/plan updated. Next: existing-data predictors of chemical roles. |
| 2026-10-26 | [Full-network continuation design](network_continuation.md), [configuration](network_continuation_config.json) | CPU-only study registered on data4: 24 accepted graphs, native/exchanged pattern families, basal-production and global-coupling slices, two arclength steps (192 traces). All 32 chemical variables free. Uniform branches use the new equilibrium. Sixteen software tests pass; one graph used for an operational continuation pilot after recording the design, before registration. Four workers. Old fixed-context implementation preserved in source snapshots. No GPU or new histories; completion and independent numerical acceptance pending. |
| 2026-10-26 | [Kinetics robustness accepted](kinetics_robustness_assessment.md), [separate numerical audit](../archive/study-reviews/2026-10-26-kinetics-robustness/review.json) | Eight variants, 144 held-neighbor contexts, 2844 CPU trajectories within three existing fresh histories. Basal production creates finite low-branch folds; at rho=0.001, all selected withdrawal schedules reach the single remaining state at 1% coupling in 3/3 histories. At full coupling unsaturated rho<=0.01 retains two crossed outcomes in 72/72 refined contexts; rho=0.1 gives one. Saturation alone retains 66/72. All endpoint/root/source-clock/baseline checks pass; 164708 bracketed roots and 732 BDF trajectories audited. Fourteen focused tests passed. Original live GPU equations unchanged; new arrays on data4. README claims revised; next full-network continuation and re-equilibrated neighbors. |
| 2026-10-26 | [Research priority reset](plan.md), [kinetics screen](kinetics_robustness.md), [frozen historical plan](lab_notebook/2026-10-26-historical-implementation-plan.md) | User redirects effort from repeated memory characterization toward kinetics, full-network theory, cell-selection predictors, shape, inheritance and scale. Registered 8 kinetic variants across 144 existing fixed contexts; four CPU workers, data4 outputs, no GPU run. Original source/model studies preserved. README reduced to five core claims, led by fresh-origin histories; prior README/plan/ledger/notebook snapshots retained in archive/study-document-snapshots/2026-10-26-before-kinetics-priority-reset. Study completion and numerical/scientific acceptance remain separate. |
| 2026-10-26T09:41:57.590731-04:00 | [Moving delayed crossed-age assessment](moving_delayed_crossed_age_response_assessment.md), [acceptance data](moving_delayed_crossed_age_response_assessment.json), [independent audit](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/review.json) | All144 new paths,72 timestep pairs and24 response comparisons accepted within three existing histories. Completed October26 03:44EDT after the preserved reporting-only recovery. Late→early delayed responses remain resolved in3/3 histories for both signs/clocks (RMS0.40509–0.41843; threshold0.01), retaining74.4–75.6% of matched immediate magnitudes. Early→late unresolved in3/3. Saved-array/BDF audit, nonchemical checkpoint inheritance and dose accounting pass. Maximum chemical clock error0.000356; waveform error2.10e-5. Supports coupled-tissue history dependence; matched current surroundings are the next test. README science row updated; ledger snapshot and manuscript unchanged. No new experiment launched. |
| 2026-10-25T20:32:02.239548-04:00 | [Moving delayed crossed-age reporting recovery](moving_delayed_crossed_age_recovery.md), [partial assessment](moving_delayed_crossed_age_response_partial_assessment.json), [relaunch](moving_delayed_crossed_age_response_relaunch.json) | Original coordinator stopped October25 15:33EDT after64/144 paths with a report-lookup StopIteration: five-field key compared with four values. Original source/protocol/failure retained. Separate one-field reporting fix;61 tests pass. Independent partial audit verifies64 completed paths,32 timestep pairs and eight history1101 comparisons. History1101 late→early delayed responses remain resolved (RMS0.41839–0.41843, both signs); early→late unresolved. All three waits complete, but histories1102/1103 responses pending. Resume PID1405866 at20:31EDT, remaining80 paths; estimate5.5–7h (October26 02:02–03:32EDT), final audit afterward. New log recovery-run.log; no full-study acceptance. |
| 2026-10-25T14:53:38.273426-04:00 | [Moving delayed crossed-age interim](lab_notebook/2026-10-25-moving-delayed-crossed-age-interim-145338.json) | 56/144 new paths complete; all 24 waits complete; 28 paired-clock checks pass. Saved-array reconstruction of history 1101 delayed challenges: late→early resolved for both signs/clocks (RMS 0.4184); early→late unresolved. History 1102/1103 challenges pending. All three histories retain late→early unpulsed separation and nearly converge early→late. Common doses equal the accepted frozen doses. GPU active; remaining estimate 6.1 h, range 5.5–7 h; final independent audit excluded. Interim only; no protocol changes or scientific acceptance. |
| 2026-10-25T12:02:41.981517-04:00 | [Moving delayed crossed-age interim](lab_notebook/2026-10-25-moving-delayed-crossed-age-interim-120241.json) | 21/24 wait tails complete (21/144 total new paths); 10 full-wait clock pairs pass, no recorded failure. Late→early target chemistry remains separated after 24 units in all three histories (refined log-RMS 1.66–1.81); early→late nearly converges in histories 1101/1102, with 1103 pending. Neighbor states also differ. Pulse challenges have not started, so retained response behavior is not yet established. GPU active. Remaining central estimate 9.1 h, range 8–11 h; final independent audit excluded. No new scientific acceptance or protocol change. |
| 2026-10-25T08:35:17.612012-04:00 | [Moving delayed crossed-age study launched](moving_delayed_crossed_age_response_launch.json), [registered design](moving_delayed_crossed_age_response.md) | Three existing histories, high recipient, late→early and early→late transfers. Reuse 24 accepted six-unit unpulsed prefixes; continue 18 units before six-unit challenges. 144 new optimized-GPU paths: 24 wait tails, 72 delayed paths, 48 matched-dose immediate pulses. Register common safe doses after all waits and before challenges; recompute frozen references at those doses. Paired clocks and inherited numerical/physical gates unchanged. 57 targeted tests pass. Input hashes and the first eight-step NumPy/GPU check, exact restore and reused-prefix junction pass; continuation is advancing. Full-window paired-clock checks and final independent review remain pending. PID 1315245; data4. Initial estimate 12–16 h (October 25 20:35 to October 26 00:35 EDT). No new scientific result accepted. |
| 2026-10-25T00:31:51.901551-04:00 | [Delayed crossed-age challenge accepted](delayed_crossed_age_response_assessment.md), [audit](../archive/study-reviews/2026-10-25-delayed-crossed-age-response/review.json) | Three existing histories; high recipient; frozen geometry, evolving finite neighbors. After 24-unit wait, late→early state responses remain resolved in 3/3 histories for both signs (RMS 0.357–0.367); early→late remains unresolved. Early→early contrasts become resolved in 3/3, indicating divergence during the wait. 72 delayed trajectories and 48 matched-dose immediate pulses pass DOP853/Radau and independently implemented BDF audit of all waits/challenges and 108 classifications; 29 tests pass. Maximum BDF response error 9.55e-7 <1e-5. Original-dose failure and common-dose amendment preserved. Production 21 s, audit 10 s, data ~5.23 MB. Coupled-tissue history dependence, not cell-intrinsic memory. Next: moving wait-and-challenge confirmation; no GPU job launched. |
| 2026-10-25T00:28:08-04:00 | [Delayed crossed-age screen launched](delayed_crossed_age_response_launch.json), [design](delayed_crossed_age_response.md) | Reuse 24 accepted frozen waits, then challenge after24 units for six units. Three existing histories, high recipient, all four age combinations and both signs. 72 new delayed paths plus48 new matched-dose immediate pulses;24 immediate controls reused. Common doses calibrated with a9% margin after the documented precheck failure; no history-specific wait tuning. 29 software tests pass. CPU DOP853/Radau, solver-specific full waiting endpoints; independent BDF wait+challenge audit required. Data4 outputs; no moving/GPU simulation launched. |
| 2026-10-25T00:26:20-04:00 | [Delayed-dose precheck and amendment](delayed_crossed_age_response_dose_amendment.json) | The original-dose preparation stopped before registration or challenge execution: former pulses equal82.9%–90.9% of the most depleted post-wait target amounts, exceeding10%. Initial design/code and failure preserved. Keep the24-unit wait; choose one common per-history dose from all post-wait preparations and both solvers, using9% of the minimum amount for numerical margin. Recompute immediate signed responses at the same smaller doses; do not rescale historical nonlinear responses. |
| 2026-10-24T21:12:12-04:00 | [Moving crossed-age confirmation accepted](moving_crossed_age_response_assessment.md) | All72 new paths,36 timestep pairs and54 classifications pass separate saved-data/checkpoint/amount and independent BDF review;26 software tests pass. Three existing histories, high-recipient position, both pulse signs, elapsed0–6. Late states in early moving environments resolve in3/3 histories (RMS0.542–0.556); early states in late environments remain unresolved in3/3 (RMS0.000135–0.001619). Environment modulation remains resolved. Reuse72 same-age moving prefixes. Completed23October23:43EDT; coordinator5h3m28s, audit15m30s. Immediate state-dependent behavior with context modulation, not durable identity. Next: cheap delayed crossed-age challenge before further moving runs; no new simulation launched. |
| 2026-10-23T18:40:07-04:00 | [Moving crossed-age confirmation launched](moving_crossed_age_response_launch.json), [registered design](moving_crossed_age_response.md) | Three existing histories, high-recipient position, both cross-age state/environment exchanges and pulse signs, elapsed0–6. 72 new optimized-GPU paths, paired clocks; reuse72 accepted same-age moving prefixes. 26 targeted tests pass. Each path retains CPU-prefix, exact-replay, physical/conservation and timestep gates. PID1092561; outputs on data4; initial estimate5–8hours. Tests whether the frozen state contribution survives evolving mechanics; no new history, durable-identity claim or scientific acceptance at launch. Resume preserves interrupted paths and cannot bypass recorded numerical failures. |
| 2026-10-23T18:33:40.819298-04:00 | [Crossed-age response screen accepted](crossed_age_response_assessment.md) | 72 new cross-age and 72 reused same-age frozen paths pass DOP853/Radau and independent BDF review; 216 classifications. Late states resolve in early environments (12/12 early contrasts); early states in late environments do not (0/12). Environmental modulation and age interaction remain resolved. Three histories, fixed geometry/evolving neighbors, immediate state-copy challenge. 82 s production, 26 s review, ~12.34 MB; no GPU run. Supports a bounded chemical-state contribution, not autonomy or a moving cross-age result. No automatic timing-grid expansion or new run. |
| 2026-10-23T18:31:09.489910-04:00 | [Crossed-age decision screen launched](crossed_age_response.md) | After project review, separate target state age (t18/t78) from bundled environment age before further 3D work. Reuse 72 accepted frozen paths; 72 new cross-age chemical paths, evolving finite neighbors, fixed geometry, matched prior doses and selected IDs. 20 targeted tests pass; DOP853/Radau plus independent BDF review required. Three existing histories, 216 nested contrasts, no GPU run or automatic expansion. Small arrays on data4; numerical kernel unchanged. |
| 2026-10-23T16:18:09.836634-04:00 | [Developmental response timing accepted](development_response_timing_assessment.md) | All 144 paths, 72 timestep pairs and 48 classifications pass independent checkpoint/hash/BDF and response audit. Three existing histories. t18 first-six-unit effects resolve only in history 1102 high recipient (both signs); t78 resolves both positions/signs in all three histories. All t18 full-window effects resolve, so later amplification must not be called starting-state identity. Same cells/doses as accepted t258. Completed 23 October 06:25 EDT after preserved termination/relaunch; recorded stage time 32 h 36 min. No exact onset, autonomy or polarity-specific causal claim. Next: limited intermediate snapshots; no new simulation launched. |
| 2026-10-22T22:01:28.061297-04:00 | [Developmental timing study relaunched](development_response_timing_relaunch.json) | User reported termination; old PID absent, GPU idle, no recorded numerical failure. Retain 106 complete paths (t18:72, t78:34). Preserve interrupted t78 h1102 low-recipient/high-state positive fine path at elapsed6 under data4 interrupted/20261022T220129; rerun this path from original preparation, then finish 38 paths. Pinned inputs/backend verified; completed metadata/evidence availability checked and paired gates recomputed; full final audit remains pending. First new eight-step CPU/GPU and exact-restore check passes. PID 969413; unchanged solver/protocol; expected remaining 8–10 h, approximately 23 October 06:00–08:00 EDT. |
| 2026-10-22T19:19:09.998473-04:00 | [Developmental response timing interim](lab_notebook/2026-10-22-development-response-interim-191909.json) | 101/144 paths and 50/72 timestep pairs pass recorded gates. t18 stage complete: early 0–6 state effects resolve only in history 1102 high recipient (both signs; 2/12 contrasts); all 12 resolve over 0–24, so differences can grow during the assay. t78 history 1101 resolves both positions/signs in both windows; histories 1102/1103 incomplete. Max recorded waveform clock error 0.00711 <0.01. Active GPU; approximately 9.5 h remaining, central finish 23 October 04:50 EDT, conditional range 03:25–06:15. No final acceptance or new run. |
| 2026-10-21T20:18:47.201408-04:00 | [Developmental response timing launched](development_response_timing.md), [launch record](development_response_timing_launch.json) | Archived t18/t78 polarity states in histories 1101–1103, fixed t78-selected IDs, identical per-history doses to accepted t258 assay. 144 moving paths, both recipient positions/states/signs/clocks, 24-unit challenges. 25 targeted checks and first actual-start eight-step CPU/GPU/exact-restore check pass; first moving path advancing. Optimized numerical kernel unchanged, single-pass storage. Serial stages fail closed; separate actual-start CPU/GPU and replay checks. PID 833438; data4 outputs; initial 36–48 h estimate. Earlier selection is retrospective, no onset-time or identity result accepted at launch. |
| 2026-10-21T19:21:56.546456-04:00 | [Native developmental responses accepted](native_development_response_assessment.md), [audit](../archive/study-reviews/2026-10-21-native-development-response/review.json) | 72 paths, 36 timestep pairs and 24 registered contrasts pass independent saved-data/BDF review. Three existing histories; untouched t258 states selected by t78 extrema, both recipient positions and pulse signs. Early state-effect RMS 0.490–0.545; waveform clock error 6.7e-05. Exploratory high-state context effects 0.187–0.220; a small late state effect persists in history 1103 low position. Runtime 20 h 3 min. Context-dependent native chemical phenotype, not autonomy, onset timing or polarity-specific causality. Numerical source and coordinator status unchanged; no new simulation launched. |
| 2026-10-19T09:36:01.093872-04:00 | [Single-pass checkpoint optimization accepted](checkpoint_io_assessment.md) | Identified five repeated compressed writes in legacy optimized checkpoint stack. Opt-in storage-only subclass inherits numerical step/restore unchanged; default DEFLATE level 1. Two real checkpoint cases: ~71–73 s to ~9 s, ~1% larger files; all fields bitwise identical and every format/API passes exact eight-step replay. 22 targeted tests pass. Data4 artifacts. Prefer new writer in future supported runners; no old runner/source transition, no numerical scope expansion and no long job launched. |
| 2026-10-19T09:11:00.793255-04:00 | [Optimized delayed qualification accepted](optimized_delayed_qualification_assessment.md), [audit](../archive/study-reviews/2026-10-19-optimized-delayed-qualification/review.json) | 32 paths, 16 timestep pairs, eight outcome records pass independent saved-data/BDF review. Histories 1101/1103, low context, both states/clocks/signs, t330–378. Max backend response error 6.982e-6 <1e-5. Runtime 10 h 58 min; path times ~2.1% longer than historical original counterparts (not controlled timing). Step-only speed gain does not establish total-run gain. Scoped optimized use accepted; no default change or new job. |
| 2026-10-18T19:21:30.064670-04:00 | [Optimized moving delayed qualification launched](optimized_delayed_qualification_launch.json), [design](optimized_delayed_qualification.md) | 32 paths, histories 1101/1103, low context, both target states/clocks and control/±pulse continuations from optimized moving-wait endpoints. Compare full trajectories, endpoint phase and normalized response against reviewed original outputs. 25 targeted tests pass. PID 329621; protocol SHA256 `c35734ebc7f6ef87f2f12546b5384d97d45180b95ca4ebc111e627243f4b1d5a`. Data4 outputs; initial 10–14 h estimate. Numerical qualification only; separate final review required before scope extension. |
| 2026-10-18T19:14:15.236186-04:00 | [Optimized mature rebenchmark completed](optimized_rebenchmark_assessment.md) | User renewed optimized-backend preference. Six current cases, 18 timed pairs, three histories/both clocks; 17 regression tests pass. Median case step speedup 1.334×; numerical differences negligible and all six exact-restart checks pass. Checkpoint writing remains substantial. Short-window only; next full wait/challenge qualification against saved original references. No long job launched; old stop record retained. |
| 2026-10-18T18:33:07.994055-04:00 | [Moving delayed-challenge response accepted](moving_delayed_response_assessment.md), [independent audit](../archive/study-reviews/2026-10-18-moving-delayed-response/review.json) | All 96 paths, 48 timestep pairs and 60 response contrasts pass saved-data/BDF audit. Three histories retain state-dependent responses after moving wait; primary separations 0.504–0.533 in both contexts/signs. Context/interaction effects below threshold, not proven absent. Runtime 33 h 26 min. Next: match current neighbor context to separate target-state storage from collective support. No new job launched. |
| 2026-10-18T16:39:25.562015-04:00 | [Moving delayed-challenge interim](lab_notebook/2026-10-18-moving-delayed-interim-163925.json) | 93/96 paths and 46/48 timestep pairs pass. Histories 1101/1102 fully compared; history 1103 low-context state contrast also resolves for both signs/windows. High-context final pulses pending. GPU active; 45–65 min estimated remaining, central finish October 18 17:30 EDT. Final independent review pending. |
| 2026-10-18T07:55:44.860636-04:00 | [Moving delayed-challenge interim](lab_notebook/2026-10-18-moving-delayed-interim-075544.json) | 69/96 paths and 34/48 timestep pairs pass. Histories 1101/1102 completed: state effects resolve in both contexts/signs/windows; context and interaction effects below registered threshold. History 1103 underway. Recent-throughput estimate 9.0 h remaining; allow 8–10 h. No independent final acceptance yet. |
| 2026-10-17T15:54:02.342728-04:00 | [Moving delayed-challenge interim](lab_notebook/2026-10-17-moving-delayed-interim-155402.json) | 24/96 paths and 12/48 timestep pairs pass. History 1101 low-context delayed state contrast resolves for both signs; full high-context comparison and histories 1102/1103 pending. GPU active; central remaining estimate 23.1 h, approximately 22–26 h allowing throughput variation. No full acceptance or protocol changes. |
| 2026-10-17T08:07:22.898942-04:00 | [Moving transfer–wait–challenge launched](moving_delayed_response_launch.json), [design](moving_delayed_response.md) | Original GPU; 96 new paths: 24 moving waits followed by 72 control/signed-dose continuations, three existing histories and both clocks. Transfer t330, moving wait to t354, challenge to t378. Fixed equal doses; paired gates and CPU-prefix/exact-restart checks. 23 targeted tests pass. PID 59283; protocol SHA256 `f93d889b63ecb65d7a49281b01f139a951618aa636b888804f76f7931d37b428`. Data4 outputs; initial estimate 28–36 h. Numerical/scientific acceptance pending; no autonomy claim. |
| 2026-10-17T07:59:01.020534-04:00 | [Delayed crossed-state response accepted](delayed_state_response_assessment.md), [design](delayed_state_response.md) | Fixed 24-unit wait, unchanged equal doses, 36 new frozen-geometry continuations; 22 targeted tests and independent BDF relaxation+challenge audit pass. State contrasts resolve in all three histories and both contexts; context/interaction contrasts below 0.01, with history 1101 high-state context 0.009989 near cutoff. Retained coupled-system behavior, not autonomous cell memory. All new arrays on data4. Next: moving transfer and moving wait before delayed challenge on original GPU. No active job from this stage. |
| 2026-10-17T07:54:41.436324-04:00 | [Crossed state/context frozen response accepted](crossed_state_response_assessment.md), [design](crossed_state_response.md) | 36 trajectories across three existing histories; 18 tests and independent BDF audit pass. State effects resolve in both common starting contexts in all three histories. High-state context and interaction effects resolve in 1101/1102, just below primary threshold in 1103; low-state context effects unresolved. Finite neighbors evolve; geometry frozen; pulse immediate after externally accounted concentration transfer. Data4 outputs. Next: preregistered delayed challenge, then original-GPU moving transfer. No active job remains from this stage. |
| 2026-10-17T07:52:15.863189-04:00 | [Moving equal-amount response accepted](moving_equal_amount_response_assessment.md) | All 24 new paths and 12 timestep pairs pass; separate saved-data/BDF audit passes. Three existing histories retain different low/high responses to equal absolute doses for both signs, in moving/frozen arms and both windows. Primary moving RMS separation 0.506–0.532; maximum waveform clock error 1.728e-5; moving/frozen waveform difference <=0.001282. Runtime 7 h 33 min; data4 outputs retained. Supports state-and-context-dependent behavior, not cell-autonomous identity. Next: crossed chemical-state/context response assay. No new job launched. |
| 2026-10-16T23:54:52.617942-04:00 | [Moving equal-amount response launched on data4](moving_equal_amount_response_data4_launch.json), [design](moving_equal_amount_response.md) | User selected data4 after data2 failure. Frozen prerequisite recomputed from intact old-drive inputs: 30 trajectories and independent BDF audit pass, same maximum errors as prior audit; prior acceptance archived. 29 targeted tests pass. Original GPU, 24 new paths, 12 verified controls reused, three existing histories, both clocks, ±10% common reference amounts. PID 16703; protocol SHA256 `454dab01cee0ca6efdf03cb25264bd12f76ee930e319a62d058d4b9ac027059a`. Initial estimate 7–9 hours. Numerical and scientific acceptance pending. No historical data moved or deleted. |
| 2026-10-16T23:44:12-04:00 | [Moving equal-amount launch blocked](moving_equal_amount_response_launch.json), [design](moving_equal_amount_response.md) | 29 tests pass; 24 original-GPU paths planned with 12 reviewed controls reused. No job launched: /mnt/data2 returned errno 5; ext4 shutdown, journal abort and offline device recorded. Code/design retained locally. No repair, remount or fallback path attempted. Reverify frozen input evidence after drive recovery before registration. |
| 2026-10-16T23:38:13-04:00 | [Equal-amount frozen response accepted](equal_amount_state_response_assessment.md) | New data root /mnt/data2/Documents/Python/embryogenesis-simulation/output. Thirty frozen trajectories across three histories; DOP853/Radau plus separate BDF audit pass. Same absolute signed doses retain low/high response differences at both sizes/signs and both windows; primary distances 0.506–0.532. This removes unequal amount as the sole explanation, not baseline/context dependence. Twelve tests pass. No moving run launched; original GPU remains selected for future scientific runs. |
| 2026-10-16T23:00:57-04:00 | [Moving-state response reviewed](moving_state_response_assessment.md) | Original GPU solver: all 36 paths and 18 timestep pairs pass, plus saved-data/BDF audit. Three histories show low/high response differences to both fractional pulse signs in moving/frozen arms. Primary RMS distances 0.522–0.552; waveform timestep error <=2.97e-6. Equal fractions deliver unequal amounts (high/low ~39,39,1174), so next priority is matched-amount stimulation. Completed 2026-10-16T21:34:02-04:00, runtime 11h20m. No new run, identity claim or optimized-backend adoption. |
| 2026-10-16T13:35:09-04:00 | [Moving-state response interim](lab_notebook/2026-10-16-moving-state-response-interim-133509.json) | 10/36 paths and 5/18 timestep pairs pass. History 1101 negative pulse: low/high normalized responses differ in moving/frozen arms, RMS distance ~0.552 over 0–6; matched clock waveform discrepancy 1.78e-6. Other histories and positive-pulse comparison pending. About 8.0 hours remain; central completion 2026-10-16 21:32 EDT. Original GPU backend; no final acceptance. |
| 2026-10-16T10:13:48.463162-04:00 | [Moving persistent-state response launched](moving_state_response.md) | Original WithdrawalGpu, 36 paths across three existing histories: intact t330 low/high endpoints, control and ±10% activator pulses, both clocks, 24-unit horizon. Each clock starts from the same refined endpoint. Matched moving/frozen responses; primary 0–6 and secondary 0–24 windows, additional waveform refinement gate. 15 tests pass. PID 1426540; [status](../output/studies/moving-state-response/status.json), protocol SHA256 `dd5c747df7d395a4574891f591329c930cde07429a0acda7385e3242d54647eb`. Initial estimate 10–14 hours; no identity claim or acceptance yet. |
| 2026-10-16T10:11:36.105996-04:00 | [Optimized long qualification stopped by user](../output/studies/optimized-long-qualification/status.json) | Coordinator 1425277 terminated as requested. 0/12 complete; first path reached elapsed 4.2/72. Partial outputs preserved; no long-backend acceptance. Continue scientific tests with original GPU solver. |
| 2026-10-16T10:07:46.667421-04:00 | [Selected long optimized qualification launched](optimized_long_qualification.md) | Twelve 72-unit optimized paths: history 1101 abrupt/ramp and history 1103 abrupt, low/high, both clocks. Compare reviewed original trajectories with unchanged gates and matched late outcomes; two existing histories, no new biological replication. 21 targeted tests pass. PID 1425277; [status](../output/studies/optimized-long-qualification/status.json); protocol SHA256 `1fa1c06c63d45699cc68ee2ed299f0ca2f611e1dd66ab4a25a451d9e84b20339`. Initial estimate 8–10 hours. Separate review required; no default switch. |
| 2026-10-16T09:53:14-04:00 | [Opt-in optimized backend integrated](optimized_mature_backend.md) | Versioned OptimizedWithdrawalGpu, constant-adhesion/16-cell/no-division guards and source/binary checkpoint provenance. Four 200-step integrated/archive comparisons match exactly, CPU prefixes and exact restarts pass, 27 regression tests pass. Original step unchanged; legacy restore now rejects optimized checkpoints. Previous original bytes preserved against accepted hash. No default switch or new science job; existing six-unit scope retained. |
| 2026-10-16T09:36:29-04:00 | [Production-GPU optimization reviewed](production_speed_validation_assessment.md) | Eight six-unit paths and saved-data audit pass in two histories at both clocks. Checked steps 44.97 → 34.00 ms (1.323×; 24.4% time saved); full paths 1.111–1.174×. Maximum backend chemical log error 1.30e-9; timestep error remains 0.001900. Exact restarts and CPU prefixes pass. Scoped mature constant-adhesion acceptance only; no production integration or new study launched. |
| 2026-10-16T08:04:05.881998-04:00 | [Production-GPU speed qualification launched](production_speed_validation.md) | Eight six-unit paths: histories 1101/1102 abrupt-low, original/candidate backends, dt=0.001875/0.0009375. Actual-start CPU reference, exact restarts, trajectory and timestep gates precede three paired timing trials. Four comparison smoke checks pass. PID 1393786; [status](../archive/benchmarks/2026-10-16-production-validation/status.json). Original solver unchanged; no automatic adoption. Approximately 45–75 minutes initially, subject to CPU checks/I/O; update from observed progress. |
| 2026-10-16T08:00:56-04:00 | [Long moving-neighbor withdrawal reviewed](fresh_moving_neighbors_long_assessment.md) | All 36 paths, 18 timestep pairs and independent saved-data/BDF audit pass; three existing histories. Intact and gradual withdrawal retain target separation in 3/3 histories; abrupt withdrawal causes target convergence in 1101/1102, retains separation in 1103. Moving/frozen classifications agree at both clocks. Completed 2026-10-16T06:12:20-04:00, runtime 29h42m. Finite-window mature intervention with 1% residual coupling, not autonomous identity. Next: full-window optimized-backend validation on the now-free production GPU; no job launched. |
| 2026-10-15T19:22:41-04:00 | [Long moving-neighbor interim snapshot](lab_notebook/2026-10-15-moving-neighbors-long-interim-192241.json) | 23/36 paths and 11/18 timestep pairs complete; all recorded checks pass. History 1102 now matches 1101 for intact separation and abrupt target convergence in moving/frozen arms at both clocks. Its ramp comparison remains pending; history 1103 has not started. Active refined ramp-low at 5.85/72. About 10.9 hours remain, central finish 16 October 06:15 EDT (roughly 05:30–07:30 conditional range). No final scientific acceptance. |
| 2026-10-15T14:05:19-04:00 | [Mechanics and geometry speed benchmark](spatial_speed_benchmark.md) | Isolated spare-GPU prototype: 66.73 → 50.47 ms per step, 1.322× speedup. Three paired trials and short checks in histories 1102/1103 pass; exact restart checks pass. Visible fields agree, effective carry differs by at most 3.33e-16. Production study continues unchanged (16/36 paths); full-window and production-GPU qualification remain required. |
| 2026-10-15T13:46:55-04:00 | [Isolated adhesion speed benchmarks](adhesion_speed_benchmark.md) | Spare GTX 1080; production GTX 1080 Ti study continues unchanged. Plain PyTorch full-step speedup 1.014×; fused CUDA 1.071×. Three paired short trials each retain existing numerical checks; visible fields and chemistry match, effective carry differs at roundoff. One checkpoint only; no scientific backend qualification or full-study speedup claim. |
| 2026-10-15T13:16:19-04:00 | [Long moving-neighbor interim snapshot](lab_notebook/2026-10-15-moving-neighbors-long-interim-131619.json) | 15/36 paths, 7/18 timestep pairs pass. All schedules complete for history 1101: intact and gradual withdrawal retain late separation; abrupt withdrawal yields target convergence, for moving/frozen arms at both clocks. Active history 1102 abrupt-low refined near elapsed 40.05/72. Roughly 17 hours remain; central completion 16 October 06:15 EDT, conditional on speed/gates. No final acceptance. |
| 2026-10-15T07:02:07-04:00 | [Long moving-neighbor interim snapshot](lab_notebook/2026-10-15-moving-neighbors-long-interim-070207.json) | 7/36 paths and 3/18 paired comparisons complete, all recorded gates pass. History 1101 abrupt preparations converge at the target in moving and frozen arms at both clocks; tissue remains patterned. Intact fine path retains separation, refined path near completion; ramp and other histories pending. About 23 hours remain; central finish 16 October around 06:10 EDT (22–25-hour range conditional on speed/gates). No new scientific acceptance. |
| 2026-10-15T00:30:33-04:00 | [Full moving/frozen withdrawal experiment launched](fresh_moving_neighbors_long.md) | Three existing histories, 36 moving paths at dt=0.001875/0.0009375, identical fine prepared starts, low/high states and intact/abrupt/ramp schedules. Common 72-unit horizon gives 62 units after ramp completion; final 24-unit outcomes are separation/convergence/unresolved, requiring timestep agreement. Fourteen software checks pass. Process 1105778; [status](../output/studies/fresh-moving-neighbors-long/status.json), [protocol](../output/studies/fresh-moving-neighbors-long/protocol.json) SHA256 `5dff00bb05ab245bd5f7e98a62340de60997f458e289a4162ef3811752777215`. Initial estimate 24–32 hours, to be updated from completed pairs. Actual-start reference checks, exact restarts and full-window gates remain mandatory. No new identity or persistence claim; manuscript/ledger unchanged. |
| 2026-10-15T00:20:27-04:00 | [Abrupt-withdrawal refinement accepted](fresh_moving_neighbors_refinement_assessment.md) | Histories 1101/1102 both pass identical-state dt=0.001875/0.0009375 comparisons. Maximum log errors 0.001896/0.001900, below 0.005; independent saved-array and BDF review passes. Rapid excursions persist. Runtime 16m16s, completed 15 October at 00:16:50 EDT. Six-unit scope only; no convergence-order or identity claim. Next: separately register complete withdrawal plus 60-unit follow-up with paired clocks. No follow-up launched. |
| 2026-10-15T00:00:41-04:00 | [Moving-neighbor abrupt-transition refinement launched](fresh_moving_neighbors_refinement.md) | Two existing histories (1101/1102), low-prepared abrupt 1% withdrawal, same accepted fine prepared states, dt=0.0009375 for six units. Ten software checks pass. Actual-start NumPy/GPU prefix and exact restart precede paired comparison with dt=0.001875; chemical tolerance tightened to 0.005 and improvement required. Process 1099752; [status](../output/studies/fresh-moving-neighbors-refinement/status.json), [protocol](../output/studies/fresh-moving-neighbors-refinement/protocol.json) SHA256 `6acfa187c157c933b670aa13b420a3932d036abb58e6f546b9423a434fc489fc`. About 15–20 minutes anticipated from prior timings, subject to gates and I/O. Separate review before longer experiment; no new scientific claim. |
| 2026-10-14T23:55:42-04:00 | [Moving-neighbor qualification completed and reviewed](fresh_moving_neighbors_qualification_assessment.md) | All 36 paths and 18 timestep pairs pass in three histories. Independent saved-data/BDF review passes; largest chemical timestep error 0.00719 against 0.01. Intact and incomplete-ramp states remain separated; abrupt low preparations in 1101/1102 undergo a large excursion while 1103 remains low. Six-unit scope only; ten-unit ramp incomplete. Runtime 3h03m, completed 14 October at 23:31:38 EDT. Next: complete withdrawal and matched follow-up, with finer checks of abrupt transitions. No follow-up launched; manuscript, ledger and README claims unchanged. |
| 2026-10-14T20:29:03-04:00 | [Moving-neighbor numerical qualification launched](fresh_moving_neighbors_qualification.md) | Three histories, 36 paths, six-unit windows, low/high starts and intact/abrupt/ten-unit ramp schedules. Eight-step actual-start NumPy/GPU checks, exact restart, inherited physical and timestep gates, matched frozen controls. Process 1069117 on the qualified GPU. [Live status](../output/studies/fresh-moving-neighbors-qualification/status.json); [protocol](../output/studies/fresh-moving-neighbors-qualification/protocol.json), SHA256 `158daca3aa17542abdbfdcffa7da49434ae0360ab8a405461563da4f94a9d48f`. Eight transport/schedule tests passed. Qualification only: no long persistence claim and no automatic longer launch. Ledger and manuscript unchanged. |
| 2026-10-14 | [Finite evolving-neighbor assay completed](fresh_finite_neighbors_assessment.md) | All 108 finite-network trajectories and three source-clock pairs pass; independent BDF/conservation review agrees. Two target preparations remain distinct in 6/9 schedules in 1101/1102 and 9/9 in 1103; no concentration clamp. Qualitative withdrawal descriptors match clamped controls, concentrations differ. Production 49.8 s, review 30.6 s. Next: separately registered moving-geometry checks; no follow-up launched. Manuscript and ledger unchanged. |
| 2026-10-14 | [Withdrawal-duration/strength map completed](fresh_withdrawal_map_assessment.md) | All 504 trajectories and three source-clock pairs pass; independent segmented BDF review agrees. Stronger withdrawal requires longer sampled ramps in 1101/1102; exact thresholds are not inferred. High controls remain high, no unresolved cases. Next: finite evolving support in the fresh cohort; no follow-up launched. Manuscript and ledger unchanged. |
| 2026-10-14 | [Withdrawal-rate assay completed](fresh_withdrawal_rate_assessment.md) | All 72 trajectories and three source-clock pairs pass; independent segmented BDF review agrees. Histories 1101/1102 lose low under immediate/1-unit withdrawal but retain it for 10–1,000-unit ramps. Long waiting before abrupt withdrawal does not rescue. History 1103 always retains low; high controls stay high. Production 34.7 s, review 16.3 s. Next: rate/strength switching map; no follow-up launched. |
| 2026-10-14 | [Coupling continuation completed](fresh_coupling_continuation_assessment.md) | Scan of 144 fixed contexts; 128,880 roots independently checked; all 60 preselected withdrawal/local-return trajectories pass BDF. No positive fold detected; singular zero limit. Abrupt 1% withdrawal loses low state in 1101/1102 spot checks although the low equilibrium remains stable; 1103 retains it. Production 47.5 s, review 34.0 s, serial-execution deviation documented. Next: matched abrupt/gradual withdrawal; no follow-up launched. |
| 2026-10-14 | [Crossed state/context assay completed](fresh_crossed_context_assessment.md) | All 288 trajectories / 144 fixed contexts pass; two starts reach different stable roots in every context across three histories. Independent BDF and bracketed equilibrium enumeration agree. Both source clocks pass. Production 37.7 s; review 18.9 s. Conditional chemical memory under maintained supply, not autonomy. Next: transport-coupling continuation toward isolation; no follow-up launched. |
| 2026-10-14 | [Clamped-neighbor response completed](fresh_clamped_neighbors_assessment.md) | All 432 new target-only trajectories pass DOP853/Radau and separate BDF review; twelve source-timestep pairs agree. Donor-nearer labels persist in all selected exchanges across three histories while continuous responses change. Fixed baseline supply remains, so autonomy is untested. Production 38.9 s, review 27.9 s. Next: cross initial target chemistry with fixed donor/recipient context; no follow-up launched. |
| 2026-10-14 | [Fresh-history post-exchange response](fresh_cell_response_assessment.md) | All 360 trajectories and twelve timestep pairs pass; separate BDF review reruns all 360. Selected exchanged responses are donor-nearer for both pulse signs, swap methods and windows in all three histories/four contexts. Relative similarity is not donor equivalence. Production 48.2 s; review 29.9 s. Next: intact versus clamped-neighbor response with matched baseline states. No follow-up launched; manuscript and ledger unchanged. |
| 2026-10-14 | [Fresh-history state exchange completed](fresh_cell_exchange_assessment.md) | All 24 graphs / 144 trajectories completed; three histories, four contexts, two clocks, six arms. Both swapped cells are donor-nearer in every selected pair under exact and conservative swaps; all controls and paired classifications pass. Separate BDF review of 72 control/exchange paths passes. Production 37.0 s, review 10.3 s. No autonomous identity claim. Next: matched post-exchange response assay; no follow-up launched. |
| 2026-10-14 | [Fresh-history cellwise persistence](fresh_cell_persistence_assessment.md) | Read-only analysis of 48 qualified histories; 24 maintenance paths separately recomputed. Relative roles persist in all polarity/full/off contexts across three histories; one high-to-low switch (cell 26, history 1101 tension/adhesion) agrees across clocks and deadbands. Concentrations drift; neighboring activities contrast. No new simulation. Next: matched endpoint chemical-state/context exchange with explicit amount accounting. Manuscript and ledger unchanged. |
| 2026-10-14 | [Completed fresh-history endpoint coexistence](fresh_zygote_endpoint_coexistence_assessment.md), [independent BDF review](../archive/study-reviews/2026-10-14-fresh-zygote-endpoint-coexistence/independent_review.json) | All 24 endpoint contexts and 120 chemical trials reviewed within three histories; all 12 source-timestep classifications agree. Polarity/full support local uniform/patterned coexistence in 3/3 histories. Feedback off supports initiation and maintenance in 3/3. Tension/adhesion histories 1101/1102 remain unresolved near uniform at 960 units; history 1103 initiates. Execution 43.4 seconds; independent third-solver review 41.7 seconds. Next: individual-cell state persistence and spatial organization from saved trajectories. Parent records, manuscript and ledger unchanged; no further job launched. |
| 2026-10-14 | [Completed fresh-history maintenance assessment](fresh_zygote_maintenance_assessment.md), [independent saved-array review](../archive/study-reviews/2026-10-14-fresh-zygote-maintenance/independent_review.json) | All 24 paths and 12 timestep comparisons accepted within three histories. Contrast is retained in all contexts; polarity/full networks lose growing uniform modes in 3/3 histories without erasing developed differences. All 144 checkpoint states and 288,024 dense graphs reconstructed. Next: separately registered frozen-endpoint coexistence, then cellwise behavior. No new job launched; production provisional records, manuscript and ledger unchanged. |
| 2026-10-13, observed at 21:00:29 America/New_York | [Third maintenance interim](lab_notebook/2026-10-14-fresh-maintenance-interim-010029.md) | 19/24 paths and 9/12 pairs complete; recorded checks pass. History 1103 feedback-off now paired; tension/adhesion fine at 64.3%. All completed paths retain patterns. About 5–7 hours remain, central October 14 02:05 local. Final review pending. |
| 2026-10-13, observed at17:55:00 America/New_York | [Second fresh-history maintenance interim](lab_notebook/2026-10-13-fresh-maintenance-interim-215500.md), [data snapshot](lab_notebook/2026-10-13-fresh-maintenance-interim-215500.json) | Seventeen of24 paths and eight of12 pairs complete, all recorded gates passing. Histories1101/1102 retain patterns under all four contexts through240 total units; polarity/full patterns persist after sampled growing modes vanish. History1103 feedback-off fine active at t89.55. About8–10hours remain, central14October02:04local. Final independent review pending; scientific documents/jobs unchanged. |
| 2026-10-13, observed at06:15:01 America/New_York | [Fresh-history maintenance interim](lab_notebook/2026-10-13-fresh-maintenance-interim-101501.md), [data snapshot](lab_notebook/2026-10-13-fresh-maintenance-interim-101501.json) | Six of24 paths and three of12 pairs complete, all recorded gates pass; only history1101 contributes completed comparisons. All three completed contexts retain patterns through240 total units. Polarity context reaches zero frozen-uniform growing modes at physical t133.95 but retains contrast to258. Full-feedback coarse active at t221.55. Approximately20–23hours remain, central14October02:03local; final review pending. No scientific documents or jobs changed. |
| 2026-10-12, launched at22:45:30 America/New_York; verified at22:50:12 | [Fresh-history long-maintenance launch](fresh_zygote_maintenance_launch.md), [registered design](fresh_zygote_maintenance.md), [launch verification](../archive/study-launches/2026-10-13-fresh-zygote-maintenance/launch-verification.json) | Continue all24 accepted t78 endpoints for180 further units through t258, totaling240 units since t18. Three existing histories, four inherited contexts, two clocks; zero new independent histories. All100 software checks and the independent68-source/602-input/432-array audit pass. First actual-start NumPy/GPU prefix and exact replay pass; production at t84.45 with physical gates passing. Estimated28–32hours from launch if gates pass. Each pair must pass unchanged gates; no automatic downstream assays or scientific acceptance. |
| 2026-10-12, completed at21:34:45 America/New_York; independently reviewed13October UTC | [Completed inherited-development formation assessment](fresh_zygote_formation_assessment.md), [assessment data](fresh_zygote_formation_assessment.json), [independent saved-array audit](../archive/study-reviews/2026-10-13-fresh-zygote-formation/independent_review.json) | All24 paths and twelve complete timestep pairs pass unchanged gates. Independent reconstruction checks9,624 regular observations,96,024 dense graphs,144 full checkpoints/native fields and432 inherited start arrays. Sustained formation and late persistence occur in3/3 histories under all four contexts at all three thresholds. Polarity delays onset but is not required; final contrast effects vary by history. Conductances fall41–51%, endpoint growing modes4–6. Maximum field/spectral errors0.01891%/0.10018%; five support mismatches retained. Execution10hours5minutes; GPU idle. Next: separately registered240-total-unit maintenance, then endpoint/behavior assays. Original production provisional records, failures, manuscript and ledger retained. |
| 2026-10-12, observed at18:43:55 America/New_York | [Second fresh-history formation interim assessment](lab_notebook/2026-10-12-fresh-formation-interim-224355.md), [data snapshot](lab_notebook/2026-10-12-fresh-formation-interim-224355.json) | Seventeen of24 paths and eight of12 timestep pairs complete, all recorded gates passing. Histories1101/1102 form sustained differences in all four contexts at both clocks, including feedback off. Polarity-associated onset delays0.45–0.60 units; conductances decline42–51% while endpoint graphs retain4–5 growing chemical modes. Two isolated support mismatches remain within unchanged gates. History1103 feedback-off fine is active at t=40.2. Estimated2¾–3½ hours remaining, central21:35 local; final review separate. Three existing histories, two fully compared; cohort provisional. |
| 2026-10-12, observed at15:28:30 America/New_York | [Fresh-history formation interim assessment](lab_notebook/2026-10-12-fresh-formation-interim-192830.md), [data snapshot](lab_notebook/2026-10-12-fresh-formation-interim-192830.json) | Nine of24 paths and four of12 timestep pairs complete; all recorded gates pass. History1101 forms sustained differences in all four contexts, including feedback off, with polarity-associated onset delayed0.45 units. Contact conductances fall43–51% but endpoint graphs retain4–5 growing chemical modes. One40/41-edge mismatch remains within unchanged spectral/transport gates. History1102 feedback-off fine is active at t=52.8. Estimated6–7 hours remaining, around21:30–22:30 local; final independent review separate. Three existing histories, one fully compared so far; no scientific acceptance or maintenance extension. |
| 2026-10-12, launched at 11:29:21 America/New_York | [Inherited fresh-history formation launch](fresh_zygote_formation_launch.md), [registered design](fresh_zygote_formation.md), [independent pre-launch audit](../archive/study-launches/2026-10-12-fresh-zygote-formation/prelaunch-audit.json) | Twenty-four full t=18–78 continuations at dt=0.00375/0.001875, nested within three existing histories and four mechanical contexts. Actual developmental chemistry/geometry and compensation retained; only the declared step horizon changes. All82 software checks pass; independent audit verifies63 source pins,523 input pins and432 inherited arrays. Process675358 running; first actual-start CPU/GPU prefix passes, and production reaches t=20.85 with physical gates passing at11:32:38. Formation uses primary contrast0.1 plus0.05/0.2 sensitivity and complete24-unit sustained windows. Provisional15–18 hours if gates pass; update after first full pair. No240-unit extension or accepted scientific claim. |
| 2026-10-12, completed at 10:42:55 America/New_York | [Completed mature-timestep assessment](fresh_zygote_mature_clock_fix_assessment.md), [assessment data](fresh_zygote_mature_clock_fix_assessment.json), [independent saved-array audit](../archive/study-reviews/2026-10-12-fresh-zygote-mature/independent_review.json) | All 24 continuations and twelve timestep pairs pass, within three existing histories. Independent reconstruction of 72 checkpoint states/density fields and 9,624 dense graphs accepts dt=0.00375/0.001875 over physical t=18–24. Maximum density/spectral discrepancies are 0.000738%/0.000981%; every recorded physical and restart gate passes. Chemical contrast grows 4.98–5.78-fold in every branch, including feedback off, while conductances decline 9.56–12.86%; endpoint graphs retain 8–9 growing chemical modes. About 2 hours 8 minutes of execution. Next is the separately gated 60-unit formation test; no new simulation launched. Original failures, production provisional fields, ledger and manuscript retained. |
| 2026-10-12, observed at10:35 America/New_York | [Mature-timestep interim assessment](lab_notebook/2026-10-12-mature-timestep-interim-143510.md), [data snapshot](lab_notebook/2026-10-12-mature-timestep-interim-143510.json) | Twenty-two of24 continuations and11 of12 comparisons complete, all recorded gates pass. Largest dense spectral difference0.000981%, density-field difference0.000738% against unchanged1% gates; no between-clock topology mismatches. Last history1103 full-feedback coarse run active at t=21; fine pending. Chemical log-contrast grows4.98–5.78-fold over six units, still no persistence or identity claim. Estimated8–12 minutes remaining, conditional on gates; independent review separate. |
| 2026-10-12, relaunched at 08:34 America/New_York | [Corrected mature-timestep qualification launch](fresh_zygote_mature_clock_fix_launch.md), [registered scheduler correction](fresh_zygote_mature_clock_fix.md), [independent pre-launch audit](../archive/study-launches/2026-10-12-fresh-zygote-mature-clock-fix/prelaunch-audit.json) | Twenty-four continuations of the actual twelve t=18 endpoints through t=24 at dt=0.00375/0.001875, within three existing histories. Sixty-six software checks passed, including the real coordinator-loop initial-checkpoint/restart regression. Original failed scheduling attempt retained; 24 unchanged start files and one qualified prefix reused with pinned provenance. Process656696 running; first trajectory reached t=20.1 at08:35:58 with physical gates passing. Provisional2–3 hours if gates pass; refine estimate after the first pair. No new histories, model changes or long scientific extension. |
| 2026-10-12, initial mature attempt stopped at physical t=18 | [Mature-clock scheduling stop assessment](fresh_zygote_mature_qualification_assessment.md), [data assessment](fresh_zygote_mature_qualification_assessment.json), [separate scheduler-fix registration](fresh_zygote_mature_clock_fix.md) | First actual-start CPU/GPU prefix passed, but initial checkpoint scheduling called the positive-duration resolver with elapsed zero. No six-unit trajectory advanced and no comparison completed. Original attempt, sources, status and evidence retained. The correction accepts step zero only in the coordinator, aliases unchanged starts and retains all physics, integrators and thresholds. |
| 2026-10-12, launched at 08:19 America/New_York | [Fresh-history mature-timestep qualification launch](fresh_zygote_mature_qualification_launch.md), [registered design](fresh_zygote_mature_qualification.md), [independent pre-launch audit](../archive/study-launches/2026-10-12-fresh-zygote-mature-qualification/prelaunch-audit.json) | Twenty-four six-unit numerical continuations from the twelve actual t=18 developmental endpoints, comparing dt=0.00375 and 0.001875 in all four contexts within three existing histories. Zero new histories, no chemistry reset or feedback switch. Fifty-eight software checks and the independent inheritance audit passed. Process 654752 launched; initial integrity verification precedes actual-start CPU/GPU prefixes. Stop on any failure; acceptance requires independent post-run review. No 60/240-unit science launched. |
| 2026-10-12, completed at 04:43 America/New_York | [Finer matched-control completed assessment](fresh_zygote_control_completion_assessment.md), [data assessment](fresh_zygote_control_completion_assessment.json), [independent saved-array review](../archive/study-reviews/2026-10-12-fresh-zygote-controls/independent_review.json) | Six new history-1103 paths complete in 5 hours 40 minutes. All three new control pairs pass unchanged gates; dense spectral maxima are 0.537%, 0.341% and 0.287%. Together with accepted feedback-off refinement and independently reconstructed earlier pairs, all twelve preparations across three fresh histories have scoped numerical support through t=18. Different refinement ladders remain explicit, and the original failed pilot remains failed. Endpoints remain near uniform; next is mature-timestep qualification on actual endpoints, then separately gated long formation/maintenance. No new simulation launched. |
| 2026-10-11, launched at 23:03 America/New_York | [History-1103 finer matched-control launch](fresh_zygote_control_completion_launch.md), [frozen design](fresh_zygote_control_completion.md), [launch verification](../archive/study-launches/2026-10-12-fresh-zygote-control-completion/launch-verification.json) | Six new numerical paths: tension/adhesion, polarity and full coupling, each at dt=0.000234375 and 0.0001171875 through t=18. Two accepted feedback-off references reused read-only; zero new independent histories. Fifty software checks and the independent frozen-start audit passed. First actual-start prefix passed and production is running on the dedicated GTX 1080 Ti. Estimated total 6–8 hours if gates pass; stop on any failure. Original failed pilot retained. No long scientific continuation launched. |
| 2026-10-11, completed at 21:10 America/New_York; independently reviewed 2026-10-12 UTC | [History-1103 completed timestep-refinement assessment](fresh_zygote_time_refinement_assessment.md), [data assessment](fresh_zygote_time_refinement_assessment.json), [independent saved-array review](../archive/study-reviews/2026-10-12-fresh-zygote-time-refinement/independent_review.json) | The dt=0.000234375/0.0001171875 feedback-off pair passes every inherited gate: maximum dense spectral discrepancy 0.4936%, density-field discrepancy 0.1007%. Completed t=18 with sixteen cells and fifteen abscissions in 76.5 minutes. One new numerical path, zero new independent histories. Original failure retained; full cohort remains unqualified. Next: six separately registered finer matched-control paths for history 1103. No new simulation launched. |
| 2026-10-11, launched at 19:53 America/New_York | [History-1103 timestep-refinement launch](fresh_zygote_time_refinement_launch.md), [frozen diagnostic design](fresh_zygote_time_refinement.md) | One new full zygote repeat at dt=0.0001171875 versus the immutable saved dt=0.000234375 reference. Zero new independent histories. Gates/model unchanged; original failed cohort retained. Actual-start prefix passed; independent post-run review is required. |
| 2026-10-11 | [Fresh-zygote pilot launch](fresh_zygote_pilot_launch.md), [frozen design](fresh_zygote_pilot.md) | Three registered independent histories with matched mechanical controls and developmental timesteps. The longer scientific window is separately gated. |
| 2026-10-11, stopped at 17:34 America/New_York | [Fresh-zygote stopped-design assessment](fresh_zygote_pilot_assessment.md), [data assessment](fresh_zygote_pilot_assessment.json), [saved-evidence audit](../archive/study-reviews/2026-10-11-fresh-zygote-stopped/independent_review.json) | Eighteen paths complete; eight of nine pairs pass. History 1103 feedback-off fails the 1% dense spectral gate at t=11.43; six controls remain unexecuted. The cohort is unqualified. Further full-start timestep refinement takes priority over long continuations. |
| 2026-10-11, 11:47 America/New_York | [Fresh-zygote interim assessment](fresh_zygote_pilot_interim.md), [data snapshot](fresh_zygote_pilot_interim.json) | Six paths and three pairs completed at that observation time; all pass their recorded gates. This is a saved interim observation, not live progress or final acceptance. |
| 2026-10-11, 16:13 America/New_York | [Fresh-zygote interim assessment](lab_notebook/2026-10-11-fresh-zygote-interim-161352.md), [data snapshot](lab_notebook/2026-10-11-fresh-zygote-interim-161352.json) | Fifteen paths and seven pairs complete; recorded numerical gates pass. About 4–5 hours of developmental computation remain. The final historical-document check needs explicit reconciliation of authorized manuscript edits. |
| 2026-10-11 | [Matched-development completed assessment](development_control_qualification_assessment.md) | Scoped numerical acceptance on one analytic preparation; zero new independent scientific histories. |
| 2026-10-11, import date | [Status history moved from the README](lab_notebook/2026-10-11-readme-status-history.md) | Original reports, engineering updates and superseded next steps retained as historical text. Import date is not the event date of every paragraph. |
| 2026-10-11 | [README consolidation record](../archive/study-document-snapshots/2026-10-11-before-readme-notebook-consolidation/migration.json) | Verbatim original README and transfer inventory; no scientific result is altered by the reorganization. |

Earlier execution dates, launches, failures and completed reviews remain in the [run-record catalog](lab_notebook/run_records.md). Reports remain at their recorded paths so source/evidence hashes and protocol references remain reproducible. The catalog is a navigation aid, not an acceptance list.

## Live progress

Latest completed assessment: **October 14** — [finite evolving neighbors](fresh_finite_neighbors_assessment.md) is complete and independently reviewed. Distinct stable outcomes and conditional withdrawal retention survive without clamped neighbor concentrations in the selected contexts. Next: matched moving-geometry checks with qualified GPU/timestep gates. No follow-up was launched. Earlier observations below are retained as dated history.

At the **13October17:55:00 America/New_York interim**, the [long-maintenance study](lab_notebook/2026-10-13-fresh-maintenance-interim-215500.md) has completed17/24 paths and8/12 paired comparisons, all with passing recorded gates. Histories1101/1102 are fully compared in all four contexts; established patterns persist even after polarity/full snapshots lose growing uniform-state modes. History1103 feedback-off fine is active at t89.55, maintenance elapsed11.55. About8–10hours remain, central completion14October02:04local, conditional on speed and gates. [Live status](../output/studies/fresh-zygote-maintenance/status.json), [active fine progress](../output/studies/fresh-zygote-maintenance/h1103_off_fine/gpu-progress.json). The rest of history1103 and final independent review remain pending. Earlier dated entries retain their original observation times.

At the **13October06:15:01 America/New_York interim**, the [fresh-history long-maintenance study](lab_notebook/2026-10-13-fresh-maintenance-interim-101501.md) has completed six of24 paths and three of12 full comparisons, all passing their recorded gates. Completed history1101 contexts (feedback off, tension/adhesion, polarity) retain contrast throughout the full240-total-unit trajectory. The polarity context persists after its sampled frozen-uniform growing modes reach zero; no endpoint stability or identity claim follows. Full-feedback coarse is at physical t221.55, maintenance elapsed143.55. Approximately20–23hours remain, central completion14October02:03local, conditional on speed/gates. [Live coordinator status](../output/studies/fresh-zygote-maintenance/status.json) and [active coarse progress](../output/studies/fresh-zygote-maintenance/h1101_full_coarse/gpu-progress.json). Other histories and final independent review remain pending. Earlier launch/interim paragraphs retain their original observation times.

The [fresh-history long-maintenance continuation](fresh_zygote_maintenance_launch.md) is running, launched12October at22:45:30 America/New_York. It carries the24 accepted formation endpoints from physical t78 to258, giving240 total elapsed units since t18, with three existing histories and all four contexts at both mature clocks. At22:50:12, the first feedback-off coarse path had reached t84.45 (maintenance elapsed6.45); its actual-start NumPy/GPU prefix and exact replay passed, and all recorded physical checks passed. No complete path/pair is finished at this observation. The [coordinator status](../output/studies/fresh-zygote-maintenance/status.json), [first path progress](../output/studies/fresh-zygote-maintenance/h1101_off_coarse/gpu-progress.json), [protocol](../output/studies/fresh-zygote-maintenance/protocol.json) and [log](../archive/study-launches/2026-10-13-fresh-zygote-maintenance/run.log) are live records. Provisional estimate28–32hours from launch if gates pass; update after the first full pair. Numerical/scientific acceptance requires a separate completed review. No endpoint/identity assay is started by this coordinator.

The [inherited fresh-history formation pilot](fresh_zygote_formation_launch.md) is complete. Its [independent completed assessment](fresh_zygote_formation_assessment.md) accepts all twelve full-horizon comparisons at dt=0.00375/0.001875, physical t=18–78. Three existing independent histories form sustained differences under all four inherited mechanical contexts, including feedback off; these are chemical patterns, not qualified biological identities. The coordinator finished12October at21:34:45 America/New_York after10hours5minutes, consistent with the revised forecast, and the dedicated GPU was idle at that completed review. The [coordinator status](../output/studies/fresh-zygote-formation/status.json), [frozen protocol](../output/studies/fresh-zygote-formation/protocol.json) and [log](../archive/study-launches/2026-10-12-fresh-zygote-formation/run.log) remain original execution records, including provisional/pending-review fields and the name of the last case. Acceptance is recorded separately. The earlier interim entries retain their original observation times. The240-total-unit maintenance continuation is the next separately registered test; this review launches no simulation. README claims reflect the scoped result; manuscript and results-ledger snapshots remain unchanged.

The [corrected mature-timestep qualification](fresh_zygote_mature_clock_fix_launch.md) is complete, and its [independent assessment accepts all twelve short mature-clock comparisons](fresh_zygote_mature_clock_fix_assessment.md). All actual endpoints reach t=24 at both clocks; no longer simulation is launched by the review. The [coordinator status](../output/studies/fresh-zygote-mature-clock-fix/status.json), [frozen protocol](../output/studies/fresh-zygote-mature-clock-fix/protocol.json), [first trajectory progress](../output/studies/fresh-zygote-mature-clock-fix/h1101_off_coarse/gpu-progress.json) and [log](../archive/study-launches/2026-10-12-fresh-zygote-mature-clock-fix/run.log) remain original execution records, including provisional/pending-review fields; the separate assessment records acceptance. The initial [attempt](fresh_zygote_mature_qualification_assessment.md) remains failed at elapsed zero on a scheduling error, despite a passing actual-start CPU/GPU prefix; its source, status and evidence remain intact. The correction preserved audited starts, physics and thresholds. Long scientific continuations remain separately gated.

The [history-1103 finer matched-control completion](fresh_zygote_control_completion_launch.md) is complete, and its [independent assessment accepts the registered finer control comparisons](fresh_zygote_control_completion_assessment.md). All twelve combined history–branch preparations now have scoped numerical support through t=18 under their declared timestep ladders. The [coordinator status](../output/studies/fresh-zygote-control-completion/status.json), [frozen protocol](../output/studies/fresh-zygote-control-completion/protocol.json), [first trajectory progress](../output/studies/fresh-zygote-control-completion/h1103_tension_adhesion_development_half/gpu-progress.json) and [run log](../archive/study-launches/2026-10-12-fresh-zygote-control-completion/run.log) remain original execution records, including their provisional/pending-review fields. That assessment did not launch a new simulation; the next qualification is registered separately above.

The preceding [history-1103 full-start timestep refinement](fresh_zygote_time_refinement_launch.md) is complete, and its [independent assessment accepts the finer feedback-off pair](fresh_zygote_time_refinement_assessment.md) within the registered short developmental window. Its [coordinator status](../output/studies/fresh-zygote-time-refinement/status.json), [trajectory progress](../output/studies/fresh-zygote-time-refinement/h1103_off_development_quarter/gpu-progress.json) and [run log](../archive/study-launches/2026-10-11-fresh-zygote-time-refinement/run.log) remain original execution records; their provisional/pending-review fields are not rewritten. The two accepted paths are reused read-only by the new study.

For the fresh-zygote study, local live records are:

The developmental coordinator has stopped on the recorded numerical gate. See the [stopped-design assessment](fresh_zygote_pilot_assessment.md) for the retained failure and next diagnostic; the earlier interim entries are dated observations, not the current state.

- [Coordinator status](../output/studies/fresh-zygote-pilot/status.json).
- [Frozen protocol](../output/studies/fresh-zygote-pilot/protocol.json).
- [Process metadata](../archive/study-launches/2026-10-11-fresh-zygote-pilot/process-launch.json) and [execution log](../archive/study-launches/2026-10-11-fresh-zygote-pilot/run.log).
- Per-trajectory `gpu-progress.json`, followed by immutable result and paired-comparison records.

Large study outputs are local artifacts on the data drive; they are not required to browse the public documentation. [Storage layout](output_storage.md).

## Recording future work

1. Add a dated entry or link to a dated launch/interim/assessment record. Include the observation time and timezone; preserve older entries.
2. Record the question, preparation, history IDs, interventions, protocol path/hash, numerical gates and decision. Count histories separately from nested branches, cells and repeats.
3. Separate execution status, numerical acceptance and scientific interpretation. Record failed or uninformative comparisons and unresolved conditions explicitly.
4. Put runtimes, completion forecasts, process/storage notes and interim values here. A running or completed job is not a new README claim.
5. After required checks and review, update the README only if the model, a supported claim or an open failure changes. Curating the hashed ledger/manuscript is a separate evidence update; do not rewrite recorded scientific inputs for editorial consistency.

## 19 October 2026 — matched current-context challenge launched

At 09:41 America/New_York, launched the [current-context response study](current_context_response.md) on the production GTX1080Ti (PID 438660). Two histories, 1101 and 1103; two retained target states, unpulsed/negative/positive matched doses, and two clocks: 24 paths. Both target preparations inherit the same low-state current recipient geometry, polarity and neighbor chemistry at t=354. Follow to t=378. This tests response under matched initial surroundings; it does not establish autonomous identity.

Uses the benchmarked single-pass level-1 checkpoint writer and unchanged optimized numerical backend. All 18 targeted tests passed before registration. Protocol SHA256: `ec44636f79c30dd895a477da66aacc9214c5b054fdf5080df5b509f703ab9b28`. Results are on data4 under `output/studies/current-context-response`; [launch metadata](current_context_response_launch.json). Initial estimate 6–8 hours, conditional on numerical gates; no scientific outcome accepted at launch.

## 19 October 2026 — matched current-context response reviewed

[Accepted scoped assessment](current_context_response_assessment.md): all 24 paths / 12 paired-clock comparisons / eight registered response classifications pass a separate saved-data and independent BDF audit. Both histories 1101 and 1103 retain distinct baseline chemical states and distinct early dose responses after matching their current starting surroundings. Response contrast is concentrated before elapsed 6; baseline state separation persists to elapsed 24. No autonomous-identity claim. Coordinator 5 h 34 min; review 157 s. Twelve unchanged sham histories/chemistry arrays match earlier optimized runs exactly; historical summed runtime is 27% shorter. Next: reciprocal common high-state environment, then history 1102. No new simulation launched.

## 19 October 2026 — reciprocal current-context response launched

At 16:00 America/New_York, launched the [reciprocal experiment](reciprocal_current_context_response.md): both retained states now share the current surroundings of the high-state wait endpoint. Same histories 1101/1103, donor states, absolute doses and clocks as the accepted low-recipient test. The high state is the sham and the low state is transplanted; 24 paths from t=354 to378. Uses the unchanged optimized numerical backend and single-pass writer. Sixteen targeted tests passed. PID 486770; protocol SHA256 `a732f4720e4e725442561e1c23af185cee6a325b7bd64c0b03fc381fd9092baf`. [Launch metadata](reciprocal_current_context_response_launch.json). Outputs on data4 under `output/studies/reciprocal-current-context-response`. Initial estimate 5.5–7 hours, conditional on gates. No new scientific outcome accepted at launch.

## 19 October 2026 — reciprocal current-context response reviewed

[Scoped acceptance](reciprocal_current_context_response_assessment.md): all 24 paths, 12 paired-clock comparisons and eight registered effects pass separate saved-data/BDF review. Both histories 1101/1103 retain distinct early state responses in the common high-state surroundings, consistent with the prior low-state recipient test. Early RMS is 0.5296–0.5307 and 0.5040–0.5041, respectively. Exploratory cross-environment analysis finds a smaller high-state context effect in history 1101 (~0.0264), but not above the effect floor in history 1103 (~0.0071). Baseline states remain distinct through 24 units; pulse-response contrast is mainly early. Twelve high-state sham histories/chemical arrays exactly match prior optimized paths. Coordinator 5 h 58 min; audit 471.8 s. Next priority: history 1102 in both matched environments with appropriate optimized-preparation validation. No new simulation launched.

## 19 October 2026 — history 1102 both current environments launched

At 22:32 America/New_York, launched [history1102-current-context](history1102_current_context.md), PID 534277. Four optimized waiting replays (t330–354, two states/two clocks) compare to accepted original-backend references before automatically proceeding to 24 matched-current-context controls/challenges (low/high current environments, both states/signs/clocks, t354–378). Unchanged sham challenges also retain full-window backend and normalized-waveform comparisons. Uses single-pass optimized checkpoints; all 18 targeted tests passed. Protocol SHA256 `b703a291a6b5cb067a4800f77330c85e3e3bad20594a1a94de816bd8f517a0ab`. [Launch metadata](history1102_current_context_launch.json). Outputs on data4 under `output/studies/history1102-current-context`. Initial forecast 7–9 hours conditional on all gates. One additional existing history; no new scientific result accepted at launch.

## 20 October 2026 — history1102 current-context cohort completion reviewed

[Scoped acceptance](history1102_current_context_assessment.md): all 28 paths (four waiting validations plus 24 scientific paths), 14 clock pairs, 16 original-backend comparisons and eight registered outcomes pass separate saved-data/BDF review. History1102 agrees with1101/1103: state-dependent early responses persist in both tested common current environments. Refined early RMS is0.5360–0.5372 in low surroundings and0.5296–0.5307 in high surroundings, above0.01. Exploratory high-state context modulation (~0.0248) is resolved, as in1101; late single-pulse contrast is small while baseline states remain distinct. Coordinator6h21min; audit668.5s. Three existing histories now complete this cohort; no autonomy/identity claim and no new simulation launched.

## 20 October 2026 — native developmental-state response launched

At22:38 America/New_York, launched [native-development-response](native_development_response.md), PID673370:72 paths in the existing polarity branches of histories1101–1103. Select min/max activator IDs at t78 and use their actual untouched t258 states, without equilibrium preparation or withdrawal conditioning. Selected low/high IDs:1101=23/24,1102=26/21,1103=26/15. Two recipient positions, two native donor states, control/±equal absolute amounts, paired continuation clocks. Native-state shams and cross-cell copies continue to t282 with moving mechanics. Source-wrapper ZIP member CRCs/sizes match every native member; only neutral scale-one schedule metadata is added. Nineteen tests pass. Uses optimized GPU/single-pass checkpoint writer and per-path prefix/replay/physical/timestep gates. Protocol SHA256 `47308b4f9eb8fb5a40dd2393aa77af7cfda883b9c3ff62ddbcbac700347a10a6`. [Launch record](native_development_response_launch.json). Outputs on data4; initial estimate18–24hours. Retrospective selection from known histories, extreme cells and one mechanical branch: no onset-time, prevalence, autonomy or polarity-necessity claim. No result accepted at launch.

## 21 October 2026 09:22 America/New_York — native-development interim

[Saved interim](lab_notebook/2026-10-21-native-development-interim-092210.json):35/72 paths and17/36 clock pairs complete, all recorded gates pass. History1101 completes both recipient contexts; eight registered response records are resolved, early RMS0.529 in low surroundings and0.497 in high surroundings, with normalized waveform clock errors <=3.315e-6. History1102 low-recipient final refined pulse is active at18.3/24; history1103 not started. Unpulsed history1101 states remain separated, but concentrations depend strongly on recipient position. No completed independent review and no cohort-wide native-development claim yet. GPU/process healthy. Remaining estimate approximately11hours, central completion around20:30 on21October, provisional range19:30–21:30 if throughput and gates remain similar. No new job launched or numerical source changed.

## 5 November 2026 — finite instructive ligand cue launched

At **10:02:49 EST**, launched the [registered sustained-cue and withdrawal
assay](sustained_cue.md), [configuration](sustained_cue_config.json),
[launch record](sustained_cue_launch.json). Eight single-thread CPU workers;
80 integrations, eight paired source-clock contexts; 48 GiB/no swap service
limit and 12 GiB address-space limit per worker. Five focused tests pass,
including both analytic Jacobians, independent concentration/amount equations,
finite exchange accounting, no-reset withdrawal, exact native/sham, an actual
80-integration spawned synthetic workflow and source-mutation rejection.

All 32 undivided cells and 64 daughters from the complete t=24 exports of
history 1203 are included; both source clocks, no new history. No intracellular
states are replaced. A finite reservoir initially at concentration 8 or 0.1
exchanges ligand with the whole tissue for twelve model units, then disconnects
for twelve units of recovery. Its capacity is 1000 times the tissue ligand
capacity, with exchange rate 200 per time unit. These are controlled assay
parameters, not biological estimates. Native/sham stocks stay disconnected.
The reservoir is neither held fixed nor replenished. Track tissue, reservoir
and signed-transfer budgets explicitly. The linear comparison precheck bounds
high-cue field above 6.7855 and low-cue field below 1.6162 on the declared
1–12 exposure grid, beyond the local N/G folds 2.08812–5.17455; actual delivered
inputs remain a required final check. No nonlinear outcome was used to select
the dose or duration.

Protocol SHA256:
`12d85b0504b288feb3f57ba842cdec852827ed079041b277badbe7f0328bcef3`.
Service `embryo-whole-generation-sustained-cue-h1203-20261105.service`, PID
1132502. New outputs:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-sustained-cue-h1203`.
A separate saved-array audit is queued automatically. Numerical exclusions,
undelivered cues and mixed/intermediate outcomes are retained; no retuning or
new follow-up is queued. The older whole-moving-trajectory exclusion remains
failed. No scientific cue-response result is accepted at launch.

## 5 November 2026 — finite instructive cue completed and reviewed

The [completed assessment](sustained_cue_assessment.md) accepts all 80
integrations/eight paired contexts, finishing at 10:03:59 EST after 69.9 seconds.
All 96 targeted readouts switch at cue withdrawal, with actual ligand outside
the local coexistence interval at both clocks/all variants. Native/sham is
bitwise exact; maximum solver/source-clock log discrepancies are
5.92411e-8/0.00797007 and relative budget error is 2.36543e-14. The saved
SciPy BDF workspace warning does not coincide with failed positivity, accounting
or reference gates. The separate read-only reconstruction verifies 191 hashes
and every target's categories, exposure and continuous score without changing
production outputs.

Registered opposite-profile late-window counts (elapsed 23–24): high cue
14/16 undivided and 20/32 daughter targets; low cue 0/16 and 2/32. These counts
are deliberately stricter than a single endpoint. Primary endpoint counts of
opposite/intermediate/original profile are respectively 16/0/0, 27/4/1, 15/1/0
and 21/11/0. A separately labeled post hoc trajectory diagnostic shows that
**all targets pass through intermediate expression after withdrawal** and no
target keeps the instructed category continuously through elapsed 12–24.
Whole-tissue maximum final-unit log(N,G) change remains 1.01–1.10: the tissue
is still repatterning. Do not call the late-window asymmetry stable memory,
irreversible commitment or a division effect. The bounded result is
instructive reprogrammability of profiles previously persistent in permissive
contexts, in one reused history. Close the assay; no dose/horizon retuning,
additional moving run or further sweep was launched. The old moving-trajectory
classification exclusion remains failed.

## 5 November 2026 — post-cue equilibrium and stability diagnostic launched

At **10:41:09 EST**, launched the [registered theory diagnostic](cue_equilibria.md)
and [configuration](cue_equilibria_config.json), with [launch record](cue_equilibria_launch.json).
The question is whether post-withdrawal profiles are settled, and whether the
observed intermediate passage is consistent with local instability. Analyze
all native/high/low endpoints at five accepted input variants and both clocks
in the same four 32/64-cell snapshots, history 1203. Sixty endpoint-seeded
searches plus four intermediate-state searches; four single-thread CPU workers,
48 GiB/no swap, 12 GiB per worker. Five tests pass, including the exact
clearance-preserving reduction/Jacobian, full tissue spectrum, retained failed
root searches, whole-tangent prediction and a spawned 64-search/audit workflow.

The exact stationary response is F=H^-1 diag(q) N, with
H=diag(theta E+u)+ell^2 L. Its rows are not normalized. Candidate roots require
full absolute/relative RHS residuals <1e-8 and an independent full-state root
check; stability uses the full N/G/F Jacobian with all original time constants,
excluding budget/reservoir neutral directions. Endpoint-seeded candidates do
not identify basins. A declared local saved-trajectory prediction checks one
unit around the closest intermediate passage, only inside log distance 0.1.
Record ineligible, inconsistent and unresolved outcomes without retrying seeds
or extending time. No new scientific time integration or independent history.

Protocol SHA256:
`55d30f04b2937339665da440413b0aee66e71683d89dc85c6dcddcc6b037876f`.
Service `embryo-whole-generation-cue-equilibria-h1203-20261105.service`, PID
1140378. Data:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-cue-equilibria-h1203`.
Root searches complete in the first 2.4 seconds; saved-array audit remains
required before acceptance. Previous cue-study results and original moving-
trajectory failures are unchanged. No further simulation is queued.

## 5 November 2026 — post-cue equilibrium diagnostic completed

The [completed assessment](cue_equilibria_assessment.md) records four source
contexts and 64/64 residual-qualified candidates, finishing at **10:41:17 EST**
after 6.88 seconds. The intermediate equilibria have 31/63 unstable directions
at 32/64 cells, leading rates +0.992704/+1.005641 per model time unit. All 40
saved local passage checks qualify with 1.00–1.52% linear prediction error;
only the 32-cell high-cue arm (ten nested numerical checks) meets the stricter
net-growth-over-window criterion. The other arms initially decay and turn
upward within the window, without net end/start growth. No window was moved.

All post-cue endpoints have relative rates 0.926–1.161 and remain far from
endpoint-seeded roots. Native controls are within 1.18e-7 maximum log distance
of stable roots, but **none passes the declared 1e-8 stationarity criterion**;
retain rather than loosen this gate. Five of six root-selection comparisons
qualify. The 64-cell high-cue search finds different saddles at the source
clocks, maximum log difference 1.3552 and six/seven unstable directions: a
retained root-selection failure, despite each root's valid residual. A post
hoc comparison identifies an opposite stable assignment in the 32-cell network,
without demonstrating that recovery reaches it. Do not infer eventual basins.

Maximum accepted-root relative RHS 2.0004e-12, independent spectral-abscissa
error 1.598e-13, and separate local-prediction reconstruction error 3.311e-13.
The read-only review verifies 95 hashes and sixteen canonical states; original
cue trajectories are unchanged. Close this bounded theory diagnostic and keep
the earlier late-window counts as transient observations. Return priority to
independent whole-wave development with matched controls. One reused history,
no new scientific integration, no moving-shape claim, no repaired old trajectory
exclusion and no additional run queued.

## 5 November 2026 — whole-generation replication in history 1202 launched

At **11:03:39 EST**, launched the [registered history-1202 whole-wave
replication](whole_generation_history1202.md), with
[launch record](whole_generation_history1202_launch.json). This tests the
32-to-64 wave in a second existing, independently generated developmental
background, retaining exactly the history-1203 address-to-due-time map
(seed1203064, due16.5–19.6), material feedback c_gamma=0.25/c_A=0.35/chi=0,
zero regulatory partition noise, t16.2 entry and t24 end. No formation-aligned
retiming, new physical equations, new zygote or population-rate claim.

Two new GPU division paths and eight new independent full-history CPU
references are queued, with one GTX1080Ti path and two single-thread CPU
workers at a time. Reuse history1202's two accepted no-division paths and
eight references by hash. Before either division path, require exact actual-
entry/eight-step no-division continuation, legacy/memory fingerprint equality,
checkpoint/restart and original-force probes at both source clocks. Inactive
control selection/schedule metadata is explicitly normalized only for the
registered original two-mother list; all physical state and RNG hashes stay
exact. The already failed source cellwise gate is carried as failed.
Matched feedback/polarity contrasts during continued division remain open;
this run replicates the material-feedback wave, not polarity necessity.

37 focused CPU tests pass; 36 opt-in GPU cases are skipped in this CPU pass,
with their accepted count/capacity coverage reused and actual-entry GPU checks
mandatory before science. The final five orchestration/scope tests pass after
provenance checks are added. This includes fail-closed source-validation
orchestration. The GTX1080Ti is idle at launch inventory (9 MiB used, zero
utilization); the other GPU is untouched. Limits remain 48 GiB/no swap for
the service and 12 GiB per CPU reference worker.

Protocol SHA256:
`2dda93783a83a4c0a3e5914e83abcd1d21a55c1e7807f7b59702b6d090546a56`.
Service `embryo-whole-generation-h1202-20261105.service`, PID1145419.
New data:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-formation-h1202`.
The first saved status is **actual_source_validation**, with zero completed
new scientific paths/references. The reported two paths/eight references
already complete are reused controls, not new progress. No scientific result
is accepted at launch. Initial estimate **7–9 hours total**, approximately
18:00–20:00 EST, conditional on source, physical, reference and paired-clock
gates. This uses the prior 1203 wave's 1.81/3.41-hour GPU-path times plus
reference/audit overhead, not an observed throughput estimate from this run.
The coordinator queues all required audits and stops after this history.

## 5 November 2026 — history1202 whole-generation replication completed and reviewed

The [completed assessment](whole_generation_history1202_assessment.md) accepts
aggregate replication in a second existing developmental history. Coordinator
completion is **18:01:12 EST**, after **6h57m24s**, within the launch forecast.
Two new GPU paths, eight new independent CPU references, twelve new solver
comparisons and the division audit complete; two no-division paths/eight
references are reused by hash. Service exits successfully, no failure file is
present, and no new simulation is launched by this review. Actual-entry checks
pass in 390.5s. The separate read-only reconstruction verifies **280 pinned
files/18.12GB**, reruns the saved native/reference checks, reconstructs all
128 delayed records and independently derives shape from endpoint occupancy.

All 32 entry mothers divide exactly once, last births20.500313/20.500195,
before20.7. Primary formation starts18.30 and confirms19.35 during active
cytokinesis with eleven intervening births. Strict18.60–19.65 and
loose17.85–18.90 also pass; every onset/confirmation matches no division at
0.15 observation resolution. Endpoints30N-high/34G-high versus15/17 without
extra division; every daughter's endpoint class matches its undivided mother
at all thresholds/clocks. Primary delayed readouts retain24/24 eligible
resolved-mother daughters at both lags, with40 intermediate-mother daughters;
strict18/18 and loose30/30. These are descriptive because the whole-cell and
all-daughter category gates fail at four transient observations (18.45/11100,
20.25/001110,20.40/000100,21.45/101110), despite continuous log error0.00760081.
The source's original separate cellwise failure is retained.

Refined axis ratio1.24428→1.10260 (11.3867% rounder), SD(logN)2.67601→2.71019,
and sister-excluded MoranI-0.19233→+0.16471. A labeled post hoc family-matched
check collapses daughters to the same32 maternal units and excludes the same
original sister-family relations: correlation remains higher, -0.19233→+0.08275
in1202 and +0.03762→+0.23160 in1203. This goes beyond direct sister duplication,
but does not establish chemical-feedback-driven sorting. The first diagnostic
implementation rejected a 1.11e-16 floating-point aggregation asymmetry under
an exact-equality check; its log is preserved and only this post hoc arithmetic
check is corrected to roundoff tolerance. No registered gate or production
array changes.

All matched solver/online-reference maxima1.84636e-6/3.73333e-6 pass; new
division maxima1.10009e-6/2.29565e-6. Maximum volume error2.7335%, minimum
radius5.27499voxels; all physical, amount, checkpoint, reference and aggregate
clock gates pass. Two historical backgrounds now support one full division
wave during formation at material feedback/chi0, with no population-rate,
unrestricted proliferation, autonomous inheritance or new-axis claim. Next
priority is matched feedback-on/off wave and no-division controls to separate
feedback from cleavage/packing; no follow-up is queued automatically.

## 2026-11-05 — Registered division-wave feedback withdrawal

Launched `embryo-division-feedback-h1202-20261105.service` at
2026-11-06 00:38:39 UTC (November5 locally). The
[registered protocol](division_feedback.md) crosses N-dependent material
feedback ON/OFF with no division/a complete32-to-64 wave, starting from the
same intact t=16.2 history1202 checkpoints. Four new OFF GPU paths and16 new
CPU references are queued; four accepted ON paths and16 references are reused
by hash. Both existing clocks, the original schedule, memory-bounded optimized
GPU kernel and numerical gates are retained. New data are on data4 under
`studies/whole-generation-feedback-h1202`.

Primary endpoint is the t=24 difference of division effects in family-matched
Moran I with the same original sister-family exclusions. The protocol fixes a
0.01 floor and five-times-numerical-uncertainty criterion. This is withdrawal
after development under feedback, not a feedback-free zygote history; the
matched OFF/no-division arm controls a shared withdrawal-relaxation component.
Positive contact correlation alone cannot establish cell sorting or a new axis.

Source-integrity checks pass; focused tests22passed/33GPU-only skipped. Actual
OFF-state preservation, checkpoint restart and original-force probes are running
before any scientific path is allowed. CPU references and independent saved-data
audits follow automatically; all scientific conclusions remain pending. The
source's individual-profile failure stays explicit. Approximate initial runtime
10–13hours, based on8.78hours of matched prior GPU production/probes plus
source validation and CPU audits. One reused history; no extra cohort/sweep.
Protocol SHA256:
`959bc1b50f7f0b9d0eb8c99213f361b51fa37f84c23795d3f7c25a3f10ffb6ae`.

Startup check at00:40:56UTC: the fine/no-division OFF entry passed full
state preservation, exact restart and eight-step original-force comparison
(maximum effective-phase difference1.11e-16; regulation/polarity differences0).
The other three entry probes remain queued/running before production.

## 2026-11-06 — Division-feedback review and reporting recovery

The history1202 service completes all four new GPU paths and16 new CPU
references, then exits at05:56:27EST with a NumPy-Boolean JSON serialization
error in the no-division clock report. Production elapsed time is10h17m44s.
There are no path/reference failure files. The original stage sources,
protocol, data, failed status and log are preserved.

The [separate review](../archive/study-reviews/2026-11-06-division-feedback/review.json)
executes both unchanged registered branch audits and the registered final
assessment using explicitly recorded report aliases and JSON-native scalar
conversion. Both aggregate audits pass. An independent grouped-sum calculation
reconstructs all four-arm family Moran values,32 reference endpoint values,
uncertainties and the primary decision; endpoint axes are reconstructed from
occupied fields. Nine focused tests pass. No GPU simulation is rerun and no
gate, threshold or scientific array is changed. Use this accepted review with
the unchanged failed coordinator record, not a claim of successful original
reporting.

At the refined clock the division effects on family Moran I are+0.275078 ON
and+0.195738 OFF. Their interaction is+0.0793404 (+0.0792174 at the other clock),
above the registered0.01 threshold. Timestep/solver uncertainty bounds are
0.000208226/2.2780e-8. This supports a material-feedback contribution to
division-associated contact organization in one common-entry background.
Primary onset18.30/confirmation19.35 and all endpoint profile assignments agree;
wave endpoints remain30 N-high/34 G-high. Axis ratios1.102597 ON and1.100566 OFF
show rounding in both arms, not a new axis. Individual-trajectory gates remain
failed (four new no-division and three new wave label disagreements).

All four entry and22 production restart/original-force probes pass. Maximum
new solver/online-reference errors are1.88336e-6/3.80056e-6; volume error2.4582%,
minimum radius5.28067voxels. The
[assessment](division_feedback_assessment.md) closes the bounded test and
identifies replication in the other whole-wave background1203 as the next
discriminating step. No new run, history or parameter sweep is launched.

## 2026-11-06 — History1203 feedback-withdrawal replication launched

Registered the [second-background comparison](division_feedback_history1203.md):
same t=16.2 common-entry preparation rule,2x2 feedback/division comparison,
32-to-64 schedule, timesteps, equations and primary family-Moran interaction.
Reuse four accepted ON paths and16 references; run four new OFF paths and16
independent CPU references. The no-division source's individual-cell gate is
qualified; its ON wave remains excluded from individual-trajectory claims.
No new zygote history, polarity necessity claim or parameter sweep is added.

The first service starts09:17:45EST, then is deliberately stopped during its
first entry probe before any production path or CPU reference. A read-only
import check shows that the CLI and numerical audit own distinct helper
modules, so patching only the CLI writer could bypass the JSON repair. All
first-attempt files, partial validation checkpoint/scratch and status are
preserved at `studies/whole-generation-feedback-h1203`.

The [launch recovery](division_feedback_history1203_launch_recovery.md) patches
the actual audit module's writer. A real CLI subprocess regression explicitly
exercises the distinct-module case and preserves failed NumPy-valued gates as
false.26 focused tests pass;33 GPU-only tests remain skipped under the existing
backend qualification. Source integrity and all matched physics/chemistry,
clock, schedule and limit settings pass. No pinned original source is changed.

Relaunched at09:20:16EST as
`embryo-division-feedback-h1203-recovery-20261106.service` on the idle1080Ti,
one GPU path at a time with two single-thread CPU reference workers and
48GiB/zero-swap limits. Active data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-feedback-h1203-launch-recovery`.
The service is performing all four actual-source preservation/restart/original-
force probes before production. Numerical and scientific acceptance remain
pending; the registered audits run automatically after integration. Initial
runtime estimate10–13hours from the corrected launch, based on the completed
1202 comparison. No further study is queued automatically.
Protocol SHA256:
`173b4a2439fe097f713f18397b860a562a52d61ce86645aaef1e99a4d7db78d1`.

Startup follow-up09:22:35EST: the corrected fine/no-division OFF entry passes
full state preservation, exact restart and the eight-step original-force
probe (maximum effective-phase difference1.11e-16; regulation/polarity0).
One of four entry probes is complete; production remains gated on the others.

## 2026-11-06 — Study stopped for acceleration validation

At the user's request, stopped
`embryo-division-feedback-h1203-recovery-20261106.service`; verified the service
inactive and the1080Ti free of compute processes. The last saved progress is
t=21.5748046875 in refined/no-division, with one of four new paths complete.
The intact periodic checkpoint is t=20.7, step176640,32 cells and no active
division. Existing results, checkpoints and protocols are preserved. The data
root's `termination.json` retains the pre-stop status/progress and checkpoint
metadata; this interrupted history is not scientifically accepted or queued
for automatic resumption.

Started the isolated [development speed benchmark](development_speed_benchmark.md)
for rank-two activity-dependent adhesion and batched CUDA pressure projection.
The initial24 CUDA/isolation checks pass. Register eight actual starting states
(32,38,53,64 cells at two clocks), four timing variants and a birth-crossing
combined comparison with exact candidate restart. Keep original scientific
modules and all previously pinned implementation hashes unchanged. Data is
under `output/benchmarks/2026-11-06-development-speed` on data4. Step speed,
short-path numerical acceptance and scientific full-window qualification must
be reported separately; no production backend is switched automatically.

The [completed assessment](development_speed_assessment.md) passes all eight
repeated timing contexts, both 0.12-unit moving comparisons with two births
each, and exact eight-step continuation of both candidate checkpoints. The
combined method achieves 1.180–1.259x checked-step speedup (15.2–20.6% less step
time). Maximum sampled chemical log discrepancy is 1.78e-15; effective-phase
discrepancy is 6.84e-12. Two separately registered 64-step feedback-OFF controls
also pass, including the preserved history1203 t=20.7 checkpoint. Their
single-pair timings are excluded from the repeated-timing range. The saved-
result audit recomputes ratios/maxima and verifies pinned source hashes;
the actual GPU comparison/replay checks are execution records. No complete-
study speedup or full-development qualification is claimed. The scientific
service remains inactive and all benchmark GPU processes have exited.

## 2026-11-06 — Optimized history1203 continuation launched

The user authorized returning to the scientific tests. The
[continuation protocol](division_feedback_optimized_resume.md) reuses the
completed OFF fine/no-division path, resumes OFF refined/no-division from
the intact t=20.7 checkpoint, and runs both remaining OFF division waves
from their original t=16.2 entries. The three method transitions preserve
complete state and are screened before production. An additional overlap
audit compares the resumed path against retained original-backend observations
through t=21.6. The original frozen protocol, interrupted outputs and ON
comparisons remain unchanged. Prefix mechanical extrema, which were not
checkpointed, are explicitly reported as conservative passing-screen bounds.

Twenty-one continuation/reporting regression tests pass. Independent reference
and saved-array audit files remain byte-identical. Launched at 12:49:46 EST as
`embryo-division-feedback-h1203-optimized-20261106.service` on the 1080 Ti with
one GPU path and two single-thread CPU-reference workers, under 48 GiB/zero-swap
limits. CPU references are pipelined with later GPU work. Three GPU paths and
16 new references remain; no additional scientific history or study is queued.
Data: `studies/whole-generation-feedback-h1203-optimized-resume` on data4.
The first stage is actual-state backend-transition validation, with existing
fine-path references running alongside it. Scientific acceptance remains
pending the original clock, solver, overlap and factorial gates. Initial
estimate: 6–8 hours from launch, based on the measured step gains and remaining
reference/probe costs, rather than claiming the step gain for all elapsed time.
Protocol SHA256:
`f2593bd4b64c62234d5dca5d8d44f943d1b931479726dfa0585924c01c4302b9`.

At 12:58 EST, all three source-transition probes passed exact restart replay
and comparison with the original adhesion, projection and force arithmetic.
Their largest effective-phase discrepancy was 1.11e-16, with zero sampled
chemical or polarity discrepancy. Production then advanced the refined
no-division control from t=20.7 to t=20.7418359375. The first independent
fine/no-division Radau reference also passed. These are startup checks;
full-window scientific acceptance remains pending.

## 2026-11-06 — History 1203 GPU paths complete; reference validation pending

The [provisional saved-data review](division_feedback_history1203_interim_assessment.md)
finds all four OFF paths complete and 12/16 CPU references passed. Two refined-wave
Radau references are running; two BDF references remain queued. There are no
path/reference failure files. Final branch audits and factorial acceptance
have not yet run.

Independent family-Moran reconstruction gives interaction +0.0598255/+0.0600525
at the fine/refined clocks, with conservative timestep uncertainty 0.000400772.
This agrees in direction with history 1202; the full solver allowance remains
pending. Both feedback states retain the same endpoint profile allocation and
observed primary onset, while division makes both aggregates rounder. All 22
production replay/original-arithmetic probes pass and the resumed original-backend
overlap is exact. Aggregate clock reconstruction passes, but transient categorical
disagreements leave individual-cell qualification false in both OFF branches.
Keep this evidence provisional; no accepted ledger claim or new run is added.

## 2026-11-06 — History 1203 feedback-withdrawal replication accepted

The [completed assessment](division_feedback_history1203_assessment.md) passes
both aggregate branch audits and the registered factorial decision. All four
OFF paths and 16 new CPU references are complete; the service exited successfully
at 19:28:48 EST after 6 h 38 min 53 s. Four ON paths and 16 references remain
reused by hash. The independent explicit-sum review reconstructs all eight
online and 32 reference endpoint metrics; 78 assessment-input hashes match.

The family-Moran interaction is +0.0598255/+0.0600525, above the unchanged 0.01
threshold. Conservative timestep/solver uncertainties are 0.000400772/1.65230e-8.
This repeats the direction in history 1202, using two existing intervention
backgrounds, not newly generated zygotes. Formation onset, endpoint class
assignments and the rounder wave shapes agree with the provisional report.
Transient category disagreements keep both OFF individual-cell flags false;
the reused ON-wave exclusion also remains. Sorting, a new axis and autonomous
identity are unestablished. The explicit backend epochs, exact overlap and
conservative prefix mechanical bounds remain recorded. The final review is
under `archive/study-reviews/2026-11-06-division-feedback-h1203-final`.
README, the current Markdown ledger and research priorities now reflect the
completed comparison; the historical machine-readable ledger, pinned source
and production data are unchanged. No next run is launched by this review.

## 2026-11-06 — Contact-organization decomposition complete

The user selected the saved-data explanation of the completed feedback effect.
The [endpoint protocol](contact_organization_decomposition.md) was pinned before
mixed weight/chemical metrics were computed. Both existing histories, both
clocks and all four arms retain the same 32 entry families and original sister
exclusions. The analysis averages the two substitution orders and partitions
the exact normalized weight term by shared, ON-only and OFF-only support.

The [accepted calculation](contact_organization_decomposition_assessment.md)
finds refined weight interactions +0.0795450/+0.0604181 and chemical-value terms
-0.0002046/-0.0003656 in histories 1202/1203. The weight component and its
shared-edge partition pass the 0.01/fivefold-uncertainty screen at both clocks;
chemical-value and gained/lost-edge terms remain descriptive below the floor.
Eleven synthetic invariance/algebra tests pass. An independent implementation
reconstructs all 16 endpoints, 128 reference pairings and 950 scalar outputs,
agreeing within 1.42e-14, with all 174 pinned inputs unchanged.

Data and status are under `studies/contact-organization-decomposition` on data4;
the archived independent audit, report and PNG/PDF figure are under
`archive/study-reviews/2026-11-06-contact-organization`. This is CPU-only endpoint
arithmetic, not a new forward simulation or causal-mechanical intervention.
Prior individual-cell exclusions remain. README and the current Markdown
ledger now state the scoped explanation. No next simulation is launched.


## 2026-11-06 — Moving/dividing instructive cue and withdrawal pilot

Registered [protocol](moving_identity_cue.md) and [launch record](moving_identity_cue_launch.json) for history 1203's qualified t=24 32-cell state. Compare frozen geometry, moving/no-division and moving/32→64 tissue under a finite high-ligand cue or disconnected sham. Preset exposure is t=24–27, recovery t=27–30; no duration/dose adjustment is queued. Eight GPU paths (two clocks) and 32 independent CPU references use the accepted combined CUDA mechanics with PyTorch float64 chemistry and complete compensated checkpoints. All new simulation data and prefix scratch are under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-identity-cue-h1203`.

All 61 focused CPU tests passed. The 16 frozen reference integrations passed: all 16 initially N-high targets switched at withdrawal at all three profile thresholds; maximum cross-solver log-concentration disagreement was 9.69e-9. At launch, actual-GPU birth/withdrawal/replay checks precede moving production. This is one reused history, with finite-window family responses as primary outcomes; cell-specific interpretation requires its own trajectory gate, and label retention alone does not establish autonomous identity.


## 2026-11-06 — CPU review follow-up launched alongside the GPU cue pilot

Preserved 15 exploratory review source/log artifacts (76,201 bytes) byte-for-byte under `archive/study-reviews/2026-11-06-claude-review-source`, with original paths and SHA-256 hashes. Registered [CPU follow-up](review_followup.md), [configuration](review_followup_config.json) and [launch record](review_followup_launch.json) before the new runs. The chemistry panel comprises 528 full/QS integrations from six frozen first-quiet-32-cell sources in histories1201–1203; eleven acute production/input arms, both source clocks and four solver variants. These are not germline-genotype or biological-age experiments. Eight synthetic compaction paths use the unchanged CPU reference mechanics, two steps and one spatial refinement, through the fixed1.5-unit horizon. Transience and unresolved contact angles remain valid outcomes.

All46 focused tests passed. Both eight-step engineering probes passed without clipping; measured step times were0.233s for a doublet and1.139s for eight cells. Chemistry and compaction paths are advancing in the new low-priority CPU service, capped at two workers/two cores,8GiB and zero new-service swap; all GPUs are hidden from it. New data are on data4 under `output/studies/review-followup-20261106`. The original GPU service remains active with the same PID1569614 and its278 pinned repository inputs unchanged; no original scientific tolerance, model or schedule was altered.


## 2026-11-07 — Thin-interface contact-force calibration launched

The completed [isolated-interface assessment](interface_calibration_assessment.md)
identifies epsilon=0.0425 as a contact-calibration candidate, not a production
replacement. The completed [moving identity-cue assessment](moving_identity_cue_assessment.md)
retains full ligand dynamics and limits its interpretation to recovery with
residual molecular information.

Registered the [contact protocol](contact_calibration.md),
[configuration](contact_calibration_config.json) and
[launch record](contact_calibration_launch.json). Thirty-two passive doublet
paths compare A/r=0/3, 4/3, 8/6 and 32/3 from tangent or overlapping starts;
four isolated controls extend the predeclared horizon to physical t=3.0.
All use the same two grids and two clocks, with fixed planar surface energy,
whole-force mobility and unchanged native mechanics. These are calibration
preparations, with zero new developmental histories.

All 87 focused tests and both engineering probes pass. The two CPU workers
are advancing, with early sampled histories showing no clipping or boundary
failure. Service `embryo-contact-force-20261107.service` has two-core CPU and
8 GiB memory limits, no new-service swap and hidden GPUs. Data are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-force-20261107`.
All 314 protocol pins and the preceding studies' pinned code remain unchanged.
The automatic independent audit distinguishes numerical acceptance, contour
geometry, candidate equilibrium and descriptive binding energy. No new result
or production coefficient is selected at launch.


## 2026-11-07 — Contact-recovery audit corrected; partial restoration retained

All fourteen passive paths completed at 21:35 EST after 14,673.6 seconds. The
original final audit rejected one fine tangent baseline for a 5.154e-9-voxel
radius-extrema discrepancy: native float32 occupancy and effective float64
observations had been compared as the same quantity. All workers had passed.

The separately documented [audit correction](contact_recovery_audit_recovery.md)
reconstructs native radii from saved checkpoints, retains the effective initial
seed and all effective safety checks, and keeps the existing 1e-12 consistency
allowance. All 89 audit/state/workflow tests and four publication tests pass.
The full 850.4-second corrected audit accepts all fourteen paths and ten paired
epoch comparisons. A first adapter metadata-lookup failure is archived; no
simulation was resumed or rerun. The original failed report and status bytes
are preserved alongside the separately published corrected report on data4.

The [assessment](contact_recovery_assessment.md) records physical failures
separately: common-state agreement holds by t=21, but all eight perturbations
miss the full-recovery criteria, and tangent baselines and perturbed paths fail
stationarity. Separation-error contraction is 74.2–79.4%; high-phase cores remain
intact and negative excess energy is resolved. Close the fixed-horizon assay;
no automatic extension or new experiment follows this audit correction.

## 2026-11-07 — Independent surface/contact-tension prototype completed

Registered the [new constitutive screen](surface_contact_tension.md) at
22:13:11 EST (2026-11-08 UTC). Three free-surface gains, two supplied preparations,
two spacings and two clocks give 24 axisymmetric paths, with no new embryo
history or production-backend change. The interface energy includes an explicit
medium and a simplex constraint; it is not an adhesion-parameter retuning.
All 29 mechanical/workflow tests passed before launch. The 12 planar checks
passed with maximum energy error 0.1822% and negligible third-phase adsorption.

Service `embryo-surface-contact-tension-20261108.service` used two CPU workers,
a two-core quota, 2 GiB RAM and no swap/GPU. All 24 paths saved their complete
histories and late fields by 22:14:32 EST, within 81 seconds of registration.
The coordinator reported failure because the energy gate's NumPy boolean
could not be serialized to JSON. Its failed status, traceback and temporary
reports remain. A separate adapter, covered by four regression tests, rebuilt
summaries and ran the unchanged saved-field audit. Publication at 22:14:59 EST
records all 24 paths, 12 clock pairs and six mesh pairs numerically accepted;
no trajectories were rerun and no thresholds changed.

The [assessment and figure](surface_contact_tension_assessment.md) show a
measured cap-angle rise from about 86–89 to 157 degrees, with fixed contact
tension and intact interiors. All 16 strengthened-surface paths pass late-window
stationarity; the eight baseline paths do not. The 2x/4x preparations reach
common states, while the baseline preparations remain different. This supports
a mechanical compaction capability in the new axisymmetric prototype, not a
new developmental axis or biological calibration. Next gate: a small full-3D
2x candidate audit with matched baseline and nonsymmetric perturbation.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/surface-contact-tension-20261108`;
final report: `report-recovery/review.json`; approximately 28 MB saved. No
additional simulation was queued after this bounded assessment.

## 2026-11-07 — Full-3D tension audit launched

The [registered Cartesian audit](surface_contact_3d.md) follows the accepted
axisymmetric prototype. It has eight paths: 1x/2x free-surface tension, unperturbed
or transverse elliptic preparation, and both timesteps. Contact tension stays
fixed. Each path uses a 90×90×120 grid, stops at t=30, and saves complete fields
over t=27–30. There is no chemistry, division or new developmental history.
The elliptic preparation starts at normalized transverse anisotropy 0.15272;
it tests one specified non-axisymmetric mode, not unrestricted 3D stability.

All 23 focused tests pass, including a complete small-fixture worker run through
JSON serialization, checkpoint loading and endpoint reference checks. The new
float64 PyTorch/custom-CUDA implementation passed all four actual-grid NumPy
comparisons before launch: maximum eight-step field difference 3.33e-16, with
exact restarted-GPU continuations. Short mechanics timing was 0.855–1.085 ms
per step; CPU observation cost was 0.264–0.298 seconds. Those are engineering
measurements, not full-window scientific acceptance or a whole-job speedup.

Service `embryo-surface-contact-3d-20261108.service` started production at
22:26:58 EST, using one GPU worker, a two-core CPU quota, 8 GiB RAM and no swap.
The first baseline path was advancing without a recorded failure when checked.
Initial expected duration is approximately 10–15 minutes, including the final
audit, based on preflight timings and its first saved progress; execution time
remains an estimate. Each path receives a saved-endpoint CPU/GPU and restart
check before the automatic full saved-field, paired-clock and axisymmetric
comparison audit. Restoration and stationarity are separate physical outcomes.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/surface-contact-3d-20261108`.
[Launch receipt](surface_contact_3d_launch.json),
[qualification](../archive/study-runs/2026-11-08-surface-contact-3d/qualification.json).
The production developmental backend and preceding studies remain unchanged;
no new scientific outcome is accepted at launch.

## 2026-11-07 — Full-3D candidate audit completed and reproduced

All eight paths and the final automatic audit finished at 22:37:34 EST after
636.16 seconds. No failure files or serialization recovery were required.
The [assessment](surface_contact_3d_assessment.md) accepts four timestep pairs,
four axisymmetric-reference comparisons and all eight saved-endpoint CPU/GPU
and exact-restart checks. A fresh read-only saved-field audit reproduced the
published assessment exactly except for its timestamp in 37.15 seconds; all
registered hashes remain intact.

The 2x candidate has mean cap angle approximately 137.75 degrees, versus
88.86 degrees for the baseline, and about 20.2% less centre separation. All
candidate paths pass full late-window stationarity and the elliptic-return
screen with intact cell interiors. The baseline also removes the imposed
ellipticity but fails stationarity, so return alone is not tension-specific.
Both methods reproduce the earlier axisymmetric outcome within the fixed
limits. The eight paths add no developmental history, and one Cartesian grid
plus one elliptic perturbation does not establish general stability or an
emergent tissue axis.

Close this audit. Next decision: full-3D mesh refinement of the same 2x
candidate at fixed physical parameters, before experimental calibration and
transport integration. No new simulation was launched by the review.

## 2026-11-07 — Registered candidate mesh refinement launched

Launched the [four-path mesh refinement](surface_contact_mesh.md) at
22:46 EST (2026-11-08 UTC). Spacing 0.0105 gives 120 × 120 × 160 voxels;
the 2x gain, supplied-cap geometry, physical domain, interface width and material
parameters are unchanged. Both unperturbed and stretch-1.08 preparations use
timesteps 0.0009375 and 0.00046875, ending at time 30. Each is matched to its
accepted spacing-0.014 path. No developmental histories are added.

The original kernel and worker are reused unchanged. Thirty-seven focused tests
passed, including complete report serialization and rejection of mesh-angle,
stationarity, endpoint-reference and missing-field failures. Actual-refined-grid
preflight checks passed for all four preparations/clocks: maximum eight-step
NumPy/GPU field difference 3.33e-16, with exact restarted-GPU continuations.
Mechanics benchmarks measured 1.99–2.45 ms/step and CPU observations about
0.66 seconds. These qualify implementation checks, not the new trajectories.

Service `embryo-surface-contact-mesh-20261108.service` uses one GPU worker,
two CPU cores of quota, 8 GiB RAM and no swap. The first path is advancing with
no recorded failure. Initial estimated duration is 15–20 minutes including
compression and the saved-field audit; this remains provisional. The audit
checks paired timesteps, native-grid observables, refined fields sampled onto
coarse voxel centers, stationarity and elliptic return throughout [27,30].
Mesh acceptance is pending; no production backend or scientific claim changes.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/surface-contact-mesh-20261108`.
[Launch receipt](surface_contact_mesh_launch.json),
[GPU qualification](../archive/study-runs/2026-11-08-surface-contact-mesh/qualification.json).

## 2026-11-07 — Candidate Cartesian mesh refinement completed

All four paths and the automatic audit finished at 22:59:35 EST after 811.68
seconds (13 minutes 32 seconds), without a failure or report-recovery adapter.
The [assessment](surface_contact_mesh_assessment.md) accepts two timestep pairs,
four mesh comparisons, both restoration comparisons and all four saved-endpoint
CPU/GPU and exact-restart checks. A fresh saved-field audit reproduced the report
exactly except for its timestamp in 74.46 seconds, verifying all 60 pinned inputs.

At spacing 0.0105, the finer-timestep unperturbed endpoint angle is 137.78423
degrees and separation / radius is 1.2280364. Across the late window and all
matched paths, refinement changes angle by at most 0.033021 degrees, separation /
radius by 8.614e-5, relative volume by 3.849e-6 and interpolated phase field by
0.003622. All paths preserve intact cell interiors and satisfy stationarity;
perturbed late ellipticity is at most 2.5451e-8 from an initial 0.15272.

Close the bounded refinement as a pass. This is two-mesh agreement of a supplied
doublet, not a formal convergence order, global stability or spontaneous axis
formation. Zero developmental histories are added. Next priority: experimental
calibration of tension ratios and doublet geometry, then contact-area/transport
calibration before any developmental integration. No new run or production
backend change was made during this review.

## 2026-11-07 — Experimental mechanics and contact calibration launched

At the user's request, registered both stages in
[doublet_calibration.md](doublet_calibration.md). Downloaded three publisher
source-data workbooks from Firmin et al. (2024) with URL/SHA256 provenance.
Reconstructed the free-surface and contact-tension means for all 44 sessions
in 14 embryos. The median last-session embryo ratio alpha=0.33887784 maps to
prototype gain 2.21318691 (embryo-bootstrap interval 1.63784–2.92307). This is
a dimensionless constitutive target, not the experimental fold increase or an
independent test of geometry inferred from those same tensions. Last sessions
are not stage matched. A source volume-unit inconsistency is retained explicitly;
no physical length, time or permeability scale is assigned.

The [input/preflight assessment](doublet_calibration_inputs.md) records a
decision-relevant contact failure. Although planar overlap normalization passes,
the radius-0.2 manufactured circular contact at spacing 0.0105 has 33.47%
overlap-area overestimation. At a physical gap of one interface width, overlap
retains 64.69% of its zero-gap value. A phase-dominance rim removes this wider
gap but fails the quarter-width gap. No tested estimator passes every sharp-area
and gap gate. Unequal-volume conservative exchange agrees with the independent
analytic solution. These failures do not alter thresholds or stop the separately
authorized mechanical calibration; they block direct-contact promotion.

All 106 focused tests pass, including experimental-session reconstruction,
embryo weighting, analytic exchange, contact-rim fixtures and the combined
reporting path. Four actual-target GPU/NumPy preflight probes pass with maximum
eight-step phase difference 3.33e-16 and exact restarted-GPU continuations.

Service `embryo-doublet-calibration-20261108.service` started at 23:16 EST with
one GPU worker, two-core CPU quota, 8 GiB RAM and no swap. Four unperturbed
doublets use spacings 0.014/0.0105 and timesteps 0.00046875/0.000234375, ending
at time 30. The first path is advancing without recorded failure. After its
mechanical audit, the service automatically evaluates all 132 late fields from
the four new and eight accepted paths for contact geometry and transport.
Initial estimated total duration is 15–25 minutes including audits, not a
guaranteed completion time. Zero new developmental histories are added.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/doublet-calibration-20261108`.
[Launch receipt](doublet_calibration_launch.json). Existing scientific chemistry,
mechanics, pinned sources and completed reports are unchanged. Final mechanical
realization and saved-field contact calibration remain pending.

## 2026-11-07 — Experimental doublet/contact calibration reviewed

The combined job completed at 23:32 EST in 968 seconds. All four mechanical
paths pass numerical, intact-interior, stationarity, timestep and mesh gates at
the data-derived gain 2.21318691. Finest endpoint angle is 141.69477 degrees;
maximum late-window residual against the sharp prediction is 1.31181 degrees.
Shared inputs between experimental tension inference and angle measurement mean
this is constitutive realization, not independent biological validation.

All twelve contact comparisons over 132 late fields pass numerical
reproducibility, as does conservative two-compartment exchange. Sharp-contact
calibration fails: at radius 0.2 and spacing 0.0105, overlap overestimates known
area by 33.47% and retains 64.69% across a one-interface-width physical gap.
Neither rim convention passes all area/gap gates. Keep this failure separate
from numerical success; developmental integration remains blocked.

Fresh CPU-only saved-data audits reproduced both reports exactly except review
timestamps in 134.29 seconds, verified all 86 pinned sources and found no failure
files. Original reports and trajectories are unchanged. See the
[final assessment](doublet_calibration_assessment.md) and
[review archive](../archive/study-reviews/2026-11-08-doublet-calibration/).
Zero developmental histories are added. Next priority is a defensible
contact/transport definition and multicell interface-tension law, checked with
asymmetric contacts/junctions and manufactured fixtures before small packing
tests. No new simulation was launched during this review.

## 2026-11-07 — Pairwise material and explicit-contact CPU screen

Implemented a separate XMPF-based reference energy with independently assigned
pair tensions and the derivative of its face-midpoint discretization. Registered
the [bounded protocol](interface_contact_reference.md) before running the panel.
The test matrix cannot be represented by the old additive phase coefficients.
Also implemented a sharp junction force-balance target and intersection of
supplied opposed convex planar faces as a direct-contact reference.

The panel completed in 21.73 seconds on CPU and saved data under data4 in
`studies/interface-contact-reference-20261108`. Twelve planar checks, eight
relaxations and four timestep pairs pass. Maximum planar energy error is 0.09235%;
maximum paired endpoint difference is 1.45e-10. Extra phases remain zero when
absent; small seeded peaks fall 3.94–3.98%. Four sharp junction reference solves
pass. All 32 geometric area/gap checks meet their physical thresholds.

The initial contact report nevertheless failed 24 gap cases because its exact
identity gate used actual-versus-analytic error rather than actual-versus-initial
error. The former contains 2.7756e-17 analytic rearrangement roundoff. Preserved
the original report/status and added a separate audit: numerical concentrations
are exactly unchanged for every zero-area case. No threshold or trajectory was
altered. All six original source pins and saved artifacts verify; planar,
junction, endpoint and contact readouts reproduce. The focused regression suite
has 26 passing tests.

See the [assessment](interface_contact_reference_assessment.md) and
[review archive](../archive/study-reviews/2026-11-08-interface-contact-reference/).
This adds zero histories and changes no production mechanics or chemistry.
Next: a moving asymmetric diffuse junction against the sharp reference, followed
by asymmetric volume mechanics and packing if qualified. Supplied faces do not
solve diffuse-field contact reconstruction; developmental integration remains
blocked.

## 2026-11-08 — Moving asymmetric diffuse-junction test launched

Registered the [moving-junction protocol](moving_junction.md) and
[configuration](moving_junction_config.json). A separate Numba kernel accelerates
the same discrete pairwise energy and mobility; it does not change production
mechanics or introduce a new chemical model. The initial junction is displaced
by (0.12,0.08) from an independently minimized sharp-interface reference, with
active tensions 1,1.3,1.6 and a fourth phase as an invasion probe.

All 22 focused tests pass, including energy/force equivalence, symmetric and
asymmetric angle-extractor fixtures, boundary preservation and workflow gates.
Eight actual-case preflight probes agree with the NumPy reference to at most
1.8131e-14, with exact split-step restarts. A coarse exploratory forecast at
model time 1 moves within 0.00957 of the sharp position, but its largest angle
discrepancy remains about 7.86 degrees at the inner readout radius. This is a
setup forecast, not registered acceptance or a reason to relax the angle gate.

Service `embryo-moving-junction-20261108.service` started at approximately
07:51 EST. Four single-thread CPU workers run eight paths: spacings 0.02/0.01,
dt 0.00005/0.000025, and zero/0.001 fourth-phase seed, to model time 6. The
resource limit is four CPU cores, 4 GiB RAM and zero swap. Outputs are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-junction-20261108`.
The first four paths are advancing with no recorded failure at the launch check.
Initial total estimate is 20–30 minutes including the saved-field audit.

The [launch receipt](moving_junction_launch.json) records hashes, preflight and
early progress. Final acceptance requires the complete late-window numerical,
motion, stationarity, angle, radial-readout and extra-phase gates; no automatic
horizon extension is permitted. This adds zero developmental histories. Direct
contact reconstruction, volume-controlled multicell mechanics and developmental
integration remain unqualified.

## 2026-11-08 — Moving junction reviewed: numerical pass, physical failure

The eight-run panel finished at 08:12 EST in 20 minutes 43 seconds. All eight
numerical paths, four timestep pairs and four mesh comparisons pass. Maximum
endpoint accelerated/NumPy error is 5.97e-14; all split-step restarts are exact.
A fresh saved-field audit reproduces the original report exactly except its
timestamp in 11.47 seconds. All eight source pins and artifact hashes verify;
no failure files are present. The 22 focused tests pass again.

Physical qualification fails in every path. Junctions move 0.1524–0.1563 model
lengths and finish about 0.0104–0.0106 from the sharp target, passing position
and motion gates. However, late angle errors reach 8.87–9.19 degrees against a
5-degree limit; radial disagreement is 3.09–3.20 degrees against a 2-degree
limit. Unseeded paths are stationary by the registered screen; the finest
unseeded first inner-radius angle changes less than 0.001 degrees from t=5 to 6.
This does not support simply lengthening the runs to remove the angle bias.

The seeded fourth-phase peak grows 7.68–7.70-fold to approximately 0.0077,
while the exactly absent phase remains zero. Seeded paths also fail late
stationarity. Post hoc saved-field measurements show a 3.43–3.47-fold increase
in the integral of fourth-phase fraction, with its maximum near the junction.
That integral is geometric phase content, not conserved chemical amount, and
the local fraction remains below 1%. No new cell or biological identity is
implied. The previous planar stability result does not qualify this junction.

See [assessment](moving_junction_assessment.md) and
[review archive](../archive/study-reviews/2026-11-08-moving-junction/).
Retain the original thresholds and failed physical outcome. Next priority:
energy/force perturbation diagnostics and an independent tangent-angle readout
on the saved junctions, then controlled width/boundary checks if needed. Pause
volume-controlled cells and packing. Zero new histories are added; no new
simulation or production-backend change was made during this review.


## 2026-11-08 — Saved-junction energy and tangent diagnostics completed

Executed the [registered diagnostic](junction_diagnostics.md) on saved fields
only, with no new time integration. All 24 insertion probes lower energy and
pass independent derivative checks. Removing the fourth phase raises energy
in all four seeded endpoints; planar controls do not show energy-lowering
insertion. These local directional results support an energetic mechanism for
the seeded growth, not a full stability theorem.

All 24 states resolve the 3–5-interface-length tangent band, with maximum sharp
angle errors 0.470–0.523 degrees. The fitted junction is about 0.013 model lengths
from the equal-fraction center. The 5–7 band resolves only the 12 fine-grid states;
the 7–9 band is unresolved throughout. This substantially reduces the original
radial-angle discrepancy without retroactively changing its failed gate.

The diagnostic finished at 08:29 EST in 0.785 seconds. All 29 focused tests pass;
fresh recomputation is exactly equal in 0.719 seconds, with all 39 pins and
artifact hashes verified. See the [assessment](junction_diagnostics_assessment.md)
and [review archive](../archive/study-reviews/2026-11-08-junction-diagnostics/).
Outputs are under data4, `output/studies/junction-diagnostics-20261108`.
Next: derive a junction-energy revision preserving binary tensions and screen
it before another moving run. No production backend change or new histories.


## 2026-11-08 — Four-phase barrier screen completed; no moving candidate

Registered the [fixed screen](junction_barrier.md) before evaluating the panel.
Added an isolated variational energy term proportional to u0*u1*u2*u3, leaving
the pinned reference and production backend untouched. Tested lambda values
0, 0.1, 0.3, 1, 3, 10 and 30 on the existing saved states. No new integration.

The screen completed in 8.35 seconds. All 37 focused tests and 252 broad/local
derivative checks pass; 84 binary fixtures retain exact energy and all forces.
A fresh read-only recomputation reproduces the full report exactly in 8.42
seconds. All 47 source/input pins and artifact hashes verify; no failure files.
Results are at data4 `output/studies/junction-barrier-20261108`, with the
[review archive](../archive/study-reviews/2026-11-08-junction-barrier/)
and [assessment](junction_barrier_assessment.md) in the repository.

All 24 broad probes pass at lambda=1 and above in the panel, and all four seeded
removals then lower energy. Local adversarial probes prevent a false promotion:
negative derivatives remain in all twelve saved states at every strength.
Two-amplitude local energy decreases resolve in 12/12 states at lambda <=3,
6/12 at 10, and 0/12 at 30. At 30 the first amplitude lowers energy but the second
raises it, so the finite-amplitude gate is unresolved; the negative-derivative
condition still blocks advancement. No coefficient is selected for moving runs.

The worst locations move from the junction core into dilute interface regions.
A labeled post hoc decomposition at one finest endpoint finds that gradient-energy
reduction exceeds the potential plus penalty. At lambda=30 the worst point is
near the boundary, but negative derivatives remain after excluding a two-delta
boundary band. This does not establish boundary independence or change gates.
Next derive an energy correction effective in these dilute regions while
preserving binary tensions, using the local failures as regression cases.
No long simulation, production adoption or new developmental history is launched.


## 2026-11-08 — Ternary-overlap candidate clears saved-state and precision screens

Registered [the candidate panel](junction_ternary.md) before evaluating seven
strengths, 0/0.03/0.1/0.3/1/3/10. The cubic triple-product energy targets the
dilute-interface weakness of the earlier quartic term. It preserves exact
binary energies/active motion but intentionally changes ternary energy/motion.
All earlier sources and results remain pinned. No new integration.

Alpha=1 is the smallest tested coefficient clearing every main gate: all 24
broad probes, twelve whole-disk local energy/growth checks, four seeded removals,
twelve binary fixtures and two planar insertion controls pass. At alpha=1 the
minimum local insertion slope density is +0.00051671 and the maximum local
infinitesimal growth coefficient is -46.1512. No voxel exclusion was used.
The active-motion change reaches 9.516 model fraction units per model time;
this is not a negligible correction to the old three-phase mechanics.

Before confirmation, inspection found that the main absolute derivative tolerance
could accept wrong-sign finite differences at weak-tail points: minor fractions
near 1e-6 were tested with a 1e-5 perturbation. Registered an additive
[local-precision audit](junction_ternary_precision.md), independently implementing
the affected voxel/face energy in 70-digit arithmetic. All twelve selected weakest
points converge to a positive derivative; maximum final relative error is
1.36e-11 and an independent high-precision derivative agrees within 1.96e-11.
The old report/gates are preserved. Future weak-tail checks must be sign-aware
and amplitude-converged.

The main screen finished in 8.57 seconds and reproduced exactly in 8.65 seconds
(55 pins); the precision audit took 0.16 seconds and reproduced in 0.13 seconds
(62 pins). All 49 focused tests pass. See the
[assessment](junction_ternary_assessment.md) and
[review archive](../archive/study-reviews/2026-11-08-junction-ternary/).
Data4 outputs are `output/studies/junction-ternary-20261108`, with the additive
check under `local-precision/`. Alpha=1 is eligible for separately registered
moving-junction qualification; no moving run or production adoption was launched.
Next: seeded/unseeded moving, mesh/clock, tangent, decay/stationarity checks,
followed by width/boundary qualification. Zero developmental histories added.


## 2026-11-08 — Moving ternary candidate launched after stable-arithmetic recovery

Registered the [moving alpha=1 design](moving_ternary.md): eight paths at two
meshes, two timesteps and zero/0.001 extra-phase seeds, to model time 6. Primary
angles use independent 3–5-delta tangent fits; fine paths also require 5–7-delta
agreement. Keep radial/outer-band diagnostics. Require seeded peak/integral decay,
late stationarity and local energy/growth checks on relaxed unseeded fields.
The final audit uses state-scaled perturbations and precision prescribed in
advance, avoiding oversized finite differences in newly dilute tails.

The first preflight remains failed at
`archive/study-runs/2026-11-08-moving-ternary/qualification.json`: trajectory
errors were below 3e-14, but raw force disagreement reached 2.06e-8 versus the
1e-10 tolerance. This also occurred in the original pairwise kernel. The largest
mismatch was on a near-pure fixed exterior voxel; interior force error reached
4.16e-10. No panel was launched from that preflight and no tolerance was relaxed.

The [stable-arithmetic recovery](moving_ternary_stable.md) expands the same
potential about its largest component's pure vertex. The identity and derivatives
hold off the simplex, so no constitutive parameter or constraint substitution
changed. Isolated NumPy and Numba implementations pass 70 focused tests, including
independent high-precision checks down to minor fractions of 1e-16. The new actual-
grid preflight has maximum energy/force/trajectory discrepancies of 1.03e-14,
2.86e-14 and 2.23e-16, with exact split-step restarts. All 81 source/evidence pins
verify, including the failed attempt. Production code remains unchanged.

Service `embryo-moving-ternary-stable-20261108.service` launched at approximately
09:07:44 EST, invocation `4d6c40f3b3e14929b646935366e45c66`, using four independent
one-thread CPU workers, CPUQuota=400% and MemoryMax=4G. Save data under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-ternary-stable-20261108`.
The first four paths are advancing; the launch snapshot reached t=0.5–1.0 with
no failure files. Estimated total is 22–32 minutes, based on a 20.54-minute
scheduled timing estimate plus observation/contention/final-audit overhead.
See the [launch record](moving_ternary_stable_launch.json). No physical acceptance
is claimed. Even a pass still requires width/boundary checks before cells or
packing; zero developmental histories are added.


## 2026-11-08 — Moving ternary panel completed and reviewed

All eight stable-arithmetic paths finished at 14:39:48 UTC / 09:39:48 EST in
32m04s, without operational failures. The [assessment](moving_ternary_stable_assessment.md)
records rejection of dynamic qualification: two fine-grid timestep-pair field
errors exceed 0.002, all eight stationarity checks fail, and all ten late fine-grid
unseeded states have high-precision-confirmed negative local insertion slopes.
Initial extra-phase seed decay and geometric checks pass, but they do not establish
suppression of new perturbations on later interfaces. The smaller-clock endpoint
has baseline/correction/total slope densities -38.91/+34.24/-4.67 at its worst voxel.

Read-only reproduction matches the original report exactly apart from review time;
all 81 pins and history/field hashes verify. All 70 focused tests pass again.
Additive audit and diagnostics are under
`archive/study-reviews/2026-11-08-moving-ternary-stable/`. Pinned protocols, kernels,
thresholds and original outputs remain unchanged. Next priority is saved-state
energy decomposition and a controlled local reseeding/refined-clock diagnostic,
not automatic extension or developmental integration. No new jobs launched;
zero developmental histories added.


## 2026-11-08 — Local interface reseeding launched

Launched the [registered local challenge](junction_local_challenge.md) from three
saved t=6 unseeded endpoints: both fine-grid parent clocks and the smaller-clock
coarse-grid control. The minimum-slope voxel is chosen by the original readout.
Each source has sham, 1e-8 and 1e-7 single-voxel insertions, each continued for 0.1
at dt=2.5e-5 and 1.25e-5: 18 paths, with fields every 0.005. Single-voxel insertion
is a local diagnostic, not a resolved physical nucleus or mesh-convergence test.

All 76 focused tests pass. The 18-state initial reference/restart preflight passes;
all 99 study pins verify. Preflight decomposition at the smaller-clock fine-grid
site gives potential +0.85349, gradient-coefficient -0.00570, gradient-flux
-39.75624, and correction +34.23654: total -4.67191. Independent 100-digit energy
calculations confirm that both registered finite insertions lower energy at both
fine-grid sources and raise it at the coarse-grid control. This explains the
sampled energy direction; the moving response and clock qualification remain open.

Service `embryo-junction-local-challenge-20261108.service` started near 15:59:02 UTC
(10:59:02 EST), invocation `52e0ef21c34743e987ff44f4015dcb83`, with four independent
one-thread CPU workers, 400% CPU quota and 4 GiB memory limit. Data are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-local-challenge-20261108`.
Preflight scheduled timing is 205 seconds; estimated total 4–6 minutes including
recording and audit. See the [launch snapshot](junction_local_challenge_launch.json).
All parent files and failed gates remain unchanged; no production backend edits
and no new developmental histories. Completion must be followed by the registered
artifact/readout, paired-clock, amplitude-response and sham audit.


## 2026-11-08 — Local reseeding completed and reviewed

All 18 paths completed at 16:02:46 UTC / 11:02:46 EST in 224 seconds, without
operational failures. The [assessment](junction_local_challenge_assessment.md)
accepts 2.66–2.69-fold amplification over 0.1 model time on both fine-grid saved
states, conditional on the inherited fields. All 18 individual paths and nine
clock comparisons pass. Four fine-grid amplitude comparisons pass; two coarse
comparisons fail, with about 30% difference versus 5%. Coarse insertions decay,
but the original panel-wide failure remains. All six shams retain exact absence.

Read-only reproduction matches the original report, all 18 endpoint reference
probes and three source decompositions exactly. All 99 pins and saved-artifact
hashes verify, and all 76 focused tests pass again. Additive review artifacts:
`archive/study-reviews/2026-11-08-junction-local-challenge/`.
The sampled negative slope is dominated by gradient flux; finite perturbations
now demonstrate its short-time dynamical consequence. This is not spatial
convergence, parent-trajectory qualification, long-time persistence or a new
embryo result. Next priority is a controlled physical-profile/fixed-support
spatial refinement before another energy revision. No new jobs launched.


## 2026-11-08 — Fixed-profile refinement completed

Implemented and completed the [registered frozen test](junction_profile_refinement.md):
three continuous profiles, two physical bump radii, four spacings (24 cases),
and two finer independent quadratures (12 references). Run finished at
16:16:17 UTC / 11:16:17 EST; computation took 1.28 seconds. Data are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-profile-refinement-20261108`.
All six comparison groups pass; all sampled slopes are positive, with negative
weighted instantaneous growth. Finest discrete versus continuous slope error
is at most 0.0552%. The [assessment](junction_profile_refinement_assessment.md)
retains the non-interpolating reconstruction's central change of up to 0.0079994.

An additive, post-hoc comparison on the original h=0.01 nodes separates support
from reconstruction. The original point direction remains negative; wider bumps
on the original field and the point direction on the smoothed field are positive.
The other parent source repeats those signs. This identifies profile/support
sensitivity, not a validated repair or full moving spatial convergence.

All 83 tests pass; 107 pins and all saved hashes verify. The registered report,
fields and analytic gradients reproduce exactly. Review artifacts are under
`archive/study-reviews/2026-11-08-junction-profile-refinement/`.
No original source, threshold or result changed. Next priority is short matched
moving continuation to test regeneration of localized weaknesses. No moving
job launched, production mechanics unchanged, zero histories added.


## 2026-11-08 — Matched local-defect recurrence panel launched

Registered the [full-domain continuation](junction_defect_recovery.md) of both
fine-grid t=6 sources, original versus locally reconstructed fields, sham versus
1e-8/1e-7 single-voxel insertions, and dt=2.5e-5/1.25e-5: 24 paths over 0.1 model
time with fields every 0.005. Reconstruction is exact in the radius-0.06 inner
region and tapers back to the original by radius 0.12. The original fixed exterior
and full domain remain unchanged. This is a local state intervention, not a new
energy or an unqualified cropped-domain substitute.

All 87 focused tests pass and the 24-path initial energy/force/eight-step/restart
preflight passes. Maximum force discrepancy is 2.85e-14; all 129 study pins verify.
At the selected sites, original S/L are -4.67191/+9.76073 and -4.61701/+9.64646;
smoothed S/L are +12.79903/-26.16228 and +12.82414/-26.21676. Both smoothed cores
have no negative S or positive L initially (minimum S about 8.94/8.97); each
transition shell retains one negative site. Pre-existing outer weaknesses are
recorded separately and cannot count as new inner defects.

Launched service `embryo-junction-defect-recovery-20261108.service`, invocation
`072eaf4587dd4150bc203742c6357acc`, with four single-thread CPU workers, 400% CPU
quota and a 4 GiB memory cap. Data are under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-defect-recovery-20261108`.
The [launch snapshot](junction_defect_recovery_launch.json) records the start and
progress. Measured scheduled kernel estimate is 398 seconds; expected total
7–10 minutes including readouts/compression/audit. Numerical recurrence qualification
requires paired sham maps, two consecutive selected-site observations and matched
crossing times; seeded gains and amplitude checks remain separate outcomes.
All earlier results and sources stay pinned. No production code change and zero
new developmental histories. Do not infer recurrence from preflight alone.


## 2026-11-08 — Local-defect recovery completed and independently rechecked

All 24 registered paths completed in 440.1 seconds, with no failed paths. The
[assessment](junction_defect_recovery_assessment.md) records no selected-site
recurrence after smoothing and no core susceptibility at any saved observation.
Original seeded gains are 2.664–2.689; smoothed gains are 0.010204–0.010218.
Seven susceptible sites remain outside the treated region at the endpoint;
local benefit is not global stability. Original controls begin defective and
are ineligible for a recurrence interpretation.

A fresh audit reproduces the registered report and all 504 field readouts,
verifies 129 pins, and repeats all 24 endpoint reference/restart probes. All
12 timestep pairs and eight amplitude comparisons pass; 87 focused tests pass.
Evidence is in `archive/study-reviews/2026-11-08-junction-defect-recovery/`.
No pinned source, threshold or original result changed. Close this bounded
sequence and next consolidate a consequence-based experimental calibration
scorecard rather than automatically launching another correction study.
No new simulation launched, production mechanics unchanged, zero histories added.


## 2026-11-08 — Experimental prediction benchmark prepared

At the user's request, the next milestone is a measured outcome excluded from
fitting. Added `benchmarks/stage_response/` with a fixed data-selection protocol,
CPU structural check, preparation command and prediction scorer. The target is
mouse ICM EPI-marker fraction after PD0325901 initiated at 90–120 cells, with
>120 cells secondary. Only early (32–64 and 64–90) matched experiments are
available for calibration; shared collection dates are excluded. The source is
Saiz 2016 commit `7d97303703c40fa754c37990fab3049690e57cff`, downloaded with
hashes to data4 under `output/benchmarks/saiz2016-stage-response/source`.

Prepared 26 calibration endpoint embryos / four litters and nine untreated
starting littermates; 21 evaluation endpoint embryos / five litters remain
reserved. The primary evaluation has only two collection dates. Endpoint
measurements are not copied to the evaluation metadata. Corrected Regime labels
and actual exposure durations are preserved. One exact duplicate calibration
cell row (051514_R3_P2, cell 7.9) caused the first extraction to stop before
writing prepared tables. An explicit source-row/deduplicated sensitivity policy
was then recorded; the affected embryo fraction differs by 0.00813. No held-out
response summaries were opened. Raw public data remain readable, so this is not
secure blinding or a prospective discovery claim.

The complete-blockade structural limit matches the existing full-ligand RHS
with maximum gene error 9.83e-10 and ligand-budget error below 8.54e-16 using
Radau and BDF. All 24 benchmark/phenotype tests pass. This check adds no fitted
model or successful experimental prediction. The scoring code retains intermediate
cells in denominators, estimates within-litter effects, resamples litters and
collection dates, and compares with zero, constant and duration-only baselines.
Calibration/time/dose/observation mappings and identifiability remain the next
work; fitting and evaluation have not run. No GPU job or production change.


## 2026-11-08 — Conditional early calibration completed and rejected

Ran the fixed four-parameter CPU calibration on the previously exported early
measurements only: 26 endpoint embryos, nine starting samples, four litters.
Full fit, four conditional omitted-litter folds and four boundary profiles
completed in 308 seconds. The later-stage outcomes were never opened. All 31
focused tests pass; full objective values and full/validation predictions
reproduce exactly and all 13 pins verify. Two of 36 sampled log-trajectory
references fail (maximum 0.002029 versus 0.0001). Scored endpoint fractions agree
within 2.44e-10 across solvers, preserving the candidate's calibration rejection.

Maximum full-fit endpoint/effect errors are 14.65/16.36 percentage points;
omitted-litter errors are 23.25/34.18. The cross-validated effect MAE is 14.87
points versus 13.78 for a duration-only baseline. Remaining inhibition is weakly
constrained by the declared boundary profile. No fitted time/drug coefficient
is promoted to a measured biological parameter.

Post-fit observation-bridge diagnostics reveal a design problem: 134/190
starting cells map above N=alpha, outside the range reachable from the usual
bounded initial conditions, and the soft EPI readout is capped at 0.77843 for
bounded N even when G vanishes. This is not evidence that a new regulatory gene
or fate lock is needed. Next validate a bounded early-sample measurement bridge
before another response fit. Preserve this failed construction and all earlier
preflight failures. The [assessment](../benchmarks/stage_response/CALIBRATION_RESULTS.md)
links the code, exact reproduction and comparison figure. All generated data are
under data4 `output/benchmarks/saiz2016-stage-response/calibration-v1/`.
No production solver change, late scoring or new developmental history.

## 2026-11-08 — Bounded starting-sample observation bridge completed

Executed the [registered measurement test](../benchmarks/stage_response/OBSERVATION_BRIDGE.md)
on 190 ICM cells from nine early untreated starting embryos, four litters and
four collection dates. Full-data thresholds reconstruct every author EPI label.
Four omitted-litter fits produce one false positive (a DN cell) and no false
negatives: nested-weighted balanced accuracy 99.723%, maximum litter fraction
error 1.923 percentage points. Mean absolute fraction error is 0.481 points,
versus 9.795 for the training-mean baseline. Both declared accuracy gates pass.
This tests agreement with supplied, pooled-pipeline marker labels, not new
experimental validation or four-class fate reconstruction.

All nine bounded width choices per fit preserve the raw marker decisions.
The existing hard classifier reaches fractions zero and one; no production
kinetics changed. Absolute concentrations remain unidentified: the median
per-cell G range across equally class-compatible widths is 6.981 on a 0–10
scale. A forward-invariant box is not proof of reachability from a zygote, and
starting fluorescence does not calibrate the distinct cultured endpoint scale.

All 36 focused tests pass. A separate reconstruction verifies eight source pins,
all 190 held-out decisions, 1,710 mapped states and all nested summary metrics.
Computation takes 0.08 seconds and outputs occupy about 112 kB in data4 under
`output/benchmarks/saiz2016-stage-response/observation-bridge-v1/`. The previous
failed calibration is preserved. No late measurements, GPU run or new history.
See the [assessment](../benchmarks/stage_response/OBSERVATION_BRIDGE_RESULTS.md).
Close this measurement test and next refit the conditional early response with
full ligand dynamics and mapping uncertainty, leaving the late outcomes closed.

## 2026-11-08 — Bounded early response calibration completed and rejected

Ran the [registered conditional response test](../benchmarks/stage_response/BOUNDED_RESPONSE.md)
using all nine bounded starting-state mappings and full shared-ligand dynamics.
Five training sets times nine mappings give 45 grids of 33 clocks by 33 remaining
reception coefficients. Four CPU workers reuse trajectories across clock choices;
the complete grid and selected reference stage finishes in 72.1 seconds. This
runtime is not a matched solver-speed benchmark. Outputs occupy about 1.34 MB
under data4 `output/benchmarks/saiz2016-stage-response/bounded-response-v1/`.

All 41 focused tests pass. The independent endpoint checks pass with maximum
scaled state discrepancy 3.39e-9 and identical hard fractions. A separate review
reconstructs 45 grid minima, 108 reference arrays and the prediction errors;
all 14 source/input pins verify. No production solver or regulatory equation
was changed. Initial marker reconstruction remains within 1.92 percentage points.

Training and omitted-litter response criteria fail. Maximum training arm/effect
errors are 13.66/26.93 percentage points; omitted-litter maxima are 24.52/47.55.
Effect MAE is 26.31 points versus 13.78 for the duration-only baseline. Only
072814_R3P passes all omitted-litter criteria. Near-optimal mappings and endpoint
threshold sensitivities do not repair robust acceptance. Exact-row deduplication
also preserves rejection.

The endpoint readout has a substantive ambiguity: increasing the N threshold
by 10% changes the full-fit treated 041114_R5 fraction from 0.8375 to 0.29375.
Post hoc saved-array inspection finds 4/10 and 11/16 cells between the original
and raised N cuts with low G, accounting for the entire 54.375-point change.
A separate post hoc feasibility check finds no fully passing candidate among
the 9,801 full-data grid points; this does not rule out off-grid solutions.

Close this test and assess the cultured endpoint observation assumption against
early joint marker measurements before altering kinetics. No late outcomes
were opened, no stage-only prediction was made, and no developmental history
was added. The [assessment](../benchmarks/stage_response/BOUNDED_RESPONSE_RESULTS.md)
distinguishes the numerical pass from the scientific failure and unresolved
observation/parameter identification.

## 2026-11-08 — Cultured endpoint marker audit completed

The [registered endpoint observation test](../benchmarks/stage_response/ENDPOINT_OBSERVATION.md)
fits only untreated controls and predicts marker labels in both arms of each
omitted litter. It uses 941 endpoint ICM rows (940 unique cells) from 26 embryos,
four litters and four collection dates. Starting samples and late outcomes stay
out. The rectangular rule and prespecified joint-marker centroid comparator
both pass the binary measurement gates. This is label reconstruction from
measured profiles, not a simulated prediction of the drug response.

Rectangular balanced accuracy is 98.81% in controls and 96.59% in treated
embryos; maximum litter arm/effect error is 4.30 percentage points. Corresponding
centroid accuracy is 99.03%/97.40%, with maximum arm/effect error 3.64/2.45 points.
Individual primary-rule embryo errors reach 11.54/10.64 points, so the passing
litter criteria do not imply every embryo is accurate. Intermediate-class
recalls are heterogeneous and three control DN cells cannot validate that class.
Exact-row deduplication and refitting preserve both binary conclusions.

All 81 combinations of concentration cuts and sigmoid widths preserve the
nominal labels when re-anchored at the fitted fluorescence thresholds. Thus
label reconstruction cannot identify the absolute model cuts. Under a fixed
hypothetical mapping, a 10% N-cut rise produces maximum omitted-litter fraction
changes of 0.98, 3.55 or 10.19 points depending on width. These are neither an
instrument-noise estimate nor a direct comparison with modeled concentrations.

All 45 focused tests pass. Independent reconstruction verifies nine source/input
pins, 941 primary and 940 deduplicated decisions, nested metrics and both gates.
The analysis finishes in 0.40 seconds with about 1.25 MB saved under data4
`output/benchmarks/saiz2016-stage-response/endpoint-observation-v1/`.
See the [assessment](../benchmarks/stage_response/ENDPOINT_OBSERVATION_RESULTS.md).

Close the classification audit. Next use frozen simulated endpoints to test
within-embryo joint-marker ordering against early measurements, with predefined
tie/noise limitations and litter-level replication. Monotone-calibration
invariance avoids another arbitrary concentration cutoff. The response-fit
failure, coarse kinetic grid and missing stage-to-starting-state mapping remain;
no late scoring, new dynamics or production change follows from this pass.

## 2026-11-08 — Frozen joint-marker ordering test completed

Executed the [registered saved-data test](../benchmarks/stage_response/JOINT_MARKER.md)
using frozen omitted-litter model endpoints and early experimental markers.
No parameter or marker classifier was fitted. Inputs contain 26 experimental
embryos/941 ICM rows and nine modeled starting populations followed under two
arms. Replication is four litters/four collection dates. Ordinary Spearman ranks
avoid an arbitrary absolute concentration cutoff, but not measurement noise.

All seven evaluable litter/arm comparisons exceed the 0.20-rho budget: modeled
rho=-1 versus experimental means -0.393 to -0.683, discrepancies 0.317–0.607.
The remaining treated 032514_R4 comparison is inconclusive. Its two modeled
profiles have raw rho=-1 across all three solvers, but near-tie collapsing
changes rho to -0.91077/-0.91668, exceeding the declared 0.05 shift limit.
Sixteen of eighteen model endpoints qualify. The global registered status is
inconclusive; no full-cohort MAE/bootstrap or baseline summary is produced.
This preserves seven qualified mismatches without silently excluding the eighth.

Eight-cell subsampling preserves those seven discrepancies (0.362–0.640), with
no undefined draws. Exact-row deduplication changes the affected experimental
litter correlation by only about 0.0010. All 50 focused tests pass; independent
SciPy reconstruction verifies 80 profile correlations, qualification decisions,
nested means and 17 source/input pins. Analysis takes 4.67 seconds. Outputs are
under data4 `output/benchmarks/saiz2016-stage-response/joint-marker-v1/`.

The steady shared-input relation G=rF/(1+N^2) provides a structural explanation
for rigid inverse ordering. It does not imply every transient is equally rigid
or exclude uncalibrated noise/biological variation. Close this test; next register
a bounded existing-parameter transient check against fraction and rank constraints,
retaining omitted-litter evaluation. Rank would then become a calibration target.
No automatic solver qualification loop, added mechanism, noise fit or late score.
See the [assessment](../benchmarks/stage_response/JOINT_MARKER_RESULTS.md).

## 2026-11-08 — Joint-observable transient feasibility completed

[Protocol](../benchmarks/stage_response/TRANSIENT_FEASIBILITY.md) and
[assessment](../benchmarks/stage_response/TRANSIENT_FEASIBILITY_RESULTS.md).
Unchanged reduced shared-ligand equations; 98 clocks, 135 reception values,
nine observation widths; full fit plus four omitted-litter fits. All 45 grids
completed. No full-data candidate among 119,070 satisfies all fraction
constraints or all qualified rank constraints; no joint-feasible candidate in
any fit. Best full score 1.78446 (acceptance <=1). All selected clocks are in
the newly exposed earlier-transient range. Omitted effect MAE improves to
11.62 percentage points versus duration baseline 13.78, but all four omitted
joint gates fail. Selected numerical states, fractions and ranks pass; largest
scaled state discrepancy 3.03e-10. Duplicate removal preserves the decisions.

A reporting-only NumPy boolean JSON failure interrupted the first assessment
save after all grids completed. Preserved the original pinned run unchanged in
`transient-feasibility-v1`. A separately registered scalar-serialization wrapper
completed from copied saved grids in `transient-feasibility-v1-completion`; it
reproduced the first reference arrays exactly and still rejects nonfinite JSON.
The original run took 180.84 seconds before failure; completion took 20.05
seconds. Preflight 55 passed plus four serialization tests. Independent review
verified 114 pins and reconstructed 45 grids and 270 solver trajectories. The
constraint-tradeoff figure was generated and visually inspected. All outputs
are under data4 `output/benchmarks/saiz2016-stage-response/`.

Close this bounded search. Next diagnose relaxation toward the instantaneous
G relation and fraction/rank timing conflicts using saved trajectories, before
justifying any kinetic change. Rank is now a fitting constraint. Four litters
are the experimental units; parameter-grid points are not replicates. No late
outcomes were opened, no developmental GPU job launched, and no successful
unfitted experimental prediction is claimed.

## 2026-11-08 — Saved-trajectory diagnostic completed

[Assessment](../benchmarks/stage_response/TRANSIENT_DIAGNOSTIC_RESULTS.md).
No new integrations or late-outcome access. Recomputed individual-litter
constraints on nine full-fit grids. Joint-feasible counts: 0, 14, 0, 198 for
032514_R4, 041114_R5, 051514_R3, 072814_R3P respectively. All litters separately
have fraction-feasible and rank-feasible choices; their intersection is empty
for two. Even independent clocks/reception/widths cannot fit all four on the
saved grid. The 051514_R3 local minimum (1.0812) is near the acceptance limit;
032514_R4's minimum (1.5444) touches the lower reception boundary. No continuous
impossibility or independently validated local fit is claimed.

At full-fit endpoints, residual G RMS/range is 0.086–0.889 and only 4/18 profiles
are nearly inverse (rho<=-0.95), despite all being rank-qualified. Instantaneous
G replacement gives rho=-1 and changes control litter-mean fractions by up to
10.80 percentage points; this is algebraic sensitivity, not a dynamic limit.
For two litters rank agreement is lost before fractions become acceptable on
the sampled path. Another retains rank agreement but fails fractions. Hence
neither shared clocks alone nor complete G equilibration explains all cases.

Six targeted tests pass. Reproduced 270 source solver endpoint readouts;
maximum scaled residual disagreement 7.56e-11. Independent review checks nine
grids, 1,170 saved primary-solver profile samples and 20 pinned inputs. All
original arrays are preserved. Saved results, review and inspected timing
figure are under data4 `output/benchmarks/saiz2016-stage-response/transient-diagnostic-v1/`.
The diagnostic computation took 2.33 seconds. Next register a controlled
G-response-time change (0.1 to 1) with other fitted settings fixed, as a
mechanistic intervention rather than a new calibration success. No job remains
running for this test.

## 2026-11-08 — Fixed-setting slower-G intervention completed

[Protocol](../benchmarks/stage_response/G_RESPONSE_INTERVENTION.md),
[assessment](../benchmarks/stage_response/G_RESPONSE_INTERVENTION_RESULTS.md).
Changed only tau_G from 0.1 to 1 at the previous full-fit initial states, clock,
reception, observation mapping and exposure times; retained full ligand dynamics.
Cached baseline references were reused exactly; 54 new integrations supplied
three-solver slow-G trajectories. No refit or late-outcome access.

Seven of eight litter/arm correlation errors improve; the 041114_R5 control
overshoots. Every arm-fraction error and all four treatment-effect errors worsen.
Mean arm-fraction error 6.36 → 43.57 percentage points; mean effect error
12.72 → 31.79 points; mean rho error 0.2097 → 0.1574. Worst rho error nevertheless
rises 0.3569 → 0.3745. Joint normalized discrepancy 1.7845 → 8.1161; neither
branch passes. These are full-fit sensitivity errors, not previous omitted-litter
scores. The isolated change affects ordering but does not repair both observables.

All state/fraction/rank gates pass across sampled times. Maximum scaled state
discrepancy 3.21e-10. Nine targeted/source tests pass; independent review verifies
13 pins and reconstructs 1,404 solver/time samples. A reviewer-only bitwise t=0
output assertion was corrected to allow machine rounding (maximum 1.78e-15);
inputs, cached baseline arrays and all scientific tolerances remained unchanged.
Result and review are under data4 `output/benchmarks/saiz2016-stage-response/g-response-intervention-v1/`.
Run took 6.14 seconds before review. No job remains active for this test.

Close the intervention without a tau_G sweep or compensating clock refit. Next
identify independent kinetic and observation constraints before deciding a
model revision. Late-stage outcomes remain unopened; this is not biological
validation or an unfitted experimental prediction.

## 2026-11-08 — Independent kinetic/observation constraints audited

[Assessment and primary-source links](../benchmarks/stage_response/CONSTRAINT_AUDIT_RESULTS.md).
No new simulations or fits. Corrected current documentation: alpha=10 and K=0.9
are published dimensionless choices, but tau_G=tau_F=0.1 are our explicit-dynamics
assumptions, not published measured coefficients. Historical pinned protocols
remain unchanged with the correction documented in the assessment. The fitted
clock implies homogeneous half-times of 80.06h for N and 8.01h for baseline G/F;
these are not measured protein half-lives or total response times.

The prepared-only measurement audit compares original means with corrected-log
channels: rho changes by >0.05 in 24/26 endpoint and 7/9 starting embryos. All
eight endpoint litter/arm means become more negative after correction and
reproduce prior corrected targets. This is not a noise estimate or proof that
the correction is wrong; no targets or labels changed. Technical noise and
absolute concentration calibration remain unidentified. Three targeted tests
pass; independent reconstruction verifies 70 embryo correlations, eight targets,
time conversion and ten pinned inputs.

Primary-source methods review identifies live joint NANOG/GATA6 reporters in
Kim-Yip et al. (2025) as a useful next temporal data source, with native marker
sampling at 30/60min and interpolated nuclear-frame alignment at 15min.
Verified GitHub revision 4ffe2f269d264643dd4a3818dbb731c3343e6546 contains 17 MAT
files totaling 7,839,114 bytes for 15 filename identifiers, including overlapping
NG-1/NG-2 short/long versions. The README's empty-repository statement is stale.
Saved tree, loader and plotting code with verified Git blob hashes; no MAT
outcome arrays opened. No request was sent to authors.

All audit artifacts are under data4
`output/benchmarks/saiz2016-stage-response/constraint-audit-v1/`.
Next qualify native sampling, lineage links and untreated trajectory reconstruction,
then register a separate embryo-level split before any kinetic fitting or treated
response analysis. Keep species/preparation differences and missing litter metadata
explicit. Original late numerical outcomes remain unopened; no active audit job.

## 2026-11-08 — Live reporter acquisition passed; graph export blocked

[Assessment](../benchmarks/stage_response/LIVE_REPORTER_QUALIFICATION_RESULTS.md).
Acquired nine untreated NG MAT files (4.85 MB, seven identifiers) and 29 small
code/license files at pinned revision 4ffe2f2. All 38 downloads and 11 input pins
were rehashed successfully. NG-1/NG-2 short/long overlap is not yet reconstructed.
All nine containers hold opaque MATLAB MCOS graph objects; loadmat reads the
container but exposes no usable node/edge tables. The initial whosmat failure is
preserved separately. MATLAB/Octave were not found on PATH or checked standard
locations; an installation elsewhere remains possible.

Prepared a source-hash-checked MATLAB plain-array exporter, not executed, and a
Python validator with eight passing synthetic tests. Native-sample masks, real
lineage integrity and untreated trace reconstruction remain not assessable.
The author's quarter-hour grid is not native reporter sampling; final ICM
annotations are future-informed labels. No treated arrays or original late
outcomes opened, no fit, no author contact and no active job. Next obtain a
lossless graph export, then finish the registered qualification before fitting.
Artifacts are under data4 `output/benchmarks/saiz2016-stage-response/live-reporter-qualification-v1/`.

### Follow-up — MATLAB unavailable; alternative reader identified

The user confirmed MATLAB is not installed. A primary-documentation search
identified Python `mat-io` (https://github.com/foreverallama/matio), which documents
MAT v7 MCOS property-map access and table conversion. No package was installed
or executed; support for these graph objects remains untested. Next use a pinned,
isolated reader feasibility test with explicit node/edge mapping before declaring
a successful conversion. Preserve the existing blocked inspection result.

## 2026-11-08 — Isolated Python reporter extraction and consistency checks passed

[Protocol](../benchmarks/stage_response/LIVE_REPORTER_PYTHON_READER.md),
[assessment](../benchmarks/stage_response/LIVE_REPORTER_PYTHON_READER_RESULTS.md).
Used pinned mat-io 1.0.2 in a temporary venv; production packages unchanged.
All nine untreated graphs (seven identifiers) expose explicit node tables and
Ir/Jc adjacency. Raw/converted columns and NPZ round-trips agree exactly.
23 tests pass; separate SciPy graph reconstruction checks 630 final-frame paths,
38 downloads, 42 registered pin entries and 18 exported artifacts. Paths share
ancestors and overlapping recordings; 630 is not an independent sample size.

The first adapter failed because pandas Name cells held singleton arrays. Its
source/result remain pinned; v2 changes only scalar-string unwrapping. All nine
then pass unique IDs, edge-count/symmetry, temporal ancestry and gap checks.
The reviewer initially expected the author's degree-three division flags to
match two-forward-child flags. Four unique first-frame division nodes differ
(one NG-1 root, three NG-3 roots); both definitions are now reported explicitly.
No interior-timepoint discrepancy or scientific tolerance change occurred.

Finite raw N/G values lie on 30-minute (NG-2/3/4) or 60-minute (NG-1/5/6/7)
schedules and match interpolated values at those nodes. Scheduled missingness:
16 rows in NG-4, one in NG-7. Instrument acquisition logs remain unverified.
NG-6 additionally contains Sox2 fields; preserved, not used for the N/G assay.
Short/long shared raw values, coordinates and edges agree exactly. Full-record
min–max normalization shifts earlier GATA6 values by up to 0.209840 (NG-1) and
0.141989 (NG-2). This is processing sensitivity, not different biological data.

Next register a raw-observation-only, division-aligned descriptive benchmark and
embryo-level split, using fixed observation mapping without future-extrema leakage.
No kinetic fit, treated-array access, original late-outcome access or production
simulation. Artifacts: data4 `output/benchmarks/saiz2016-stage-response/live-reporter-python-reader-v1/extraction-v2/`.
No active job remains. MATLAB reference equivalence and biological calibration
are not established by this internal consistency audit.

## 2026-11-08 — Registered raw division benchmark completed on development embryos

[Protocol](../benchmarks/stage_response/RAW_DIVISION_BENCHMARK.md),
[assessment](../benchmarks/stage_response/RAW_DIVISION_BENCHMARK_RESULTS.md).
Selected longest versions; identifier-hash split stratified by sampling assigns
NG-2/4/5/7 to development and NG-1/3 to evaluation. Prior schema exposure means
the latter are not pristine blind data. NG-6 remains quarantined: paper methods
identify a dual-reporter cross, but its extra Sox2 fields are unexplained.

Primary measurement uses only raw values, mother-specific predivision median,
two daughter-hour bins and equal daughter weights. Canonical rows are unique;
no ancestral-trace replication or final-ICM filtering. Registered quality mask
covers NG-4 frames 75–125; NG-3's reserved mask is 55–70. Two-hour segment coverage
and native-sample requirements accept 201/250 divisions: 64/65 NG-2, 22/56 NG-4,
61/65 NG-5, 54/64 NG-7. Exclusions: 29 quality, four mother-window, 16 daughter-window.
All excluded events remain in ledgers. No event-window node reuse occurred.

NANOG median hour-2-minus-hour-1 response is +2.99%, +10.63%, +2.25%, +1.53% of
mother baseline across these embryos; GATA6 +0.43%, +3.84%, -0.41%, -0.67%.
Histone changes differ again. These describe fluorescence around division,
not causal division effects, protein kinetics or autonomous identity.

Thirteen synthetic tests pass. Separate reconstruction checks 22,793 canonical
node rows, all 250 event ledgers and all 201 inclusion decisions; largest metric
residual 1.11e-16. Fifteen inputs and eight output hashes verified. Clarified the
prior reader report: the author loader manually includes root divisions for
stage annotation even though its trace helper's degree-three flags omit them.

NG-1/3 and NG-6 arrays were not reopened by this test/review; only hashes checked.
No kinetics fit or simulation. Runtime 0.33 seconds; no active job. Results under
data4 `output/benchmarks/saiz2016-stage-response/raw-division-v1/`.
Next compare predivision constant-signal and linear-trend forecasting baselines
on development embryos with prespecified scores before attempting a model fit.

## 2026-11-08 — Simple predivision forecast comparison completed

[Protocol](../benchmarks/stage_response/DIVISION_FORECAST_BASELINES.md),
[assessment](../benchmarks/stage_response/DIVISION_FORECAST_BASELINES_RESULTS.md).
Compared mother-median constant continuation and unweighted predivision linear
extrapolation on the same 201 eligible development divisions. Fixed native times,
quality masks, windows and cohort; no clipping, fitting to postdivision values,
new exclusions or smoothing. Mean absolute error is scaled by mother baseline,
with equal daughter/hour weights and equal embryo weights after event averaging.

Constant wins in all four embryos for NANOG, GATA6 and companion Histone.
Combined N/G errors: 7.29% constant versus 18.26% linear; hour 1 7.16%/13.63%,
hour 2 7.43%/22.88%. Per-embryo combined scores: NG-2 4.94%/11.25%, NG-4
12.21%/29.41%, NG-5 5.90%/16.81%, NG-7 6.13%/15.55%. All predictions positive.
Ninety events have only two predivision N/G observations. This is empirical
forecast performance, not evidence of a chemical reset or measured rate constant.

Thirteen tests pass. Separate least-squares audit reproduces 1,206 channel/model
forecasts and 10,874 observation predictions; largest predicted-value discrepancy
1.99e-13 and score discrepancy 9.78e-16, within unchanged 1e-12 gates. Verified
16 pinned inputs and four forecast artifacts. Only canonical NG-2/4/5/7 arrays
opened; reserved NG-1/3 and quarantined NG-6 remain closed in this test/review.
No mechanistic fit, environment change or GPU run. Runtime 0.38 s; no active job.
Artifacts: data4 `output/benchmarks/saiz2016-stage-response/division-forecast-baselines-v1/`.

Next register a same-embryo/time matched nondividing-window control with the same
forecast scores, to distinguish general extrapolation failure from error
associated with crossing division. Retain constant continuation as the reference;
keep reserved embryos closed until later model/scoring rules are fixed.

## 2026-11-08 — Matched nondividing forecast controls completed

[Protocol](../benchmarks/stage_response/NONDIVIDING_FORECAST_CONTROL.md),
[assessment](../benchmarks/stage_response/NONDIVIDING_FORECAST_CONTROL_RESULTS.md).
Matched same-embryo/frame uninterrupted four-hour tracks using exactly the target
native pre/post schedules. No amplitude, slope or fate matching. Controls found
for 196/201 divisions: NG-2 60/64, NG-4 22/22, NG-5 60/61, NG-7 54/54. Retained
five unmatched targets. There are 4,655 pairs and 3,448 distinct control windows;
997 windows reused, maximum five times. Windows/observations remain correlated.

Matched joint constant/linear errors: targets 7.31%/18.33%, controls 4.92%/6.71%.
Excess linear penalty across division is +9.24 percentage points overall
(+5.68 first hour, +12.80 second), positive in each embryo. N/G individual excess
penalties +11.30/+7.18 points, both positive in 4/4. Histone +7.52 points, 3/4.
This associates forecast failure with division but cannot distinguish regulation,
cell-cycle physiology, reporter behavior, segmentation or optics. No causal or
population inference. Constant remains the reference for predictive comparisons.

Twenty-one tests pass. Separate reconstruction checks all candidate/match sets,
4,655 control pairs, 27,890 channel/model forecasts and 247,032 predicted values.
Maximum coefficient/prediction error 2.84e-13; score error 1.21e-15 within 1e-12.
Verified 24 pins, four ledgers, unchanged target scores and aggregate contrasts.
Only canonical development arrays opened; NG-1/3, NG-6 and original late/treated
outcomes remain closed. Runtime 9.03 seconds; no active job or GPU run.
Artifacts: data4 `output/benchmarks/saiz2016-stage-response/nondividing-forecast-control-v1/`.

Next register a minimal division-aware observation forecast and evaluate it
leave-one-development-embryo-out against constant continuation before revising
GRN kinetics. Keep reserved embryos closed until model/scoring rules are frozen.

## 2026-11-08 — Shared postdivision adjustment fails development acceptance

[Protocol](../benchmarks/stage_response/DIVISION_ADJUSTMENT_LOEO.md),
[assessment](../benchmarks/stage_response/DIVISION_ADJUSTMENT_LOEO_RESULTS.md).
Registered two relative offsets per reporter, learned by embryo-balanced weighted
median on three development embryos and predicted on the fourth. All 201 events
retained; no new quality selection, slopes, clipping, kinetic fit or normalization.
The prior development summaries informed model choice, so LOEO is development
cross-validation, not independent validation. Reporting units remain four embryos.

Joint N/G MAE changes from 7.2933% to 7.2535% of mother baseline (+0.0398-point
improvement). NG-2 worsens by 0.4357 points; NG-4 improves by 0.2710; NG-5 improves
by 0.3741; NG-7 worsens by 0.0504. NANOG error increases from 8.3182% to 8.4974%;
GATA6 decreases from 6.2683% to 6.0096%. Histone companion decreases from 9.6133%
to 9.3324%. All predictions positive. The frozen gate fails both cross-embryo
nondegradation and primary-marker nondegradation, although aggregate joint MAE
slightly improves. Mean-bias reduction does not rescue this absolute-error gate.

Twenty-six targeted tests pass (13 new, 13 baseline). Separate audit reconstructs
all 201 events, 12 reporter fits, 24 weighted-loss minimizer certificates and
10,874 point predictions. Exact agreement for offsets/predictions; maximum score
error 5.55e-17 within 1e-12. Earlier constant predictions unchanged, all hashes
verified. Numerical acceptance is distinct from failed predictive acceptance.
Only four canonical development arrays opened; NG-1/3, NG-6, late and treated
outcomes remain closed. No GRN changes or GPU runs. Runtime 0.45 seconds.
Artifacts: data4 `output/benchmarks/saiz2016-stage-response/division-adjustment-loeo-v1/`.

Keep the constant reference. Division-associated extrapolation failure alone does
not identify a useful shared correction or a gene-regulatory reset. Before a
further mechanistic forecast, specify its cell-state-to-fluorescence mapping and
freeze its comparison; no automatic holdout opening or expanded tuning follows.

## 2026-11-08 — Live observation contract verified on synthetic cases

[Contract](../benchmarks/stage_response/LIVE_OBSERVATION_CONTRACT.md),
[assessment](../benchmarks/stage_response/LIVE_OBSERVATION_CONTRACT_RESULTS.md).
Rechecked the primary experimental methods: the recorded quantity is mean
reporter fluorescence inside nuclear masks. Added an explicit conditional
background + gain × bright nuclear amount / nuclear volume operator, its
instantaneous N/G approximation, and the prewindow-relative expression. Gain
cancellation in relative observations does not determine initial activity scale;
background and reporter-response assumptions remain. Nuclear volume is distinct
from phase-field cell volume. Equal amount/volume partition preserves mean
signal, so division alone does not require intensity halving.

Registered three synthetic full-ligand GRN examples before execution, with no
experimental array access or parameter fit. Same initial N/G fluorescence with
F=0.5 versus F=4 produces opposite initial G derivatives. An activity/gain rescale
also preserves the initial signal but changes the future. Illustrative clock
0.05/hour is not a fitted biological value. These examples do not reproduce
complete prehistories or prove full-trajectory nonidentifiability.

Fifteen tests pass. Independent scalar RHS/Radau reconstruction agrees with
production RHS/DOP853 to 7.19e-12 in state and 7.11e-15 in algebra, within fixed
1e-8/1e-12 limits. Saved extraction metadata for NG-2/4/5/7 shows reporter and
centroid columns but no nuclear volume, background, absolute gain, ligand signal
or preforecast ICM node field. This does not rule out information in images or
other annotations. No raw, treated, reserved or quarantined arrays were opened.
Production code and old registered results are unchanged; no GPU job launched.
Artifacts: data4 `output/benchmarks/saiz2016-stage-response/live-observation-contract-v1/`.

Next qualify preforecast ICM eligibility from source annotations or image-derived
information available at the forecast time. The 201-event all-lineage empirical
benchmark is not automatically an ICM-specific assay. A new cohort would require
new registration and its own matched constant baseline. Full state, clock and
observation initialization must be specified before mechanistic fitting; no
terminal-label filtering, kinetic sweep or holdout opening follows automatically.

## 2026-11-08 — Preforecast ICM source audit completed; annotations needed

[Assessment](../benchmarks/stage_response/PREFORECAST_ICM_ELIGIBILITY_RESULTS.md),
[data specification](../benchmarks/stage_response/PREFORECAST_ICM_ANNOTATION_REQUEST.md).
Verified that the MATLAB trace helper assigns ICM by terminal membership, then
uses it for the ancestral trace. This supports retrospective lineage analysis,
not compartment occupancy at each forecast mother. Inspected the full pinned
repository inventory and two additional, hash-verified Python source files.
An optional frame-124 ICM route exists but is disabled by default and traces
annotations to terminal descendants. Its applicability to our development cohort
is unverified. A separate stack10t MAT is byte-identical to NGS-2, outside the
selected cohort. Annotation data files and their assignments were not loaded.
No full microscopy image stacks with searched extensions occur in this Git tree;
that does not rule out data elsewhere or on request.

Created a blank worklist for NG-2/4/5/7: 64/22/61/54 forecast mothers, 201 total.
All calls remain unknown. Zero qualified annotations is not an estimate of zero
ICM cells. Added a declaration validator requiring matching recording/node,
current-frame image evidence, no future-image use, verified identity mapping and
biological review. It does not itself classify cells or validate human blinding.
Fifteen synthetic gate tests pass; eight author source blobs, 22 input hashes,
and all 201 roster identifier/frame pairs pass reconstruction. Separate final
hash checks pass. Production code, old cohorts and scores remain unchanged.

Artifacts: data4 `output/benchmarks/saiz2016-stage-response/icm-eligibility-audit-v1/`.
No experimental arrays, phenotype/ICM data files, reserved/treated outcomes,
kinetic fits or GPU runs were used. Source code containing terminal assignments
was inspected for provenance; those assignments were not extracted or applied.
Prepared an annotation/data request specification, but did not contact anyone.
Next needs verified forecast-frame annotations or suitable images/node mapping;
do not repeat source audits or substitute terminal labels without new evidence.

## 2026-11-08 — Public availability search and ICM data-request packet

[Search assessment](../benchmarks/stage_response/ICM_PUBLIC_DATA_SEARCH.md),
[local email draft](../benchmarks/stage_response/ICM_DATA_REQUEST_EMAIL.txt).
Live GitHub metadata confirms main remains 4ffe2f269d264643dd4a3818dbb731c3343e6546;
no releases or issues returned. An independent reader searched primary article,
laboratory, repository and BlastoSPIM resources plus common data-repository search
results. No matching forecast-time ICM table or raw 3D stacks for NG-2/4/5/7 were
verified. Public article movies are projected presentation material; BlastoSPIM
has no verified crosswalk to our NG nodes. Direct BioImage Archive access failed,
so the search does not establish universal absence. The article directs data
requests to its lead contact.

Prepared a local request email to Eszter Posfai, prioritizing existing annotations
and allowing a small agreed image subset if necessary. It has not been sent and
requires the sender's name/affiliation. No external correspondence or new
annotation/fluorescence data was opened. The unresolved input is now explicit;
do not repeat source qualification without new information.

Saved portable packet: data4
`output/benchmarks/saiz2016-stage-response/icm-data-request-v1/icm-data-request.zip`.
Contains seven files, including the unchanged blank 201-mother worklist,
annotation specification, email, availability notes, current repository metadata,
README and SHA256 manifest. Verified exact source worklist hash, all 201 unique
embryo/node pairs, 64/22/61/54 counts, unknown labels, archive contents, checksums
and relative Markdown links. ZIP is 9,309 bytes; SHA256
3b3a08a91ecea0ff3f1c3f309d2d2b73e8dea455ac7df5cf007f7b4b3920968d.
No new simulation or empirical score was generated. Current-cohort mechanistic
forecasting awaits external annotations/images and subsequent provenance review.

## 2026-11-08 — Synthetic prehistory-to-forecast identifiability completed

[Protocol](../benchmarks/stage_response/SYNTHETIC_IDENTIFIABILITY.md),
[assessment](../benchmarks/stage_response/SYNTHETIC_IDENTIFIABILITY_RESULTS.md).
Used two synthetic transient states of the unchanged scalar full N/G/F circuit,
self reception, fixed kinetic coefficients and affine instantaneous optics.
Initialized at -2 hours; native aligned/offset hourly and half-hourly prehistory
schedules end at/before zero, with future samples through +2 hours. Eighteen
contexts include known/unknown optics and two richer-history known-optics controls.
Eight fixed multistarts per context, plus 32 affine state/clock proposals for
unknown optics; oracle candidates are labeled, never counted as recovered fits.
Saved and hashed all fit ledgers before computing future readouts.

Unknown optics: near-exact (max pre-residual <=1e-6 of baseline) candidates give
>1% future disagreement in 4/8 native contexts. Two-point hourly-offset spreads
are 25.94% and 34.68%; three-point hourly-aligned spreads 1.12% and 2.11%.
With an illustrative 1% observation budget, 7/8 contexts contain ambiguity;
maximum found spread 52.70%. These are pointwise pair differences normalized
by reporter baseline, not MAE, confidence intervals or measured noise. Offset
schedules differ in sample count and final observation gap as well as phase.
Known-optics searches find agreeing forecasts and dense controls recover the
synthetic parameters, but do not exhaust the 1% feasible set or prove uniqueness.
At exact equilibrium, clocks 0.005/0.05/0.5 give identical constant forecasts.

All 12 focused tests pass. One preflight assertion compared absolute equilibrium
fluorescence and was corrected before registration to the declared normalized
observation gate; registered scientific limits were unchanged. Full execution
used four CPU workers and took 47.53 s. Of 144 optimizer attempts, 116 terminate
successfully and 28 reach their fixed budget; there are no integration exceptions.
Admissibility follows residuals rather than optimizer success. Independent scalar
Radau audit checks all 18 cases/187 candidate arithmetic records and integrates
178 oracle/one-percent-compatible candidates: max state error 7.57e-10,
normalized observation error 5.70e-10, both below 1e-7. All pins/envelopes verify.
Independent interpretation review confirms that positive witnesses are decisive
within bounds while negative searches and calibrated-optics agreement are limited.

Artifacts: data4 `output/benchmarks/saiz2016-stage-response/synthetic-identifiability-v1/`.
The PNG/PDF ambiguity figure was generated and visually inspected. No empirical
arrays, reserved outcomes, production-model edits or GPU runs were used.
This adds no developmental history. The bounded test is closed; no job remains
active from it. Next initialization question: whether shared embryo-level optical
coefficients across multiple cells reduce ambiguity. Preserve compatible ensembles;
do not elevate the isolated-trace result to failure of joint inference or insist
that external optical measurements are the only possible resolution. The separate
forecast-time ICM annotation input is still needed for empirical model testing.

## 2026-11-08 — Shared-calibration synthetic comparison completed

[Protocol](../benchmarks/stage_response/SHARED_OPTICS_IDENTIFIABILITY.md),
[assessment](../benchmarks/stage_response/SHARED_OPTICS_IDENTIFIABILITY_RESULTS.md).
Ran sixteen synthetic contexts: four/eight cells, diverse/identical trajectories,
two/three hourly observations and shared/cell-specific optical coefficients.
Both optical models retain the same unknown common clock and cell-specific
initial N/G/F. Full ligand self-reception is unchanged; pooling adds information,
not intercellular signaling. Optical bounds are fixed across models and counts.
All shared candidates are embedded in the unshared set; all fitting is frozen
before forecasting. Local oracle-direction probes supplement fixed multistarts
so the one-percent compatible sets are not sampled only at zero-residual minima.

With two prepoints and shared calibration, the first four diverse cells' found
near-exact forecast width drops from 14.99% to 0.01056% when four different
trajectories are added. Whole-eight-cell width is 0.01253% shared versus 41.85%
unshared. Repeated identical trajectories retain four local null directions in
the sparse schedule (ranks 13/17 and 25/29), with roughly 6% near-exact forecast
separation. Three-point repeated controls retain two null directions. These are
bounded-search widths, not biological rates or certified uncertainty intervals.
All eight shared conditions still admit >1% forecast separation within the
illustrative 1% pre-residual budget. This threshold is distinct from empirical
mean absolute prediction error; equal widths or slight countwise increases
reflect incomplete search and cannot establish equal feasible regions or loss
of information from extra observations.

All twelve tests pass. Full execution takes 24.24 s on four CPU workers;
84/96 optimizer attempts terminate successfully, twelve reach their fixed budget,
no integration exceptions. All 544 candidates are audited independently with
scalar-cell Radau, requiring 1,956 distinct cell paths and verifying 184 exact
shared/unshared candidate mappings. Max state error 1.19e-10 and normalized
fluorescence error 1.61e-10 pass 1e-7 limits; arithmetic error 4.34e-19. All source,
fit-freeze and output hashes pass. Independent design/interpretation review
checks first-four-cell comparisons, local-rank limits and finite-search claims.
PNG/PDF figure generated and visually inspected.

Artifacts: data4 `output/benchmarks/saiz2016-stage-response/shared-optics-identifiability-v1/`.
No experimental arrays, new developmental histories, production changes or GPU
runs were used. No job remains active from this task. Close the bounded synthetic
initialization panel: shared embryo/reporter optics are a conditional inference
assumption, compatible state/clock ensembles remain necessary. Empirical tests
still need qualified ICM eligibility and calibration/error inputs. While those
are unavailable, next ready computation is the experimental mechanics/contact
scorecard with a practical stopping rule; do not launch another automatic
random-start, calibration or kinetics sweep.

## 2026-11-08 — Mechanics/contact scorecard and transport consequences completed

The [scorecard](mechanics_contact_scorecard.md) separates the accepted symmetric
doublet calibration from failed contact accuracy and moving-material qualification.
Retained the 14-human-embryo tension-ratio estimate and its bootstrap interval;
the angle comparison shares force-balance inputs and is not independent validation.
No experimental length, time or permeability scale is newly assigned.

Reanalysed sixteen existing contact fixtures with three estimators (48 systems),
without new mechanics trajectories, fits or developmental histories. At radius
0.2 and spacing 0.0105, overlap area shortens touching exchange half-time by
25.08%; at a positive gap of one interface width it causes 45.04% false contrast
loss over the true touching half-time. The rim estimator fixes touching area but
still leaks across narrow gaps; the dominance estimator underestimates touching
area. None passes the joint physical panel. Conservative algebra passes all 192
matrix comparisons and 144 exact zero-flux reference checks. An independent
Radau audit reproduces all 48 systems and 12 root-solved touching half-times,
with maximum half-time-ratio error 4.20e-14 and contrast-loss error 1.38e-14.

Existing 5% area and 1%-of-own-touch gap limits imply touching half-time ratios
0.952381–1.052632 and false contrast loss at most 0.725162% if both gates pass.
These are engineering consequences, not biological error bars. Review identified
that the old prose says "below 1%" while the implementation accepts equality;
the final reanalysis preserves the operational inclusive comparison. No current
fixture is on that boundary and no classification or numerical consequence changes.
The first draft is retained in data4 `output/benchmarks/mechanics-contact-scorecard-v1/`;
the final report, independent audit, source snapshot and visually inspected PNG/PDF
figure are in `output/benchmarks/mechanics-contact-scorecard-v2/`.

Close the local-defect correction sequence. Preserve the parent moving-junction
clock, stationarity and local-suppression failures despite local recovery. Next
register one bounded contact-reconstruction benchmark with hidden ground truth,
rotations/subvoxel offsets and explicit unresolved outcomes/coverage requirements.
Do not equate unresolved with biological zero flux or accept all-unresolved output.
No production mechanics/chemistry changes, GPU launch or developmental promotion.

## 2026-11-08 — Conditional contact reconstruction completed

[Prospective protocol](contact_reconstruction.md),
[configuration](contact_reconstruction_config.json),
[assessment](contact_reconstruction_assessment.md). Registered a single seven-
parameter product-logistic cylinder fit before scoring: fields, sampled axes
and epsilon only; true radius, gap, orientation, shift and reference faces are
withheld. Fixed disjoint training/held-out samples, full-support residual and
conditioning gates, one optimizer start, explicit UNRESOLVED with null area/g/P.
The exchange helper rejects unresolved measurements even at permeability zero.

All 128 core fixtures resolve correctly: 32 touching, 96 gaps including 32
quarter-width gaps. Maximum touching-area relative error is 7.996e-9; inferred
gap area is exactly zero. All sixteen curved-profile controls return UNRESOLVED
through the fixed residual gates. Sixteen mesh/sampling pairs, four pose groups
and 128 independently supplied polygon references pass. These are noiseless
measurement fixtures, not developmental histories or independent embryos.

The first run completed in 16.38 seconds but failed aggregate completeness:
JSON key sorting reordered fixture names before regeneration. Preserved its
protocol, failed report and original runner. Corrected only four ordering loops,
added a round-trip/reordering regression test, and registered a new receipt.
The same 144 geometries complete in 16.37 seconds on four CPU workers. All
eighteen focused tests pass; no candidate, scientific threshold or fit-policy
change. An independent 41.86-second CPU audit verifies eight source pins, 144
field hashes, 432 sample hashes and all residual/area/status/coverage summaries;
maximum metric error is 1.11e-16. All 144 geometry-matched v1/v2 fits, inputs and
truths agree. Four central-difference Jacobian checks and a separate transverse-
vector arithmetic diagnostic pass without changing scientific tolerances.

Artifacts: data4 `output/benchmarks/contact-reconstruction-v1/` (preserved original)
and `output/benchmarks/contact-reconstruction-v2/` (final report, independent audit,
tests and exact source snapshots). Dense fields are regenerated from pinned
recipes rather than stored repeatedly. No active task remains from this panel.

Interpretation: known-profile overlap leakage is avoidable with an assumed
measurement model. This is inverse-generator verification, not validation of
that profile on closed/evolving cells, noisy data or curved contacts. The curved
controls are rejected, not reconstructed. The next decision is the representation
of general curved contacts (explicit topology or independently validated local
reconstruction), not another global fit/threshold sweep. Production mechanics,
transport and full ligand dynamics are unchanged; developmental promotion stays
blocked on general contact accuracy and the existing moving-material failures.

## 2026-11-08 — Curved shared-interface representation qualified as a reference

[Protocol](contact_geometry.md), [configuration](contact_geometry_config.json),
[assessment](contact_geometry_assessment.md). Defined an explicit paired-mesh
contract for shared membranes, registered translated medium layers and unknown
relationships. Material topology is supplied, not discovered or externally
authenticated. Generic triangle-area measurement checks manifold/orientation/
ownership consistency, supports holes, and preserves null area/g/P when unknown.
It is not a phase-field decoder or a closed-cell mechanical model.

The fixed 195-case CPU panel completes in 8.17 seconds with four workers:
45 shared contacts, 135 registered medium layers and fifteen unknown controls.
All pass. Five surface families, three meshes and three poses give maximum area
error 0.234411%, finest maximum 0.014646%, and fifteen decreasing-error sequences.
Pose spread is at most 2.855e-16. All 47 focused tests pass, covering malformed
topology, unknown exchange at P=0, holes, ownership, invariance and reporting.
Projected footprint area would lengthen exchange half-time by 8.52–19.09% for
the chosen curved fixtures; these are manufactured effects, not embryo rates.

An independent 5.83-second audit checks four source pins, 780 mesh hashes,
Kahan–Heron areas and adaptive quadrature without candidate measurement imports.
All 180 Radau paths pass original 1e-12 limits: maximum concentration difference
1.53e-14 and relative amount error 1.62e-15. Receipt binds protocol, exact review
and auditor source. A compact bump demonstration preserves sampled arrays
exactly while changing the unsampled medium; it proves only unrestricted
continuum-embedding ambiguity without a profile/gradient/energy bound, not
different discrete states or hidden films in actual simulations.

Artifacts: data4 `output/benchmarks/curved-contact-geometry-v1/`, including source
snapshots, tests, independent audit and visually inspected explanatory PNG/PDF.
No dense mesh duplicates, production changes, GPU runs, new histories or
developmental promotion. Close this area-only reference panel. Next resolve the
mechanical material-adjacency rule in a minimal contact-creation/removal case;
do not automatically enlarge the inverse fit or the geometry sweep. Existing
moving-material failures and the physical transport interpretation remain open.

## 2026-11-08 — Reduced mechanically timed contact events verified

[Prospective protocol](contact_dynamics.md),
[configuration](contact_dynamics_config.json), [assessment](contact_dynamics_assessment.md).
Implemented one-coordinate dry, nonadhesive compliance x'=mu*(F-k*x_positive),
with an imposed area proxy pi*R_eff*x_positive. Forces/parameters are inputs;
contact onset/loss times and new episode IDs follow the state. RK4 contact flow
and exact gap motion split at numerical roots and force changes. Accumulated
area drives conservative passive exchange. Dense reporting does not alter
mechanical steps. No production phase-field or regulatory chemistry changes.

The 21-path/seven-protocol/three-step panel and three uncertain intervals finish
in 1.28 seconds on four CPU workers; every frozen gate passes. Compression,
release, recontact, insufficient push, initially contacting, zero-force and
zero-permeability controls give 30 event markers and eighteen positive-area
episodes across numerical realizations, not new developmental histories.
Zero-duration boundary grazes carry no positive-area episode or flux. Unknown
intervals retain null area/g and reject exchange even at P=0.

Maximum normalized state/event errors are 1.511e-6/2.107e-6, relative exposure
error 4.924e-6, concentration error 2.094e-8, and relative amount error 1.489e-16.
All seven refinement groups pass. Zero-force release retains positive approach
2.17559e-10, without an invented finite cutoff; zero-exchange controls are exact.
The nominal cycle retains 89.34284% passive contrast, which is not a cell-identity
result. All 62 focused tests pass after source freezing.

Independent Radau integrates approach, cumulative area and compartment amounts
for seven force programs, auditing all 21 paths and three unknown controls.
All pass in 1.56 seconds; independent/analytic discrepancies are at most
2.25e-12 in their registered normalized/relative quantities. Final receipt binds
four source pins and exact protocol/review/auditor hashes. Only the uniquely named
final independent-audit artifacts are archived after verification.

Artifacts: data4 `output/benchmarks/mechanical-contact-events-v1/`, including
source snapshots, tests, independent audit and visually inspected PNG/PDF.
No active task remains from this panel. Close numerical event qualification;
next calibrate the physical contact/medium closure and an excluded-from-fit
loading/unloading prediction. Dry apposition, compliance and area remain imposed;
at zero force the proxy cannot sustain finite equilibrium area. Fluid drainage,
adhesion, molecular junctions, closed-cell deformation and topology from the
production fields remain unresolved. Existing moving-material failures stand;
no GPU launch, new history, identity/shape claim or developmental promotion.

## 2026-11-08 — Physical contact inputs and raw rupture scaling assessed

[Method and input contract](contact_physics.md),
[assessment](contact_physics_assessment.md),
[pinned configuration](../benchmarks/contact_physics_config.json).
Audited all seven Firmin publisher source workbooks, adding four previously
uninspected intervention/phenotype/recovery files. Reproduced fourteen human
embryos/44 sessions and alpha 0.3388778397904557. The normalized effective
interfacial preference is 0.66112216, bootstrap95% 0.54207936–0.74342001.
The median embryo-level dimensional contrast is 2.03388358 nN/micrometre.
This net cortical/adhesive contrast does not identify molecular adhesion,
mobility, rupture strength or wet-film behavior. Absolute tensions exist in
the source; the prototype remains fitted only through their ratio.

Recovery raw rows reconcile with cached means/counts for six ML7 and six EDTA
embryos. Equal-embryo mean angles control/drug/three-hour recovery are
132.497/106.037/142.960 and 141.309/86.854/143.962 degrees, respectively.
Every embryo increases angle after washout. These are serial distributions,
not pressure-unloading or relaxation trajectories, and their main-Fig2
counterparts share embryos but cannot be joined by individual contact.
Recovery outcomes were inspected; no pristine prospective split is claimed.

Retrieved the S-BIAD1057 public index and only two small analysis workbooks for
de Plater/Firmin/Maître mouse doublets; no bulk microscopy download. F2 has
88 unique destructive endpoints and 85 separation durations. Contact length is
diameter, verified by all perimeter/area/force-per-radius identities. Searching
anywhere for DPA tags yields fourteen source groups versus thirteen experiments
reported. Parent embryos/group mapping and pressure brackets are unavailable.
Raw two-hour counts 9/7/19/25/16/12 differ from cached87-total counts and the
caption. In the 8–10h cached outcome means, row77 is omitted although cached
age includes it. Preserve all88 raw records and do not invent an exclusion.

One bounded 0.21-second CPU comparison fits one coefficient/no intercept for
constant, radius and area relations, equal training-group weights and omitted
source-group evaluation. Mean group MAE is 21.566211/15.429533/18.628702 nN;
sqrt(mean group MSE) is 27.866665/19.612091/22.543184 nN. Radius improves MAE
28.455% over constant and beats area in9/14 groups. Full-data radius coefficient
5.01276553 nN/micrometre is descriptive protocol-specific force per radius,
not surface tension or the human effective interfacial preference.

Independent raw-XML/scalar-loop audit verifies all nine source hashes,
42 fold-model comparisons and264 held-group predictions. Maximum discrepancies:
coefficient2.78e-17, MAE1.42e-14 nN, MSE6.82e-13 nN², prediction4.26e-14 nN;
human static8.88e-16 and recovery5.68e-14 degrees. An initial audit summarized
mean(group RMSE); final output explicitly uses the registered sqrt(mean group
MSE), retaining both named aggregates in its receipt. Archived-input replay
has exactly identical scientific outputs. No production solver imports/edits.

Artifacts: data4 `output/benchmarks/contact-physics-inputs-v1/`, with exact
source/config snapshots, unchanged input workbooks, source-index provenance and
independent audit. Close this retrospective diagnostic. Obtain bracket and
sample-provenance inputs, then freeze a separate loading/separation prediction
before fitting a dynamic law. No new simulation or GPU job is launched;
physical medium closure and prior moving-material/contact failures remain open.

## 2026-11-09 — Contact-force input recovery completed; missing records specified

[Updated assessment](contact_physics_assessment.md),
[bounded recovery method](contact_physics.md#bounded-recovery-of-the-missing-measurement-inputs),
[local measurement-request draft](contact_physics_data_request.md).
Refreshed S-BIAD1057 study/file metadata; live and archived file inventories agree.
Compared all88 F2 IDs with the88 deposited TIFF names. Independently verified
52 literal matches plus one trailing-whitespace correction:53 total, of which
four have empty movies and49 have conservatively matched nonempty movies.
Thirty-five mappings remain unresolved;34 naming repairs are retained only as
hypotheses. Parent embryo and experimental-batch relationships remain unknown.

An initial redirect-host fetch was stopped and replaced with the observed direct
host. The final four-worker bounded pass makes88 requests, zero errors,
receiving5,505,024 bytes:84 nonempty64-KiB prefixes and four confirmed empty
DPA17 objects. Thirteen DPA tags have nonempty movies, fourteen occur in the
table; this does not reconcile the reported experimental units or authorize
excluding DPA17 force records. No full nonempty movie is downloaded.

First-directory/ImageJ descriptions,Info,labels and resolution tags decode for
83 objects. One native TIFF places its firstIFD at5,606,408 and is unresolved
within the prefix. An explicitly separate4,096-byte IFD +4,628-byte XML read
then recovers its49 first-page metadata fields. All84 nonempty first-page
descriptions are now examined, without a pressure-keyword hit. Scope excludes
image annotations, later frames, other private tags and unshared laboratory logs.
No sample-linked force bracket or probing-pipette radius is reconstructed.

Independent tifffile/receipt audit verifies all88 lengths,HTTP ranges,partial
hashes,index joins and83 ImageJ decodes. Among78 with retained native/current
scales,six agree,61 differ by1.5882354 and11 by1.1127452. These are export-history
ambiguities,not proved scale errors. Acquisition dates occur in78 files over13
dates; they are not verified independent embryos. The native XML adds its own
0.162um pixel calibration,without a pipette-size ROI or pressure record.

Recovered the supplementary Movie2 pressure sequence230/280/330/380/430Pa,
holding400Pa,pull60um/s,frames0.1s. Lastfailed/successful bracket380–430Pa is
known for that example; table ID and Rp remain null,so its force bracket remains
unknown. Do not invert a published force to manufacture these inputs. The
described examples use the same loading speed; Fig4WT reusesF2,so no distinct
mechanical-protocol holdout is established.

The first offline analysis accidentally filtered an uppercase .TIF out of its
inventory summary. Corrected suffix handling before release; preserved that
draft and reran from unchanged receipts. Final88-path counts and53/35 matching
agree with an independent literal-XLSX/filename audit. The preceding force
diagnostic and all its88 raw records are unchanged.

Artifacts: data4 `output/benchmarks/contact-physics-provenance-v1/`, including
prefixes/range receipts, source pins, independent checks, the unmapped caption
record, and88-record missing-measurement template. The data request is a local
draft only; no external message is sent. Close this source-recovery task. Obtain
the original pressure/radius/crosswalk records or a genuinely new source before
fitting a dynamic law. No GPU job,new developmental history or model change.

## 2026-11-09 — free curved four-cell recovery fails on mesh crowding

Froze and executed the six registered mesh/timestep paths in data4
`output/benchmarks/free-four-cell-mechanics-qualification-v1/`. All 98 core
and orchestration checks passed before production. Column journals and fresh,
bounded workers avoid the earlier memory problem; actual peak worker RSS is
197.97 MiB. Every path stops early on the original 0.05 triangle-quality
guard, at times 4.27, 1.10 and 0.53 on successively finer meshes. No recovery
path is complete or qualified, and there is no automatic retry.

Independent inspection of all 58 saved/actual endpoint frames finds conserved
volumes, decreasing energy and no sampled intersections. The moving outer
triple junction crowds its almost stationary neighboring mesh point; their
edge shrinks to about 5% of its starting length. Halved timesteps reach the
same barrier. Independent journal/clock/topology checks find no storage or
two-cell-constraint bookkeeping error. Original evidence is unchanged.

Static junction-aware arclength redistribution plus four-volume retraction
restores quality on the failed endpoints, with measured small energy/area
changes. This candidate has not been used in a physical trajectory. Next:
qualify its representation-error accounting, geometry and surface comparison
before repeating free recovery. The consolidated method and evidence links
are in `docs/mechanics_integration.md`; the archived failure assessment is
`analysis/failure_assessment_2026-11-09/receipt.json`. One engineered
preparation, zero new developmental histories or experimental predictions.

## 2026-11-09 — qualify mesh maintenance during free four-cell recovery

Implemented zero-time triple-line arclength redistribution with unchanged
physical forces, four-volume correction and explicit representation-error
budgets. The first six-path follow-up applied two maps per path, then failed
to improve triangles joining interface-interior samples to the moving rim.
Independent audits pass all 12 accepted map triplets and 126 saved/actual
endpoint frames; that panel remains incomplete and unqualified.

Extended maintenance to shared-interface interiors using simultaneous
neighbor-centroid relocation projected onto old incident triangles. Boundary
samples and free-patch interiors are excluded from this added stage. All
thresholds remain unchanged. Core tests: 112 passed. Independent geometry
tests: 25 passed; all six new static donor maps pass reconstruction, geometry,
volume, energy and intersection checks. The original triple-only outputs
remain bitwise identical on their six static fixtures.

The first moving extension was interrupted by an advisory progress-file read
race. Preserved its four attempted and two unstarted paths. Patched only that
reader/callback; targeted, coordinator and resource/interruption checks pass.
Relaunched all six paths from fresh prepared initial arrays in data4
`output/benchmarks/free-four-cell-interface-mesh-execution-followup-v1/`.
Physical sources, mapper, scientific configuration and gates are unchanged
from the interrupted extension. All six paths finish time 180 with 721 saved
surfaces each; peak simulation-worker RSS is 256.79 MiB. A NumPy-Boolean JSON
serialization error stops the panel summary writer after all six workers have
returned. A separately saved reporting-only normalization reproduces the
frozen summary without changing values or gates. Original failure statuses
are preserved. The frozen independent audit is launched separately and
finishes all six case audits, three temporal comparisons and the mesh comparison.

All 44 accepted map triplets pass independent geometry, reconstruction,
volume, surface-distance and energy/area/work budgets. Maximum volume error
is below 2e-13; whole physical-work defects are at most 0.712%. General
qualification remains false: every mesh fails the raw rim-force check;
medium/fine meshes fail full-speed settling and actual clock separation;
one fitted-angle mesh trend fails. Actual base/refined mean-step ratios are
1.7011, 1.1660 and 0.9581. Close paired surfaces do not qualify an unrefined
clock comparison.

The floating embedding audit reports 27 pairs across 23 frames. Exact rational
rechecking of the complete reported list finds legal shared-vertex contact
only for all 27, without nonlocal penetration. Original embedding flags remain
recorded; this is not an exact audit of all unflagged pairs or between snapshots.
Endpoint force/velocity and projected-Hessian diagnostics suggest testing
smaller prospective caps to restore genuine temporal separation. They do not
waive any original gate or guarantee stability throughout a trajectory.

Final receipt:
`output/benchmarks/free-four-cell-interface-mesh-execution-followup-v1/analysis/final_assessment_2026-11-09/receipt.json`.
The derivative joined assessment resides under `analysis/reporting_repair_2026-11-09/`;
the original failed coordinator is not overwritten. A reproducible diagnostic
figure is saved in `docs/figures/free_four_cell_mesh_recovery_20261109.png`.
One reused engineered preparation, zero developmental histories, and no
promotion of the failed earlier panels. No simulation or audit remains active.

## 2026-11-09 — short actual-clock separation pilot

Registered twelve standalone geometry probes before a new full recovery run:
three meshes, two smaller numerical clocks, and two fixed starting states per
mesh. Prepared-state windows last 3 time units; copied refined-donor time-170
windows last 2. Original targets, material parameters, topology, physical
forces and mesh-map formulas/limits are unchanged. Local clocks and cumulative
bookkeeping reset explicitly; these are not resumed parent checkpoints.

All six baseline geometries pass 48 static checks. Preflight passes 30
driver-guard tests, 20 independent-audit tests and a bitwise two-step stream
regression from prepared and mature states. Frozen pilot:
`output/benchmarks/free-four-cell-clock-separation-pilot-v1/`.

All 12 probes and 18 independent case/pair audits finish. The six actual
base/refined mean-step ratios are 2.0000/1.9722/1.9903 for prepared starts and
2.0000/1.9688/1.9950 for mature starts. Every pair exceeds the 1.5 requirement.
All 22 maps pass independent audits; maximum paired patch-surface
RMS/reference length is 6.486e-5. Volume error is below 1.76e-13 and physical
work-budget defect below 0.649%. All 132 saved observations have zero floating
BVH flags. Peak simulation/audit-worker RSS is 198.88/88.79 MiB.

`analysis/joint_assessment.json` records pilot pass with full mechanics
qualification false. No earlier failed gate is reclassified. Next: complete
time-180 refinement with these clocks, retaining the force, settling, spatial
and representation requirements. One engineered preparation, zero new
developmental histories. No simulation or audit remains active.
Postcompletion verification checks 275 evidence files; its final receipt is
`analysis/final_assessment_2026-11-09/receipt.json` in the frozen pilot root.

## 2026-11-09 — launch full time-180 clock refinement

The short pilot qualifies trying smaller caps over the original complete
recovery horizon. Registered six fresh time-zero paths at mesh-specific
base/refined caps 0.032/0.016, 0.008/0.004 and 0.005/0.0025. Preserved all
original physical parameters, forces, targets, connectivity, map formulas,
late window, numerical ceilings and scientific gates. The old configuration
and every inherited source remain unchanged; a separate clock amendment
declares the active six cases.

Driver/coordinator/audit guards pass 29/19/22 checks respectively; 24 static
baseline checks pass before launch. Four isolated simulation workers run first,
followed automatically by two isolated independent audit workers. Memory
limits and interruption/prefix preservation remain in force. No retries or
post-result threshold/horizon changes are scheduled.

Launched at 2026-11-09 21:33 UTC under
`output/benchmarks/free-four-cell-full-clock-refinement-v1/` on data4.
Results and qualification remain pending. This is one reused engineered
preparation, six numerical paths and zero new developmental histories.

## 2026-11-09 — completed full clock-refinement review

All six time-180 trajectories and nine independent audit tasks finish. Each
path has 721 observations; the panel takes 21.42 minutes including 15.56
minutes of audit. Peak simulation/audit-worker RSS is 287.67/120.69 MiB.
The coordinator and joined assessment are complete with qualification false.

Actual base/refined mean-step ratios are 2.0000/1.9688/1.9870. All paired
surface comparisons and all 44 map triplets pass. Independent full temporal
checks pass for meshes 6 and 9 but fail for mesh 12: the finest refined path's
accepted intervals exceed 180 by 1.28e-10, above the unchanged 1e-10 gate.
An exact rational ledger accounts for the excess through native-addition
rounding, with no missing steps or endpoint snaps. Merely replacing the
reduction with `math.fsum` would not repair the interval sum.

Raw facet rim-force limits still fail for all six paths. The finer meshes
still exceed the late full-speed limit, and the fitted-angle spatial trend
still fails. Volume, work, late energy span, manifold and mesh quality pass.
Refined endpoint area/energy/radius errors differ from the parent by at most
2.05e-7, so another timestep reduction alone is unlikely to resolve the
remaining mechanics failures.

The floating embedding audit reports 35 pairs across 26 frames. Exact saved-pair
predicates classify all 35 as legal shared-vertex contacts, with no nonlocal
penetration among them. This does not audit every unflagged pair or motion
between observations. All original embedding, clock and mechanics failures
remain preserved; no thresholds or outcomes are overridden.

Saved-only independent review verifies 283 evidence files, including all 154
source pins and six input pins. Final receipt and reproducible diagnostics:
`output/benchmarks/free-four-cell-full-clock-refinement-v1/analysis/final_assessment_2026-11-09/receipt.json`
on data4. No solver steps or production source changes were made in this
review. Next priority is to qualify clock accounting and collision predicates,
then diagnose spatial force/settling errors before another full recovery run.
One reused engineered fixed-topology preparation, zero developmental histories.
No simulation or audit remains active; general 3D mechanics is unqualified.

## 2026-11-09 — clock and exact-collision components pass

Registered `docs/vertex_numerics_qualification_protocol.json` before new
mechanical probes. Added exact physical-time bookkeeping and exact nonlocal
triangle predicates in separate reusable modules. Existing physical sources,
older archives, force formulas, thresholds and full-panel failed gates are
unchanged. The component scope contains one reused four-cell preparation,
twelve numerical probe paths and zero developmental histories.

Clock tests preserve actual accepted intervals, carry exact residuals through
observations, reject nonadvancing/invalid trials and verify clock-only resume.
The long 75,601-step schedule reduces old duration error 2.409e-10 to 2.435e-21;
a separate independent 90,001-step schedule passes. Exact collision tests
cover all 35 old flags, genuine tiny crossings and overlaps, positive gaps and
invalid geometry. A different exact oracle agrees on analytic/permuted cases
and exhaustive packs containing 76 true nonlocal pairs; no BVH misses occur.

All twelve native/accumulated-clock short paths complete in 24.63 seconds at
215.92 MiB peak RSS. Their first actual physical calls match bit for bit.
Maximum paired displacement is 6.605e-15 L and relative E/area/volume
differences stay below 2.34e-15. All six accumulated final exact clock sums
match the duration. Finer native probes contain ten/six tiny boundary-tail
steps absent with exact accumulation; their total durations are only
5.33e-14/3.20e-14 and every difference is retained.

Independent saved-array review passes every time row, matched observation,
source/raw/journal hash and all 22 original map/work/representation audits.
Exact scans find no nonlocal intersections in 66 candidate observations and
66 native/candidate map states. Audit runtime is 32.51 seconds at 110.21 MiB.
The scoped unit/regression checks pass 174 tests. Future-workflow execution
and no-overwrite guards were added afterward and tested separately; the
pilot's frozen executable and its explicitly launched path remain preserved.

Root on data4: `output/benchmarks/vertex-clock-collision-qualification-v1/`.
`joint_assessment.json` and
`analysis/final_assessment_2026-11-09/receipt.json` hold the completed scoped
result; the earlier physical-stage status remains immutable hashed evidence.
No new full time-180 run is launched. Clock/collision components pass, while
general mechanics remains unqualified. Next is saved-data diagnosis of
spatial rim-force and finer-mesh settling errors. No simulation remains active.

## 2026-11-09 — three bounded review actions completed

**Export dependency repair.** The CPU checkpoint exporter now uses a
standard-library-only registry of two complete historical producer signatures,
instead of importing retired GPU study adapters. All nested provenance and
existing state/amount/correction validations remain. Thirty-six scoped tests
pass. The original exporter first reproduced four frozen 32/64-cell h1203
snapshots; an isolated HEAD-package-plus-intended-files export then matches all
four exactly, including signed zero. No compiler, CUDA initialization, loaded
kernel or scientific integration is needed by the repaired export. This is a
tested source change; the old HEAD/remote is not asserted to contain the new
helper. [Scope](regulatory_export_portability.md).

**Contact-area diagnostic.** Nine saved force states across three meshes and
129 saved area states were evaluated, with one mesh map separated. At time
180, tangential motion contributes 99.496–99.984% of weighted squared speed,
but almost none of the six cell–cell area rates. Maximum physical contact
changes over time 170–180 are 0.005390%, 0.003669% and 0.004163%. The finest
map contributes at most 0.0000264%. Medium/fine areas still differ by 1.606%.
Twelve tests and an independent source/pin/arithmetic audit pass. The first
review helper's pressure-free work guard is retained; its corrected check
uses the full pressure-work identity without changing production gates.

This is one engineered preparation, not nine histories. There are no new
trajectories or physical steps. The analysis concerns shared cell–cell
conductances at fixed permeability, not medium exchange or chemical outcomes.
Original force, finer-mesh settling and angle-trend failures remain. Decision:
park another full free-four-cell panel, keep general mechanics unqualified,
and use the qualified confined model for later bounded chemistry questions.
[Assessment and figure](contact_area_rate_assessment.md).

**Observation scorecard.** One calibration-only analysis and twenty static
tests complete. The primary observable is the full EPI/PRE/DP/DN fraction
vector, with embryos averaged within each of four experimental litters and
litters equally weighted. Starting/control/treated double-positive means are
65.44%/8.95%/4.67%. Endpoint treated-minus-control DP changes are +0.23,
−26.05, +3.19 and +5.52 percentage points across litters: no universal decrease
is supported. Starting and endpoint embryos use different classification
scales, so those means are not same-cell transition rates. One duplicate-row
sensitivity changes any class fraction by at most 0.2033 percentage points.

Within-class ranks remain descriptive because the classes use the same marker
channels. A toy perturbation is not estimated observation noise. No current
versus published-comparator prediction is scored: the unit/measurement map,
starting initialization and observation uncertainty must first be justified.
Old rank/transient failures remain. Early calibration reuse is not independent
validation; late Saiz and reserved NG-1/3 outcomes stay closed. No fit, root
search or model dynamics was added. [Scorecard](coexpression_observation.md).

All three worksets are copied without overwrites to data4 under
`output/benchmarks/regulatory-export-portability-v1/`,
`output/benchmarks/contact-area-rate-diagnostic-v1/` and
`output/benchmarks/coexpression-observation-v1/`. Archive verification checks
42 payload files (1.69 MiB total), including source/receipt hashes and the
compact candidate-source bundle. Original checkpoints are referenced by hash,
not duplicated. The [archive index](review_actions_20261109.json) records the
three manifest hashes. Total scoped tests: 68 passed. README chronology was
shortened and the current-state page now leads with claims, limits and the next
decision. No new GPU or simulation jobs were launched.

## 2026-11-09 — exact four-class attainability and label reconstruction

Completed one pre-registered, calibration-only structural audit before any
current-versus-comparator clock fit. The current circuit's synthetic
three-point stationary-locus illustration and the comparator's three saved
verified roots have identical attainable class-count vectors across all sixteen
cut regions each. Either DP or DN can occur, but not both simultaneously with
common noiseless rectangular cuts. This does not compare population frequencies,
basins, finite-time dynamics or all possible comparator states.

Exact four-class rectangular reconstruction passes all nine starting embryos
and 24/26 cultured endpoint embryos. It passes 4/4 starting litter groups but
only 4/8 endpoint litter/arm groups; the pooled starting group passes and the
pooled endpoint group fails. Two starting and three endpoint embryos contain
both author DP and DN labels. Those counts do not reject either biological
mechanism: stationarity, activity-to-marker units and observation uncertainty
remain unidentified, and author labels come from a joint-marker classifier.
This does not reverse the earlier binary EPI-label reconstruction result.

No cuts or approximate classifier were fitted. Removing the one exact duplicate
changes no feasible interval, support or contradiction decision. A manufactured
mapping witness preserves all observed quadrants while changing the marker
interpretation of one unchanged latent point; it is not calibrated uncertainty.

Twenty core tests and five wrapper tests pass. A standard-library independent
audit reproduces all 49 primary and 49 deduplicated groups, exact witness rows,
root coordinate conversion and all sixteen cut regions per set, and verifies
eighteen source/input/completion hashes. The registered calculation takes
0.054 seconds after registration/input hashing. Four reused experimental
litters are the replication units. There are zero new trajectories, roots,
fits, developmental histories or GPU jobs; late Saiz and reserved NG data stay
closed. All older failure gates remain unchanged.

Decision: close this audit and preserve `blocked_measurement_map`. Do not launch
a clock/cut/noise rescue search. A circuit comparison needs a justified joint
observation law, activity units, separate starting initialization and independently
constrained observation uncertainty. [Assessment](four_class_attainability_assessment.md),
[pre-outcome method](four_class_attainability.md).

Root on data4: `output/benchmarks/four-class-attainability-v1/`.
Final archive receipt: `analysis/final_assessment_2026-11-09/receipt.json`.
All fourteen archived payload files are hash-verified (234,522 bytes); original
registered results and sources are unchanged. No simulation job was launched.

## 2026-11-09 — manuscript refocused on signaling symmetry breaking

Rewrote the canonical manuscript around initiation versus maintenance on
mechanically remodeling chemical networks. The evidence chain now comprises
fresh GM histories 1101–1103, the separate mature-reset conductance intervention
in histories 7–9, transport-law sensitivity and finite kinetic/coupling limits.
Mechanics generates the communication network; identity, inheritance, regulatory
assays and shape outcomes are excluded from the paper's Results. Biological
and numerical limits remain explicit.

The revised draft has 5,083 source words, four unchanged accepted figures,
three numerical tables and fourteen cited references. Fifty-seven editorial
checks verify tables, scope, citations and thirty-nine pinned files. All sixteen
PDF pages were rendered and inspected; source, generated Markdown/HTML/LaTeX
and the delivered PDF are synchronized. The previous complete revision and its
checksums remain under `manuscript/archive/before-signaling-only-2026-11-09/`.
Alternate introductions and scientific sources are untouched. This is an
editorial revision, with zero new simulations, fits or numerical acceptance.

[Editable draft](../manuscript/sections.md),
[PDF](../manuscript/main.pdf),
[build and visual review](../manuscript/build_validation.json).

## 2026-11-11 — threshold-free identity-observation milestone

At the user's request, defined one experimental readout before circuit fitting:
the two-component ordinal marker response to MEK inhibition, higher NANOG and
lower GATA6 relative to controls within litter. Registered the method before
scoring, including prior adaptive exposure, equal embryo/litter weights, exact
ties, raw-marker and duplicate sensitivities, and a no-integration stop rule if
the observation/initialization dependencies remain missing. Checked the author
depth-correction code at the already pinned commit; it does not center embryos,
but its corrections do not establish a shared latent measurement/error law.

All four reused early litters have the hypothesized direction for both markers.
Equal-litter corrected-marker probabilities are 0.676688/0.730434; all directions
survive raw-marker scoring and removal of the one duplicate. This is a measured
marker bias, not fractions switching fate or an identity result. Forty-nine
focused tests and 213 independent direct-enumeration checks pass. No circuit
kinetics, earlier failure, manuscript or held-out outcome was changed.

The observation model is only partially identified. Unknown residual error,
starting activities/receptor/ERK/ligand, physical clock and effective inhibition
prevent interpreting a current-versus-De-Mot comparison. Saved the concrete
input requirements and a sixteen-integration ceiling for the later eligible
full-ligand comparison. **No simulations or fits launched.** This ends the
bounded analysis rather than choosing noise, clock or initial states to obtain
agreement. [Assessment](identity_observation_assessment.md).

Artifacts: data4 `output/benchmarks/identity-ordinal-observation-v1/`.

## 2026-11-11 — identity readout sampling robustness

The user requested the next test. Existing source audits had already checked
the missing calibration, so no repeated source-search study was launched.
Registered one distinct sampling question: single-embryo deletion and exact
whole-embryo treatment-label permutations within the four reused early litters,
with four-litter sign reversal as a separate replication sensitivity.

The pooled marker direction survives every deletion in corrected/raw and
duplicate sensitivities. Removing `032514_R4_P1` changes its litter's corrected
NANOG probability from 0.554378 to 0.478039; the same raw-marker deletion loses
the local GATA6 direction at 0.497575. Corrected embryo-label tails are
466/560000 and 125/560000 for N/G, conditional on exchangeability; random
allocation was not verified. Four-litter one-sided tails are 1/16 for both
markers. Small within-preparation tails do not provide more independent
litters or estimate technical noise.

Thirty-seven manufactured/parent tests and 2,863 independent saved-data checks
pass. The independent audit exhaustively enumerates the global assignments;
its numbered-source filename lookup was corrected after its first read failed.
No scientific output, model, fit, held-out outcome or manuscript changed. Close
this sampling analysis; retain the empirical circuit-comparison block and stop
further refinement of these four litters without new justified input.
[Assessment](identity_sampling_assessment.md).

Artifacts: data4 `output/benchmarks/identity-sampling-v1/`.

## 2026-11-11 — theoretical formation on a regular endogenous-ligand network

Following the user's approval of the revised identity strategy, separated a
model-unit formation question from the blocked empirical comparison. Registered
one fixed source coefficient set, a 16-node ring, declared edge exchange equal
to ligand loss, a matched fully evolving shared pool and three tiny temporary
receptor profiles with both signs. Uniform controls, duration 100, numerical
variants and a 100-integration ceiling were fixed before outcomes. No fate
labels, target proportions, maintained unequal reception or continuous noise
were imposed. No experimental outcome was opened or fitted.

All 100 CPU integrations complete in 146.7 seconds with two workers. No seeded
condition forms sustained opposing G/N contrast. Maximum gene ranges remain
below 1.56e-6, compared with the registered 0.001 late criterion. Uniform
controls retain symmetry. Transient perturbation growth is real: the lowest
local nonuniform mode peaks at 6.3834 but contracts to 0.00031991 by time 100;
the well-mixed transverse block peaks at 4.6210 and contracts to 0.00120365.
Frozen endpoint spectra are negative but the common RHS remains 5.01e-6, so no
equilibrium stability or biological identity conclusion is claimed.

Sixty-two tests pass. All 376 numerical gates pass; an independent saved-array
reader reproduces them and the outcome in 1,583 checks using independent source
equations, complex-step spectra and a real graph eigenbasis. Figures explicitly
mark residuals below the solver-comparison scale. No larger perturbation,
exchange sweep, longer horizon, growth, division or new mechanics followed.
The next mechanistic question concerns a differentiation trigger, separately
from maintenance of an established split and empirical validation.
[Assessment](regulatory_network_formation_assessment.md).

Artifacts: data4 `output/benchmarks/regulatory-network-formation-v1/`.

## 11 November 2026 — brief reception cue, full ligand dynamics

The bounded ligand-pulse assay is complete: 64 segment integrations representing
40 trajectories, 99.1 seconds on two single-thread CPU workers. Parameters,
initial states and ligand dynamics are unchanged from the source formation
preparation. A ±3% alternating reception bias acts over time 0–10; exact matched
forks then withdraw or maintain it. No cue is an additional matched control.
No amounts, intracellular states or cumulative budgets reset at the switch.

Both preparations have resolved opposing G/N profiles at time 10. The shared
pool retains and strengthens those profiles after withdrawal (final normalized
ranges 0.89038/0.94681); the local ring loses them below numerical resolution.
The local maintained control stays modestly split (0.05430/0.04089); the shared
maintained control stays strongly split (0.89936/0.95175). Both no-cue controls
remain uniform. These are theoretical transport-dependent finite-window
responses, not spontaneous identity, commitment or multigeneration inheritance.
The shared-pool alternating groups reduce exactly to the accepted two-cell
source; this is not a sixteen-history replication.

Eighty targeted tests, all 348 numerical gates and 1,652 independent saved-array
checks pass. Maximum normalized path discrepancy is 6.36e-9 and internal-state
budget residual is 5.28e-15. No additional integrations were needed for audit.
The figure was inspected. Parent source hashes remain unchanged, and data stay
in the designated data4 folder. No rescue sweep, growth, division or empirical
fitting followed. Because the two preparations differ already at withdrawal,
the next decision concerns a common-state transport control that separates
establishment from maintenance. [Assessment](regulatory_ligand_pulse_assessment.md).

Artifacts: data4 `output/benchmarks/regulatory-ligand-pulse-v1/`.

## 11 November 2026 — common-state post-cue transport control

The registered 24 continuations finish in 48.6 seconds on two single-thread
CPU workers. Each paired local/shared branch receives the same saved shared-pool
state at time 10, including exact intracellular values, uniform F and cumulative
total budgets. No prefix is rerun, no ligand is homogenized from heterogeneous
pools, and reception remains equal throughout time 10–100.

**Both transport laws retain the common cue-established split.** Final normalized
G/N ranges are 0.62712/0.37548 locally and 0.89038/0.94681 with shared ligand.
All four variants and both cue signs agree. Uniform no-cue starts stay uniform.
Shared continuations replay their accepted source paths and budgets bitwise.
Ninety targeted tests, 348 numerical gates and 1,553 independent saved-array
checks pass; no extra scientific integrations or roots were used for audit.
Maximum normalized path error is 6.36e-9 and internal budget residual 4.20e-15.
All parent/source hashes remain unchanged. The figure was inspected.

This corrects the broad reading of the earlier short-pulse comparison: local
exchange can maintain this shared-cue-established profile. The earlier local
loss depends on the state produced during cue establishment. The current data
do not separate intracellular priming from inherited ligand context, prove a
critical amplitude, establish asymptotic bistability or validate autonomous
identity. Local retained groups still experience different endogenous ligand
inputs. The next bounded choice is a crossed state-transfer control; no dose,
transport or horizon sweep, growth, division or empirical fitting was launched.
[Assessment](common_state_transport_assessment.md).

Artifacts: data4 `output/benchmarks/common-state-transport-v1/`.

## 11 November 2026 — crossed intracellular/ligand state transfer

The registered 2x2 comparison is complete: 32 local continuations, both cue
orientations and four numerical variants, in 59.2 seconds on two single-thread
CPU workers. Every hybrid inherits G/N/R/E from its cell donor and ligand plus
cumulative total budgets from its ligand donor. Source time-zero amount is
preserved. No new prefix, extra scientific integration, correction pulse,
mechanics run, fit or root search is used. All branches use the same local ring
and equal reception during time 10–100.

**Retention follows the intracellular donor in all eight orientation/variant
comparisons.** Local-cue intracellular states fade with either initial ligand
condition; shared-cue intracellular states persist with either condition.
Their final normalized G/N ranges are about 0.62711/0.37548. Native local/local
and shared/shared paths replay accepted sources bitwise, including budgets.
These are two engineered donor profiles and nested controls, not independent
embryos or autonomous identity. Endogenous signaling remains active and the
transferred N alters subsequent ligand secretion.

All 110 targeted tests, 432 numerical gates and 2,049 independent saved-array
checks pass. Maximum normalized path discrepancy is 1.07e-8 and internal
ligand-budget residual 4.97e-15. The figure was inspected. All parent/source
hashes remain unchanged; new data stay in the designated data4 folder.

The two-block question is closed: the initial ligand difference alone does
not explain the earlier local/shared-cue discrepancy. Individual G/N/R/E
components, asymptotic attractors and biological commitment remain unresolved.
The next useful design decision is a bounded growing-graph pilot with tested
conservative partitioning/timing and controls for inherited surroundings.
No division, component sweep or larger perturbation has been launched.
[Assessment](ligand_state_transfer_assessment.md).

Artifacts: data4 `output/benchmarks/ligand-state-transfer-v1/`.

## 11 November 2026 — one conservative 16-to-32 graph cleavage

The registered pilot is complete: 32 continuations, four arms, both orientations
and four numerical variants, in 34.9 seconds on two single-thread CPU workers.
No new prefix, roots, fits, mechanics runs or developmental histories were added.
Time-100 patterned source states continue to 190, assessed over 170–190.

Daughters receive half the capacity and ligand amount and copy parent G/N/R/E;
budgets and total capacity 16 are preserved. The exact-transport lift matches
the undivided dynamics (maximum family-field error 1.71e-10). The refined 32-node
ring retains mother-aligned contrast with final normalized G/N ranges
0.68031/0.44717, compared with 0.62712/0.37549 for parent/lift. Intracellular
contrast erasure, with inherited ligand intact, produces no resolved late
reconstruction. Its residuals are below solver agreement and are not reversed
identities. All variants and orientations agree on classifications.

All 130 targeted tests, 500 numerical gates and 2,214 independent saved-array
checks pass. Maximum normalized path discrepancy is 1.33e-9, internal ligand
budget residual 7.15e-15, and ligand partition error zero. The full graph spectra
are archived: the source motif's eigenvalue is 0.33 in parent/lift and 0.66 in
the refined ring. Long-wave finite-volume scaling does not spatially resolve
this near-Nyquist source pattern. The figure was inspected. Parent artifacts
and source files remain unchanged, and data are stored on data4.

This is persistence after imposed activity copying through one symmetric graph
cleavage, not autonomous identity, fresh development, physical 3D inheritance
or resolution-independent pattern selection. An erased-profile context control
fails to reconstruct the profile in this window; ongoing ligand feedback still
participates in the inherited branch. The next discriminating choice is a
matched daughter-context challenge with per-cell readouts. No repeated division,
new timing, stronger cue, transport sweep or mechanical integration followed.
[Assessment](graph_cleavage_assessment.md).

Artifacts: data4 `output/benchmarks/graph-cleavage-pilot-v1/`.

## 11 November 2026 — daughter exchange and recipient-signal replay

The bounded exchange assay completes 32 continuations in 45.1 seconds on two
single-thread CPU workers: eight native references, then sham, crossed-live
and crossed-replay branches. Adjacent boundary daughters exchange full G/N/R/E
and ancestry; ligand, capacities, graph and cumulative budgets stay at sites.
The source orientation rotates both tissue and target pair. No new prefix,
division, root, fit, mechanics run or fresh history is added.

All crossed targets remain donor-nearer by the registered four-variable RMS
margin over time 260–280. In tighter Radau, the live donors end at distances
0.00211/0.03660 from native donor references; replay distances are 0.00702/0.34894.
The last large displacement is substantial plasticity despite a donor-nearer
sign. Maximum unexchanged-cell response is 0.32480 live and 0.32337 replay over
the full trajectory; the environment is responsive, not held unchanged.

The signal-direction check was declared before execution: recipient F initially
reinforces each donor's G direction. Opposite-profile neighbors do not make
this a verified opposing instructive cue. Live ligand pools adapt; in replay,
actual pools stay dynamic but target perceived input follows the native
recipient curve. Donor similarity under these exposures is not autonomous
identity or exact recovery. A future challenge requires a genuinely opposing
input and positive switching controls before interpreting withdrawal.

All 146 targeted tests, 496 numerical gates and 2,340 independent checks pass.
Native/sham physical paths are bitwise identical; maximum normalized path
error is 1.25e-8, budget residual 8.62e-15 and reference interpolation error
6.95e-12. The independent reader uses explicit Hermite basis functions and
performs no extra integration. Source/parent hashes are unchanged, the figure
was inspected and new data stay on data4. No dose, time, pair or further-
division sweep followed. [Assessment](graph_daughter_exchange_assessment.md).

Artifacts: data4 `output/benchmarks/graph-daughter-exchange-v1/`.

## 11 November 2026 — opposing-input positive control, numerical gate open

Completed the predefined 32 continuations on two single-thread CPU workers in
67.7 seconds. Starting from native time-190 daughter states, the G-richer target
receives zero receptor activation and the N-richer target receives either the
closed-model concentration bound (occupancy 0.0634542) or ideal saturation (1).
Full actual ligand dynamics and all fixed kinetics are retained. There is no
state exchange, withdrawal, new division, fit, root or mechanical simulation.

Both targets reverse G and N and become opposite-nearer in the full regulatory
profile throughout 260–280 in every solver/orientation. These are provisional
reference-relative outcomes; the high-input target can overshoot the native
opposite profile substantially. Native/sham match bitwise and replay exactly.

All 164 targeted tests pass, but only 612/616 registered numerical gates pass.
Four original-BDF positive-log errors fail (4.59e-5 to 6.39e-5 versus limit 1e-5).
The worst plus-orientation errors are in ERK at time 193.5, activity 2.94e-8,
absolute discrepancies 1.35e-12 to 1.88e-12. The eligibility floor and gate were
not changed. Independent saved-array reconstruction gives the same four failed
gates and no reported-value or classification mismatch (3,147 checks). Original
Radau and tighter BDF meet their log gates; normalized paths, budgets, rotation,
source replay and input-locality checks pass.

Preserve numerical non-qualification. Next register a correction of only the
four original-BDF positive-control continuations, without changing the science
or launching withdrawal yet. No post hoc dose/time expansion followed.
[Assessment](opposing_input_control_assessment.md).

Artifacts: data4 `output/benchmarks/opposing-input-control-v1/`.

## 11 November 2026 — four-case opposing-input accuracy correction passes

Registered a separate numerical correction before rerunning exactly the four
failed original-BDF opposing-input cases. Only absolute tolerance changed from
1e-12 to 1e-15; relative tolerance remains 1e-10. Scientific states, inputs,
kinetics, full ligand dynamics, observation windows and acceptance thresholds
remain fixed. The failed original assay and all its receipts are preserved.
The corrected root contains four new trajectories and hash-verified links to
28 reused trajectories, with per-case solver overrides recorded explicitly.

The four new continuations took 6.09 seconds on two single-thread CPU workers.
All 616 original numerical gates pass on the composed dataset. Maximum log
error falls from 6.39e-5 to 1.58e-6 (unchanged limit 1e-5); maximum normalized
physical path discrepancy is 2.17e-9. All 168 targeted tests and 3,372 independent
saved-array checks pass. The reader reconstructs all outcomes/gates and verifies
the original failed parent is unchanged; it performs no extra integration.

Every switching classification is unchanged. Both selected daughter profiles
reverse G/N and become opposite-nearer under each held opposing-input control
in all solver/orientation controls. This is one engineered preparation, not
independent biological replication or autonomous identity. The input ceilings
remain imposed pathway interventions rather than calibrated ligand treatments.
No withdrawal, fresh development, new division, root, fitting or mechanics was
added. Next predeclare a matched maintained-versus-withdrawn experiment from
one common challenged state with native/sham controls and full ligand dynamics.
[Assessment](opposing_input_accuracy_assessment.md).

Artifacts: data4 `output/benchmarks/opposing-input-accuracy-v1/`.

## 11 November 2026 — common-state withdrawal retains induced profiles

Completed 32 registered continuations in 26.94 seconds on two single-thread CPU
workers. Maintained/withdrawn branches fork from identical full bounded-challenge
time-280 states. Withdrawal restores natural F/(Kd+F) inputs without resetting
intracellular states, ligand amounts or cumulative budgets. Native/sham continue
native endpoints. Full ligand dynamics, fixed kinetics and the 32-node ring
remain active; assess 350–370 after following 280–370.

Both withdrawn targets retain reversed G/N and opposite-nearer G/N/R/E profiles
in every solver/orientation, as do maintained controls. Native/sham remain
original and bitwise identical. Withdrawn primary opposite-nearer margins are
0.47159/0.44779, with distances 0.00265/0.30857 from the opposite native profile.
Release produces profile shifts of 0.02985/0.16378 from the challenged state,
so retained classification coexists with plasticity. Untargeted response versus
native reaches 0.32394; the network itself retains challenge history.

All 175 targeted tests, 600 numerical gates and 2,770 independent saved-array
checks pass. Maximum normalized path/log errors are 4.21e-10/6.43e-9 and amount
budget residual is 6.19e-15. Source and parent receipts are unchanged; no extra
audit integration, new prefix, root, fit, dose/timing search, division, mechanics
or fresh history is added. The source challenge is reused.

Interpret as finite-window network history dependence after an imposed pathway
intervention, not cell-autonomous identity, an asymptotic attractor proof or a
calibrated embryo treatment. Next cross target intracellular state with native
versus challenge-remodeled background under full natural ligand dynamics;
longer persistence alone would not isolate the mechanism.
[Assessment](opposing_input_withdrawal_assessment.md).

Artifacts: data4 `output/benchmarks/opposing-input-withdrawal-v1/`.

## 11 November 2026 — maintenance series closed; prospective formation matrix launched

Finalized the interrupted target/background crossing from its saved outputs
without new integrations: all 608 gates and 2,973 independent checks pass.
Target starting GNRE state determines late profile class in both backgrounds;
background shifts one native profile by 0.025 without changing its class.
This closes the chain originating in the alternating 3% equal-group cue.
[Closing assessment](target_background_cross_assessment.md).

Following the review, registered random-heterogeneity-formation-v1 before its
prospective outcomes: 16 cells, fixed source kinetics, seeds 11001–11012, nominal
Gaussian amplitudes 1, 2, 2.5, 3, 5 and 10%, paired across local/shared transport
and BDF/Radau. Save raw/centered draws and realized gains, withdraw at 10 and
assess 80–100. Four distinct zero-cue controls avoid duplicate seed runs.
The plan is 292 trajectories / 584 segments with two single-thread workers.
No extra amplitude, seed, duration, mechanics or size study is registered.

All 88 focused tests passed before launch, including independent gain-weighted
RHS/Jacobians, ligand-budget preservation and exact withdrawal forks. The run
uses a parameterized formation runner. Automatic saved-data audit, plots, CSV
verification and a data-derived report are scheduled after producer completion;
they perform no extra integration. Source coefficients and held-out experimental
outcomes stay fixed/closed. Full G/N distributions and descriptive activity bands
are retained; no forced binary identity or proportion-regulation claim follows.
[Protocol and method](random_formation.md). Results remain pending at launch.

Artifacts: data4 `output/benchmarks/random-heterogeneity-formation-v1/`.

## 11 November 2026 — random-heterogeneity formation matrix reviewed

All 292 trajectories / 584 exact segments complete in 1,201.8 seconds. Fixed
kinetics, twelve prospective paired draws, six amplitudes, two transports and
two methods remain as registered. BDF/Radau agree on every formation and
profile-count classification; all four zero controls remain uniform. Formation
counts (local/shared, out of twelve) are 0/1 at 1%, 0/10 at 2%, 1/12 at 2.5%,
2/12 at 3%, 10/12 at 5%, and 12/12 at 10%.

At 3%, shared endpoints average 18.75% N-dominant and 81.25% coactive, with
2–5 N-dominant cells per draw and no G-dominant cells. Composition varies with
amplitude; at shared 10%, G-dominant profiles appear in five draws, including
one 9:7 N/G split. These are descriptive model-activity bands, not measured
lineages. No size or proportion-restoration assay is included.

All 88 focused tests pass on review. Of 4,388 numerical gates, one fails:
shared 2.5%, seed 11005, Radau-versus-primary-BDF path error 7.66e-7 (limit 1e-7).
Peak discrepancy is G at time 39.25; late disagreement is 7.01e-10 and final
1.03e-10. Both methods give formed, two N-dominant/fourteen coactive. Independent
saved-array audit reconstructs all results and the same failure in 22,034 checks.
No thresholds or tolerances are changed. Source/case hashes and CSV exports
are verified; both figures are visually inspected. Preserve strict numerical
non-qualification and the distinction between outcome agreement and transient
trajectory accuracy. No correction or new scientific integration is launched.
[Assessment](random_formation_assessment.md).

Artifacts: data4 `output/benchmarks/random-heterogeneity-formation-v1/`.

## 11 November 2026 — single-condition formation refinement passes

Registered four new segments for shared transport, sigma 2.5%, seed 11005:
independent BDF/Radau cue and post-cue histories, rtol=1e-13, atol=1e-16.
All scientific inputs, saved cue vector, windows, observations, maximum step
and acceptance thresholds remain fixed. Other 580 segments / 290 trajectories
are referenced from the unchanged original dataset. Four new integrations
complete in 42.76 seconds on two single-thread CPU workers.

The affected cross-method path difference drops from 7.66e-7 to 2.63e-8
(limit 1e-7). Original-to-refined changes are 7.40e-7 for BDF and 4.40e-11 for
Radau, supporting an original BDF transient accuracy explanation. The composed
matrix passes all 4,388 numerical gates and 24,417 independent saved-array
checks; 92 targeted tests pass. Every formation/profile classification and
population/paired transport summary is unchanged. The original failed matrix
and all its receipts remain intact; this qualifies the new composed matrix.

Close numerical correction here. The next scientific question is cell-number
dependence of random-cue formation and composition at fixed kinetics. No new
scientific integration, timing/amplitude sweep, fate fitting or mechanics is
launched. Proportion regulation would still need a distinct population-
composition perturbation/recovery assay.
[Assessment](formation_refinement_assessment.md).

Artifacts: data4 `output/benchmarks/formation-refinement-v1/`.


## 2026-11-11 — Cell-number dependence of random-cue formation launched

Following qualification of the full n16 formation matrix, registered and launched
one bounded comparison of n=8,16,32 at sigma=0.03 and 0.10, fixed GNRE kinetics
and full ligand dynamics. Twelve seed families 11001–11012 share nested PCG64
raw draws; each size recenters its own prefix to mean gain one. Do not rescale
by realized SD. The expected centered variance is sigma^2(1-1/n), and extreme
values and discrete fractions can vary with population size. These are random
preparations, not new independent developmental histories.

The local ring retains degree two, conductance 0.0825 and per-cell capacity one;
the well-mixed pool capacity is n. Cue 0–10, withdrawal 10–100, late window 80–100,
all kinetics, observations, thresholds and numerical limits remain fixed. Both
BDF and Radau run every condition. This is population/domain size, **not**
spatial-grid refinement, ongoing division, embryo growth or demonstrated
proportion regulation. The two amplitudes were chosen from already known n16
regimes; n8/n32 outcomes were unopened at registration.

The wrapper leaves every pinned previous producer untouched. It evaluates 300
trajectories / 600 segments: 200 new trajectories / 400 segments at n8/n32 and 100
exactly referenced qualified n16 trajectories / 200 segments. Two single-thread
CPU workers run the new conditions. Reuse hashes and exact saved draws were
checked. Preflight: 103 focused tests pass; reanalysis of the reused n16 subset
passes 1,508 gates and 7,580 independent saved-array checks without a new solve.

Protocol: [formation_size_protocol.json](formation_size_protocol.json).
Method: [formation_size.md](formation_size.md).
Runner: `benchmarks/stage_response/formation_size.py`; separate audit:
`benchmarks/stage_response/formation_size_audit.py`; automatic audit/report/CSV
verification and hash-manifest driver: `formation_size_execute.py`.
Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/formation-cell-number-v1`.
Log: same path with `.log` appended. Progress is recorded in `progress.json`.
Initial launch verified registration, 200 referenced NPZ files, advancing new
segments and no failure record. Integration, automatic audit and report remain
pending. No outcome or size-robustness claim is accepted by launching this run.

After integration the driver reconstructs numerical gates and every endpoint,
formation count, four-band composition, paired size effect and seed-level
summary independently from arrays. It exports all continuous G/N endpoints,
preparation/cell CSVs, figures, assessment, verification and artifact hashes.
Any numerical failure stays visible, with no extra tolerance/seed/size/amplitude
or horizon expansion. Figures still need visual inspection when completed.


## 2026-11-11 — Cell-number formation comparison reviewed and accepted

The registered n8/n16/n32 matrix is complete: 400 new segments, 200 exactly
referenced qualified segments, 300 represented trajectories. Integration and
producer summary take 1,019.79 seconds (17 minutes), with two single-thread
workers. All 4,524 numerical gates and 24,128 independent saved-array checks
pass. The 103 focused preflight tests passed before execution. No numerical
refinement or additional solver calls were required during this review.

Rechecked all 1,273 manifest-listed artifacts, live source and parent hashes,
and completion receipts. The saved finalizer verifies 300 preparation CSV rows
and 5,600 per-cell rows. Both figures were visually inspected and copied
unchanged to `docs/images/formation-size-summary.png` and `formation-size-GN.png`.
The original verification/manifest remain unchanged; their visual-inspection
flag reflects the earlier automatic finalization stage.

At sigma=0.03, local formation is 1/12,2/12,6/12 for n8,16,32; shared formation
is 11/12,12/12,12/12. There are 10,10,6 shared-only paired outcomes and no
local-only outcomes. Every formed weak-cue local preparation has exactly one
N-dominant cell, so formation frequency alone overstates the breadth of the
population response. Shared weak-cue mean N-dominant fractions are 16.67%,
18.75%,19.79%, with the remainder coactive. These are descriptive fractions,
not an established regulated set point or two mature lineages. At sigma=0.10,
local forms in 11/12,12/12,12/12 and shared in 12/12 at each size; shared
N-dominant fractions rise 32.29%→33.85%→38.54%, while G-dominant fractions
are 6.25%,5.73%,1.82%. All zero controls stay uniform. Primary random paths
retain descriptive bands throughout the late window.

The twelve paired seed families are the units. n16 is previously known evidence;
n8/n32 were unopened at registration. This is fixed population/domain size,
not a continuum refinement, growing embryo, division or fresh history cohort.
The random-gain extremes and finite-n centered variance also change with n.
Do not attribute the local increase to graph modes alone.

Close this registered comparison. Recommend next a selective N-dominant versus
coactive removal/recovery test on shared 3% endpoints, with matched removal and
untouched controls, explicit ligand amount/capacity bookkeeping, fixed kinetics
and prospective discrete-count-aware recovery readouts. It would distinguish
composition restoration from an initially selected mixture. No follow-up run
is launched by this review.

[Full assessment](formation_size_assessment.md).
Artifacts: data4 `output/benchmarks/formation-cell-number-v1`.
Result SHA-256: `d7f0da8557d8ceb2da799ef31f8c47049a4b0e72bd46d96aef83f06ccb8442fc`.
Independent audit SHA-256: `6330c3622940a851c6109626d43c30f0fdd76f27741ec5ed6a65ddbba2f6c24f`.


## 2026-11-11 — Cue-to-state interpretation saved; matched cue timing launched

Accepted the evening review's cue-threshold criticism, with qualifications about
post-hoc prediction, near-equality versus exact symmetry and the exploratory
status of its three-seed timing/removal integrations. Saved a bounded diagnostic
from the qualified n16 six-amplitude matrix and n8/n32 two-amplitude extensions,
without duplicating n16. Fixed review-supplied cuts: gain 0.975 shared, 0.938 local;
no new optimization or integration. Shared: 101/120 exact preparation counts,
25/2,112 cell errors, 106 N-containing preparations with zero rank violations.
Local: 93/120 exact counts, 38/2,112 cell errors. The per-cell CSV contains 4,224
observations and separate counting reproduces both error totals. Parent/source
hashes are verified; the gain-versus-N figure was visually inspected and copied
to `docs/images/gain-state.png`. These known-data classifications are not
independent predictive validation. Similar fractions across sizes largely track
the imposed cue tail; do not infer proportion restoration.

Diagnostic: [formation_gain_assessment.md](formation_gain_assessment.md).
Output: data4 `output/benchmarks/formation-gain-diagnostic-v1`.
Source: `benchmarks/stage_response/formation_gain.py`.
The old withdrawal-only removal recommendation is explicitly superseded.

Registered and launched `cue-timing-v1`: same n16 kinetics, amplitudes 0.03/0.10,
twelve paired seeds 11001–11012, local/shared transport and BDF/Radau. Compare
pulse 0–10 followed through 100 with pulse 100–110 followed through 200; both have
identical stimulation duration 10 and post-pulse duration 90. Late windows 80–100
and 180–200. The autonomous RHS reads no chronological clock; this is a starting
chemical-state comparison. Delayed starts from the exact zero-cue time 100 state
of the matching context/method, carrying GNRE, ligand and cumulative budgets.
No budget reset or per-seed repeated preconditioning. Time 100 is near stationary,
not an assumed exact equilibrium. Three delayed shared-pool seeds were already
explored by the reviewer and this prior exposure is disclosed prospectively.

Reuse 100 qualified early trajectories / 200 segments; compute 100 delayed trajectories/
200 segments with two single-thread CPU workers. All new segments use BDF/Radau
rtol=1e-13, atol=1e-16, chosen globally before outcomes. Keep maximum step/grid 0.25
and all previous acceptance limits. No kinetic change, threshold refit, continuous
noise, maintained cue, removal, division or mechanics. Stop after this matrix
and preserve failures, without automatic refinement or scientific expansion.

All 115 focused preflight tests pass. Reanalysis of the exact early subset passes
1,608 numerical gates and 7,971 independent saved-array checks, with no new solves.
Initial execution confirms registration, 200 referenced NPZs, advancing new delayed
segments and no failure. Integration and full independent audit remain pending.
The driver automatically audits arrays, exports verified preparation/cell CSVs,
plots results and writes hash receipts when complete. Timing outcomes remain
unaccepted until all stages are inspected.

Protocol/method: [cue_timing_protocol.json](cue_timing_protocol.json),
[cue_timing.md](cue_timing.md). Wrapper/auditor/reporter/driver live under
`benchmarks/stage_response/cue_timing*.py`.
Output: data4 `output/benchmarks/cue-timing-v1`; log: same path plus `.log`.
No persistent-heterogeneity removal study has been launched.


## 2026-11-11 — Matched cue timing completed; audit-only correction qualifies paths

The entire fixed timing matrix finished: 100 new delayed trajectories / 200 segments,
100 early trajectories / 200 segments reused, two single-thread workers, 465.11 seconds
including producer summary (7.75 minutes). All 3,216 producer gates pass. Full
GNRE/ligand, cumulative budgets, original draw vectors, ten-unit pulse and ninety
post-pulse units are retained. No new numerical refinement, condition or solve
was added during assessment.

The independent delayed reader had a variable shadow: `with np.load(...) as z`
replaced centered-cue array `z` with an NPZ handle. This produced 200 false cue
gate failures plus 400 value/pass mismatches. Early audit passed. Original source,
failed audits, source hashes, scientific result and 827-file manifest stay intact.
The corrected reader uses a helper to load prep state without changing the cue;
all limits, comparisons and arrays remain unchanged. It writes to the separate
`cue-timing-audit-correction-v1` root. All 16,801 independent checks now pass.
All 116 focused tests pass, including the reader regression (115 passed prelaunch).
The corrected report verifies original artifacts before/after reading, its own
18 manifest entries, 200 preparation CSV rows and 3,200 cell rows. Figure inspected
and copied unchanged to `docs/images/cue-timing.png`. Original receipts preserve
the failed-reader status; the corrected report qualifies the same trajectories.

BDF/Radau agree on all formation and final/late profile regions. At 3%, shared
formation 12/12→1/12 (only seed 11006 forms late, with one N-dominant cell); local
2/12→0/12. At 10%, shared 12/12→12/12, local 12/12→8/12. Shared N-dominant fraction
falls 18.75%→0.52% at 3% and 33.85%→21.88% at 10%; its G-dominant fraction falls
5.73%→0.52% at 10%. Local N-dominant fraction falls 26.04%→5.73% at 10%. Zero
controls remain uniform. Late activity bands are stable over registered windows.
The same 3% gains selected 36 N-dominant cells early but only 1 late, directly
limiting the transferability of the old approximate 0.975 cut.

This tests starting chemical state, not chronological age: the equations are
autonomous, and both intracellular state and baseline ligand change with
preconditioning. Time 100 is not assumed an exact steady state. Two amplitudes
do not establish a new critical threshold or a threefold shift. The reviewer
already explored three delayed shared seeds, so prior exposure remains explicit.
These are twelve paired random families, zero independent developmental histories,
no new biological fate map, proportion restoration, division or 3D evidence.

Close the timing matrix. Next candidate: removal under persistent reception
heterogeneity, with fixed surviving gains, explicit capacity/ligand removal,
matched coactive removal, untouched continuations and withdrawn-cue controls.
No such follow-up has launched. [Assessment](cue_timing_assessment.md).

Scientific output: data4 `output/benchmarks/cue-timing-v1`.
Corrected audit/report: data4 `output/benchmarks/cue-timing-audit-correction-v1`.
Scientific result SHA-256: `3a92e1dbe36e82cef63e64010cbd958de4573fa9565cc83bb92fa614f0d70ae9`.
Corrected audit SHA-256: `ecb832838ae8c1501cd2d33745b5614612acc1d06c606fae0791c7fbd1c78a96`.


## 2026-11-11 — Persistent-heterogeneity removal cohort registered and launched

Moved from the completed cue-timing comparison to a bounded shared-pool 3%
removal assay. Twelve original seed families 11001–11012, n16, fixed GNRE kinetics
and full ligand dynamics. Each preparation maintains original gains through 100;
its exact time 100 state forks into retained gains versus gain one and three
interventions: remove all endpoint N-dominant cells, remove the same number of
coactive cells (ascending original index), or leave untouched. This common-state
withdrawal control isolates ongoing cue exposure and differs from the reviewer's
pulse-withdrawn-at 10 preparation. Its three maintained-cue forecasts (seeds 11001–
11003, new-N 3/0/1 after removing 6/4/4) are disclosed as known, not held-out evidence.

Survivor GNRE and gains are exact and ordered by original cell IDs, without
recentering, rescaling or new noise. Removing k cells removes k units of shared
fluid capacity and ligand amount R=kF100, with concentration continuous. Cumulative
production P/loss D remain carried; check n_survivor*F -16*F_initial -P +D +R=0.
This is a declared intervention law, not fitted physical ablation. No local
network rewiring or 3D mechanics is introduced.

Primary readout counts newly N-dominant original survivor IDs that stay in that
activity region at every sample 280–300; subtract conversion in those same IDs
in the untouched continuation. Report newN/removedN separately from restored
fraction: original fraction r/16 implies target n_survivor*r/16, with a prospective
half-cell nearest-count criterion and raw fraction errors. r=0 remains recorded
with ineligible/null replacement ratio. Insufficient coactive matching or fewer
than 4 survivors stops with a visible feasibility failure. Both methods must
agree on preparation maps and pass path/bound/budget gates before follow-up.

The fixed computation is 24 new preparation integrations plus 146 follow-ups=
170 integrations; two qualified zero-cue time 100 endpoints are reused for two
homogeneous continuations included in the 146 follow-ups. BDF/Radau at every seed
and branch use rtol=1e-13, atol=1e-16, maxstep/sample 0.25, two single-thread workers.
No fits, roots, new developmental histories, amplitudes, timing extensions or
post-outcome recentering/precision changes. All 131 focused tests pass, including
an entire manufactured preparation/ablation/audit fixture with known 75% replacement
but exact fraction restoration; those synthetic fixtures are not ODE study results.
Short manufactured ODE tests also verify amount budgets after pool removal.

Registration and advancing preparation integrations are verified. Automatic
preparation qualification, full independent saved-array audit, CSV verification,
plots and final artifact manifest are scheduled by the execution driver. Outcomes
remain pending; do not call this evidence of regulation, identity or compensation
before the entire matrix is reviewed. The study stops after this registered cohort.

Method/protocol: [persistent_removal.md](persistent_removal.md),
[persistent_removal_protocol.json](persistent_removal_protocol.json).
Reusable pool-removal helper: `embryo/population_intervention.py`.
Producer/auditor/report/driver: `benchmarks/stage_response/persistent_removal*.py`.
Output: data4 `output/benchmarks/persistent-removal-v1`; log: same path plus `.log`.


### Persistent-removal launch check

All 24 real maintained-cue preparation integrations completed in about 192 seconds.
The recorded preparation gate passes, including method paths, physical bounds,
ligand budgets and exact endpoint activity-map agreement. Removal follow-ups are
now advancing, with no failure record and all pinned live sources unchanged.
No removal outcome is interpreted here; the full cohort and independent audit
remain pending. The execution driver will finish auditing/exporting automatically.


## 2026-11-11 — Persistent-removal cohort completed and assessed

All 170 new integrations (24 preparations plus 146 follow-ups) completed; two
qualified zero endpoints were reused. All 547 preparation gates, 3,603 final
numerical gates and 17,434 independent reconstruction checks pass. The 131 focused
preflight tests had passed before launch. BDF/Radau classifications and IDs agree.
Integration plus producer summary took 606.04 seconds on two single-thread CPU
workers. All 369 manifested files and pinned live source/parent hashes were
rechecked without mismatch. The figure was visually inspected and copied
unchanged to docs/images/persistent-removal.png; immutable output receipts were
not changed, including the pre-review visual flag. No new integration was run
for this assessment.

After N-dominant removal, retaining the original 3% gains gives stable new N
cells in 10/12 families versus 1/12 after withdrawal from the exact same time 100
state. Total new N is 14 versus 1 after 44 removed N across the cohort. Mean
per-family replacement ratios are 32.92% versus 1.39% (not pooled ratios).
Ten paired families favor retained gains, two tie, none favors withdrawal.
Original fraction restoration meets the nearest-count criterion in only 1/12
(seed 11005 retained) versus 0/12. All exact targets remain undershot.

Untouched and equal-number coactive-removal controls produce no new N cells,
and surviving preexisting N cells retain their bands. Coactive removal gives two
nearest-count passes under each policy without conversion or loss: seeds 11006
and 11011 keep two N cells against target 1.75. Those passes reflect rounding,
not active recovery. Most survivors remain coactive. These are twelve paired
random preparation families, zero new developmental histories. Persistent input
supports partial recruitment, not reliable proportion regulation, autonomous
identity, calibrated ablation, division or 3D shape. Three retained-cue outcomes
were already review-exposed; withdrawal at 100 differs from pulse-off at 10.

Close the registered matrix. Next recommended work uses saved survivor gains and
ligand paths to explain limited recruitment before any further simulation sweep.
No new job is launched. [Assessment](persistent_removal_assessment.md).
Output: data4 output/benchmarks/persistent-removal-v1.
Result SHA-256: a42c9b89afc0c49fa07f152df6510c5dde67a43a98c63953c03ec01331a3a5b4.
Audit SHA-256: 0d47578f25cb824b85bcbb92238031e1033841e1d264cead75e798f790ec7a9e.


## 2026-11-11 — Intrinsic-noise formation registered, run and assessed (Claude session)

At the user's request, Claude (Fable 5.2) registered and ran `noise-formation-v1`:
16 identical cells, published kinetics, no imposed cue; chemical-Langevin noise
on G/N/R at system sizes none, 10,000, 3,000, 1,000, 300, 100; shared pool, local
ring and a clamped no-communication control on the same noise increments; 96
populations; Euler-Maruyama to 300 at paired steps 0.0025/0.005. Protocol and six
tests were fixed before any stochastic circuit run. One run, 888 s, one thread.

All six registered gates pass (noise-free endpoint within 1.7e-7 of the BDF zero
control; largest fine/coarse band-fraction difference 0.0046). A light independent
reader passes 90 checks. Shared-pool N-dominant fraction at 300: 2.5%, 14.8%,
31.2%, 47.2% at sizes 3,000 to 100, changing by at most 3 points after time 100.
The clamped control reaches 44.0%, 96.4%, 99.9% and is still rising. Paired count
differences from clamped are many standard errors. The variance-ratio criterion
is met at 1,000 and 3,000 and is not evaluable at 300/100 because the control
saturates. At size 100 the shared pool gives 47% N-dominant, 46% G-dominant.
System size is uncalibrated; no removal test; bands are not lineages.

Next candidate: removal/recovery under noise. Not launched. Nothing committed.
[Assessment](noise_formation_assessment.md), [method](noise_formation.md).
Output: data4 `output/benchmarks/noise-formation-v1`.
Result SHA-256: `57b7e125da84b47dd0ef91324170f3f7e008c12c8e68f557e70442e74011e79d`.


## 2026-11-12 — Removal and recovery under intrinsic noise (Claude session)

At the user's go-ahead, Claude (Fable 5.2) registered and ran `noise-removal-v1`:
shared pool, system sizes 1,000 and 300, the 96 populations of noise-formation-v1
regenerated bitwise to time 100, then four branches on the same noise to 300
(untouched; all N-dominant removed; matched coactive removed; N-dominant removed
with noise off). Protocol, forecast and four tests fixed before any removal run.
One run, 295 s, one thread; fine/coarse fraction gap 0.0013; preparation gap 0.

Size 1,000: 219 N-dominant removed in 93 eligible populations, 95 new by 300
(5 in the same cells untouched), recovery ratio 0.46 at 200 and 0.61 at 300,
still rising; none with noise off. Size 300: 407 removed in 89 populations, 285
new by 300 (21 untouched), ratio 1.02, survivor fraction 28.6% against 28.6%
before removal; 46 convert even with noise off. Matched coactive removal: no
reversion, fraction stays raised. Recovery is one-sided. System size uncalibrated;
shared pool only; light independent recount only.

No follow-up launched. Nothing committed.
[Assessment](noise_removal_assessment.md), [method](noise_removal.md).
Output: data4 `output/benchmarks/noise-removal-v1`.
Result SHA-256: `adb78a502e274ae4772e0ff73c632bc77cec638dedfcbde0f27ce1654b9d1134`.


## 2026-11-12 — Cell addition under intrinsic noise (Claude session)

At the user's go-ahead, Claude (Fable 5.2) registered and ran `noise-addition-v1`:
shared pool, system sizes 1,000/300/100, the 96 populations of noise-formation-v1
regenerated bitwise to time 100, then five branches with identical host noise to
300 (untouched; +4/+8 N-dominant copies; +4/+8 coactive copies). Protocol, forecast
and three tests fixed before any addition run. One run, 738 s, one thread;
fine/coarse band-fraction gap 0.012; preparation gap 0. Eligible 93/94/65.

No original N-dominant host reverts (0 of 219/442/425); 1 of 3,024 added N cells
changes band. Hosts newly N-dominant fall to 0/0/3 after N addition (untouched
5/21/45). Hosts newly G-dominant at dose 8: 217, 969, 296 (untouched 0, 21, 165);
at dose 4: 14, 394, 293. Coactive addition raises host recruitment (15, 78, 97 at
dose 8). The G-ward criterion is met in five of six conditions (not 1,000 dose 4).
Forecast of little response at 1,000 or dose 4 was wrong. System size uncalibrated;
shared pool only; light independent recount only.

No follow-up launched. Nothing committed.
[Assessment](noise_addition_assessment.md), [method](noise_addition.md).
Output: data4 `output/benchmarks/noise-addition-v1`.
Result SHA-256: `7510fe367343200017d211e75634eec51e29cab30aeaebf4d300aedf6872a206`.


## 2026-11-12 — Removal under intrinsic noise on the local ring (Claude session)

At the user's request, Claude (Fable 5.2) registered and ran `noise-ring-removal-v1`:
local ring, system sizes 300/100, the 96 ring populations of noise-formation-v1
regenerated bitwise to time 100, then four branches on the same noise to 300
(untouched; N-dominant removed; matched coactive removed; N-dominant removed with
noise off). Removed cells leave with their ligand and the ring closes. Protocol,
forecast and six tests fixed before any ring removal run. One run, 335 s, one
thread; fine/coarse gap 0.0041; preparation gap 0. Eligible 94/96.

Recovery ratio at 300: 0.71 (size 300, still rising; partial) and 1.03 (size 100;
restored). New N-dominant survivors 145 and 388 against 68 and 48 untouched.
Registered locality criterion NOT met (−0.005 ± 0.020; −0.055 ± 0.093): neighbours
of removed cells convert at the same rate as far cells. Untouched, neighbours of
N-dominant cells almost never convert (0 of 529; 19 of 762). Post hoc: the excess
over untouched is local (0.118 vs 0.024 at 300). Noise off: 6 and 150 conversions.
Coactive removal: original N-dominant cells revert (25/328, 79/272; untouched 5, 5);
post hoc, 21/95 and 75/207 of those that gained an N-dominant neighbour on closing.
Forecast of ≥0.8 recovery at size 300 was wrong; reversion was not forecast.
System size uncalibrated; closing rule is a choice; light recount only.

No follow-up launched. Nothing committed.
[Assessment](noise_ring_removal_assessment.md), [method](noise_ring_removal.md).
Output: data4 `output/benchmarks/noise-ring-removal-v1`.
Result SHA-256: `615febcd72da87556616954e9541f8b57d20147535f15487758614db49ebb3ee`.


## 2026-11-12 — Cell insertion under intrinsic noise on the local ring (Claude session)

At the user's go-ahead, Claude (Fable 5.2) registered and ran `noise-ring-addition-v1`
to test prospectively the post hoc reversion finding of noise-ring-removal-v1. Ring,
system sizes 300/100, parent populations regenerated bitwise to time 100, one cell
inserted per population: N-dominant copy beside its isolated N-dominant host, the
same copy apart, coactive copy at each site; untouched branch. Protocol, forecast
and five tests fixed first. One run, 405 s, one thread. Eligible 93/95.

Reversion on contact NOT supported: pairs losing a member 0/93 and 2/95 beside,
0/93 and 2/95 apart; paired difference 0.00. Forecast (35–70% of pairs) wrong.
Flanks of inserted N-dominant cells turn G-dominant at size 100 (73 vs 25; 51 vs 6).
Coactive cells inserted apart become N-dominant (9/93; 68/95).
GATE FAILED: site choice differs between step sizes (9 entries, 2 populations per
size; eligibility differs in 1). Other gates pass; primary readout equal at both steps.
Post hoc on the removal data: reverting N-dominant cells had N-dominant cells on
both sides after closing (25/44 and 76/124) against 0/112 and 3/124 with one.

No follow-up launched. Nothing committed.
[Assessment](noise_ring_addition_assessment.md), [method](noise_ring_addition.md).
Output: data4 `output/benchmarks/noise-ring-addition-v1`.
Result SHA-256: `7b242789eeaf863069eb7467d61e4316a916f5a7fa4763ed16f3196c22578e66`.


## 2026-11-12 — Enclosure test on the local ring (Claude session)

At the user's go-ahead, Claude (Fable 5.2) registered and ran `noise-ring-enclosure-v1`
to test prospectively the post hoc both-sides reading. Ring, system sizes 300/100,
parent populations regenerated bitwise to time 100, two cells inserted per population:
host copies on both sides (enclosed); one beside the host and one apart (one side);
coactive copies on both sides; untouched. Sites fixed from the fine step. Protocol,
forecast and four tests fixed first. One run, 347 s, one thread. Eligible 93/95.

Enclosed host not N-dominant at 300: 56/93 and 88/95; one side 0 and 0; coactive both
sides 0 and 0; untouched 0 and 0. Paired difference 0.60 ± 0.05 and 0.93 ± 0.03.
Lost member is the middle cell (56/56; 88/94). Still falling at 300 for size 300.
Forecast 40–60%: met at 300, exceeded at 100. All gates pass (step-size gap 0.022;
coarse 55/93 and 87/95; 19 band differences at time 100 reported, sites fixed from
fine). Light recount only (40 values match). System size uncalibrated.

No follow-up launched. Nothing committed.
[Assessment](noise_ring_enclosure_assessment.md), [method](noise_ring_enclosure.md).
Output: data4 `output/benchmarks/noise-ring-enclosure-v1`.
Result SHA-256: `dc56187cb231380fd5e974246aa97b5628e11d32de2b5ea9878862b72c6af0dd`.


## 2026-11-12 — Conditional stochastic enclosure numerical check launched

The two-day review verified the six stochastic study receipts and current source
copies; all 28 prior stochastic unit tests passed. Shared-removal reconstruction
identified two reporting corrections: noise-on/off converting sets overlap in
31 cells (285 versus 46 total, hence 254 noise-only and 15 off-only), so 239 is
a net count difference rather than attributable conversions. At system size 300
the instantaneous recovery ratio at time 120 is about 0.67, not complete recovery
within twenty units. Corrected current assessment prose without changing old
scientific outputs.

Registered noise-enclosure-numerics-v1 before any new scientific integration.
Select the first 24 original indices jointly eligible at system sizes 300 and
100: 0–17, 19–21, 23–25. All start from exact saved time-100 intracellular states,
ligand and fixed sites. Run clipped Euler–Maruyama at h=0.0025, h/2 and h/4 and
reflection at h/4 as an explicitly different boundary-policy sensitivity.
Retain untouched, enclosed, one-side and coactive-neighbor controls. Original
96-population host/added RNG streams preserve historical increments; independent
Brownian bridges split each h increment for refinements. This does not refine
the initial preparation or add independent developmental histories.

Record full state/ligand every unit, original ten-unit window readouts at 200/300,
per-cell/component boundary hits/corrections and ligand production/loss budgets.
Require historical replay <=1e-12; finest clip fraction differences <=0.125 and
mean normalized host G/N differences <=0.05; report reflection under the same
separate sensitivity limits. Effect direction is separately gated. No subset,
noise level, horizon, threshold or new method is added after outcomes.

Twenty focused tests pass, including kernel equality with historical arithmetic,
Brownian reconstruction/covariance, prefix-stream continuity, boundary correction
accounting, conserved short manufactured trajectories and an entire independent
saved-array audit fixture that honestly preserves a failed effect. Tamper and
false-summary rejection pass. Synthetic fixtures are not scientific trajectories.

Launched the automatic run/audit/report driver on one CPU thread into data4
output/benchmarks/noise-enclosure-numerics-v1. Outcomes remain pending. New sources
are under benchmarks/stage_response/noise_enclosure_numerics*.py; old producers
are unchanged. [Fixed method](noise_enclosure_numerics.md).


## 2026-11-12 — Conditional enclosure numerical study completed and assessed

noise-enclosure-numerics-v1 completes in 848.28 seconds (14.1 minutes), one CPU
thread. All 37 registered gates pass: conditional timestep agreement, boundary
sensitivity and effect direction. The independent saved-array reader passes all
718 checks; read-only rerun during review agrees. All 21 manifested files and
pinned parent/live/snapshot source hashes rechecked without mismatch. No failure
record. Figure visually inspected and copied unchanged to docs/images; immutable
receipts, including their pre-review visual flag, were not changed. No additional
integrations or parameter changes were performed during assessment.

At time 300, enclosed host loss is 17/24 at noise scale 300 and 23/24 at 100 for
all three clipped timesteps and finest-step reflection. Untouched, one-sided and
coactive-neighbor controls show zero host loss. All final host activity labels
agree individually. Enclosed four-band counts (N/G/coactive/other) are 7/1/15/1
and 1/4/18/1, so most losses are returns to coactivity rather than opposite-state
conversion. Finest clipped comparison has fraction difference 0.002315 and mean
normalized host G/N difference 0.000321; reflection comparison 0.002315/0.0000721.
No host loss-status disagreements at either registered time in those comparisons.
Maximum paired host-window G/N difference is 0.004205 (finest clips) and 0.001923
(reflection), a post-hoc continuous diagnostic rather than an additional gate.
Historical replay matches parent exactly. Maximum recorded relative ligand
budget residual 3.38e-14, active-cell transport-sum residual 1.78e-17.

Boundary corrections are present: finest clipped G hit rates in the enclosed
branch are 0.0207%/0.2338% at noise scales 300/100. Reflection changes corrections
without changing the host outcomes. This supports limited boundary sensitivity
of the tested response, not disappearance or physical correctness of projection.
Twenty preflight tests passed before execution.

Close this registered matrix. These are 24 paired reused preparations and zero
new developmental histories. Conditional response qualification does not validate
stochastic formation, calibrated molecular noise, precise switching rates,
biological identity or proportion homeostasis. Next mechanism study: matched
noise withdrawal and ligand-input controls to distinguish deterministic
destabilization from noise-assisted escape. No new jobs launched by this review.
[Assessment](noise_enclosure_numerics_assessment.md).
Output: data4 output/benchmarks/noise-enclosure-numerics-v1.
Result SHA-256: 238f7e7dace47ef7d1e73bfec6d18eac229fd2b5f0e31ce4f0ecac63f8346b4d.
Audit SHA-256: d64f7553f92acd611f2ef2fc3f1ec902ed981e5c1899b03fae828b21223ecde3.


## 2026-11-12 — Enclosure noise-withdrawal and host-input mechanism study launched

Registered noise-enclosure-mechanism-v1 before new scientific integrations.
Same 24 reused starts/sites and original population IDs, noise scales 300/100,
fixed published kinetics and time 100–300. Two workers execute steps 0.00125 and
0.000625 on the qualified parent's matched Brownian paths. No new preparation,
noise family, amplitude, duration, growth, mechanics, division or fit.

Each noise condition (continued or withdrawn globally from G/N/R after 100) has
eight branches: natural untouched/enclosed/one-side/coactive-neighbors; enclosed
and one-side self-replays; enclosed central host reading natural one-side input;
and one-side host reading natural enclosed input. Donors are simultaneous
natural references in the same noise condition. Only receptor input S changes,
never physical ligand F or mass. Full secretion/loss/conservative exchange
continues in all compartments. Withdrawal retains inherited stochastic state,
so deterministic switching would not establish a uniform-state instability.

Numerical acceptance requires exact self-replay and common starts/maps, natural
noise-on replay <=1e-12, finite physical states, ligand/transport budgets and
registered timestep agreement. Mechanism contrasts are separately scored: off
enclosed minus off one-side for deterministic response; on-minus-off enclosure
for noise assistance; natural enclosure minus one-side-input enclosure for
prevention; enclosed-input one-side minus natural one-side for sufficiency.
Substantial effects require >=0.25; all except deterministic response also
require >2 paired population SE. Mixed or null effects are not numerical failures
and do not authorize another sweep. Full activity bands, continuous G/N/R/E,
actual/input ligand and boundary diagnostics are retained.

All 31 focused tests pass (11 new and 20 previous numerical/formation/enclosure
tests). Tests verify same-condition/host-only input mapping, unchanged physical
ligand on first-step receptor intervention, exact historical natural arithmetic,
noise-off independence from future draws, exact shams, budgets and saved input.
A complete manufactured two-worker run with an intentionally non-solution parent
passes independent reconstruction while retaining its failed replay; favorable
false mechanism flags and altered artifacts are rejected. These fixtures are
not scientific trajectories.

Launched automatic integration/audit/report execution with two single-thread
CPU workers into data4 output/benchmarks/noise-enclosure-mechanism-v1. Both
workers are initializing/advancing and no failure record exists. All outcomes
remain pending; the run stops after the fixed two-step matrix. Old producers
and scientific outputs are unchanged.
[Method](noise_enclosure_mechanism.md),
[protocol](noise_enclosure_mechanism_protocol.json).


## 2026-11-13 — Enclosure noise/input mechanism study reviewed and accepted

noise-enclosure-mechanism-v1 completed in 1,076.48 seconds (17.9 minutes), two
single-thread CPU workers. All 16 numerical gates pass, including exact natural
noise-on parent replay and exact all-step self-replay. Independent reconstruction
passes all 233 checks; a read-only rerun during review agrees. All 22 manifested
files and pinned parent/live/snapshot source hashes match. No failure record.
The figure was inspected and copied unchanged to docs/images; immutable outputs
and automatic receipts, including the earlier false visual flag, were preserved.
No scientific integrations were repeated during review.

Both timesteps give enclosed host loss 17/24 (noise scale 300) and 23/24 (100)
with noise on. With all future G/N/R noise off, loss is zero at both scales.
Natural one-side, untouched and coactive-neighbor controls have zero loss under
both noise conditions. Enclosed hosts receiving one-side input show zero loss;
one-sided hosts receiving enclosed input reproduce 17/24 and 23/24. All final
individual host labels agree across steps. Noise-on enclosed band counts
(N/G/coactive/other) are 7/1/15/1 and 1/4/18/1; noise-off enclosed is 24/0/0/0.
Noise-assistance/rescue-on/sufficiency-on contrasts each 0.7083 +/- 0.0948 SE
and 0.9583 +/- 0.0417, meeting fixed criteria. Deterministic-response and off
replay contrasts are zero; those null mechanism criteria remain false.

Maximum cross-step readout fraction difference 0.002315; mean normalized host
G/N difference 0.000321; zero host loss-status disagreements at both assessment
times in every branch and noise condition. Maximum recorded relative ligand
budget residual 1.30e-12 and transport-sum residual 1.83e-17, below fixed limits.
Thirty-one focused tests had passed before execution.

Post-hoc saved-path inspection finds exact G/N/R/E tracking of the input donor
for both reciprocal replays, despite actual host F differences up to about
0.0197. This exactness is expected from identical host state, receptor input
and random increments: the model has no other context input. Treat replay as
a mediation/implementation control, not independent mechanistic prediction.
Global noise withdrawal removes both host and surrounding-cell fluctuations
and changes donor ligand history; it does not isolate host-intrinsic noise.
No deterministic endpoint switch is observed in this finite window, which does
not establish indefinite stability or an escape-barrier mechanism.

Close the matrix. These remain 24 paired reused stochastic preparations, zero
new developmental histories; no calibrated noise law, autonomous identity,
proportion homeostasis or biological lineage/shape claim. Next candidate: cross
host noise on/off with identical noisy versus noise-free input histories,
qualifying any signal replay approximation first. No new job launched.
[Assessment](noise_enclosure_mechanism_assessment.md).
Output: data4 output/benchmarks/noise-enclosure-mechanism-v1.
Result SHA-256: 9234546e89b698200bc01c25e0204ff4ae955cad226a5c30feb178089d53a906.
Audit SHA-256: 5139e756c4fcec77bbfbe7aa3bcbdfd6f7e522e1d2d9d3dcfd5db5d77c896cfc.


## 2026-11-13 — Host-noise by live-input crossover registered and launched

Registered noise-host-input-cross-v1 before new scientific integrations. Same
24 original IDs, inherited time-100 host states/sites, noise scales 300/100 and
paired Brownian paths. Two single-thread CPU workers run 0.00125/0.000625 to
time 300, with original ten-unit assessment windows at 200/300. No new
preparation, parameters, noise family, horizon, mechanics, division or fitting.

Natural enclosed and one-sided reference populations run with global expression
noise on/off, retaining full endogenous ligand production/loss and conservative
exchange. Conditional host probes cross reference signal history (noisy or
noise-free) with host expression noise (on/off). Every probe consumes its live
reference-host F at every old-time Euler substep, with no temporal interpolation
or feedback into the reference population. The two diagonal probes must match
their reference hosts exactly and are controls; new information is in the two
off-diagonal responses. Reference trajectories must reproduce the qualified
mechanism parent within 1e-12.

Noisy histories include the reference host's own noise and feedback as well as
neighbor effects; they may differ in mean/trend as well as fluctuations. Host
probes share original host Gaussian increments. Interpret this as a conditional
realized-input-history experiment, not independent environmental noise or a
neighbors-only knockout. Probes are feed-forward response calculations, not
additional secretors or replacement cells in a coupled tissue.

Registered signed contrasts: host-noise effect under each fixed input history;
signal-history effect under each host-noise flag; interaction; and enclosed
versus one-sided response for all four combinations. Resolved contrasts require
absolute fraction difference >=0.25 and >2 paired population SE. All bands and
continuous states remain visible; null/mixed results do not fail numerical
acceptance or authorize expansion. Fixed numerical gates cover starts/maps,
exact diagonal shams, parent replay, physical bounds, input maps, ligand
conservation and timestep agreement.

All 42 focused tests pass (11 new, 31 preceding). They verify reference/host
indexing, exact substep diagonals, lack of probe feedback, host-noise-off
independence from future draws under common input, shared signal across host
flags, signed/null contrasts, short manufactured budgets, independent full
saved-array reconstruction, false-contrast and tamper rejection. A complete
manufactured two-worker driver preserves its intentionally failed parent replay
while passing independent reconstruction. Those fixtures are not scientific
outcomes.

Launched automatic run/audit/report driver into data4
output/benchmarks/noise-host-input-cross-v1. Both workers initialize/advance;
no failure record is present. All outcomes remain pending. Old producers and
scientific outputs are unchanged; the matrix stops at the registered limits.
[Method](noise_host_input_cross.md),
[protocol](noise_host_input_cross_protocol.json).


## 2026-11-13 — Host-noise/live-input crossover completed and assessed

noise-host-input-cross-v1 completed in 411.71 seconds (6.9 minutes), two
single-thread CPU workers. All 16 numerical gates and 630 independent checks
pass. A read-only audit rerun agrees; all 24 manifested files and pinned
parent/live/snapshot source hashes rechecked without mismatch. Reference replay
and all-step diagonal probe controls are exact. No failure record or scientific
reintegration. Figure inspected and copied unchanged into docs/images; immutable
scientific receipts, including their pre-review false visual flag, preserved.

At time 300, enclosed host losses for scales 300/100 respectively:
noisy input plus host noise on, 17/24 and 23/24; noisy input plus host noise off,
19/24 and 13/24; noise-free input plus host noise on, 23/24 and 24/24; noise-free
input plus host noise off, zero at both. One-sided losses are all zero at scale
300; at 100 they are 2/24 in each off-diagonal condition and zero on diagonals.
Both steps agree on every individual host band at 200 and 300 and on all
registered contrast decisions. Fraction differences zero; maximum mean
normalized host G/N difference 0.002337. Maximum recorded relative reference
ligand-budget residual 1.19e-12; transport-sum residual 1.83e-17. Forty-two
focused preflight tests had passed before launch.

Host-noise effect under noisy input is -0.0833 +/- 0.1464 SE at 300 (unresolved)
and +0.4167 +/- 0.1191 at 100 (resolved). Under noise-free input it is +0.9583
and +1.0 (resolved). Enclosed difference-of-differences is -1.0417 +/- 0.1409
and -0.5833 +/- 0.1191 (resolved); these contrasts range [-2,2] and are not
probabilities. Do not infer a simple additive noise mechanism.

Off-diagonal endpoints differ from natural coupled tissue: enclosed noisy
input/no-host-noise bands (N/G/coactive/other) 5/17/1/1 and 11/11/2/0; noise-free
input/noisy-host bands 1/23/0/0 and 0/24/0/0. Natural noisy diagonals remain
7/1/15/1 and 1/4/18/1. Probes do not regulate their own signal through secretion;
do not call their G-dominant fraction a coupled-tissue differentiation rate.
Noisy histories include donor-host transition feedback as well as neighbor
noise and differ in mean/trend, not only variance. Post-hoc saved-input means
over 281–300 are 0.0741/0.1031 (noisy/noise-free, scale 300) and 0.0636/0.1031
(scale 100); first twenty-unit means are much closer. These are explanatory
diagnostics, not registered gates or causal temporal attribution.

Close the fixed matrix. Same 24 paired reused preparations, zero new developmental
histories, no calibrated noise, biological identity or proportion homeostasis.
Next use saved paths to align donor/probe transitions with input changes,
separating early triggers from late secretion-feedback consequences before
another integration. No new jobs launched by this review.
[Assessment](noise_host_input_cross_assessment.md).
Output: data4 output/benchmarks/noise-host-input-cross-v1.
Result SHA-256: 21b9fbcd1f01eabb419fb07a9501541ca2ed4590bdb5cfd1b6b7852673c5a404.
Audit SHA-256: 9138cf05c9eab5286ddbe48d7d926f985e8a8ed26579655ec0b86323fcf023af.

## 2026-11-13 — Saved donor/probe/input timing completed and assessed

Completed the authorized next analysis without new integrations. Fixed the
timing protocol before calculating events; parent endpoint outcomes and input
means were already known, so this remains exploratory. Reused the same 24
paired stochastic preparations, two noise scales, two contexts and both saved
timesteps. No new developmental histories. Primary events require five
consecutive saved samples outside the original N band or beyond a 5% marker;
report all fixed 2.5%/10% marker and three/ten-sample dwell sensitivities.
Store start intervals separately from confirmation times. Union timestep
intervals before ordering; keep censored/inconsistent cases in denominator 24.

Ten manufactured tests passed before execution. The producer calculation took
0.7424 seconds, excluding auditing/rendering. All 17,924 independent plain-loop
reconstruction checks pass, including a read-only audit rerun. It reconstructs
960 event records, 3,360 joint-step order records, phase windows, sampled rate
balances, CSVs and hashes, without importing producer analysis or integrating.
All 15 manifested files and pinned parent/live/snapshot hashes verified. Both
figures visually inspected and copied unchanged into docs/images. Immutable
receipts retain their pre-review false visual flag; parent arrays unchanged.

Primary enclosed noise-free-probe versus noisy-donor order: probe first 12/24
at each scale, donor first zero; at scale 300 twelve pairs are censored, while
at 100 eleven are censored and one overlaps. Median probe leads among observed
pairs are 42 and 35 units, not universal response times. Input divergence
precedes donor band departure in 16/24 and 22/24 at scales 300/100; one reverse
pair at each, seven/one censored. At a 10% marker, these become 9/24 and 16/24,
with eight/seven reverse pairs. Do not infer a unique signal-first sequence.
Source decline and molecular changes can precede categorical departure.

Input falling below its own starting level follows donor departure in all
17/17 and 23/23 jointly observed primary pairs; seven/one censored. Direction
holds across all five settings. Before/after windows show lower source and
input, with inward exchange partly compensating. These are instantaneous
saved-state rate evaluations, not integrated budgets or secretion knockouts.
The replay therefore carries early differences as well as later donor-feedback
consequences; donor feedback may already act before its band departure.

At scale 100, fourteen deterministic probes ever sustain a departure versus
thirteen outside the registered late endpoint band: original population 6
returns. This does not revise the endpoint assay. Six primary observed event
times differ between steps (maximum nine units), despite event-presence
agreement. Across sensitivities, one presence disagreement and a maximum
44-unit timing difference occur (one-sided secretion marker). Interval unions
retain this uncertainty; no exact-onset convergence claim.

Close the analysis. Candidate next experiment is early-only versus late-only
input replay with full-history and noise-free controls, requiring a registered
switch rule and signal handling before integration. No new simulation launched.
No calibrated noise, causal neighbor-only initiation, autonomous identity,
proportion regulation or experimental validation claim.
[Assessment](noise_transition_timing_assessment.md),
[method](noise_transition_timing.md),
[protocol](noise_transition_timing_protocol.json).
Output: data4 output/benchmarks/noise-transition-timing-v1.
Result SHA-256: 44dd5851fe686f8fa1bb59e8037044cf069c5be08eeec433fc2fe57eaae46fd2.
Audit SHA-256: 6c17ad9b4e4775ced895ccc7f61059f53af9a899594fe7a44213536aa7c63b88.

## 2026-11-13 — Fixed-midpoint input-window experiment registered

Authorized next test: equal-duration early-only versus late-only noisy-reference
input, with full-noisy/noise-free controls. Fixed switch at t=200 on the original
t=100–300 window, before window-probe integrations. Same 24 preparations,
topologies, noise scales, paths and two timesteps; deterministic hosts throughout.
Both restricted schedules receive 100 units of noisy input. References retain
full ligand dynamics; probes cannot feed back. Replacement changes the selected
signal without resetting state. Early-only has a 100-unit noise-free chase at
300; late-only is still on exposure, not a comparable retention measurement.
This midpoint does not isolate input before versus after donor transition.

All 21 focused preflight tests pass (ten new and eleven preceding) in 9.10 seconds.
They cover original host mapping, integer switch semantics, exact pre-switch
shams, switch continuity, old-time versus instantaneous input, parent deterministic
control replay, no probe feedback, signed/null contrasts, independent full saved
reconstruction, false-result/tamper rejection and complete two-worker driver
execution preserving a manufactured parent-replay failure. Fixtures are not
scientific evidence. Numerical gates and paired effect flags fixed separately.

Scientific output reserved as data4 output/benchmarks/noise-input-window-v1.
No additional histories, kinetic fitting, switch sweep or time extension.
[Method](noise_input_window.md), [protocol](noise_input_window_protocol.json).

## 2026-11-13 — Fixed-midpoint input-window study completed and assessed

noise-input-window-v1 completed in 413.59 seconds (6.9 minutes), two single-thread
CPU workers, followed by independent audit/rendering. All 19 numerical gates and
1,751 independent reconstruction checks pass; a read-only audit rerun agrees.
All 25 manifested files and pinned parent/live/snapshot source hashes rechecked.
Figure inspected and copied unchanged into docs/images. Immutable scientific
receipts retain their pre-review false visual flag. No failure record; parent
scientific sources and arrays unchanged. The 21 focused tests passed preflight.

At 200, enclosed full-noisy and early-only deterministic probes have 14/24 host
N-band losses at each scale, while noise-free and late-only have zero. At 300,
losses (scales 300/100) are full-noisy 19/24 and 13/24; noise-free zero; early-only
17/24 and 14/24; late-only 8/24 and 1/24. Both restricted noisy-input windows
have duration 100; early-only has a 100-unit noise-free chase at the endpoint,
whereas late-only is still on exposure. All fourteen early-only departures at
the switch are outside N at the final window at each scale; three additional
scale-300 probes depart by the final readout. Early-only final departures are
all G-dominant, not the mostly coactive natural noisy-host endpoints.

Enclosed early-minus-late fraction differences are +0.3750 +/- 0.1320 paired SE
at scale 300 and +0.5417 +/- 0.1039 at 100; both resolve under the fixed rule.
Late-minus-noise-free resolves only at 300 (+0.3333 +/- 0.0983 versus +0.0417
+/- 0.0417 at 100). Early-minus-full is unresolved at both scales; do not claim
equivalence. All scale-300 one-sided losses are zero; at 100 their final counts
are full 2/24, noise-free 0/24, early 1/24, late 1/24. One-sided contrasts do not
resolve. These small responses remain reported.

Both timesteps agree on every individual band at both readouts and every
resolved-contrast flag. Fraction differences zero; maximum normalized mean G/N
difference 0.0023364. Parent reference and deterministic control replay exactly
match; all-step pre-switch shams and saved input selection are exact. Maximum
relative ligand budget residual 1.18e-12, transport-sum residual 1.82e-17.
Switch-state and before/after input records pass reconstruction; no state reset.

This shows first-half input can leave a retained conditional response after
replacement, not autonomous identity or fully coupled tissue memory. Histories
include donor feedback and different means/drifts as well as fluctuations;
the fixed midpoint does not isolate donor pre-/post-transition phases. Probes
cannot reduce reference secretion when they become G-dominant. Same 24 paired
reused preparations, zero new developmental histories, uncalibrated noise/time.

Close the window matrix. Candidate next control restores host-to-ligand feedback
from a matched probe profile/local ligand state, with tissue initialization and
source matching registered before integration. Natural t=200 noise withdrawal
alone would not isolate that effect because earlier host noise/states differ.
No additional follow-up launched.
[Assessment](noise_input_window_assessment.md).
Output: data4 output/benchmarks/noise-input-window-v1.
Result SHA-256: 386d37d016beb07524d519e29a6ea84700316c29f60708081fa7115f24e98f0e.
Audit SHA-256: f980307a18ef1deadd00d98bce6f9d441f4a5710f300cbdb415b7b12d6a9dfd3.

## 2026-11-13 — Matched host-secretion feedback restoration registered

Authorized next test restores the retained early-only probe's own secretion in
the finite dynamic tissue. At each original timestep, initialize from the
noise-free reference tissue at 200. Transplant the early-only host G/N/R/E into
both source-replay and feedback-restored branches; preserve identical ligand,
neighbors, alive masks and contact maps. Source replay borrows the simultaneous
native-sham host q(N); restoration uses the transplanted host's own q(N). All
other sources remain local and dynamic; all future expression noise is off.
Native sham is unmodified and has a different host state, so is a reference
control rather than the matched causal comparison. No prescribed ligand input.

Fixed horizon 200–300, ten-unit G/N windows at 250/300. Primary paired contrast
is restored minus replay G-dominant fraction; outside-N fraction is secondary,
with all four bands and parent-window subsets reported. G-to-coactive conversion
must not be misreported as N recovery or retention of the original profile.
All 24 reused preparations stay in primary denominators; no fresh histories.
No fitting, source ramp, new noise, mechanics, divisions or horizon expansion.

All 32 focused tests pass (eleven new and 21 preceding) in 17.43 seconds.
Preflight exposed a reader distinction: a deliberately failed budget gate must
remain a numerical failure while the independent reconstruction can pass. The
reader now checks sampled residuals against recorded maxima and reconstructs
the numerical verdict separately; the manufactured failed-gate test passes.
No scientific integration preceded that repair. Tests cover exact matched
transplants, source-only intervention, neighbor propagation, budgets, null
native-state transplant, signed effects, complete independent reconstruction,
false-result/source/parent rejection, exact complete-driver replay and refusal
to overwrite existing artifacts.

Output reserved: data4 output/benchmarks/host-secretion-feedback-v1.
[Method](host_secretion_feedback.md), [protocol](host_secretion_feedback_protocol.json).

## 2026-11-13 — Matched secretion-feedback restoration completed and assessed

host-secretion-feedback-v1 completes in 254.41 seconds (4.2 minutes), two
single-thread CPU workers, followed by audit/rendering. All 19 numerical gates
and 382 independent reconstruction checks pass; a read-only audit rerun agrees.
All 24 manifested files and parent/live/snapshot source hashes match. Figure
inspected and copied unchanged into docs/images. Immutable receipts retain the
earlier false visual-review flag; no failure record or parent modification.
All 32 focused tests passed before scientific integration.

Experimental branches match every host/tissue/ligand state and contact at 200;
only host source q(N) differs (native-source replay versus own-state source).
No prescribed F, state reset, new noise, mechanics or divisions. All cells and
finite ligand evolve. Native state/F and source-replay host sampled states/shared
final window match their parent exactly. The replay F and nonhost environment
match the native control exactly throughout, as expected from these equations.

Enclosed counts at 300 in N/G/coactive/Other order (scales 300 and 100):
native [24,0,0,0] at both; source replay [7,17,0,0] and [10,14,0,0]; restored
[9,0,1,14] and [10,0,0,14]. Restored-minus-replay G fraction is -0.7083 +/-
0.0948 paired SE and -0.5833 +/- 0.1028; both resolve under the fixed rule.
Outside-N contrast is -0.0833 +/- 0.0576 and zero; neither resolves. All fourteen
original enclosed departures remain outside N at both 250/300 in the restored
branch, classified Other. Among originally G-dominant hosts (13/12), all are
Other after restoration and all are G under replay at both readouts. At scale
100 one-sided replay has one G host and restoration one coactive host; at 300
all one-sided hosts stay N. No one-sided categorical contrast resolves.

Continuous profiles prevent an identity-erasure interpretation. Originally G
hosts average normalized G/N 0.9582/0.0150 under replay but 0.7964/0.1127 and
0.7902/0.1193 under restoration. Native counterparts are about 0.025/0.960.
Restored ranges G=0.776–0.800, N=0.109–0.135 sit just outside fixed G cutoffs
G>=0.8 and N<=0.1 while retaining strong G bias. Other is a residual band,
not a new identity. The continuous change is real, but the zero-G label
amplifies its categorical appearance. Do not report complete N recovery.

Post-outcome descriptive final-step rate reconstruction for the original G
subset gives host F replay/restored 0.10312/0.05452 and 0.10313/0.05419;
own restored sources 1.84e-6/2.37e-6, versus replay approximately 0.0095.
Restored inward neighbor flux 0.004496/0.004468 nearly balances degradation
0.004498/0.004470. These are instantaneous saved-state diagnostics, not
integrated flux budgets, a necessity knockout or extra registered effect gate.

Both steps agree on every individual band and contrast flag at both readouts.
Fraction differences zero; maximum normalized mean G/N difference 0.0004959.
Maximum relative ligand budget residual 1.29e-12; transport-sum residual
1.82e-17. Source mapping and all-step replay environment discrepancy zero.
The independent reader reconstructs sampled source laws/last ligand updates,
transplants, conservation, subsets, readouts, gates and provenance without
importing producer analysis or integrating.

Same 24 paired reused families, zero new developmental histories; reference
noise labels describe inherited starts, not active noise here. Native and
restored branches obey the same fully coupled equations but retain different
profiles over this interval. They are candidates for coexisting network states,
not certified attractors or autonomous identities. No natural-development,
inheritance, shape or experimental validation claim.

Close the source matrix. Candidate next check is steady-state residual/root
and full chemistry–ligand Jacobian stability analysis for native/restored
endpoints, before another long simulation. No follow-up launched.
[Assessment](host_secretion_feedback_assessment.md).
Output: data4 output/benchmarks/host-secretion-feedback-v1.
Result SHA-256: f940d7f5586f1e2bcf677521dc4c77426c09e3e86ccd471cfeddd9bbfef719a2.
Audit SHA-256: 5f0b40af72ad9e4b606360de5a6070271e01a893993730a922c6065b4c8c08f3.

## 2026-11-13 (Claude session): noise-free threshold scan `enclosure-fold-v1`

Reviewed the five enclosure follow-up studies (`reviews/2026-11-13-enclosure-mechanism-chain-review.md`).
A scratch constant-input scan put the one-cell threshold within 0.05% of the
saved enclosed input, so I registered a deterministic scan (protocol SHA-256
27d3194c..., forecast inside, six tests) at 19:41 and ran it: one-cell
thresholds by bisection, then 19 downward conductance sweeps on circulant
graphs of degree 2, 3, 4, 6 with k N-dominant neighbours, BDF and Radau.
351 s, 17 gates pass, correspondence with saved inputs passes.

Result: threshold 0.103155; G-dominant state kept down to 0.0533. Ring host
with both neighbours N-dominant is never lost between 0.25 and 2.0 times the
reference conductance. It is within 1% of the threshold over 0.775 to 1.2 and
passes it smoothly below about 0.95. Higher degree with fixed per-edge
conductance puts a fully surrounded host 5 to 9% below threshold. Forecast of
deterministic loss just below the reference conductance was wrong; so were
the k=1, k=0 and higher-degree loss forecasts. Result SHA-256 c100ff81....
[Assessment](enclosure_fold_assessment.md). Nothing committed; no follow-up launched.

## 2026-11-13: registered coupled identity state map

After the identity-direction review, registered `identity-state-map-v1` before
new calculations. No source/loss fitting or biological datasets. Exact stationary
R/E elimination supports bounded 7×7/13×13 single-cell root discovery; stability
uses all four dynamic variables. All partitions of sixteen cells into up to three
profile groups, five explicit source/loss variants, two seed panels, and complete
shared-pool eigenmodes are fixed. Full native/restored endpoints for all 24 reused
preparations and both steps are polished separately. Discovered roots, unresolved
seeds, band descriptions and stability are separate outputs; finite search is
not an exhaustiveness proof. Uniform roots also receive matched-exchange ring
and degree-six initiation spectra. Held-out data remain closed.

Preflight: 26 tests pass across the new state-map, prior fold and host-secretion
feedback tests. This includes exact elimination, analytical/finite-difference
Jacobians, grouped/full eigenmode correspondence, within-group unstable modes,
bifurcation versus classification, and independent rate reconstruction.
Bounded spot checks recover five fixed-input roots (three stable) and stable
mixed shared-pool states; one actual restored endpoint is close to a stable root.
These implementation checks do not replace the complete study/audit.
[Protocol and limits](identity_state_map.md).

## 2026-11-13: coupled state map completed and qualified

`identity-state-map-v1`: 158 ligand inputs, 30 integer partitions × five
source/loss settings, 64 fold searches and 384 reused full-population endpoint
roots. First attempt 353.88 s; corrected source-archive replay 354.98 s, four
CPU workers, single-thread BLAS. All 29 focused tests pass. Eight numerical
checks, 68 independent checks, read-only audit repeat and 394 separate
coverage/pairing checks pass. All 28 manifested files and source/parent hashes
match; both PNG figures viewed and copied unchanged into docs.

The original source archive overwrote the model with an equally named runner.
Its 65/66 passing audit and one failed source check are retained. The repair
uses repository-relative archive paths; no numerical model or protocol changes.
Registration, single-cell/mixture/fold/endpoint files and scientific summaries
reproduce exactly. Both attempts have terminal status.

Reference coefficients admit stable self-consistent N/G allocations 7/9 through
14/2, including 8/8. Multiple allocations are possible; no unique ratio or
reachability is inferred. Stable uniform coexpression remains at F=0.05854575,
g=0.43615, n=0.80857 on shared, ring and degree-six matched-exchange graphs.
All saved native/restored endpoints polish to nearby stable roots. Refined-step
enclosed distinct pairs are 15/24 and 14/24; one-sided pairs 0/24 and 1/24.
The parent timestep roots agree to 1.92e-15. Same 24 reused families; no new
histories, biological identity, autonomous memory or developmental claims.
Mixture coverage disagreements and rejected seed solves remain explicit.

Close the enclosure/source matrix. Next question is how a coexpressing
progenitor exits its stable state at fixed kinetics, separating finite initial
heterogeneity from ongoing fluctuations and transport. No follow-up simulation
is launched; experimental observation mapping and held-out data remain closed.
[Assessment](identity_state_map_assessment.md).
Output: data4 output/benchmarks/identity-state-map-v1-provenance-recovery.
Result SHA-256: 75c32b43fcb3919d77050da90c0e6139838cbcdb665a7a6a076d08661b72d3b5.
Audit SHA-256: cf7c87644a0ffd1cec5df5576e74eb062ac5559a525ee45d9b4a1c06be93f739.

## 2026-11-13: registered progenitor-formation assay

`progenitor-formation-v1` follows the qualified state map. Start at its stable
endogenous coexpressing root. Cross mean-preserving initial spread alpha
0/0.25/0.75 with expression noise off/Omega300/Omega100, on shared/ring/degree-six
transport (matched total local exchange). Twenty-four random preparations;
all conditions paired. Initial G/N/R means are exactly unchanged and no cell
starts in either strict opposing band. ERK and finite ligand remain dynamic.
Noise ends at 100, followed by a noise-free chase to 200. No source fitting,
geometry, division, experimental data or new developmental histories.

Read ten-unit means at 50/100/150/200; distinguish opposing pattern, nearly
resolved pattern, same-preparation retention and individual-cell transitions.
Paired h=.00125/.0025 Brownian paths, full budgets/correction records, and fixed
BDF/Radau references for preparation IDs 0/1. Four six-preparation workers;
sparse time recording avoids geometry/checkpoint memory costs. Stop after the
fixed matrix; failures/negative results remain reported. [Protocol](progenitor_formation.md).

Preflight: 17 tests pass (5.37 s), covering exact initial mean/bounds, absence
of initial opposing band cells, conservative matched exchange, array/reference
drift and Jacobians, stationary two-profile positive control, paired Brownian
increments, noise-stop/readout timing, corrections, complete short execution
and independent audit, plus deliberate summary corruption detection. Existing
noise-law and source-snapshot tests pass. No full formation outcomes were
examined before registration. Launch scientific calculation to the user-selected
data4 output/benchmarks/progenitor-formation-v1 folder.

## 2026-11-13: progenitor formation completed and qualified

`progenitor-formation-v1`, fixed before full outcomes: 27 initial-spread/noise/
transport conditions ×24 paired random preparations ×two Brownian-paired
steps, plus 36 BDF/Radau references. Full dynamic G/N/R/E and finite ligand;
noise ends at 100 and the chase ends at 200. Four CPU workers; 330.82 s.
No empirical data, source fitting, geometry, division or new developmental
histories. All 17 preflight and 3 supplementary synthetic readout tests pass.
All 51 numerical and 688 independent checks pass, including a read-only audit
repeat. All 41 manifested files and parent/live/snapshot hashes verified;
three figures inspected and copied unchanged into docs.

Larger initial heterogeneity alone yields N/coactive mixtures in 24/24 on
each context, without an opposing strict N/G pattern. Omega300 also yields no
retained opposing patterns. Omega100 yields shared retention 17/24,19/24,18/24
for alpha0/.25/.75, versus ring1/24,2/24,5/24 and degree-six zero. Pattern
retention is observed at 100/150/200, not unchanged single-cell behavior. In the
fixed strongest shared arm all 147 N-band and 70 G-band cells at 100 retain
their bands at 200; the original tissue/signal context remains present.
Shared final coactive fractions remain 35–41%; full N/G resolution occurs in
only one strongest-spread shared preparation. Same-cell autonomy and
biological identity remain unestablished.

Fine/coarse mean fractions differ by at most .0026042 and mean normalized
G/N by .0009512; thirteen individual cell-band entries differ, but no retained
preparation or effect flag differs. Ligand-budget max 4.92e-13; transport-sum
max 1.65e-17. Deterministic-reference difference 7.25e-6; BDF/Radau 6.43e-9.
Whole-run projection-hit maximum 0.5424%, normalized correction rate 2.204e-4.

Post-outcome descriptive diagnostics (no new criteria/roots/runs) match all
216 shared endpoints to the prior stable-state catalog within 2.35e-4, allowing
cell permutations. All strong-noise shared final ligand values remain within
the prior coactive-branch interval. Initial mean secretion rises 0.686%/6.179%
at alpha.25/.75 despite exact gene-mean matching; that nonlinear source
response is part of the perturbation, not separately isolated.

Close the matrix without increasing noise/amplitudes to select a preferred
ratio. Next register one common-state shared-to-local continuation from the
alpha0/Omega100 time 100 state, all 24 preparations, full chemistry/ligand, no
noise and a shared sham. This separates formation from maintenance before
functional opposing-cue tests and division. No follow-up job launched.
[Assessment](progenitor_formation_assessment.md).
Output: data4 output/benchmarks/progenitor-formation-v1.
Result SHA-256: 3705a9d1b0c2d5c67790299f9979f0cdad4e359acceb271594c2fb6c8db12005.
Independent audit SHA-256: 1f1a0684aee9f3f7861433809212d5a7e8a774137f6f6d4b0681d1301cc38314.

## 2026-11-14: localized instruction and one bounded numerical confirmation

Registered a five-arm single-target challenge on all 24 qualified geometric,
capacity-noise 32-cell endpoints from growing-local-formation-v1. Common strict
G/N source-window tags from both inherited clocks select lowest-index low/high
targets before outcomes. Every source keeps its own raw GNRE/F, counters and
original ligand origin; no averaging. Pulse 0–50, withdrawal/hold through 150;
ten-unit readouts 50/100/150. Full local ligand and unforced neighbors evolve;
fixed conservative ring, no new noise/division/mechanics/zygote histories.
Four single-thread workers; vectorized RHS and separately evaluated sparse
analytic Jacobian; bounded-memory saved-case readers. Original preflight 31
tests pass.

Original 480 cases/960 segments finish in 99.51 s but fail the unchanged normalized
BDF/Radau path limit: 2.227873e−6 > 1e−6. Independent reconstruction (26,310 checks
and 1,935 numerical gates) identifies the same sole failure: both source clocks
of preparation 18/high_hold, unforced cell 0 G/R delayed transition around 119 (target 1).
Saved states remain finite. Preserve the complete 519-file inventory and logs;
read-only repeat and deliberate false recovery-count rejection pass. Original
run remains unqualified.

After documenting this failure, separately register one full 480-case numerical
confirmation. Same physical cases/targets/observations/gates; only both solver
tolerances tighten from 1e−9/1e−11 to 1e−11/1e−13. New preflight 23 tests pass
(overlapping original coverage). All 519 original files and nine provenance pins
verified. Refined run 208.58 s; all 1,935 producer gates, 28,986 independent checks
and 1,935 reconstructed gates pass. Path 1.03468e−8, window 5.29834e−10,
budget 5.02484e−14, zero solver decision differences. No old/new categorical,
source-response or joint-intersection decisions change. Original three and
refined one SciPy BDF internal warnings remain; no case-linked explanation
is established. No further numerical rescue is launched.

Qualified outcomes: both cues effective in 24/24; stable target shams and sustained
held responses in 24/24 both directions. Original-profile recovery 0/24 in either
direction. G→N opposite persistence 24/24 at both later windows; N→G 16/24,
with two coexpressing and six Other nested under eight unresolved. Other lies near strict G
thresholds, not new identities. Selected targets agree across source clocks,
but nonselected cell 8 in preparation 11 retains an inherited alternative profile (15
band entries over three windows and five arms; max all-cell normalized GN difference 0.944709).
Final indirect non-target band changes in 12/24 low and 15/24 high preparations
show why unforced neighbors are not chemically fixed controls.

Close the challenge. This is finite-window local-cue plasticity in a connected
population, not autonomous identity, permanent commitment or a localization
effect isolated from the older 16-cell/shared-pool global assay. Same 24 reused chemical
preparations throughout; zero new histories. Three qualified figures inspected;
full raw paths, audit and assessment retained. [Assessment](local_profile_challenge_assessment.md).
Output: data4 output/benchmarks/local-profile-challenge-accuracy-v1; original
failed data remain in local-profile-challenge-v1.
Qualified result SHA-256: ae881b112dba6abab6b7f9862b37f8a8a4409da42873541c2271ae991a47a8bc.
Qualified audit SHA-256: f3fd1fbf5045f344f4090cf385d821288ce3dd6cd5d97185fdd9ddb0c723d2c9.


## 2026-11-14: conditional cell-intrinsic memory in isolated formed profiles

Before new transfers, fix the 12-context/variant matrix, targets, receptor
input, kinetics, horizon and memory/response hierarchy. Source-only precheck
passes 577 checks including all 543 parent files. It proves no stationary strict
G state is possible in unchanged closed isolation, and identifies the
production-capacity confound in both no-autoactivation strict bands.
Twenty manufactured/preflight tests pass; freeze 13 scientific files.

Run 2,304 cases/6,912 segments, four single-thread CPU workers, BDF and Radau
rtol1e-11/atol1e-13. Same 24 reused chemical preparations, both inherited
sources, one preselected strict G/N pair each; zero new zygote histories.
Wash F to original progenitor S0, preserve native GNRE, start fresh cell-only
amount counters. Endogenous ligand evolves in all contexts; common/blocked
reception is explicitly overridden, not a physical bath model. No neighbors,
noise, transport, growth, mechanics or division.

All cases complete in 371.78 s including summary. All 6,926 producer gates,
365,148 independent checks and ten independent numerical gates pass. Path
3.01495e-9, GN window1.60943e-10, maxrelativebudget7.35422e-15; zero solver
or inherited-source categorical disagreements. Read-only audit repeat matches;
temporary false robust memory count is detected and original files unchanged.

Common input: 24/24 selected pairs retain distinct stable G/N roots and recover
after mix10, R/E reset and common weak pulse. Pulse contrast .0308133 exceeds
.01; largest later GNRE pulse/native discrepancy1.66e-7. Native new dominant
production182.64–202.99 initial amounts; linear-loss old-stockbound1.38e-87.
Autocrine origins merge to progenitor-like C, blocked origins to N, no-auto
origins to one intermediate root, all24/24 in each context. No-auto band loss
is not the evidence; continuous same-root merging is. Its pulse-return0/24
reflects unperceivedF endpoint distance4.27e-5>1e-5, while intracellular GNRE
recovers within .000731 and roots agree. Do not call that reprogramming.

Positive conditional intracellular storage is compatible with earlier strong
cue rewriting. It is not signal independence, closed-cell self-maintenance,
biological lineage function or proof that the imposed multistable architecture
emerged. Stop the fixed battery; no post-outcome dose/time/kinetic expansion.
Three qualified figures reviewed. [Assessment](intrinsic_memory_assessment.md).
Output: data4 output/benchmarks/intrinsic-memory-v1.
Result SHA-256: 344a19f55a7572007307bd4daa0a20a91952977f8c66e99b374616603cc7cf0e.
Independent audit SHA-256: 52788f23b946a635f4a1af227baad00236426dbc17660eac360c1d41038912a4.

## 2026-11-14: conditional memory through one conservative graph division

Fix the full eight-arm protocol before new outcomes: common supplied reception
versus local endogenous ligand, undivided 32 versus split 64 at elapsed50,
sham versus adverse selected-family reception pulse 100–110. Reuse the same 24
chemical preparations, both raw source clocks, original capacities, selected
G/N targets and complete ligand accounting. No wash, averaging, new source
selection, noise, mechanics, growth or independent zygote histories. Source-only
precheck verifies 543 source and 2,356 memory-reference files. Eighteen focused
preflight tests pass; freeze 14 scientific files.

At 50 split every mother into .45/.55 capacities, equal G/N/R amounts, copied
E/F concentrations. G/N/R concentration perturbations are +11.11%/−9.09%;
all maternal amount proxies and ligand amount conserved. Rebuild the local
conservative ring from actual daughter widths. Gene measurement counters start
a declared post-50 epoch in both count arms; global ligand origin/counters never
reset. No clipping at old production normalizers. This is a prescribed graph
split, not physical cytokinesis or a pure cleavage intervention. Follow every
descendant of the two selected mothers, not identity in all 64 cells.

Four single-thread CPU workers complete 768 trajectories/3,072 segments in
338.58 s including summary. BDF/Radau rtol 1e-11/atol 1e-13; all 4,624 producer
checks, 456,063 independent checks and 14 independent numerical gates pass.
Maximum path 8.11574e-8, GN window 3.34351e-8, gene budget 5.89480e-15,
ligand budget 4.86587e-14, division amount error 4.44089e-16; no solver or
source categorical disagreement. Read-only repeat and temporary false positive
count challenge pass, original report restored exactly, zero extra integrations.
All frozen sources and parent inventories unchanged. Two SciPy BDF internal
subtract warnings remain in the log, without an established case-linked cause;
saved sampled/accepted states and numerical gates pass.

Qualified outcome: every tracked G/N descendant passes regenerated retention,
mother agreement and late pulse–sham return in all 24 preparations, both sources,
both count arms and reception contexts. Local divided new dominant-marker
production G 134.02–170.67, N 134.99–165.11 post-event initial amounts; passive
old-stock bound e^-150=7.18e-66. Primary Radau maximum late mother GN RMS .02630
<.05 and pulse–sham GNRE 8.57e-6 <.01. Common-input endpoint GNRE returns to
previously certified intracellular roots (max primary Radau distance 2.74e-14).
Those root certificates do not certify local-network attractors.

Strongest joint criterion 24/24 common, 21/24 local at both counts. Local
preparations 11/16/19 have challenge contrast below .01 while retaining memory.
Effective divided G-family displacement 48/48 common daughters and 42/48 local
daughters (24/24 and 21/24 nested preparation families). N-family displacement
0/48 in either context: N partition repair/regeneration is positive, but do not
claim recovery from an individually resolved N signaling challenge. G and N
receive opposite gains (.95/1.05), so challenge contrast does not establish
different responses to an identical input; that separate result belongs to
the previous common-pulse assay. No post-outcome amplitude rescue.

Independent scientific and numerical readers and actual figure QA support
conditional heritable regulatory memory through one prescribed division.
This does not establish closed-cell self-sufficiency, all-cell lineage
resolution, physical movement, multigeneration inheritance, a fresh-zygote
cohort or calibrated biological function. The published multistable circuit
architecture is an assumption, not a new emergent theory. Close the fixed
battery without dose/time/kinetic expansion. [Assessment](division_memory_assessment.md).
Output: data4 output/benchmarks/division-memory-v1.
Result SHA-256: e294ed99446903c0037c6e265bba684f397977aae34d236e421e28a1c1c66f27.
Independent audit SHA-256: 035f1a9b76f139a0c6dd506395a0f9fcd78121047c1c2c5c53eb87123f553674.

## 2026-11-14: fresh formation to common-environment memory through two divisions

Fix the fresh-identity-v1 registration, unchanged published kinetics, four new
noise seeds and independent bridge seeds, both source clocks, three supplied
input values, two divisions and the full criterion before new cohort outcomes.
Twenty-four new chemical preparations start with sixteen identical coexpressing
progenitors, no preassigned identities, reception biases or selected G/N targets.
These are not independent zygote-derived histories. Thirty-three preflight tests
and 74 source-only precheck checks pass; freeze 21 scientific files. Prior
division-memory sources and all pinned parent inventories remain unchanged.

Formation uses full finite shared ligand and declared uncalibrated expression
noise at Omega = 100 over 0–100, then no noise through 200, with matched
noise-off controls. Brownian-paired steps 0.000625/0.00125 preserve the
stochastic path relation. Formation gates pass before lineage production.
Retained opposition is 13/24 at both clocks; window-based opposing counts at
100/150/200 are 13/15/15. Nearly resolved counts are 3/4/4; noise-off opposition
is 0/24. All 384 mothers at 200: 146 N, 58 G, 180 coexpressing, zero Other.
Stable strict origins through all three windows: 143 N + 50 G. Eleven late
strict origins remain outside that conditional subset. No individual
source-band disagreement occurs at the registered windows.

Transfer every cell with its own GNRE/F, without washing, to
S0 = 0.05854575468468396, low = 0.056 and high = 0.100 for 100 units,
then S0 through elapsed 200. Each input applies identically to every origin.
Own F secretion/loss evolves but reception is overridden: an idealized
receptor-input control, not a physical bath or endogenous post-transfer
signaling. Cross undivided 16 with conservative 16→32→64 splits at 50/125;
capacities split 45:55, gene amounts equally, E/F concentrations copied.
Preserve global ligand budgets. Gene measurement origins and cumulative
production/loss start at transfer and are allocated at births without resets.
No growth, movement, mechanics or new noise follows transfer. Twelve canonical
naive paths are deterministic controls, not another 24 replicates.

All 588 adaptive paths / 2,352 segments finish using four single-thread CPU
workers in 496.74 s including formation/summary. All 7,107 producer checks,
459,862 independent checks and 18 numerical gates pass. Solver path error
4.61715e-9, window 1.88677e-9; gene budget 1.73390e-14, ligand 2.26656e-14,
combined formation/lineage ligand 6.28431e-14, division amount 8.88178e-16.
Zero solver/category or source-family decisions differ. Read-only repeat
matches; a temporary false primary count is specifically rejected, originals
unchanged, no extra scientific solves.

The strongest criterion passes in 13/24 for both solvers and intersected source
clocks, above the preregistered 6/24 floor. IDs:
1, 4, 6, 8, 9, 12, 14, 15, 16, 17, 18, 22, 23. All 50 stable G and
143 stable N mothers' applicable descendants retain, regenerate, inherit and
return under all three inputs/both count arms. G-low displacement 0.02699 and
N-high 0.01876 exceed 0.01; both adverse challenges are effective, unlike the
prior weak N pulse. Naive controls actually choose N at low and G at high.
Primary fine-source Radau late mother GN RMS <=7.94e-5, return GNRE about
2.05e-8, root distance <=3.18e-12. Remaining eleven preparations fail
formation/origin abundance, not eligible memory: ten have only one stable G,
preparation 20 has none; late-forming 13/21 remain primary failures.

Registered production uses cumulative transfer-origin counters, including
pre-birth production allocations. Separately subtract inherited counters at
125+ to measure actual daughter production over 125–200, descriptive only,
without a new gate: primary fine-source Radau approximately G 67.57–82.42 and N 67.50–82.50
actual post-birth dominant-marker amounts across three inputs. The passive
125+ stock bound exp(-75) = 2.68e-33 under modeled unit losses is distinct
from the transfer bound exp(-200) = 1.38e-87. Do not label cumulative maternal
production as fresh daughter production.

All 180 coexpressing mothers remain C under S0 through both divisions; low/high
instruct N/G and those choices persist after restoration. This supplies a
plastic population alongside stable origins, not complete two-lineage differentiation.
No matched noise-on fixed-reception formation control tests communication
necessity. Positive evidence is autonomy of regulatory state choice under
three tested permissive inputs, not closed-cell signal independence, biological
function, new multistability theory, physical division or a fresh zygote cohort.
Close this fixed battery without seed/dose/kinetic/time rescue. Three actual
figures inspected. [Assessment](fresh_identity_assessment.md).

Output: data4 output/benchmarks/fresh-identity-v1.
Registration SHA-256: 4dc7b1b8c5a0dba3bea7613170e2a12bf048981713e4a8dcba034298746aba1c.
Result SHA-256: 587f16245fc9b4af5eb675a24ed7d08e1bc415f16c02639097d94d0fad78c0c8.
Independent audit SHA-256: d1d7990e29eaeeae4aab6886984466144fa0d1596fb2ef45b3476f4e8856fee7.
Verification SHA-256: b67dd1b4347c679574d2c16f29928e29369612fa0cdbd5a4a45a85881ee7186d.

## 2026-11-14: regulatory memory with endogenous population support

Fix endogenous-identity-v1 before outcomes. Reuse every raw fresh-identity-v1
formation endpoint, all 24 preparations and 384 mothers, both original source
clocks, GNRE/F, capacities and ancestry. Zero new chemical preparations or
zygote histories. No target selection, wash, receptor bias, new noise, growth
or mechanics. Preserve published kinetics, secretion/loss and the full parent
inventory. Four contexts: supplied common S0 benchmark, finite endogenous
shared pool, local conservative ring, and local ring with one fixed family
permutation during 75–100. Native adjacency returns at 100; no physical state,
amount, counter or ancestry reset occurs. Undivided 16 and two-division
16→32→64 arms share 50/125 event boundaries; only the divided arm splits,
with 45:55 capacities and equal gene amount partition. Rewiring preserves graph spectrum and changes chemical-state
alignment with adjacency; it is not mechanical movement.

The source-only precheck generator was refreshed before freeze to use the
registered1e-12 spectrum limit instead of its hardcoded1e-11. The first official
preflight rejected the stale generator hash before tests or production; retain
precheck-before-generator-refresh.json. Regenerate the source-only receipt:
729 checks pass. Final preflight29 tests pass; freeze19 scientific files.
All21 prior-study frozen files remain unchanged. No outcome-informed criterion
or kinetics change occurs.

Four single-thread CPU workers complete784 paths/3,920 segments in533.94s,
including summary. BDF/Radau rtol1e-11/atol1e-13. All15,704 producer checks,
723,872 independent reconstruction checks and21 numerical gates pass.
Path/window disagreement2.03281e-8/3.89876e-9, gene budget1.31432e-14,
ligand1.02669e-14, combined formation/lineage ligand6.28403e-14,
division amount8.88178e-16, shared-pool spread4.16334e-17. No registered
solver, source-family, preparation or challenge disagreement. Three SciPy BDF
internal subtraction warnings remain in the log without an established
case-linked cause; saved physical states, budgets and solver gates pass.

Read-only full-audit repeat is identical apart from elapsed time. A temporary
false robust preparation count is rejected at exactly
reported/robust_rows/0/context_both_source_count. Original artifacts and inventory
coverage, all19 frozen files, and all662 unique parent files (661 manifest
entries plus manifest) remain unchanged. Verification349.64s; no new ODE/root
solves. A solve-free descriptive receipt separates cumulative regeneration
from actual production after the last birth. Three actual PNGs reviewed by
root and an independent figure reader; all six PNG/SVG hashes bound to QA.

The full conjunction passes13/24 common and13/24 shared endogenous,0/24 local
and0/24 rewired. Shared has no supplied receptor input: every descendant of
all143 stable N and50 stable G origins retains, regenerates and inherits.
Shared production over200 is about16.5 transfer ligand amounts; passive initial
ligand stock bound exp(-16.5)=6.83e-8 of its initial amount. Direct125–200
daughter production in primary fine-source Radau is G67.55–82.45 and
N67.50–82.50 actual125+ dominant-marker amounts, with inherited counters
subtracted. Passive birth-stock fraction≤exp(-75)=2.68e-33 under modeled unit
losses. All180 coexpressing mothers remain C under common/shared; every naive
control also remains C. This is not complete two-lineage resolution.

Conditional local N/G regenerated retention:142/6 undivided and141/11 divided;
inheritance142/6 and141/2, with denominators143N/50G. Rewired retention142/0
and140/2; inheritance142/0 and140/0. Most G losses are coexpression, not strictN.
Final-only G counts cannot replace sampled-window retention. Inheritance also
requires a stable undivided same-context reference, not daughter distance alone.

Mechanistic matched rewire comparison excludes origins already unstable in
the local sham. Undivided: six locally stable G families, all effectively
challenged, all C100/150/200, none late recover. Divided: eleven locally stable
G families in eight preparations; eight effective in seven preparations.
Four effective families [(1,12),(8,0),(10,15),(23,1)] regain their original
G bands and GNRE distance≤.01 from local sham at150/200 after leaving/mixing
during exposure. Both clocks and solvers agree. These descriptive recoveries
fail the registered return flag because it includes retention at100. The
single divided G registered-return family has a subfloor challenge. Never
translate zero effective registered returns into zero physical late recovery.
Restoration100 precedes another birth125; restoration-only recovery is not
isolated. Effective N registered return20/21 undivided,15/17 divided.

Qualified interpretation: endogenous population support can sustain distinct
internally stored, regenerated regulatory choices through two prescribed
splits; local signaling exposes limits and some later recovery. This extends
the supplied-input result without contradicting isolated autocrine failure.
Common starts at a different perceived input than raw inheritedF, so it is not
the matched sham for attributing endogenous temporal variation; shared/local/
rewired are matched transport branches. Not ligand-independent isolated-cell
identity, new biological lineages, a new multistability mechanism, physical
cytokinesis or a fresh-zygote cohort. Close the registered battery without
post-outcome diffusion, permutation, kinetic, seed or time rescue.
[Assessment](endogenous_identity_assessment.md).

Output: data4 output/benchmarks/endogenous-identity-v1.
Registration SHA-256: f3a4c4d1d64493ca812f2068087b3ed8d047e8adfac6c4f5cd6659ff69151897.
Result SHA-256: 4b64e975c05026afd31817441fef74646743f1d2e4e5852eec400156a8d00edd.
Independent audit SHA-256: 1f0fdbd8a01d2b580a0e92a2ce98b11b73d32fcabfcea89aa96768bfde603f4c.
Verification SHA-256: 8f3c3fc6bf4631e180e566c96b9dd20ea706ab8d5828a015d2116ba011ff1b5b.

## 2026-11-14 (Claude session): registered `rim-force-balance-v1`, not run

At the user's request, registered a saved-state test of the free four-cell
panel's remaining failures: raw facet rim force at every mesh and late full
speed on meshes 9 and 12. It asks whether these are force imbalances or
artifacts of the observables. The test reads the six completed full-clock
paths and exact sphere-and-plane control meshes; it adds no physical step or
trajectory, and it cannot qualify the existing panels.

The one-facet readout is first order even on exact geometry (0.311 to 0.045
from mesh 6 to 24). A quadratic-fit estimator is second order there (order
2.18 from 12 to 24). Decision rules D1 (discrete rim equilibrium), D2
(quadratic residual within the original limits and converging) and D3
(remaining speed after removing reparameterization within 1e-4 L) map to three
named next steps. A forecast is registered. Only parent-archived values were
recomputed before registration, to align definitions.
[Method](rim_force_balance.md), [protocol](rim_force_balance_protocol.json),
SHA-256 `1073de612104bfc2e5f8a7d47d927c88eb7fb41748da11b7bedd182439d7578a`.

## 2026-11-14 (Claude session): `rim-force-balance-v1` result

Ran the registered saved-state test (10.5 s, no new trajectories). Outcome
`rim_failure_is_estimator_bias`, settling `reparameterization_drift`; all
validity checks and D1–D3 pass. Discrete rim force ≤ 0.0020; quadratic rim
residual 0.300/0.079/0.031 (meshes 6/9/12) against limits 0.40/0.25/0.18;
remaining speed 4.0–5.9e-6 L. Forecast misses: discrete force 0.00201 against
≤ 0.002 at mesh 9; quadratic at mesh 12 0.031, below the 0.04–0.15 range.
Base and refined clocks give the same states, so the evidence is three meshes
of one preparation. The old panels stay failed. A prospective panel needs an
unseen preparation. [Assessment](rim_force_balance_assessment.md); result
SHA-256 `7a994ef3d756d1f11c801aa4e5302ac030d6954a244edb0d3a76c40440502cfc`.

## 2026-11-14 (Claude session): registered `free-four-cell-unseen-v1`, not run

Following `rim-force-balance-v1`, registered a six-path free four-cell panel
on a preparation no earlier panel used: q = 0.5 (contact tension 1.0),
initializer q 0.3, reversed affine sign, the interface bump moved to pair
(2,3) and a new central direction. It reuses the frozen harness physics, maps
and checks with the qualified exact-clock stream. The raw facet rim and full
late-speed gates are replaced by the quadratic rim residual and the
reparameterization-free speed; every other original gate is kept, including
the angle trend. Exact embedding, an exact clock sum and an energy/volume
reconstruction are added. Forecast: qualified with probability 0.30. Seven
preflight tests pass, including a 3-subdivision smoke run.
[Method](free_four_cell_unseen.md), [protocol](free_four_cell_unseen_protocol.json),
SHA-256 `c6fad2c5b9a89ae4be477e1b9c34e0758bb69e1add2ec455cdac2e9d055e89d3`.

## 2026-11-14: bounded identity integration battery

Registered the [six-priority battery](identity_integration_battery.md) before
new outcomes. The unequal-partition panel completes all 288 paths / 576
segments in 177.94 s; 10,129 producer checks and 120,346 independent checks
pass. Both selected profiles retain and regenerate in 6/6 reused preparations
per context. Local G preparation 4 retains its band but misses proximity to no
birth (0.011996); no categorical clock/solver disagreement occurs. Four BDF
warnings retain an unknown cause. No fraction, scale or threshold is rescued.

Launched the separate 32-path confined moving-contact identity panel after
19 source tests, 30 source checks and an actual eight-worker preflight.
Each worker uses one BLAS thread and an 8-GiB virtual-memory limit. Production
and independent audits are still pending. The free-surface static candidate
fails its geometric/efficacy gates and adds no physical trajectories.
Metadata-only recovery and the nearest-point certificate preserve the original
reader failures. Four experimental mappings remain missing; physical division
and fresh zygotes remain gated. The concurrent rim estimator diagnostic and
prospective unseen preparation are separate studies.
[Assessment and evidence links](identity_integration_battery_assessment.md).
Queued the held independent moving reader automatically after production,
with source/input rechecks and explicit failure recording. Its machine report
is `moving-contact-identity-v1/analysis/automatic_review.json`; it does not
rerun science or modify documents. Early runtime projection is 1.5–3 hours,
pending the full-feedback arms.

## 2026-11-15: moving-contact identity result and unseen mechanics launch

The moving-contact panel completed 32/32 paths in 4,515 s; all 345,741
independent checks pass, and source/input pins and case receipts match.
All four selected profiles retain their late G/N bands and regenerate in
every arm. Fixed versus evolving chemical contacts yields a maximum normalized
G/N contrast of 0.01529; tension/adhesion and polarity contrasts are 0.001677
and 0.000928, below the 0.01 model floor. This is one engineered, confined,
fixed-volume preparation and adds no zygote, formation or division.
[Assessment](identity_integration_battery_assessment.md).

Started the registered six-path [unseen free-four-cell preparation](free_four_cell_unseen.md)
with four single-thread workers. The original 15 pins and seven source tests
pass. A separately prepared reader additionally requires six complete cases
and three paired comparisons; a supplementary surface-position comparison
uses the earlier sampled-distance limits without changing the registered
decision. Results and both reviews are pending.

## 2026-11-15: unseen four-cell mechanics result

All six paths completed in 446.20 s and pass their registered revised criteria;
the original raw rim criterion fails on all paths and the original full-speed
criterion on the four mesh-9/12 paths. The independent structural reader
confirms all six complete cases, three timestep pairs, result decisions and
source pins. Separate sampled surface comparisons have maximum RMS / L
6.39e-5, 2.20e-5 and 1.55e-5 at meshes 6, 9 and 12, below the earlier 0.005
comparator. The surface check is an additional diagnostic, not a retroactive
change to the registered qualification. The full mechanics auditor was not
rerun, and collision checks cover saved frames only. One fixed-topology
preparation adds no physical division or zygote. The failed ALE candidate
remains failed. [Assessment](free_four_cell_unseen_assessment.md).

## 2026-11-15: independent literal audit and collision discrepancy

After an interrupted attempt, restarted the saved-frame and mesh-work reader
in a separate output directory. All six cases completed in 556.6 s; all 56
input pins were unchanged and all 32 representation maps passed the independent
mesh-work audit. The maximum reported endpoint and sampled-observation
reconstruction discrepancies were 5.59e-16 and 7.46e-14, respectively.
Physical work accounting still uses archived internal-step dissipation, since
internal vertices were not saved. The original raw-rim and full-speed failures
are preserved; the revised quadratic-rim measure was not independently rebuilt.

The floating-point reader flagged 18 pairs in 10 frames across three paths.
An additional exact rational calculation classifies every flagged pair as
touching only at its shared vertex on the saved coordinates; the registered
producer's predicate agrees on those pairs. The floating-reader failures stay
recorded. This post-result pair certificate is not a continuous-time or
finite-clearance guarantee and does not change the frozen panel decision.
The exact-certificate and literal-audit helper tests pass (8 total).
Receipt and source locations are recorded in the
[assessment](free_four_cell_unseen_assessment.md).

## 2026-11-15: manufactured curved contact and gap

The prescribed two-doublet, four-cell panel completed 36 transport cases,
18 controls and 33 explicit mesh snapshots in 93.5 s. The declared producer
gates pass. Independent saved-data readers pass for all 36/18 transport
paths and all 33 meshes; they verify the otherwise omitted per-path clock
limits, measured mesh gaps, mesh/polygon area agreement and analytic volume
residuals. There are 15 strictly positive measured gap snapshots, and no
detected nonlocal intersections at the sampled coordinates. The finite-pool
model conserves passive tracer; fixed direct contact produces a gap flux that
the moving-contact case does not. A separate prescribed mesh-collapse probe
shows the old solver's 0.05 quality guard fails between separations
$2-10^{-3}$ and $2-10^{-4}$ for all three tested subdivisions. This does not
prove force-driven separation or general mesh failure. Some preflight
geometry and fine-clock outcomes were inspected before the full panel.
[Assessment and data hashes](curved_contact_manufactured_assessment.md).

## 2026-11-15: exploratory high-tension bonded doublet

Four paths used free vertices and a fixed bond: tension 1.2 or 2.4 and
maximum timestep 0.02 or 0.01. The two coarse-clock paths reached time 20;
the high-tension interface area declined from 1.1576 to 0.2071 and the
control grew to 1.9640. Both fine-clock paths stopped at time 2.25 after a
5.329e-15 accepted endpoint step triggered the preset 1e-8 stall guard. This
is a clock-rounding stop, not evidence of a mechanical singularity. All four
journals and partial outputs are retained. No collisions or topology changes
were checked. The separate carry-clock repeat reached time 40 on all four
paths, retaining the original partial outcomes. At high tension its interface
area fell to 0.06540–0.06543; the control rose to about 2.1451. An independent
reader checked all 12,160 accepted clock/mesh records, source and output
hashes, and reconstructed energies and volumes. The high-tension minimum
triangle quality was 0.092, above the 0.05 guard. Neither run checked
collisions or changed topology. [Original protocol](curved_contact_force_pilot.md),
[carry-clock protocol](curved_contact_force_clock_pilot.md),
[audit](../archive/study-launches/2026-11-15-curved-contact-force-pilot/independent_audit_v2.json).

## 2026-11-15: extended high-tension interface reduction

Both nonblind reruns start from the identical original mesh and reproduce
their own time-40 parent observation vertices bit for bit. The two paths
stop at 61.35863 and 61.36894 with the contact area still positive
(0.0206336 and 0.0206334). Each next step exhausts 13 predictor trials below
the 0.05 mesh-quality guard; the final accepted worst triangle is a free
face adjacent to the interface rim. An independent reader verifies clock,
journal, energy, volume and parent-input records. This is a numerical stop
of fixed-bond, single-mesh mechanics, not detachment; collisions remain
unchecked. [Protocol](curved_contact_force_extension.md),
[audit](../archive/study-launches/2026-11-15-curved-contact-force-pilot/independent_audit_extension_v2.json).

A post-result [static edge-flip screen](../archive/study-launches/2026-11-15-curved-contact-force-pilot/edge_flip_probe.md)
enumerates 768 admissible single free-face diagonal flips at the final fine
mesh. None improves its affected pair's minimum triangle quality; all change
cell volume and increase free-area energy before correction. No remesh was
applied and no collision or multi-flip search was performed.

### 2026-12-05 — Error-controlled hydraulic replay launched; original native-force discontinuity exposed

Registered the same 1314 t=43 checkpoint and prescribed moving geometry through t=48 in [the implicit replay protocol](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay/protocol.md). BDF integrates owned water/salt, film water/salt and source ledgers; native lifts are driven separately under a strict accepted-state zero-native-storage gate. Conservative film-emptying events include initially dry films that fill and later drain. Local finite-step amount/film consistency, corrected native-lift consistency, Jacobian, purity and dense-output checks passed.

The unchanged native-force law is **not qualified**: exact-positive activation allowed a finite 0.03835 target-lift jump for water around 1.77e-25 versus exact zero. Original attempts are preserved. An explicitly registered correction replaces that predicate with the two existing continuous wetness factors. This changes native lift dynamics; it does not change core amount rates while the checked zero-native-storage condition holds. An eventual pass must not be attributed to the implicit integrator alone.

At this entry, maximum-step 0.01 and 0.005 branches completed accepted-state checks through t=44. Across the two saved half-unit intervals, maximum owned-water and salt differences were 1.15e-9 and 5.57e-8; film/lift differences were 7.56e-10 and 7.33e-8. Sampled amount budgets closed within 6.4e-15. The same cavity had 88.518% dominance after the t=44 remap. These are **interim**, not full t=48 convergence, tolerance refinement, or Radau confirmation. Finer-clock and tighter-tolerance runs are registered and queued; [the pipeline](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay/finish.py) runs final audits/reporting only after all branches complete and stops on failure. The inherited-wall proxy, unlimited donor supply, prescribed geometry and maintenance-only scope remain.

### 2026-12-05 — Diagnosed the t=44.5 implicit failure; full repaired comparisons launched

Preserved the failed original implicit study. Reconstructed the original t=44.5 start with exactly zero discrepancies in all three saved prefix starts and reproduced failure at approximately t=44.5000000151. Found two numerical defects: dry-film Newton probes crossed the unilateral boundary, and the trial extension globally scaled all film banks when one owner was empty. A probe in one new film erased unrelated banks and created a spurious Jacobian entry near 9.96e13. A dry-film active set alone was insufficient.

The [repaired protocol](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v2/protocol.md) keeps the predecessor's continuous-native-force-wetness physical branch and pressure/pumping/donor parameters fixed. It uses local trial extensions, independent free-bulk/film coordinates, edge-specific events, a conservative error-controlled first-wetting startup, local elapsed clocks and actual accepted-state validation. Raw amounts/source ledgers are never increased by geometry-only tolerance handling. Fixtures verify conservation, trial purity and locality; the coordinate rate identity closes within 5.6e-17. A matched BDF/Radau restart comparison over t=44.5–44.51 has maximum full-state difference 6.91e-8 (<1e-6), with zero native slit liquid storage and closed water/salt budgets. The longer BDF diagnostic through t=45 and the four full t=43–48 clock/tolerance replays are running; no full t=48 qualification is claimed at launch. A final-interval Radau audit and full-array comparison are required afterward.


### 2026-12-05 — Exact local event endpoints: tighter restart passed; v3 quartet launched

V2 completed its three standard replays through t=48 but remained unqualified because the tighter branch stalled just after t=44.5. Its event restart evaluated dense output after converting local time to an absolute clock and back, displacing the tighter endpoint by 3.74e-15 and retriggering the first-wetting boundary. V3 preserves the exact accepted local endpoint; no constitutive parameters were retuned. The matched cold tighter-checkpoint BDF/Radau test over t=44.5–44.51 passed with maximum full-state difference 1.08e-9, closed water/salt budgets and zero native liquid storage. See [local comparison](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v3/local-comparison.json).

The full four-branch comparison was relaunched from the original t=43 state with one frozen implementation, rather than reusing the three v2 outputs. At this entry it is running; full-state timestep/tolerance convergence and the final-interval Radau audit remain required. V2 is preserved as unqualified in its pipeline status. Numerical scope and biological caveats are unchanged. See [v3 protocol](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v3/protocol.md).


### 2026-12-05 — V3 exposes dry-state roundoff amplification; invariant-preserving v4 launched

V3 cleared the original t=44.5 failure but already failed standard/tighter full-state agreement by that endpoint: salt difference 1.5938e-4 at contact 100000–100011, with the gate first crossed at t=44.06. The standard run left this exactly dry compartment at zero; the tighter solver introduced water around 1e-28 near t=43.09, growing to 1.30e-19 by t=43.5. The original RHS is zero at exact dryness, but positive water perturbations initially grow about 47.45 per time unit. This is uncontrolled numerical seeding of an unstable dry equilibrium, not a physical water source. See [early tolerance diagnostic](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v3/early-tolerance-failure.json).

The [v4 protocol](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v4/protocol.md) preserves only the exact dry-bulk invariant when there is no incident film or mechanically opened face, reconsidering it at every event/switch/geometry interval. No positive amount is rounded down and no wetness floor or physical parameter is added. Original-RHS fixtures pass under 24 other-state perturbations and genuine mechanical filling releases the constraint. The tighter cold BDF/Radau comparison passes with maximum full-state difference 1.079e-9. The four full v4 comparisons are launched; three workers are temporarily paused to preserve memory headroom until v3 finishes, while the fourth advances. V3 will complete its failed convergence audit separately. Neither v3 nor v4 has full t=48 qualification at this entry.


### 2026-12-05 — Superseded v3 stopped after three standard endpoints; v4 quartet resumed

All three standard v3 branches completed through t=48. The tighter branch completed through t=46.5 but had already failed full-state agreement by t=44.5 owing to dry-state roundoff seeding. V3 is unqualified; its partial tighter continuation was stopped after preserving completed standard audits and saved prefix data. No final-interval v3 Radau qualification is claimed. The exact-invariant v4 quartet is now fully active after temporary memory staggering. The final registered clock/tolerance and Radau assessment will use v4, not a mixture of source versions.


### 2026-12-05 — Initial Radau report: label serialization failure (superseded)

The four corrected numerical replays completed through t=48. Overall registered qualification: FAIL. Maximum common-time owned-water/salt differences 2.42151e-07/3.99379e-07; minimum cavity share 85.42244%; final-interval Radau failed. The root defect was global film-bank projection during an infeasible Newton probe. Free-bulk coordinates, unilateral film events, exact local endpoints, conservative error-controlled startup and exact dry-bulk invariants repair the numerical boundary handling without changing the predecessor's continuous-native-wetness physical branch. Native storage remains a strict zero-storage scope gate. This is one-history inherited-cavity maintenance, not formation or a new shape mechanism. See [assessment](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v4/assessment.md).


The initial Radau report above is superseded: every numerical difference was within its gate, but a raw tuple cavity identity was compared with its JSON list representation. This is a reporting defect, not an independent-solver disagreement. The original report is preserved under the v4 report-before-label-normalization folder. Labels will be canonically compared with individual checks recorded, and the independent Radau audit is repeated before issuing the corrected final assessment. The frozen replay source, all four BDF arrays and the acceptance thresholds are unchanged.


### 2026-12-05 — Invariant-preserving hydraulic replay v4: final assessment

The four corrected numerical replays completed through t=48. Overall registered qualification: PASS. Maximum common-time owned-water/salt differences 2.42151e-07/3.99379e-07; minimum cavity share 85.42244%; final-interval Radau passed. The root defect was global film-bank projection during an infeasible Newton probe. Free-bulk coordinates, unilateral film events, exact local endpoints, conservative error-controlled startup and exact dry-bulk invariants repair the numerical boundary handling without changing the predecessor's continuous-native-wetness physical branch. Native storage remains a strict zero-storage scope gate. This is one-history inherited-cavity maintenance, not formation or a new shape mechanism. See [assessment](../archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v4/assessment.md).
