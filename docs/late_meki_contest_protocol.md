# Late-stage MEK inhibition prediction contest

The contest asks whether the coupled 3D model predicts the mouse epiblast response to late MEK inhibition better than a duration-only baseline or a reduced regulatory circuit. It uses the already defined Saiz split and a new joint prediction lock. This is a retrospective outcome holdout. The published qualitative trends are known, and the source is part of the literature used to develop the models.

## Data and prediction target

Use the existing `benchmarks/stage_response/protocol.json` source version, marker panel, endpoint, and embryo split. Before the joint lock, forecasting code can read only the verified early calibration artifacts and the prepared split metadata. The evaluation consists of 13 R4 endpoints from three paired experiments on two collection dates (5 control, 8 PD03_1, 20 hours) and 8 R6 endpoints from two paired experiments on two collection dates (3 control, 5 PD03_1, 15 hours). The untreated stage-target table used to tune the lead contains 22 calibration embryos, none of which appear among these 21 evaluation embryos.

Each model must supply a predicted EPI fraction for every embryo in each arm. The observed quantity is the fraction of all author-classified ICM cells labeled `EPI` in `Identity.km`. Double-positive and double-negative cells remain in the denominator. Cells within an embryo contribute to its fraction. Embryos are averaged within each litter and arm. Litters are weighted equally within a regime. R4 is the primary regime and R6 is secondary.

## Fixed forecasting rules

- **Exposure duration.** Fit the difference between PD03_1 and control to exposure hours by least squares on the four paired early calibration litters. Use the equal-litter calibration control mean for both evaluation regimes. Add the predicted difference for the treated arm and bound the prediction to [0, 1].
- **Core circuit.** Use the NANOG–GATA6 circuit with graded memory and a dynamic, shared extracellular FGF4 pool in a reduced ICM preparation. Initialize 22 unlabeled, equal-volume sites at the 32-cell clock with a 3% RMS NANOG fluctuation. Average reference seeds 1501–1505. Freeze the initialization, both numerical checks and the observation rule with the predictions.
- **Full model.** Use the existing coupled lead, including moving geometry, division, extracellular transport, and the cavity. The primary forecast uses the matched reference history 1501 at timestep 0.0625. Use the model's geometry-based inside-cell classification for the ICM proxy. Preserve the native signal in controls and block response to FGF4 in treated branches while evolving the ligand itself. Score the full model at the two registered endpoint times even though its division schedule stops at 128 cells.

The nominal stage anchors are 104 and 128 total cells, using the first corresponding division events in the full model at t = 21.5 and 24.5. The shared clock maps 1 model unit to 1.6 hours, giving endpoints t = 34 and 33.875. The 128-cell anchor represents the high-stage window at the model's division ceiling. Model marker classes are proxies for the experimental ICM annotation. Since stage and exposure duration vary together in this dataset, the two regimes cannot identify their separate contributions.

## Lock and scoring

Use the joint lock command to verify all three complete candidate files, preserve their contents and record the hashes of the scoring code, protocol, source declaration and outcome-free metadata. A missing or invalid candidate leaves the outcome table unopened. Run scoring only after verifying the written lock and its independent SHA-256 record. Report both arm means and their signed treated-minus-control difference, with discrepancies in percentage points and a sensitivity analysis that deduplicates segmented cells by ID.

Report mean absolute error across the four arm means and, separately, across the two regime effects. Keep the inherited 10 percentage-point accuracy margin for each arm and effect, and report whether differences between candidates exceed 5 points in mean absolute effect error. For each regime, report a paired-litter bootstrap interval for the effect discrepancy and repeat by collection date. The small number of litters limits inference. Earlier calibration checks retain their recorded status. The exploratory contest does not replace those checks or the numerical refinement study.
