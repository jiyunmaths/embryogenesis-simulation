# Fresh-history cellwise chemical persistence: analysis plan

Analyze the existing qualified formation (t=18–78) and maintenance (t=78–258) observations, without running dynamics or assigning cell identities. Three independent histories (1101–1103), four nested mechanical contexts, two source timesteps. This is a descriptive post hoc analysis of an already examined cohort, not a new prospective biological validation.

Before measuring cellwise outcomes, fix these definitions:

- Track saved cell IDs, explicitly align columns, require a constant set of 16 IDs and no active division. Match the shared t=78 chemistry and geometry before joining the windows. Verify each input against the accepted independent review hashes.
- Primary window: maintenance t=78–258. At each observation, compute each species' log concentration and its deviation from the contemporaneous cell mean. Report activator Spearman rank correlation against t=78, its minimum and endpoint; report endpoint and maximum two-species log RMS drift per cell. A stable rank does not imply constant concentration.
- Report sampled sign reversals in centered log activator, using deadbands of 0.05, 0.1 and 0.2 log units. Ignore samples within the deadband; count switches between successive resolved signs. These are sensitivity diagnostics for relative chemical roles, not two prescribed fates. Report cells ever switching and their IDs. Unsampled switches cannot be excluded.
- Describe spatial organization using conductance-weighted Moran's I of log activator, with symmetric off-diagonal conductances g_ij=V_i Delta_ij. Positive values mean similar neighboring states, negative values mean unlike neighboring states. This is not a significance test or proof of a tissue axis.
- Compare both source timesteps for continuous metrics and exact switch counts/IDs; retain any disagreement. Plot all fine-clock cell trajectories from t=18–258, ordered by each path's t=78 activator state, with that ordering held fixed.
- Unit of evidence is the developmental history, not cells, contexts or time samples. No null-hypothesis p-values, clustering into fates, autonomy/commitment claims, or new simulation launches. Observational persistence motivates later matched perturbation/context-exchange tests; it cannot replace them.

Record hashes, software checks, extracted metrics and a human-readable assessment separately from original production records. Preserve manuscript and results ledger.
