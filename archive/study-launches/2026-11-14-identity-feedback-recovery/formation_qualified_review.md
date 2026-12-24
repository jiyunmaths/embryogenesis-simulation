# Qualified formation-history result and timestep scope

Read-only review after the 497,193-check independent audit passed. Final integrity verification was still running when this note was prepared; this note is not the final packaged assessment. No new simulation, root search or code change.

- Closed shared and its exact self replay retain opposition in 13/24 preparations; pair-swapped external input gives 15/24; fixed S0 gives 0/24. Counts and qualifying preparation IDs agree across both timesteps. Noise-off controls remain coexpressing.
- Cross minus closed is +0.08333 with descriptive pair-cluster SE 0.10360, based on 12 independent pairs. It is unresolved under the registered criterion, not evidence of equivalence or superiority.
- Cross minus fixed S0 is +0.625 with pair-cluster SE 0.125, meeting the registered operational criterion at both timesteps. The donor generated the input with endogenous feedback, but the recipient did not need its own real-time feedback to realize this finite-window outcome. This is not a closed-recipient autonomy result or proof that input histories fully explain the closed network.

## Cellwise caveat that must appear in reporting

Cross replay has **one cell with a different choice across timesteps**, recorded as three mismatch entries: preparation 12, cell 12. At window 100 the fine path is Other and the coarse path is coexpressing; at 150 and 200 the fine path is strict G and the coarse path remains coexpressing. Maximum individual normalized G/N window difference is **0.7069758105** (N at window 100). It is not a small trajectory discrepancy.

Normalized G/N windows for that cell:

| Window | Fine h | Coarse 2h |
|---|---|---|
| 100 | (0.799684, 0.101277) | (0.428957, 0.808253) |
| 150 | (0.873717, 0.056469) | (0.594093, 0.658475) |
| 200 | (0.873253, 0.056758) | (0.595098, 0.657255) |

The affected preparation still qualifies in both clocks. The pooled band-fraction discrepancy is 1/384=0.00260417 (limit0.03), maximum pooled normalized mean-GN discrepancy0.00182227 (limit0.03), and retained-preparation fraction discrepancy0 (limit0.125). Thus qualification is for the registered distributional/preparation outcome, **not every cell's trajectory or identity assignment**. Final cross endpoint counts are fine N160/G81/C143 versus coarse N160/G80/C144. Stable-origin counts are N155/G69 at both clocks, because the discrepant fine cell was not strict G at the first window and therefore is not a stable G origin.

Closed shared and self replay have no band mismatches and maximum normalized individual differences about0.003430; fixed S0 has no band mismatches and maximum about0.0004182. Future target eligibility and inheritance comparisons must retain both clocks rather than selecting the fine path as truth.

## Bound inputs

- `registration.json`: `5d92bf4006a651a459c3e83ec65b082f489a06f25b7bd7efb48a65d7a18769cc`
- `history_replay/result.json`: `e181d71f444c90968a688ceff7d9c35d963efbc7b837a13b573fed18677017d9`
- `independent_audit.json`: `2dc88f8fbe9f1b6d624650f236cf61d59a77b13e172f613c2d2e8ce12f952e64`
