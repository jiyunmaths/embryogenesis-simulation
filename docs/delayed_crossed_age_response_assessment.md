# Delayed crossed-age challenge: assessment

**Accepted within the registered frozen-geometry scope.** In three existing developmental histories (1101–1103), late chemical states transferred into early tissue still give different responses after a 24-unit wait. Early states transferred into late tissue give unresolved differences after waiting. This supports retained history dependence in the coupled tissue; it does not establish memory intrinsic to a cell.

[Registered design](delayed_crossed_age_response.md) · [independent numerical audit](../archive/study-reviews/2026-10-25-delayed-crossed-age-response/review.json) · [machine-readable acceptance](delayed_crossed_age_response_assessment.json)

## What was compared

For each history, copy either the selected low or high donor's activator and inhibitor concentrations into the same high-recipient cell. Cross donor-state age (t18 or t78) with recipient-environment age (t18 or t78). These are the original snapshot ages, not the ages of new developmental trajectories. Cell labels were selected retrospectively using t78 activity. Geometry, volumes and conservative contact transport remain fixed at the recipient snapshot, while all 16 cells' chemicals evolve throughout the wait and challenge.

Wait 24 model time units without a pulse, then apply an equal positive or negative activator amount and observe for six units. Each pulse has its own unpulsed continuation. Recompute the immediate challenges at the same doses to compare immediate and delayed responses fairly. The low/high labels identify the donor preparations; they are not prescribed cell types or a claim that the original concentrations remain unchanged.

The target response is the two-component concentration change relative to its unpulsed control, multiplied by its volume and divided by the absolute delivered activator amount:

$$
R_i(t)=\frac{V_i}{Q}\begin{pmatrix}a_i^{\mathrm{pulse}}(t)-a_i^{\mathrm{control}}(t)\\b_i^{\mathrm{pulse}}(t)-b_i^{\mathrm{control}}(t)\end{pmatrix}.
$$

For each matched environment, compare the response from the high-donor preparation with that from the low-donor preparation:

$$
E=\left[\frac{1}{2T}\int_0^T\left\|R_i^{\mathrm{high}}(t)-R_i^{\mathrm{low}}(t)\right\|^2\,dt\right]^{1/2},\qquad T=6.
$$

Thus larger E means more different pulse responses, after removing each preparation's ongoing unpulsed dynamics. It does not measure a change in cell type. The registered operational threshold is the larger of 0.01 and five times the relevant numerical contrast discrepancy; it equals **0.01 throughout this study**. This threshold is not a statistical confidence interval. Repeated pulse signs and preparations are nested interventions; the replication unit is **three existing histories**.

## Results

Ranges below span the three histories and both pulse signs. A history is counted as resolved only when both signs pass. Immediate and delayed values use the same new dose within a history.

| Donor-state age → recipient age | Immediate response difference, E | Delayed response difference, E | Histories resolved immediately → after waiting |
| --- | --- | --- | --- |
| Early → early (18 → 18) | 0.00105–0.01103 | **0.02856–0.28187** | 1/3 → **3/3** |
| Late → early (78 → 18), primary | 0.54556–0.56187 | **0.35725–0.36746** | 3/3 → **3/3** |
| Early → late (18 → 78), primary | 0.000136–0.001617 | **Unresolved**, below numerical reporting resolution | 0/3 → **0/3** |
| Late → late (78 → 78) | 0.45007–0.45703 | **0.46513–0.46765** | 3/3 → **3/3** |

![Matched immediate and delayed responses in each history](../archive/study-reviews/2026-10-25-delayed-crossed-age-response/delayed-crossed-age-responses.png)

The delayed early→late estimates differ between solvers at tiny scales; their precise residual values are not interpretable. All solvers classify them as unresolved. The figure censors values below 1e-5 instead of depicting those residuals as measured physical differences.

**Late-state distinctions survive the tested delay in early tissue.** Their response differences are smaller than in the matched immediate assay, but remain well above the effect threshold in every history. This extends the immediate crossed-age result beyond an instantaneous response to transferred concentrations. It does not establish indefinite persistence or equilibration.

**Early states can acquire distinct behavior during the wait.** In early environments, history 1102 alone resolves the immediate contrast, whereas all three histories resolve the delayed contrast. This is divergence during the assay, not evidence that a durable identity was already present at t18. In late environments, the same early-state contrast remains unresolved and the unpulsed preparations converge within numerical resolution.

**The surroundings still matter.** Environment-age effects on the low/high response contrast remain resolved after waiting: E=0.02856–0.28187 for early donor states and 0.11356–0.17570 for late donor states. These are waveform contrasts across bundled environments, not estimates of separate geometry and neighbor-chemistry causes. They cannot be turned into causal percentages by subtracting scalar RMS values.

## What the wait does and does not establish

The low/high preparations initially share the same recipient neighbors, but those neighbors subsequently evolve differently. In the late→early comparison, the unpulsed target log-concentration separation after 24 units is 1.384–1.522; the corresponding unweighted RMS over nontarget cells and both chemicals is 0.960–1.062. These are descriptive diagnostics, not identity thresholds. They show that the delayed pulse encounters different current surroundings in the two preparations.

The evidence therefore supports **retained coupled-tissue history dependence**. It does not isolate storage in the target cell, demonstrate autonomous identity, establish lineage inheritance, or identify a polarity-specific cause. Geometry is frozen here. The preceding [moving crossed-age test](moving_crossed_age_response_assessment.md) established immediate responses under moving mechanics, not this 24-unit delayed result. Combining those two experiments does not substitute for a moving wait-and-challenge test.

## Dose amendment and numerical checks

The original-dose preparation stopped before registration or challenge execution: those pulses would have removed 82.9%–90.9% of the activator in the most depleted post-wait preparation, exceeding the 10% bound. The [preserved precheck and amendment](delayed_crossed_age_response_dose_amendment.json) retain that failure. Waiting time was unchanged. One new dose per history was fixed from prechallenge amounts as the smaller of the original dose and 9% of the minimum post-wait target amount across all eight preparations and both production solvers.

| History | Common absolute activator dose, Q |
| --- | --- |
| 1101 | 4.30414127179645e-5 |
| 1102 | 4.38415046749772e-5 |
| 1103 | 5.85458198516290e-5 |

All immediate signed responses were recomputed at these doses; no historical nonlinear response was rescaled. Concentration copies and pulses are externally supplied interventions, not conservative cell exchanges. The contact transport itself retains volume-weighted conservation.

- **29 software tests pass.** The registered production calculation includes 72 new delayed trajectories and 48 matched-dose immediate pulse trajectories. It reuses 24 accepted waits and their immediate control prefixes. Every new trajectory is solved using both DOP853 and Radau, starting each challenge from that solver's own full-tissue waiting endpoint.
- A separately implemented **BDF audit** reintegrates all 24 waits from the transferred initial states, all 72 delayed challenges from BDF's own endpoints, and all 48 immediate signed challenges. It verifies hashes, conservative transport, exact preparation and pulse accounting, times, target/neighbor diagnostics, and all **108 immediate/delayed classifications** across 54 comparison records.
- Maximum BDF-versus-production log-concentration discrepancy: **9.59e-10 during waiting**, **2.03e-9 during delayed challenges**, and **4.35e-10 during immediate challenges**. Maximum normalized response discrepancy: **9.55e-7**. All are below their unchanged **1e-5** limits.
- Production takes about **21 seconds** and the independent numerical audit about **10 seconds** on CPU, excluding setup/tests. New study data total approximately **5.23 MB**. This is a small frozen ODE calculation, not a full 3D simulation or a GPU speed benchmark.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/delayed-crossed-age-response`. Protocol SHA256: `b124f55516fe0e0328c45595b95c41ac2ad8341cb98f0c67357d2202cafebfe0`. Execution status is preserved; acceptance is recorded separately.

## Next decision

Proceed to a focused **moving transfer–wait–challenge confirmation**: late→early is the retention test, with early→late as the unresolved-reference comparison, using the same three histories and selected recipient. Both states must undergo the entire 24-unit wait with chemistry and mechanics co-evolving, followed by six-unit positive/negative challenges and unpulsed controls at paired timesteps. Use the accepted optimized GPU backend. Fix safe common doses from moving waiting endpoints before any challenge; recompute matched-dose immediate responses if the doses change. Frozen waiting endpoints cannot stand in for moving waits.

If the delayed distinction survives, separately match current neighbor states at challenge time to test target-state retention against distributed tissue support. That question cannot be answered by the present delayed contrast alone. No moving job or onset-time grid is launched as part of this frozen assessment.
