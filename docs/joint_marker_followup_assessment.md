# Did single-marker profiles persist after hour 16?

In NG-5, the only test embryo with later readings, **both qualifying cells lost their NANOG-high/GATA6-low profile at hour 17**. One lineage subsequently expressed both reporters strongly through hour 23. The other ended with both reporters low. NG-7 had seven qualifying cells at the hour-16 landmark, when its recording ended. Their later profiles are unknown. [Registered design](joint_marker_followup_protocol.md) · [Per-cell traces, calibration and gain sensitivity](../archive/study-reviews/2026-11-24-joint-marker-followup/result.json)

## Following the same cells

We followed the same 20 founders with eventual inner-cell-mass descendants as in the original formation analysis. A branch qualified when it began outside either single-marker profile and then had one reporter ≥0.6 and the other ≤0.4, using NG-2’s low/high reference levels. Both channels had to satisfy their cutoffs on the mean of hours 14–16. Persistence required the same profile at **each** reading at hours 17, 18, 19 and 20. The code apportioned the founder’s weight equally between daughters at each division.

| Embryo | Founder units at entry | Hour-16 branches meeting the joint rule | Result over the next four hours |
|---|---:|---|---|
| NG-5 | 11 | 2 NANOG-high/GATA6-low, totaling 1.0 founder unit | Both interrupted at hour 17 |
| NG-7 | 9 | 4 NANOG-high/GATA6-low and 3 GATA6-high/NANOG-low, totaling 4.0 founder units | All 7 censored at movie end |

In NG-5, the descendant of founder 084_009 lost its low-GATA6 classification first. By hour 18 both reporters were high and stayed high across every subsequent reading. In the descendant of 084_020, NANOG fell, taking both reporters into the low range at hour 17. Neither reacquired the original joint profile through hour 23. Across six gain combinations with at least one qualifying NG-5 branch, none retained its call through the next four readings. The remaining three gain combinations enrolled no branch.

![Two NG-5 lineages showing calibrated NANOG and GATA6 from hours 12 to 23](../archive/study-reviews/2026-11-24-joint-marker-followup/ng5_followup.png)

The beige band marks the readings averaged for the landmark call. The grey band separates the low (≤0.4) and high (≥0.6) regions. The dotted line separates the landmark from the seven subsequent hourly observations. Values outside 0–1 can occur because the reference values are class medians.

No nominally qualifying branch in either movie had the same joint profile at every reading from hours 12 to 16. Two NG-7 branches shared the NANOG-high profile at hours 13–16. These readings document continuity *before* the movie ended. Under the same scale, zero founder weight in NG-5 and one unit in NG-7 started with both reporters high. None of the nine nominal landmark calls arose from that both-high subset. The two-movie result therefore cannot estimate a general rate of differentiation from double-positive progenitors.

## Did the thresholds transfer between embryos?

In the NG-2 calibration movie, leaving each labelled reference nucleus out in turn recovered **8/12 epiblast labels** as NANOG-high/GATA6-low and **6/6 primitive endoderm labels** as GATA6-high/NANOG-low. In NG-4, the three terminal nuclei designated EPI-1 all scored **both-high** under the transferred NG-2 scale. Their NANOG ranged from 1.22 to 1.37 and their GATA6 from 2.58 to 2.92 in those units. This directly demonstrates a mismatch for the available NG-4 cells. Both channels must qualify for a single-marker call.

The public annotation script supplies terminal ICM membership for 23 NG-5 and 21 NG-7 nuclei. Its EPI-1 lists are empty for both recordings, and neither contains a node-linked terminal fate table. Consequently neither movie provided the two labelled reference populations required to establish embryo-specific thresholds. The paper reports extended tracking for fate verification in NG-1 and NG-2. The present analysis uses NG-2 for calibration and preserves the reserved movies. The calibration result leaves the biological meaning of interruptions in NG-5 open. [Kim-Yip et al., *Current Biology* (2025)](https://doi.org/10.1016/j.cub.2025.07.031)

The forward reconstruction matched a backward walk through native edges for all 39 follow-up paths, including those with no recording beyond the landmark. All 33 selected branches' raw hourly marker pairs through hour 16 matched the previous lineage archive. Both nominal denominators and exit weights matched the separate formation check, and exit fractions matched the first implementation across all nine gain combinations. All 37 relevant software tests passed. [Registration and input fingerprints](../archive/study-launches/2026-11-24-joint-marker-followup/registration.json)
