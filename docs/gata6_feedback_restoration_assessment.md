# Do settled targets stay double-positive when original GATA6 feedback returns?

**208 of 235 targets stayed double-positive and 27 switched to NANOG dominance** when original GATA6 self-activation was restored. Every target in 36 of the 40 preparations retained double positivity. In the other four preparations, every tagged target switched. All 235 matched controls stayed double-positive and settled when reduced feedback continued under the same fixed ligand.

| Outcome after restoration | Targets | Preparations | When the marker profile became lasting | When all four circuit variables settled in that band |
|---|---:|---:|---|---|
| Remained double-positive | 208 | 36 | Already present at restoration and retained at every hourly reading | 325–359 h after restoration, median 326 h |
| Switched to NANOG-dominant | 27 | 4 | 24–31 h after restoration | 89–96 h after restoration, median 89 h |
| Continued reduced feedback (paired control) | 235 | 40 | Already present and continuously double-positive | Already settled at restoration, 0 h |

The switch was made **169 hours after ligand handoff**, or **+329 hours after pulse withdrawal**. All targets were double-positive and met the low-drift criterion immediately before restoration. Full feedback changed the GATA6 production rate and every target exceeded the drift limit at the instant of the switch. Concentrations were continuous. The last targets settled into their eventual state **359 hours later**, at hour 528 after handoff or +688 after withdrawal. All endpoints persisted through +1440 hours after withdrawal.

The switching targets belonged to preparations 25 (6 cells), 26 (7), 30 (7) and 45 (7). They first left the double-positive band 14–20 hours after restoration. None returned during follow-up. The last targets to re-settle within the double-positive band were 18 cells from preparations 15, 23 and 41. One hourly reading earlier, at hour 358, GATA6 was the only variable still above the drift limit in those cells.

![Marker retention and re-settling times in the 208 targets remaining double-positive and the 27 switching to NANOG dominance.](figures/gata6_feedback_restoration.png)

## What the switch establishes

The reduced circuit had brought every target into a settled double-positive state by hour 169. That marker profile alone was insufficient to predict what an individual target would do when the original feedback law returned. For 208 targets the restored endpoint agreed with the original, always-intact fixed-ligand trajectory to within 5 × 10⁻¹⁴ on the normalized variables. The other 27 reached a different marker state under the same original equations and the same fixed ligand following their interval of reduced feedback. This is a history-dependent response in the fixed circuit over the observed window.

## Scoring and numerical checks

- Both NANOG and GATA6 had to be at least 25% of their respective original reference maxima for double positivity. NANOG dominance required NANOG at least 80% and GATA6 at most 10%. Settlement required 25 consecutive in-band hourly readings and absolute normalized GATA6, NANOG, receptor and ERK rates below 10⁻⁶ per model time unit. The reported hour begins the uninterrupted period of qualification in both paired recipients. We carried forward the 24 observed marker readings preceding restoration.
- Fine-input DOP853 and RK45 agreed on every hourly marker band, final class and settling hour. The coarser formation inputs reproduced all 235 outcomes and the same cohort maxima. Six double-positive targets settled up to 3 hours earlier with the coarser inputs. Under tenfold looser and tighter drift criteria the last retaining target settled at 278 and 441 hours, respectively. These hours describe convergence in the simulation.
- Restarting with the original handoff-matched reduced production term reproduced the uninterrupted control trajectory within 3 × 10⁻¹⁵ on the normalized variables in the primary panel. All targets continued to meet the inherited settling criterion from the switch onward.

[Registered protocol](gata6_feedback_restoration_protocol.md) · [Registration](../archive/study-launches/2026-11-25-gata6-feedback-restoration/registration.json) · [Target timings](../archive/study-reviews/2026-11-25-gata6-feedback-restoration/targets.csv) · [Preparation results](../archive/study-reviews/2026-11-25-gata6-feedback-restoration/preparations.csv) · [Numerical assessment](../archive/study-reviews/2026-11-25-gata6-feedback-restoration/assessment.json) · [Hourly trajectory manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/gata6-feedback-restoration-v1/run.json)
