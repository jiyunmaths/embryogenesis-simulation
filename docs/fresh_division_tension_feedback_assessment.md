# NANOG-dependent tension changes cell shape more than tissue shape

All nine tension-feedback branches reached t = 23.85 with 64 cells. At
the registered gain of 0.25, **all 576 endpoint labels matched their
feedback-off controls by lineage address**, and both founders contained
N-high and G-high cells in every branch. Feedback and control started
from matched t = 16.2 entries and used the same early division schedule.

| History and cue | First sustained coexistence, feedback / control | Endpoint N-high / G-high / intermediate, both | Both daughters retained the profile of each resolved feedback mother |
|---|---:|---:|---:|
| 1301, zero | 17.700 / 17.700 | 32 / 32 / 0 | 20/20 |
| 1301, positive | 17.500 / 17.500 | 28 / 36 / 0 | 23/23 |
| 1301, reversed | 17.925 / 17.925 | 30 / 32 / 2 | 14/14 |
| 1302, zero | 17.900 / 17.900 | 30 / 28 / 6 | 17/17 |
| 1302, positive | 17.775 / 17.775 | 32 / 32 / 0 | 20/20 |
| 1302, reversed | 18.075 / 18.075 | 32 / 32 / 0 | 15/15 |
| 1303, zero | 17.925 / 17.925 | 30 / 33 / 1 | 15/15 |
| 1303, positive | 18.100 / 18.150 | 28 / 36 / 0 | 15/15 |
| 1303, reversed | 17.775 / 17.775 | 28 / 36 / 0 | 18/18 |

Whole-tissue coexistence began at the same saved observation in eight
branches and about 0.05 time units earlier with feedback in the 1303
positive-cue branch. The `10000` mother in 1301 with zero cue was N-high
before division under feedback and intermediate in the control. Both
daughters were born N-high under feedback and intermediate in the
control, and both ended N-high in both runs. The other 287 families had
the same maternal and daughter labels at birth.

The final contact-conductance matrices changed by 5.3–9.4%, measured as
the Frobenius norm of the difference divided by the control norm. The
fraction of conductance between the two founders decreased by 0.01–0.19
percentage points. Within founders, the share joining opposite resolved
profiles changed by at most 0.94 percentage points. Across the whole
tissue, the N-high to G-high share of total conductance increased in
eight of nine branches, by 0.10–0.41 percentage points, and fell by 0.05
in the 1302 positive-cue branch. **The endpoint contacts give no evidence
of sorting into separate N-high and G-high groups at gain 0.25.** This
comparison measures contact mixing at t = 23.85.

## Matched shape comparison at t = 23.85

We restarted each feedback-off history from its saved t = 21.0
checkpoint and ran it to t = 23.85 on its original GPU. At all 39
observations per history, cell addresses, volumes, conductances and
chemistry for all three cues matched the archived controls exactly.
The three cue conditions share the same feedback-off geometry within
each history. The endpoint comparison pairs each feedback branch with
its own cue-matched control and compares cells by lineage address.
Both branches start from the same t = 16.2 entry and use the same
scheduled divisions, ligand kinetics and force law apart from the
NANOG dependence of tension.

Each cell's smooth occupancy uses the phase field with phase carry.
Tissue shape uses the sum of those occupancies capped at one. The axis
ratio $\sqrt{\lambda_{\max}/\lambda_{\min}}$ compares the longest and
shortest spatial spreads of the corresponding occupancy, using the
extreme eigenvalues of its spatial covariance. An isotropic shape has
an axis ratio of 1. The control tissue ratios declined from 1.07623
to 1.07111 (1301), 1.08677 to 1.07732 (1302), and 1.08915 to 1.08137
(1303) over the replay interval.

All changes below are feedback minus control. Cell summaries are
medians of the paired cell differences within each branch and profile.

| History and cue | Control tissue axis ratio | Change in tissue axis ratio | Long-axis rotation | Median N-high cell change | Median G-high cell change |
|---|---:|---:|---:|---:|---:|
| 1301, zero | 1.07111 | +0.00009 | 0.515° | −0.01599 | +0.04340 |
| 1301, positive | 1.07111 | +0.00012 | 0.513° | −0.01685 | +0.04208 |
| 1301, reversed | 1.07111 | +0.00005 | 0.468° | −0.01530 | +0.04672 |
| 1302, zero | 1.07732 | +0.00141 | 0.232° | −0.01798 | +0.04637 |
| 1302, positive | 1.07732 | +0.00153 | 0.254° | −0.01820 | +0.04354 |
| 1302, reversed | 1.07732 | +0.00120 | 0.254° | −0.01921 | +0.04163 |
| 1303, zero | 1.08137 | +0.00083 | 0.327° | −0.01923 | +0.03615 |
| 1303, positive | 1.08137 | +0.00097 | 0.420° | −0.01894 | +0.04008 |
| 1303, reversed | 1.08137 | +0.00111 | 0.338° | −0.01901 | +0.04538 |

All 270 N-high cell observations had a lower axis ratio with feedback,
and all 297 G-high observations had a higher one. Nine intermediate
observations are included in the tissue measurements. Cell asphericity
showed the same directions for the branch medians. Tissue asphericity
increased by $1.29\times10^{-5}$ to $6.96\times10^{-5}$. The largest
relative change in tissue axis ratio was about 0.14%, and the long axis
rotated less than 0.52° in every comparison.

### Why the tissue responds less than the cells

The feedback law raises the scalar surface tension as NANOG increases.
With volume constrained by the mechanics, higher tension favors a
compact cell shape. Lower-tension cells can deform more as they
accommodate their neighbors. That force balance is consistent with
rounding in N-high cells and elongation in G-high cells. The scalar
tension law specifies no common direction for those deformations.

The tissue tensor measures the spatial spread of the combined occupied
region. When neighboring cells reshape a shared interface, one cell's
occupancy can replace the other's at nearly the same location. This
changes each cell's tensor and can change contact conductance while
barely changing the combined occupancy. To change the tissue axis
appreciably, local changes must add up to a directional redistribution
of tissue occupancy. The observed contact mixing and small endpoint
axis changes are consistent with the local shape responses largely
being absorbed within the packed tissue. The measurements do not
quantify how much comes from internal interface motion versus
deformation near the exterior.

**Remaining protocol deviation.** The replay fills the gap in the
matched endpoint shapes and supplies the late control trajectory.
Feedback-on phase fields are available at t = 16.2 and t = 23.85.
The intervening feedback-on shape trajectory remains unavailable,
so transient tissue anisotropy and persistence of an axis are
unresolved. The shape comparison uses one mechanical grid and timestep
and three independent histories.

[Replay protocol](fresh_division_control_shape_replay_protocol.md) ·
[Control replay and paired shape data](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-division-control-shape-replay-v1/comparison.json) ·
[Feedback checkpoint shapes](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-division-tension-feedback-comparison-v1/shape.json)

## Paired CPU chemistry audit

`fresh_division_tension_feedback_compare.py` completed both chemistry
replays, 0.001875 and 0.0009375, for all 9 branches. All 18 replays
reproduced the saved maternal, daughter birth and endpoint labels.
Both daughters of all 157 resolved feedback mothers retained their
maternal profile at every audited chemistry step. The largest replay
ligand-budget residual was 1.90 × 10⁻¹³, and all recorded division events
passed the existing conservation and connectivity checks. The audit
uses the recorded feedback geometries at one mechanical grid and
timestep. Cue conditions and cell families are nested within three
independent histories.

[Protocol](fresh_division_tension_feedback_protocol.md) ·
[Completed paired comparison and chemistry audit](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-division-tension-feedback-comparison-v1/comparison.json)
