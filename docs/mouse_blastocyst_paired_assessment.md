# Same-source full-filling blastocyst replays

The [registered comparison](mouse_blastocyst_paired_protocol.md) starts histories 1313 and 1314 from zygotes and runs each to time 27. The control uses the combined mechanics and adaptive reaction clock. The clearance arm excludes only dry contacts that would reach the exterior in a trial hydraulic step. Each pair uses a common timestep, and every run uses one archived source manifest.

All eight runs reached time 27, passed the solver checks, and retained one enclosed cavity throughout the saved 128-cell interval. Seven passed strict sampled containment. Halving the timestep clears the original 1314 flag while preserving the opening contact. Across the four pairs, the clearance rule changes zero first-64-cell counts. The largest count is 13 against the approximate mouse reference of 22. All eight runs have at least one 128-cell frame with a split inner group.

## Completed coarse runs

Here, `inside / largest` gives strictly inside cells and the count in the largest connected component. At the first 64-cell frame, 22 is the approximate mouse imaging reference. The near-450 pL column uses the nearest saved 128-cell frame. The final column gives the minimum fraction of inside cells in the largest component across the whole 128-cell window.

| History | Arm | Strict sampled containment | Inside at 64 cells | First 128 inside / largest | Near 450 pL inside / largest | At time 27 inside / largest | Minimum connected fraction |
|---|---|---|---:|---:|---:|---:|---:|
| 1313 | Control | Pass | 13 | 22 / 20 | 18 / 10 | 16 / 8 | 42.9% |
| 1313 | Clearance | Pass | 13 | 22 / 20 | 18 / 10 | 16 / 8 | 46.7% |
| 1314 | Control | One crossing at 9.375 | 11 | 29 / 29 | 25 / 24 | 26 / 25 | 95.7% |
| 1314 | Clearance | Pass | 11 | 18 / 14 | 13 / 13 | 15 / 13 | 50.0% |

The four coarse runs pass the water, ligand, and fitted-envelope solver checks. Every saved 128-cell frame has one enclosed cavity. The largest connected component equals the strict inside census on 2 of 20 frames in each 1313 arm and on 9 of 20 versus 1 of 20 in the 1314 control and clearance arms. Both marker profiles remain present among inside cells in all four endpoints.

In 1313 the screen rejects no contact. Both arms open `01101–11100` at time 9.34027 and reach first 64 cells at 198.23 pL. Small continuous geometry differences accompany the same milestone counts and endpoint markers. In 1314 the screen rejects the native first `00011–00111` lens and a second candidate `00000–01111`. It opens `00100–11101` at time 9.29578 instead of the original time 9.29145. Both cavities are promoted at time 9.375. Promotion water falls from 0.7695 to 0.7348 pL. The opening-site change clears the sampled crossing and reduces late retention. At first 128 cells, the count of originally inner descendants retained inside falls from 21/32 to 9/32. The matched first-64 volumes are 198.64 and 198.61 pL.

The paired dry prefixes have exact agreement in cell count, lineage addresses, inside classification, marker calls and water. The small nonzero exterior area differences are reported separately. Both coarse pairs keep the same division address schedule. Component sizes are read from the stored fitted geometry, while the inside and marker counts are independently recounted from saved cells. The audit verifies agreement between the live trace and final result record.

## Fine runs

| History | Arm | Strict sampled containment | Inside at 64 cells | First 128 inside / largest | Near 450 pL inside / largest | At time 27 inside / largest | Minimum connected fraction |
|---|---|---|---:|---:|---:|---:|---:|
| 1313 | Control | Pass | 12 | 16 / 10 | 15 / 7 | 15 / 9 | 45.5% |
| 1313 | Clearance | Pass | 12 | 18 / 10 | 14 / 6 | 12 / 5 | 38.5% |
| 1314 | Control | Pass | 13 | 14 / 11 | 10 / 7 | 10 / 7 | 33.3% |
| 1314 | Clearance | Pass | 13 | 14 / 11 | 11 / 7 | 9 / 6 | 36.4% |

At 0.0625 both 1314 arms pass the solver and strict sampled containment checks, and the screen rejects no contacts. Both open the same `00011–00111` contact as the coarse control, at about time 9.29096. The finer geometry step promotes a smaller lens to an explicit cavity at an earlier frame, with 0.1666 pL at time 9.3125 versus 0.7695 pL at 9.375 in the coarse control. Both fine arms retain 13 connected inside cells at first 64 cells and 196.91 pL. At first 128 cells, both have 14 inside at 418.69 pL. Their inside counts differ by one near 449.88 pL and at the endpoint even though the screen rejected no lens. Neither has all inside cells connected at any of the 40 late samples. The coarse control's larger inner mass is sensitive to the timestep.

In 1313 both fine runs open `01101–11100`, the same contact as their coarse counterparts. Both reach time 27 at 485.85 pL and clear strict sampled containment. The screen rejects no contacts. Both have 12 connected inside cells at first 64 cells and 196.49 pL. Near 449.46 pL the control has 15 inside and the clearance arm has 14. The largest connected groups are seven and six. Each run has zero fully connected samples in the 40-frame late window. With zero exclusions, differences in inside counts measure sensitivity to numerical variation between replays.

## Audit and interpretation

The audit verifies all 1,175 archived source hashes, agreement with the eight result manifests, trace equality, the numerical gates, and paired division schedules. In every pair the discrete dry prefix agrees exactly. The largest dry difference in a stored exterior cell area is 4.33 × 10⁻⁶ µm². The small dry differences and the late differences with zero exclusions make exact cell histories more sensitive than the shared census conclusions. Both fine-step controls pass containment as assessed on sampled geometries and the frozen-geometry hydraulic steps.

The old full-filling reference keeps four and seven inside at 64 cells in 1313 and 1314 at either timestep. The combined model improves on those developmental references, whose chemistry and dry geometry differ. Changing the dry-opening rule in the actual matched comparisons leaves the early census unchanged. The coarse 1314 rule clears the flag by redirecting the first opening, which is accompanied by a smaller later mass at the same cavity size. Refinement clears the flag at the original contact, with a decline in late connectivity. The results support cavity retention and partial inner tissue retention under full filling. They leave the anatomical census and sustained ICM connectivity below the targets. Raw simulation data and the pinned source snapshot are in the `mouse-blastocyst-paired-v1` benchmark directory on the project data drive.
