# Repaired implicit 1314 replay: final assessment

**PASS** under the registered numerical gates. This is one developmental history with four numerical clock/tolerance replays. It is not an independent biological cohort. All four replays completed through t=48.

## Full-state comparison

| Quantity | Largest common-time difference | Gate |
|---|---:|---:|
| Owned water | 2.42150879e-07 | 1e-6 model units |
| Owned salt | 3.99379457e-07 | 1e-6 model units |
| Free-bulk amounts | 2.07561361e-07 | 1e-6 model units |
| Film amounts | 7.34633803e-07 | 1e-6 model units |
| Native lifts | 4.8663444e-07 | 1e-6 native units |
| Source ledgers | 4.82670324e-07 | 1e-6 model units |
| Cavity share | 1.75234246e-06 percentage points | 0.01 percentage points |

These compare maximum steps 0.01, 0.005 and 0.0025 plus tenfold tighter tolerances at 0.005 over every saved 0.005 observation, with compartment and edge identity alignment. Endpoint vectors are checked too. The complete comparisons are in `audit.json`.

## Independent method and maintenance checks

The reconstructed tighter t=44.5 failure-window comparison has maximum full-state BDF/Radau difference 1.0789863e-09 over t=44.5–44.51. The independent final-interval Radau audit passed over t=47.5–48, including the final geometry remap; see `radau-audit.json`. Radau replaces BDF for the amount/film/source subsystem; native lifts retain their separately controlled DOP853 integration. This does not mean Radau independently reran the entire t=43–48 history or independently integrated native lifts with Radau.

The first final-interval report incorrectly compared an in-memory tuple identity with its JSON list representation. Its numerical errors were within every gate, but the metadata check returned false. That report and audit source are preserved in `report-before-label-normalization/`. The corrected audit normalizes the two label containers, verifies that different identities still fail, records every criterion and both labels, and repeats the independent Radau integration. The registered thresholds and frozen replay source are unchanged.

Minimum dominant shares across the four replays: 85.422435%, 85.422435%, 85.422435%, 85.422436%. Endpoint shares: 92.512058%, 92.512058%, 92.512058%, 92.512058%. The same enclosed cavity remained above 80% at all checked accepted states, fixed observations and geometry boundaries. This is sampled qualification, not certification of every dense-output point.

Maximum end-of-replay owned water/salt budget residual: 8.8817842e-15. Maximum endpoint film charge/release residual: 3.27186195e-14. Native slit liquid storage was zero at the registered geometry checks. Largest geometry-only tolerance extension: 0; no such extension is added to actual amount arrays or source ledgers. Largest boundary-startup scaled discrepancy: 6.44354687e-06 (gate 0.05).

## Diagnosed failure and repair

The predecessor is preserved unchanged. Its exact t=44.5 restart is reconstructed with zero prefix initial-state discrepancies and reproduces the original failure. A film-only Newton probe at an empty owner globally rescaled unrelated film banks to zero, creating a spurious Jacobian near 9.96e13. Dry-film tangent constraints alone did not repair that defect.

The repair removes global trial projection, integrates free bulk and film amounts independently, reconstructs owned amounts conservatively, and retains internal bulk state across events. Edge-specific opening events and a short conservative, error-controlled boundary startup handle first wetting. Source clocks use local elapsed time; accepted states are validated directly even when physical timestamps round to the same float. Componentwise finite differences follow each amount's tolerance. Fixtures verify trial locality/purity and the coordinate-rate identity.

V2 completed the three standard branches but stalled at tighter tolerances: its event endpoint was converted to an absolute clock and back before dense evaluation. This displaced the saved tighter endpoint by 3.74e-15 and retriggered the dry-film boundary. V3 introduced restart from the exact accepted local endpoint; v4 retains this repair. None of the final comparisons substitutes a completed v2 branch. The cold failure-window BDF/Radau comparison also uses the tighter checkpoint and tolerances. Unsuccessful relative/scaled Newton probes were not adopted. The actual water/salt, pressure, pumping, donor, wetting-scale and wall parameters are unchanged from the predecessor's continuous-native-wetness branch.

V3 cleared the failure point but failed the tolerance comparison by t=44.5. An exactly dry compartment with no incident film or mechanically opened face received a roundoff water seed around 1e-28. Its dry state is an exact invariant, but positive perturbations grow initially at about 47.45 per time unit. V4 preserves this invariant within each mechanical-switch segment: zero bulk water and constant salt only for exactly dry, non-film-endpoint, mechanically inactive compartments. A real positive initial amount, incident film or mechanical opening releases this restriction. No positive amount is rounded down. The original rate function is checked to vanish on the invariant, including 24 other-state perturbations; constant rows/columns are excluded from Newton differentiation. The fixed-observation invariant audit passed. All four full replays above use v4 from the original t=43 state; v3 is preserved separately.

## Limits and interpretation

The earlier exact-positive native-force law remains unqualified: the predecessor had already replaced it with continuous wetness. The present result concerns that corrected branch, with explicitly recorded numerical dry-film and tolerance-limited geometry handling.

This is maintenance of an inherited cavity on prescribed moving geometry, with unlimited donor replacement and an inherited wall/pumping-area proxy. No explicit lumen wall or excluded cell volume is created. Even a numerical pass does not establish spontaneous coalescence from a zygote, a physical blastocoel, or biological shape symmetry breaking. Protocol, code hashes, failed variants and detailed local diagnostics are retained.

The dry-invariant repair qualifies the specified exact-zero initial condition. It does not establish insensitivity to real positive water seeds: the constitutive dry equilibrium can be unstable. A physical, water-conserving nucleation law and finite-seed sensitivity remain separate questions.

![Full-state refinement](implicit-refinement.png)
