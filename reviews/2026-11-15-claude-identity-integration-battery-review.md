# Review: identity integration battery (14–15 November)

Claude session, 15 November 2026. This review covers the battery registered
late on 14 November: the unequal-partition panel
(`identity-partition-robustness-v1`), the free-surface ALE candidate
(`free-multicell-spatial-repair-v1`), the experimental readiness check and the
32-path moving-contact panel (`moving-contact-identity-v1`). Items 45–49 in
`docs/current_state.md` (communication through identity-next) are not reviewed
here. All my calculations below are scratch, post hoc and unregistered.

## Summary

- **Numerics and bookkeeping hold up.** Both identity panels are complete, and
  their independent readers pass 120,346 and 345,741 checks respectively. The
  ALE rejection is carefully argued, and its preserved reader failures are
  handled honestly.
- **Both positive identity results were forced by the one-cell state map.**
  Every selected cell's input stays inside the bistable window (0.0533 to
  0.1032) throughout. The imposed perturbations are 3.7 to more than 40 times
  smaller than the push needed to leave the basin. Neither panel registered a
  probability forecast, so neither could have contradicted an expectation.
- **The moving-contact result is not yet in the docs.** It finished at 00:51
  and its automatic review passed. `docs/identity_integration_battery_assessment.md`
  (last edited 23:42) still says the panel is "running", and
  `docs/current_state.md` has no item for it.

## 1. Unequal partition

**Reproduced.** In the forecast file, the concentration multipliers for the
daughter pushed away from its profile are G ×0.778, N ×1.222 (G origin) and
G ×1.182, N ×0.818 (N origin). R and E copy. The source inputs of the
selected cells span 0.0601–0.0975.

**Post-birth input stays in the window.** From the 72 Radau unequal-birth
paths, these are the input ranges of the selected daughters after birth:

| Context, origin | Input range after birth |
|---|---|
| Shared, G (sham) | 0.0600–0.0636 |
| Shared, N (pulse) | 0.0618–0.0650 |
| Local, G (sham) | 0.0611–0.0755 |
| Local, N (pulse) | 0.0787–0.0986 |

**Basin margin along the registered direction** (one cell, clamped input,
displacement scaled by k times the registered split, until the strict band is
lost):

| Input | G origin, lost at k | N origin, lost at k |
|---|---:|---:|
| 0.0601 | 4.48 | >40 (never lost) |
| 0.0693 | >40 | >40 |
| 0.0965 | >40 | 4.60 |
| 0.1000 | >40 | 3.71 |

The registered split is k = 1. Every selected daughter therefore sits at least
3.7 times inside its basin edge, at an input where its state exists. 6/6
retention in every group was the expected outcome. The test confirms that
native ligand after birth does not move cells out of the window. It cannot
discriminate robustness, because the perturbation never approached the edge.

**Proximity failure is inherited.** Local G preparation 4 misses proximity
after copying (0.011650) as well as after unequal partition (0.011996), so the
unequal split adds only 0.00035. The assessment says this correctly.

**The forecast has no probabilities.** The file records the known folds but
explicitly makes no outcome prediction ("deliberately conditional"). The folds
were in hand before the run, so a margin calculation like the one above could
have been registered.

## 2. Moving contacts

**Result.** All 32 paths complete in 4,516 s. The independent reader passes
345,741 checks with no failures. Every path keeps all four profiles strictly
(G0, N0, G1, N1 codes 1/0/1/0 at both late windows). There are no band
disagreements, and new marker production is 84–101 initial stocks.

Effects, normalized G/N:

| Contrast | Effect | Numerical spread | Resolved (≥0.01 and >5× spread) |
|---|---:|---:|---|
| Tension/adhesion vs cross off | 0.0017 | 5.4e-6 | no |
| Full vs tension/adhesion | 0.0009 | 4.8e-6 | no |
| Fixed chemical contacts vs full | 0.0153 | 1.4e-5 | **yes** |

Contacts do rearrange mechanically. One pair goes from area 0 to about 1.4,
and another from 0.36 to 0. Freezing the chemical conductance at its initial
matrix therefore shifts G in the two G cells by about ±0.03 (1.81 vs 1.84,
1.85 vs 1.83). Material and polarity feedback add nothing detectable.

**Retention was again forced.** In every arm each cell's input stays between
0.0562 and 0.0975, inside the window. The construction loses ligand over the
run (the medium starts at the mean and is source-free), so the G cells' input
falls from 0.069 to 0.0564 and 0.0580. That is 5.7% and 8.8% above the G fold
at 0.0533. The input is nearly flat over 80–100 (G0 0.05623 → 0.05636). It is
the closest approach to a threshold in this battery, but it does not cross.

**The two source clocks are one starting state.** Initial physical states
differ by at most 3.6e-9 (relative 9e-9), and final G/N/R/E by 1.4e-12.
Paths from the two clocks are numerical duplicates, not alternatives with
distinct chemistry. The protocol already states "one chemical preparation".
The spread for each contrast therefore mostly reflects solver and cap
differences.

**Supported claim.** Within one engineered confined preparation, moving
versus frozen chemical contacts makes a small, numerically resolved,
continuous difference to G levels, with no categorical consequence.
Retention itself is not evidence of contact robustness, because no cell left
the bistable window.

## 3. Free-surface ALE candidate

The rejection is sound. The candidate fails efficacy at every finer saved
state: tangential squared speed rises 1.6–9.1% instead of falling. No
strength was tuned after outcomes. The index bug, the failed original reader
(non-unique nearest points on symmetric fans) and the separate set-valued
certificate are all preserved without relabelling.

**Cross-check against my rim study.** Its analytic and saved raw-facet values
(0.311/0.163/0.108 and 0.518/0.339/0.238) match mine exactly. Its rim
variational residual 0.0013/0.0045/0.0052 is a summed norm
sqrt(Σ r²/m) over rim vertices, not a per-length average, so it is not
directly comparable with my discrete rim force (at most 0.0020). Both are
about 0.3% of the boundary loads, so they agree that the rims are balanced. A
tangential-only cure was unlikely anyway: my split shows the late motion is
99.98% reparameterization, which the corrected observables handle without any
mesh map.

## 4. Readiness check

The readiness check is correct as a blocking check. It makes zero fits,
integrations or reserved-outcome reads. Four mapping inputs are missing:
observation/error law, starting ensemble, physical time conversion and
drug-to-signal intervention. These still need the user.

## Minor points

- The partition output's inherited `interpretation` string calls unequal
  events "concentration-copy". It is documented and not used as evidence. It
  should be fixed in the code before the next use, not in frozen output.
- Unexplained BDF warnings recur (four here). Saved states pass, but the
  cause has not been looked for in several studies now.

## Suggestions

1. Record the moving-contact result in the battery assessment, current_state
   and lab notebook. This is the owning session's job; I have not edited its
   documents.
2. For any future robustness or retention panel on this circuit, register the
   one-cell window and basin margin with a probability forecast. Choose a
   perturbation or input history that crosses a fold or approaches the basin
   edge, so that the outcome is not settled before the run.
3. A discriminating version of the moving-contact test would need contact
   changes that move some cell's input across 0.0533 or 0.1032. Examples are a
   cell gaining or losing most of its contacts with opposite-profile cells, or
   a G cell near the fold. As constructed, the G cells come within 6–9% of
   the fold.

## Scratch files

- `/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/b4ec7005-2b84-40f1-89ce-766c01e83c49/scratchpad/partition_margin.py`
  (basin margins along the registered split).
- The input ranges and source-clock differences were computed inline from
  `cases/*.npz` in the two study roots.
