# Cavity ligand compartment: assessment

Claude session, 7 December 2026. Study `blastocyst-cavity-ligand-compartment-v1`, registered 09:51:15 EST, run once. [Protocol](blastocyst_cavity_ligand_compartment_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-ligand-compartment-v1/` (`summary.json`, `verification.txt`, `runs/`).

## Result

**8 of 10 forecasts held, Brier 0.189.** All 30 runs passed the gates, including the ligand ledger with the cavity in it. The independent verifier reproduces every outcome.

With the cavity as its own ligand compartment and no decay in it, the cavity changes no cell's fate in any history. The loss of GATA6-high cells found earlier is therefore a consequence of ligand decaying in the cavity, not of the cavity itself. When cavity ligand decays at the tissue rate, the loss returns.

Cells changed against the no-cavity run at t = 30 (mean cell ligand as a fraction of the no-cavity value):

| History | old rule | no decay | decay × 0.1 | decay × 1 |
|---|---|---|---|---|
| 1311 | 16 (0.49) | 0 (0.98) | 0 (0.86) | 3 (0.45) |
| 1312 | 24 (0.64) | 0 (0.96) | 0 (0.83) | 27 (0.66) |
| 1313 | 10 (0.46) | 0 (0.97) | 0 (0.85) | 3 (0.44) |
| 1314 | 10 (0.45) | 0 (0.97) | 0 (0.85) | 0 (0.44) |
| 1315 | 9 (0.48) | 0 (0.98) | 0 (0.87) | 0 (0.46) |

| | Statement | p | Outcome |
|---|---|---|---|
| C1 | All 30 runs pass the gates | 0.70 | held |
| C2 | Old rule repeats the earlier counts exactly | 0.90 | held (16, 24, 10, 10, 9) |
| C3 | No decay: ≤ 2 cells change in every history | 0.55 | held (0 in all) |
| C4 | Full decay: ≥ 3 cells change in ≥ 4 of 5 | 0.60 | **failed** (3 of 5: 3, 27, 3, 0, 0) |
| C5 | Full decay changes fewer cells than the old rule, every history | 0.70 | **failed** (1312: 27 against 24) |
| C6 | Changed cells ordered no decay ≤ × 0.1 ≤ × 1 | 0.55 | held |
| C7 | Every cell changed under full decay was GATA6-high | 0.65 | held (33 of 33) |
| C8 | No decay: mean ligand ≥ 0.9 of no-cavity value | 0.65 | held (0.96–0.98) |
| C9 | No decay: cavity concentration within the range of its facing cells | 0.55 | held (within 1% of their mean) |
| C10 | No decay: changed cells at step 0.0625 within 1 of step 0.125 | 0.70 | held |

## What the runs show

- **A cavity without decay is neutral.** It fills to the mean level of the cells around it and holds 2–4% of ligand out of circulation while it grows. No cell changes class. Linking cells across the cavity, which I thought might shift fates, does nothing here.
- **A tenth of the tissue's decay lowers ligand by 13–17% and still changes no cell** by t = 30. Ligand is still falling at about 1.5% per time unit as the cavity grows, so this arm has not reached its end state.
- **Full decay reproduces the old rule's ligand loss.** Mean ligand at t = 30 is 0.44–0.66 of baseline, the same as under the old rule. Exchange between cells and cavity is fast enough that the finite conductance does not limit the sink.
- **The two failed forecasts are a timing effect (post hoc).** Hour by hour, ligand under full decay follows the old rule about half a time unit later, and cell changes start correspondingly later: in 1311 the old rule has 7 changed cells at t = 29 and 16 at t = 30, full decay 0 and 3. In 1312, where changes begin earliest, full decay has caught up and passed the old rule (27 against 24). The counts at t = 30 are snapshots of the same transition at different stages, so "fewer cells than the old rule" was the wrong thing to forecast.
- **Direction is unchanged.** All 33 cells changed under full decay were GATA6-high.
- The one changed cell in 1315 at step 0.0625 is the known one-cell difference between steps in the no-cavity run, as the scorer's note anticipated.

## Limits

- **The decay rate of ligand in the cavity is now the deciding unknown**, and I have no measured value for it. Between zero and a tenth of the tissue rate the cavity is harmless by t = 30; at the tissue rate it erodes the GATA6 lineage.
- **End states are not reached** in the `partial`, `decaying` and old-rule arms; all are still moving at t = 30.
- **The cavity cannot enrich ligand in this model.** With symmetric exchange it sits at the mean of its facing cells. The reported support of the GATA6 lineage by luminal FGF4 (from memory, unverified) would need secretion directed into the cavity or retention there. That is a separate build.
- The timing explanation of C4 and C5 was found after the outcomes and is not a registered result.
- Cavity size and timing rest on unverified envelope constants and an unchecked filling rate.

## Recommendation

Adopt the compartment with no decay as the default cavity ligand rule: it conserves ligand, adds no constant, and removes an effect that came from an accounting choice. Keep the decay switch for sensitivity runs. The old rule should not be used for identity results after t ≈ 27.

## Default switched (7 December 2026, after the study)

The user accepted the recommendation. `LiveCavityParams.cavity_ligand` now defaults to `"compartment"` with `cavity_ligand_decay = 0`. Consequences:

- Any new pocket-body run uses the compartment unless it sets `cavity_ligand="capacity"`.
- The runners of finished studies that relied on the old default (`blastocyst_pocket_body.py`, `blastocyst_shell_cavity.py`, the `cavity` arm of `blastocyst_cavity_identity.py`, the `capacity` arm of this study) would no longer reproduce their identity outputs if rerun from the working tree. Their cavity results (water, pressure, placement) do not depend on the ligand rule only if identity does not feed back on mechanics, which it does weakly through tension; exact reproduction needs the model copies saved in each study's output folder (`pinned_*.py`).
- Models without pocket bodies are unaffected.
