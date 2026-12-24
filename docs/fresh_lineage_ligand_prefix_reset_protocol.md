# Which maternal marker carries the early ligand effect?

Use the three previously confirmed handoffs at t = 19.245, 21.980 and
20.230 for mothers `11101`, `10010` and `01011`, respectively. At each
handoff, set the mother's NANOG or GATA6 to the amount in the same mother
under the one-cell signal at that instant. Volumes are shared across the
paired replays, so matching amounts also matches concentrations. Test a
no-reset control, a reset of both markers, and continuous one-cell signal
as controls. Keep the two-cell removal and full ligand dynamics in all
arms. After handoff, use the one-cell ligand trace in the mother and both
daughters. Apply no further marker resets.

When the handoff falls inside a chemistry substep, split that substep at
the handoff and linearly interpolate the saved donor ligand only for
the new solver stages. Apply the same split to all arms. Check no-reset
and continuous one-cell controls against the prior handoff scan. With
both markers reset and the same sensed ligand afterward, require the
target's subsequent marker states to reproduce the continuous one-cell
signal control. Repeat at both chemistry steps. Score G-high at birth and
at every checked chemistry step through t = 31.5. Also report final labels
when a reset delays G-high past birth.
