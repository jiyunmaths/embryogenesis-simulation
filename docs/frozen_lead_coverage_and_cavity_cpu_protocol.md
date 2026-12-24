# Geometry-only coverage and cavity–ligand separation on CPU

## Geometry-only 4-of-8 comparison

Use the saved 128-cell full-secretion controls as the reference. For the geometric null, assume the half-size ICM has half the cells and volume, the same PrE proportion and per-cell apical area, and a geometrically similar cavity-facing interface. The predicted interface area scales as `(1/2)^(2/3)`, and available PrE area as `1/2`. The ratio of available PrE area to interface area therefore scales as `(1/2)^(1/3)`. Report this ratio separately from area measured on the actual normal-size runs. Treat the resulting coverage extrapolation as a geometric null for a future 4-of-8 continuation.

## Cavity capacity and ligand amount

Use the four conserved control tapes from `coupled-lead-cavity-withdrawal-v1` (1501 and 1502 at `dt = 0.0625` and `0.03125`, from `t = 17` to `20`). At the first recorded chemistry interval after the matched cleavage, run this factorial. Keep the saved contact, geometry, division, secretion capacity, uptake, gain and kinetic settings. The native NANOG-dependent secretion and GATA6 commitment feedback evolve in all arms.

| Arm | Cavity capacity during the window | Cavity ligand amount at the fork |
|---|---|---|
| Native sham | Native trace | Native |
| Volume only | Cap at 150 pL | Native |
| Amount only | Native trace | Remove the share corresponding to 150 pL at the original cavity concentration |
| Both | Cap at 150 pL | Same one-time removal as amount only |

After the initial treatment, carry the cavity ligand and cell states forward in all arms with native exchange and no further explicit ligand withdrawal. The combined intervention preserves the initial cavity ligand concentration. Changing volume here changes the ligand compartment capacity. It holds the recorded geometry and conductances fixed, so this test isolates dilution and ligand storage from mechanical remodeling. It tests a single initial ligand removal, whereas earlier moving deflation runs also removed ligand during ongoing fluid withdrawal.

Recover daughter volume fractions from successive tape operator states. Carry cellular ligand by those fractions, reconstruct conservative NANOG/GATA6 inheritance with the native seed-specific shifts, and carry commitment memory by the same lineage addresses as the live code. Reconstruct and audit the untreated transport and marker trajectories across every division. Run BDF and Radau. Require the native sham to reproduce all saved marker labels, with maximum normalized marker error at most `1e-5`, maximum raw signal and ligand amount error at most `1e-6`, and mass balance residual at most `1e-9` after accounting for the initial intervention. Require BDF/Radau agreement in labels and normalized marker error at most `1e-6` in each arm. Score continuous marker changes and endpoint classes among the original unresolved, strictly internal, cavity-facing ICM roots and their descendants. Keep each history/clock result visible.
