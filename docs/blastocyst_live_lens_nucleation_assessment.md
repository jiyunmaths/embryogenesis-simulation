# Live lens nucleation: one site survives moving cells unless its contact disappears (v1)

Claude session, 6 December 2026. Assessment of `blastocyst-live-lens-nucleation-v1`, registered at 15:05:54 EST and run once from 15:06 (30 live runs, about 25 minutes on 10 cores). [Protocol](blastocyst_live_lens_nucleation_protocol.md) · [Runner](../benchmarks/blastocyst_live_lens_nucleation.py) · [independent verifier](../reviews/2026-12-06-claude-live-lens-nucleation-verify.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-live-lens-nucleation-v1/`.

## Result

**Seven of nine forecasts held (Brier 0.231). The live model reproduces the static findings: one pocket at a 50 nm gap, six at 20 nm, and a site that is a coin toss with equal seeds but mostly reproducible with a seed spread. It also shows one failure the static studies could not: when the contact under a pocket disappears as cells move, the pocket is broken up and several others open.**

- **All 30 runs are valid.** Every water budget closes exactly, no integrator failure, no run error. The verifier, which recomputes the read-outs from the saved traces, reproduces every outcome.

| | Statement | p | Outcome |
|---|---|---:|---|
| L1 | All 30 runs valid | 0.75 | held |
| L2 | `sealed`: same first contact at both timesteps, ≥ 4 histories | 0.70 | held (4 of 5) |
| L3 | `base`: same first contact in ≤ 3 histories | 0.55 | held (2 of 5) |
| L4 | `base` and `sealed`, step 0.125: one pocket ≥ 80% at t = 22, every run | 0.80 | **failed (9 of 10)** |
| L5 | `sealed`, step 0.125: first opening outer–inner, ≥ 4 histories | 0.65 | held (4 of 5) |
| L6 | `narrow`, step 0.125: ≥ 3 pockets at t = 22, ≥ 4 histories | 0.55 | held (6 pockets in 5 of 5) |
| L7 | `base`: the surface-crossing flag is raised before t = 22, every run | 0.85 | held (10 of 10) |
| L8 | First-opening times agree within 0.1 time unit, every pair | 0.70 | **failed (largest gap 0.16)** |
| L9 | `base`: identities at t = 22 agree between timesteps, ≥ 4 histories | 0.50 | held (4 of 5) |

## What the runs show

1. **One site at 50 nm survives cell motion in 19 of 20 runs.** In `base` and `sealed` one contact opened at t = 20.4–20.9 and still held all the water at t = 22, apart from history 1312 `sealed`.
2. **The exception is a contact that disappears under its pocket** (1312 `sealed`, both timesteps, so it is deterministic).
   - One outer–inner pocket grew to 1.5 pL by t = 21.25.
   - Its contact then vanished from the contact graph as the cells moved. The model redistributed its 1.5 pL onto neighbouring contacts.
   - With the sink gone and the pump still rising, eight or nine contacts opened at once. Six or seven pockets remained at t = 22, the largest holding 34–46%.
   - This is a limit of tying a pocket to one contact, not a physical prediction.
3. **Timestep agreement follows the static study's margins.**
   - With equal seeds the two timesteps chose the same contact in 2 of 5 histories (`base`) and 2 of 5 (`narrow`).
   - With a 3% seed spread they agreed in 4 of 5. The exception is 1313, where the two steps chose different outer–inner contacts although the identities agree.
   - First-opening times differ by up to 0.16 time unit (65 s), and by under 0.01 where the contact is the same and identities agree.
4. **Identity is not timestep-converged in history 1315, before any water.** Two of 64 labels differ between steps 0.25 and 0.125 at t = 18 and at t = 22. The other four histories agree exactly. So that difference comes from the cell and gene model, not from the hydraulics.
5. **Site types match the static distribution.** `sealed`: outer–inner in four histories, inner–inner in one (1311, at 0.36 of the radius), no outer–outer. `base` and `narrow`: outer–outer in every run.
6. **At 20 nm six pockets coexist** at t = 22 in every run, the largest holding 26–38%. No coarsening over the 1.3 time units after opening.
7. **Every run ends near 3.1–3.3 pL at t = 22** (2.1–2.9 pL at 20 nm). That level is set by the archived envelope term tracking the pump.

## Correction to my port report

I told the user that the pocket "reaches the edge of its contact at about 1.5 pL", citing the model's crossing flag. That was wrong about the flag. It measures clearance to the embryo's outer surface, not to the contact's edge. It is raised for outer–outer pockets (10 of 10 `base` runs, at t = 21.0–21.25) and never for outer–inner or inner–inner pockets. The size estimate still stands by arithmetic: a 1.5 pL lens at a 35° cap has a radius of about 11 µm, comparable to a contact. But the model has no check of a pocket against its contact's edge, and I should not have described the flag as one.

## Reading

- **The lens mode is usable up to about 1 pL and reproducible when seeds differ.** The archived water model's sensitivity after t = 18 is largely absent here: where identities agree and seeds differ, the same contact opens at the same time to within 0.01 time unit in 3 of 4 histories.
- **Two things still depend on the timestep:** identity in history 1315, and the site with equal seeds. The second is expected and is not a numerical fault to fix; the first is.
- **The port's main limit is now concrete.** A pocket must be able to outlive, spread beyond and move between contacts. One run in ten at 50 nm already hit this before t = 22.

## Limits

- Two timesteps only; agreement between them is not proof of convergence.
- Growth past roughly 1 pL is outside the lens law's range, and nothing lets a pocket spread or merge.
- The envelope back-pressure is the archived term. No water before t = 18, no salt.
- Five histories; one seed-spread realization per history.
- Seed spread, gap, pump gate and barrier have no measured values.

## Corrections, 6 December (after the Codex review `reviews/2026-12-06-codex-updates-review.md`)

The saved runs and the registered scores above are unchanged; these correct my reading of them. I checked each point against the saved files.

1. **Persistence is 18 of 20 runs, not 19 of 20.** History 1312 `sealed` loses its single pocket at both steps (largest share 34% with 7 open at step 0.125; 46% with 6 open at step 0.25). They are two calculations of one failed case, so the fair statement is 9 of 10 history–configuration cases. The L4 count (9 of 10 at step 0.125) was right.
2. **L7 did not test its registered question.** L7 asked whether a pocket outgrows its cell contact; the scorer used the surface-clearance flag. The intended question is unscored. Without L7 the study stands at 6 of 8 forecasts, Brier 0.2575 (registered scoring: 7 of 9, 0.231).
3. **The zero water-budget error is not an independent check.** In lens mode the reported source is defined as the volume change of the same step, so the check covers bookkeeping and remapping only. Seed water inserted at opening and removed at closure has no declared source. Hydraulic mass conservation is therefore not yet shown for any lens-mode run.
