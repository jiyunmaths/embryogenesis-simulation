# How a contact's conductance changes as its pocket grows: assessment

Claude session, 3 December 2026, 08:15 EST. Study `blastocyst-opening-contact-stokes-v1`.

- **Protocol:** `docs/blastocyst_opening_contact_stokes_protocol.md` (sha `c600b328…`), registered 07:32 with the runner pinned.
- **Runner:** `benchmarks/blastocyst_opening_contact_stokes.py` (sha `f846cd5a…`).
- **Outputs:** `output/benchmarks/blastocyst-opening-contact-stokes-v1/` (`summary.json`, `geometries.json`, `verification.json`, `run.log`).
- **Run:** once, 07:40–08:11, CPU only, 4 workers at nice 19 (another session was using 6 cores), 31 minutes. Nothing was rerun or changed after launch.

## Result in brief

- **Pocket growth barely opens a contact.** With the film fixed, conductance follows the thin-film (lubrication) law: a slow logarithmic rise. Growing the footprint from 0.10 to 0.90 of the contact radius multiplies the pocket's volume by 729 and its conductance by 19–26.
- **It is not a power law in volume.** The equivalent exponent is 0.21 for a small pocket, 0.47 at half the contact radius and 0.9 at 0.70. It passes the assumed 2.11 only beyond about 0.85 of the contact radius, and reaches 2.5 at 0.90 in the thinnest film.
- **The conductance scales as film thickness cubed** (exponent 2.93 for thin films, 2.86 for thick). The exponent 2.11 used so far belongs to the rectangular duct, as the protocol argued.
- **The resolved value sits 4–8% below the lubrication formula** over most of the range in the thinnest film, and further below near the rim (22% at 0.95). The formula's divergence at the rim is therefore softened, not sharpened.
- **Six of nine registered statements held** (H1–H5 and H9, Brier score 0.195). The thick-film conductance exponent was about 2.86 at every angle, above the 2.7 cutoff in H6. The lens-pressure spread exceeded 5% in nine of ten footprints and varied with grid refinement (H7). Moving inflow to the apex changed conductance by 7.6% in one of 30 geometries, exceeding the 5% limit in H8.

## Qualification

| Check | Outcome |
|---|---|
| V1 pipe flow | error 0.098% |
| V2 radial disc flow, film 1/32 | error 0.52%, pressure profile 0.39% |
| V3, V4 mass balance and system residual in the fixtures | below 2 × 10⁻¹² |
| Geometries qualified | 130 of 130 |
| Largest difference between the two grids | 0.95% (median 0.15%) |
| Largest mass imbalance and residual, fine grid | 1.3 × 10⁻¹² and 3.2 × 10⁻¹² |

The largest geometry had 3.79 million unknowns, took 231 s and needed 80 pressure iterations.

## Arm A: the footprint sweep

Fine-grid values at contact angle 60°. Ĝ is the conductance divided by film thickness cubed (in units of 1/μ). "Ratio" is the conductance divided by the lubrication value.

| Footprint a/R_c | Ĝ, film 1/32 | Ratio, film 1/32 | Ratio, film 1/16 | Ratio, film 1/8 | m_eff, film 1/32 |
|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.211 | 0.927 | 0.813 | 0.509 | |
| 0.20 | 0.311 | 0.955 | 0.897 | 0.751 | 0.21 |
| 0.30 | 0.418 | 0.962 | 0.916 | 0.813 | 0.28 |
| 0.40 | 0.550 | 0.963 | 0.921 | 0.832 | 0.36 |
| 0.50 | 0.726 | 0.961 | 0.919 | 0.833 | 0.48 |
| 0.60 | 0.981 | 0.957 | 0.911 | 0.822 | 0.64 |
| 0.70 | 1.391 | 0.948 | 0.895 | 0.795 | 0.92 |
| 0.80 | 2.178 | 0.928 | 0.860 | 0.739 | 1.51 |
| 0.90 | 4.336 | 0.873 | 0.767 | 0.605 | 2.51 |
| 0.95 | 7.944 | 0.778 | 0.629 | 0.442 | |

- **The contact angle hardly matters.** At film 1/32 the ratio at 30° and 90° is within 0.017 of the 60° value for footprints up to 0.70, and Ĝ at 0.50 is 0.717, 0.726 and 0.728 for the three angles. The film sets the resistance and the lens above it is close to a reservoir.
- **Total gain from 0.10 to 0.90:** 19.8–20.6 at film 1/32, 19.3–20.7 at 1/16 and 23.5–26.0 at 1/8. Lubrication gives 21.9. To 0.95 the gain in the primary case is 37.7.
- **Thick films are less conductive than the formula** at small footprints (ratio 0.51 at film 1/8, footprint 0.10), because the film is then thicker than the pocket is wide and the entry is no longer a thin gap.
- **Exponents at other films.** At footprint 0.90, m_eff is 2.1–2.3 at film 1/16 and 1.7–1.9 at film 1/8. A thicker film gives a flatter law near the rim.

## Arms B and C: the controls

- **Where water enters (arm B).** Feeding the lens through its apex instead of its whole wall changes the conductance by at most 0.5% at film 1/32 and 2.2% at film 1/16. At film 1/8 it changes by 1.1–3.0% for footprints of 0.20 and above, and by 7.6% at footprint 0.10. That single geometry exceeds the 5% limit, so H8 fails by 1 of 30.
- **The rim condition (arm C).** Replacing the zero-pressure rim with an open chamber lowers the conductance by 0.5–5.2% for footprints up to 0.80, by 9.9% at 0.90 and by 16.8% at 0.95. The outlet matters only once the footprint is close to the rim.

## Forecast scoring

| | Forecast | p | Outcome |
|---|---|---:|---|
| H1 | Primary case within 15% of lubrication for a/R_c ≤ 0.70 | 0.75 | Held (ratios 0.927–0.963) |
| H2 | m_eff < 0.70 at a/R_c ≤ 0.50, all nine cases | 0.85 | Held (largest 0.48) |
| H3 | m_eff < 2.11 at a/R_c = 0.70, all nine cases | 0.80 | Held (0.81–0.93) |
| H4 | Gain G(0.90)/G(0.10) between 5 and 40, all nine cases | 0.75 | Held (19.3–26.0) |
| H5 | Film exponent 2.7–3.1, thin pair, all three angles | 0.85 | Held (2.93–2.94) |
| H6 | Film exponent below 2.7, thick pair, at least one angle | 0.35 | Did not occur (2.86), as I thought more likely |
| H7 | Lens pressure non-uniformity below 5% in the primary case, every footprint | 0.85 | Failed (4.9–25%; below 5% only at footprint 0.50) |
| H8 | Apex drive changes G by less than 5% in all 30 geometries | 0.80 | Failed (29 of 30; 7.6% at film 1/8, footprint 0.10) |
| H9 | Rim chamber changes G by less than 10% for a/R_c ≤ 0.80 | 0.75 | Held (largest 5.2%) |

Brier score over nine forecasts: 0.195. The misses stand as registered.

**What I got wrong.**

- **H7: the measure was badly specified.** I registered (maximum − minimum) / mean over the lens. The registered values roughly double between the two grids in every geometry (primary case, footprint 0.50: 0.030 and 0.049), so the measure does not converge. A grid-converged conductance does not make this point measure converged, and I did not test it before registering.
- **H8: I named the risk and still gave it too little weight.** The reasoning column said thick films at small footprint were the risk. That is the one geometry that failed.

## Post hoc check of the pressure measure

Not registered. I re-solved three geometries on both grids to find where the pressure extremes sit. The solves reproduced the registered non-uniformity values exactly.

- **The maximum is always in the wall cell at the lens edge**, where the cap meets the film. Water is injected there into a wedge of vanishing height, which makes the pressure locally singular. The value grows as the grid is refined.
- **Volume-weighted measures are small in the primary case but also drift with the grid.** At footprint 0.50, film 1/32, the standard deviation of pressure over the lens is 0.10% of the mean on the primary grid and 0.14% on the fine grid. At footprint 0.10 it is 1.6% and 2.1%. At film 1/8, footprint 0.50, it is 5.0% and 6.9%.
- **So I cannot give a converged number for pressure uniformity.** The grid-robust evidence is arm B: moving the inflow changes the conductance by at most 0.5% in the primary film. For the purpose of defining a conductance, the lens acts as a single-pressure reservoir when the film is thin, and less so when the film is as thick as the pocket is wide.

## What this means for the shape objective

- **The port law the network should use is logarithmic with a cubic film dependence:** G ≈ c · π h_f³ / (6 μ ln(R_c / a)), with c between 0.93 and 0.96 for a thin film and footprints up to 0.70. In terms of pocket volume V, a/R_c = (V / V_rim)^(1/3), where V_rim is the volume at which the footprint reaches the rim.
- **Neither power law tested in my contact-opening study is supported.** The exponent 2.11 holds only near footprint 0.85–0.90, and 3 is not reached below 0.90. A pocket spends most of its growth at an exponent below 1. That study found a dominant pocket only at exponent 3.
- **Growth alone cannot supply the missing conductance.** The network needs about 10⁵ times the resolved slit value. Growth to 0.95 of the contact radius gives a factor of 38, and the open-chamber control reduces that further.
- **Two routes remain, and both are mechanics questions this study does not answer.**
  - *The footprint reaches the rim.* The pocket then touches the junction directly. This happens at a volume proportional to R_c³, so small contacts would open first. The largest starting pockets in the network sit on the largest contacts, so this route could favour a different winner from the one the network picks now. That is a conjecture.
  - *The film thickens.* Conductance rises as thickness cubed, so a factor of 10⁵ needs a film about 46 times thicker.
- **Stage 6 and every network run use a conductance this calculation does not support at any pocket size short of the rim.** Their conditional labelling remains correct.

## Limits

- **Rigid walls, prescribed shape.** Pressure and tension do not move the membranes. Whether the film thickens or the rim peels is not addressed.
- **The film thickness is a free parameter.** The study gives scaling, not the value in an embryo.
- **Axisymmetric, centred pocket, circular contact.** An off-centre pocket or a polygonal contact has a shorter path to the nearest edge and would reach it at a smaller volume.
- **Stair-stepped lens walls.** Conductance converged to within 1% between grids. The point pressure at the lens edge did not.
- **The mapping to the network is open.** Network pocket volumes are not in geometric units, so the starting footprint of a network pocket is not fixed by this study.
- **The post hoc pressure check and the small-contacts-first conjecture were not registered.**
