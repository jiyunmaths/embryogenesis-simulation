# Calibration inputs: the four decisions needed before the pressure scale is raised

Claude session, 6 December 2026, at the user's request ("start step 3"). This is desk work: code reading, arithmetic and a literature check. I ran no model and edited no model file. It follows the [pressure-scale note](2026-12-05-claude-pressure-scale-calibration.md) and corrects two of its numbers.

## Summary

| Decision | Recommendation |
|---|---|
| Dry contact holding salt | Remove the case. Treat a pocket's osmotic excess as an algebraic quantity, not a stored one: pumping delivers near-isotonic fluid. |
| Junction opening threshold | Replace the 18 Pa, 6 Pa and 100 Pa constants with one lens law, P_open = 2γ sinθ / a₀. With measured inputs it gives about 0.2–4 kPa, set mostly by the seed radius a₀. |
| Water permeability | Use the measured embryo value, about 0.8–1.1 × 10⁻¹² m s⁻¹ Pa⁻¹ per membrane at 37 °C. My earlier estimate was 3–10 times too high. |
| Compliance term | Drop it. It has no physical origin at these timescales. Coexistence of pockets must then come from pumping, not from this term. |

One new controlling quantity comes out of this: the **pump stall pressure**, P_stall = j_s / (c₀ L_p). A pocket grows only while its pressure is below it.

## 1. A dry contact that holds salt

**What the code does.** In `continuous-hydraulic-wetness/run.py` (`native_rates`), the concentration is c = (salt + FILM)/(owned + FILM). Salt and water are stored separately, so a pocket can reach zero water with salt left over. Its concentration is then large while the wetness factor switches its flux off; any trace of water switches the flux on against that head. This is the instability v3 found and v4 repaired numerically.

**Why it can't be kept at the physical scale.** Take a 50 nm intercellular film between two membranes, with L_p = 8 × 10⁻¹³ m s⁻¹ Pa⁻¹ and Π₀ = 0.70 MPa.
- A concentration excess in the film relaxes by drawing water at a rate 2 Π₀ L_p / h ≈ 22 s⁻¹, so in about 50 ms.
- A model time unit is 400 s. The film equilibrates about 9,000 times per time unit, and a micron-sized pocket hundreds of times.
- So a stored osmotic excess is a stiff variable that never departs measurably from its quasi-steady value. A dry contact with salt is a state the physics does not allow for longer than milliseconds.

**Recommended rule.** Make the excess algebraic.
- Pumping at salt flux j_s per wall area delivers water at j_s / c₀ (isotonic secretion).
- Pressure pushes water back out at L_p P.
- Net water flux per wall area: J = j_s / c₀ − L_p P. The excess concentration follows as Δc = (P + J / L_p) / RT and is never integrated.
- The error is of order Δc / c₀, about 1%.

This removes the dry-salt case, removes the stiffness that the calibrated model would otherwise inherit, and reduces the hydraulic state to water alone. It also defines the stall pressure:

| Salt flux j_s (osmol m⁻² s⁻¹) | Basis | P_stall |
|---|---|---|
| 3 × 10⁻⁸ | mean blastocoel growth (about 150 pL in 15 h over the trophectoderm) | 0.14 kPa |
| 4.3 × 10⁻⁷ | needed to hold the measured 2 kPa | 2.0 kPa |
| 1.6 × 10⁻⁶ | e2 pocket B's peak gain, 0.35 µm/min | 7.4 kPa |

The pump must be able to stall at or above the measured blastocoel pressure, so the target is **j_s ≈ 0.4–1.6 × 10⁻⁶ osmol m⁻² s⁻¹**. Generic sodium-pump densities and turnover rates (textbook orders of magnitude, not embryo measurements) give a capacity of about 1–5 × 10⁻⁶, so this is feasible but near the top of the range. The mean growth rate uses only a few percent of it, which means the mature cavity sits near stall or loses most of its fluid through leaks.

## 2. Junction opening thresholds

**Current values.** An 18 Pa peeling threshold (√(2W/ΔC) in the compliant-junction study), a 6 Pa adhesion and a 100 Pa closing-load proxy. All three are declared constants; at kilopascal heads every junction would open.

**Derivation.** A nascent lumen between two adherent cells is a lens: two spherical caps of cell–lumen tension γ meeting the contact at angle θ, with cos θ = γ_cc / 2γ, where γ_cc is the contact tension (cortical tensions minus adhesion energy). For a lens with base radius a, P = 2γ sin θ / a. Adhesion enters only through θ. Opening is therefore a nucleation problem: a seed of radius a₀ grows when the available pressure exceeds

    P_open = 2γ sin θ / a₀.

**Inputs.**
- γ = 0.5 mN/m (0.2–0.8), already in the model.
- θ ≈ 74°, from the compaction ratio γ_cc / 2γ ≈ 0.28. This is my recollection of Maître et al. 2015 (external contact angle about 147° after compaction); I could not re-read the paper today. sin θ = 0.96, so the result is insensitive to it.
- a₀, the seed radius, is not measured. It is the size of the unbonded gaps in the contact.

| Seed radius a₀ | γ = 0.2 mN/m | γ = 0.5 mN/m | γ = 0.8 mN/m |
|---|---|---|---|
| 0.25 µm | 1.5 kPa | 3.8 kPa | 6.1 kPa |
| 0.5 µm | 0.77 kPa | 1.9 kPa | 3.1 kPa |
| 1 µm | 0.38 kPa | 0.96 kPa | 1.5 kPa |
| 2 µm | 0.19 kPa | 0.48 kPa | 0.77 kPa |

**Reading.**
- Micron-scale seeds open at 0.2–1 kPa, the range of measured blastocoel pressures. Sub-micron seeds need more than the pump's stall pressure and stay shut.
- Opening is thus a competition between P_stall and P_open, so the fraction of contacts that open depends on the seed-size distribution and the local pump flux. Neither is measured; a₀ should be a declared parameter scanned over 0.25–2 µm.
- The same law gives the pocket's pressure as it grows (rising to the hemisphere-like maximum, then falling). It replaces both the thresholds and the reference term the old pressure law used to get pockets started.
- **Closing** has no derived value. A receding contact line re-bonds, so there is hysteresis, but I have no measurement for it.

**Not verified.** Dumortier et al. 2019 is the direct source for fracture pressures and microlumen sizes. Its open copy refused automated access, so I have no number from it. My recollection is a blastocoel pressure of about 300 Pa by aspiration, which would correspond to seeds of 1–3 µm in the table; treat that as unconfirmed. Le Verge-Serandour and Turlier (2021) give no nucleation criterion (they call it out of scope) and quote only scales: Π₀ ~ 10⁵ Pa, pressure jumps of 10²–10³ Pa, a 50 nm gap, and a hydraulic screening length of about 84 µm.

## 3. Water permeability and secretion

**Measured permeability.** A 2006 *Biology of Reproduction* study reports L_p of mouse morulae and blastocysts as 3.6–4.5 µm min⁻¹ atm⁻¹ at 25 °C, with an activation energy of 5.1–6.3 kcal/mol (channel-mediated; oocytes and four-cell embryos are about 0.63–0.70).
- Converted: 5.9–7.4 × 10⁻¹³ m s⁻¹ Pa⁻¹ at 25 °C, so about **0.8–1.1 × 10⁻¹² at 37 °C** per membrane.
- If transport crosses two membranes in series, the transepithelial value is about half.
- These are whole-embryo shrinkage measurements, not trophectoderm-specific.

**Correction to my 5 December note.** I gave 3 × 10⁻¹² to 1 × 10⁻¹¹, inferred from one pocket's peak growth at an assumed 0.5–2 kPa head. The measured value is 3–10 times lower. At the measured value that peak growth needs a head of 7–15 kPa, a luminal excess of 1–2%, not 0.1–0.3%. The mean blastocoel growth rate needs only 0.14–0.28 kPa above the hydrostatic pressure, an excess of about 0.2–0.3%. The peak figure probably includes water arriving from neighbouring pockets, so the mean-rate figure is the safer target.

**Second correction.** The same note gave salt secretion as 1–2 × 10⁻⁹ mol m⁻² s⁻¹. That was a unit slip of 10³: c₀ × J at 0.35 µm/min is 1.6 × 10⁻⁶ osmol m⁻² s⁻¹. I have marked both corrections in that file.

**Not found.** A measured blastocoel osmolarity for mouse, or a per-area sodium flux for trophectoderm. Rabbit electron-probe work (Borland, Biggers and Lechene, 1976–77) shows Na⁺ and Cl⁻ carry the water, without values I could read.

## 4. The compliance term

**What it is.** The 1.5 v term in `local_pressure`: 75 Pa per water unit, about 28 Pa per picolitre.

**Physical origin.** I can find none.
- On timescales of minutes and longer, cells respond as tension-bearing liquids, and that tension is already the Laplace term.
- The only genuinely elastic restraint is global (trophectoderm stretch and the zona), which is the envelope term.
- At kilopascal heads the term is negligible anyway.

**Recommendation: drop it, and note what it was doing.** It set v\*, the volume above which a pocket was stabilized, and so produced the two- and three-pocket end states of 1311–1315. Without it, coexistence has a different and physical cause: each pumped pocket approaches P_stall regardless of size, so pumping stabilizes many pockets, and one cavity wins only where hydraulic exchange between pockets outpaces pumping. This is the pumping-versus-coarsening competition of Le Verge-Serandour and Turlier (their dimensionless threshold is about 0.44). That ratio becomes the controlling parameter for the selection test.

**Envelope term.** It caps total water near 0.8 units, about 2 pL, or 1% of embryo volume. That is an early-cavity scale only. It needs re-deriving from trophectoderm and zona mechanics before any run that follows the cavity past its first few picolitres.

## What this changes in the plan

- **Calibrated nucleation (step 4)** becomes a test of one inequality per contact, P_stall against P_open(a₀), on live geometry. The forecast is forced unless a₀ or the pump flux varies between contacts, so the study should declare where that variation comes from (contact age, inner versus outer position, pump polarity) before it runs.
- **Junction opening (step 5)** merges into step 4: it is the same law.
- **Selection (step 6)** is governed by the exchange-to-pumping ratio, with the 84 µm screening length indicating that the whole embryo is hydraulically coupled.
- **The clean module** needs the water-only hydraulic state as an option. That is a model change, so it belongs after the port is verified against the archived run.

## Limits

- The algebraic closure assumes the solute is impermeant on the equilibration timescale and that secretion is near-isotonic. Both are standard for epithelia but unmeasured here.
- θ, the Dumortier pressure and the pump capacity are from memory or generic values, as marked.
- a₀ has no measurement and dominates the opening threshold.

## Sources

- [Channel-dependent permeation of water and glycerol in mouse morulae (Biol. Reprod. 2006)](https://complete.bioone.org/journals/biology-of-reproduction/volume-74/issue-4/biolreprod.105.045823/Channel-Dependent-Permeation-of-Water-and-Glycerol-in-Mouse-Morulae1/10.1095/biolreprod.105.045823.full)
- [Le Verge-Serandour and Turlier 2021, PLOS Comput. Biol.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8445475)
- [Dumortier et al. 2019, Science (record only; full text not read)](https://ui.adsabs.harvard.edu/abs/2019Sci...365..465D)
- [Borland, Biggers and Lechene, as summarized in a secondary source](https://cob.silverchair.com/dev/article-pdf/88/1/365/3295528/develop_88_1_365.pdf)
