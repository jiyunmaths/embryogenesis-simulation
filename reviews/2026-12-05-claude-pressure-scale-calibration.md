# Pressure scale: where the model is off, and the physical targets

Claude session, 5 December 2026, about 23:15 EST, at the user's request (item 1 of "fix the pressure scale; converge the developmental path; consolidate the live model"). This is a desk calculation from the code and from published values already cited in this project. I ran no model and edited no file.

## The mismatch is in the osmotic term, not the Laplace term

**Water flux.** In the live model (`archive/study-reviews/2026-12-04-zygote-closed-loop/run.py`, `hydraulic`; the same form appears in `continuous-hydraulic-wetness/run.py`, `native_rates`), the flux into a pocket is proportional to

    c − 1 − p,

where `c` is the pocket's salt concentration relative to the bath, and `p` is pocket pressure in the model's pressure unit of 50 Pa.

- **The model's osmotic scale.** A concentration excess of 1 (twice the bath) is worth 1 model unit, which is 50 Pa.
- **The physical osmotic scale.** By van 't Hoff, Π = cRT. At 37 °C, RT = 2.58 kPa per mOsm/L. Culture media are about 250–290 mOsm, so doubling the bath concentration is worth about **0.65–0.75 MPa**.
- **So the model's osmotic scale is about 13,000–15,000 times too small.**

**Consequence for luminal salt.**
- **Steady luminal excess.** The salt-pump term `0.18 (1 − c + 1.10·gate·supply)` drives the luminal excess towards about 1.1 in the absence of water.
- **End state of the archived run** (1314, dt 0.5, t = 48): liquid water 0.865 and salt 4.04 model units, a mean luminal concentration of **c ≈ 4.6 times the bath**. Physically that would be over a thousand mOsm above the medium, an osmotic pressure of megapascals.
- **What the model makes of it:** about 180 Pa, balanced by the envelope term.
- **The model gets plausible-looking volumes by pairing a wildly hyperosmotic lumen with a tiny osmotic coefficient.**

**Laplace pressure is already physical.**
- The curvature coefficient (0.829 model units) corresponds to a wall tension of 0.50 mN/m. That matches the aspiration-based estimate, with a bracket of 0.2–0.8 mN/m (`2026-12-04-physical-curvature-dry-junction`).
- At 0.5 mN/m, 2γ/R is about 3.3 kPa at R = 0.3 µm, 1 kPa at 1 µm and 100 Pa at 10 µm.

**This is why the continuous law could not nucleate from the zygote.** In the pressure-law comparison a fresh pocket faced kilopascal-scale Laplace pressure against an osmotic drive of a few tens of pascals. The old law got pockets started only because its reference term subtracts the small-volume curvature pressure.

## Physical targets

| Quantity | Target | Basis |
|---|---|---|
| Bath osmotic pressure Π₀ = c_bath·RT | 0.65–0.75 MPa (working 0.70 MPa) | van 't Hoff at 37 °C, 250–290 mOsm medium |
| Measured blastocoel pressure | about 0.3–2 kPa | Chan et al. 2019 probe traces (medians 1.03 and 1.98 kPa, as read in `2026-12-03-e2-pressure-supply`); preprint values of about 700 Pa at E4.0 and above 1.5 kPa at E4.5 (search-level, unverified) |
| Luminal osmotic excess for 1–2 kPa | 0.4–0.8 mOsm, i.e. c − 1 ≈ 0.0015–0.003 | Π₀ above |
| Nucleation condition | excess head above 2γ/R of the nascent pocket: about 1–3.3 kPa for R = 1–0.3 µm, so 0.4–1.3 mOsm | Laplace at 0.5 mN/m |
| Wall tension γ | 0.5 mN/m (0.2–0.8) | already in the model |
| Water permeability L_p | about 3 × 10⁻¹² to 1 × 10⁻¹¹ m s⁻¹ Pa⁻¹ | e2 pocket B's peak gain of 0.35 µm/min per unit wall area (my conductance-bound note), at a driving head of 0.5–2 kPa |
| Salt secretion per wall area | about c_bath × the water flux per area, i.e. about 1–2 × 10⁻⁹ mol m⁻² s⁻¹ at 0.35 µm/min, plus a leak term that sets the steady excess | near-isotonic transport |

**Corrected 6 December** (see [calibration inputs](2026-12-06-claude-calibration-inputs.md)): the measured embryo L_p is about 0.8–1.1 × 10⁻¹² m s⁻¹ Pa⁻¹ at 37 °C, 3–10 times below the row above, and the secretion row has a unit slip of 10³ (it should read about 1.6 × 10⁻⁶ osmol m⁻² s⁻¹ at 0.35 µm/min). The luminal excess needed is then 0.2–0.3% at the mean growth rate and 1–2% at the peak pocket rate.

The L_p and secretion values are order-of-magnitude estimates from one embryo's growth rate. They need checking against literature measurements for trophectoderm before they are fixed.

## What changes in the model under these targets

1. **Osmotic coefficient:** from 50 Pa to about 0.70 MPa per unit concentration excess.
2. **Salt pump and leak:** retuned so the steady luminal excess is about 0.1–0.3%, not about 100–360%.
3. **Water permeability:** retuned so pockets grow at measured rates under kilopascal heads. The current coefficient was implicitly tuned to tens-of-pascals heads.
4. **Laplace term:** unchanged.
5. **Compliance term** (1.5 per water unit, about 75 Pa per unit): negligible at kilopascal heads. It either needs a physical origin (tissue elasticity) or should be dropped. This is the term that set v\* and the coexistence of two or three pockets.
6. **Envelope term** (30 per unit excess water, about 1.5 kPa per unit): already the right order of magnitude. It should be re-derived from trophectoderm and zona mechanics rather than kept as a fitted constant.
7. **Junction opening thresholds:**
   - The current values are the 18 Pa peeling threshold, the 6 Pa adhesion and the 100 Pa closing-load proxy.
   - At kilopascal heads, every junction would open.
   - They must be re-derived from adhesion energy and cortical tension before rechecking junction opening. This is the item most likely to change the cavity outcome. I have not found a measured value for the luminal pressure that fractures a mouse blastomere contact; Dumortier et al. 2019 show that hydraulic fracturing occurs, but I have no threshold from them.
8. **Inter-pocket osmotic differences become large.** A 0.1% concentration difference between two pockets is now about 700 Pa, comparable to their Laplace difference. Coarsening becomes coupled osmotic and Laplace exchange, as in Le Verge-Serandour and Turlier (2021), not pure Laplace ripening.

## How to recheck nucleation and junction opening

Do this on the consolidated module (item 3), with parameters set from the table:

- **Nucleation:** start from dry contacts and turn on pumping. Pockets should begin to fill when the luminal excess exceeds the Laplace pressure of a nascent pocket. Test under both the old and the continuous pressure law.
- **Junction opening:** use the re-derived thresholds and report which contacts open, and at what pressure.
- **Water budget:** compare the time to reach a given lumen fraction with the movie growth rates.

## Limits

- Π₀, γ and the Chan pressures are well grounded. L_p and the secretion rate rest on one embryo and need literature checks.
- I have not looked up measured blastocoel osmolarity. The 0.4–1.3 mOsm requirement is derived, not compared with a measurement.
- The junction-opening threshold is the largest open input and has no value yet.
