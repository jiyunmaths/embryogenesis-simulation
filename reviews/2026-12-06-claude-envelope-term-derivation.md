# Envelope term: derivation from the mechanics of the embryo's outer surface

Claude session, 6 December 2026 (user: "Yes, envelope term"). Desk derivation plus development runs; no registered study. The archived term is unchanged and remains the default; the new law is a switch (`envelope_law="shell"`).

## The archived term

Pressure opposing all pocket water: zero below 0.8 water units (2.1 pL), then 1.5 kPa per unit (560 Pa per pL). It reaches 480 Pa at 3 pL and 2.2 kPa at 6 pL. Every lens and body run so far ended at 3.0–3.3 pL and 580–630 Pa because of it.

## Physical law

Cavity water of volume V expands an embryo of dry radius R_d = 40 µm (dry volume 268 pL): R = R_d (1 + V/V_d)^(1/3). The outer surface carries tension T and resists with the Laplace pressure 2T/R. Tension rises as the surface stretches: T = T₀ + K (R²/R_d² − 1).

| Input | Value | Basis |
|---|---|---|
| T₀, resting outer tension | 0.4 mN/m (range 0.2–0.9) | my recollection of micropipette measurements during compaction; **not verified today** (publisher and archive refused the fetch) |
| K, effective area modulus | 40 mN/m (range 25–50) | chosen so that pressure at blastocyst size matches the 0.3–2 kPa blastocoel pressures already recorded in `2026-12-05-claude-pressure-scale-calibration.md` |

K is an effective secant value: real trophectoderm also grows by division, so it is not a material constant.

| Cavity (pL) | Embryo radius (µm) | Archived (Pa) | Shell, central (Pa) | Shell, range (Pa) |
|---|---|---|---|---|
| 0 | 40.0 | 0 | 20 | 10–45 |
| 3 | 40.1 | 479 | 35 | 19–63 |
| 6 | 40.3 | 2,157 | 49 | 28–82 |
| 20 | 41.0 | 9,991 | 116 | 70–164 |
| 100 | 44.5 | 54,753 | 442 | 274–570 |
| 250 | 49.8 | — | 902 | 562–1,143 |
| 500 | 56.8 | — | 1,447 | 902–1,822 |

- The archived term reaches blastocyst-scale pressure about 100 times too early in volume, and its slope (560 Pa/pL) is about 100 times the shell's (5 Pa/pL).
- The shell law reaches the pump's stall pressure (1.99 kPa) near a 500–600 pL cavity, a blastocyst-sized embryo. The two calibrations, made separately, agree.
- The zona is not included: published stiffness is a few kPa at morula and early blastocyst, and the embryo does not fill it until expansion.

## Development runs with the shell law (step 0.25, bodies, 50 nm, 3% seed spread; not registered)

| History | End | Cavity (pL) | Pressure (Pa) | Cells touched (inner, outer) | Centre depth | Roundness |
|---|---|---|---|---|---|---|
| 1312 `sealed` | t = 22 | 6.0 | 125 | 15 (6, 9) | 0.46 | 0.85 |
| 1314 | t = 26 | 44 | 267 | 25 (11, 14) | 0.36 | 0.93 |
| 1311 | t = 26 | 45 | 269 | 29 (14, 15) | 0.13 | 0.94 |
| 1313 | t = 30 | 104 | 492 | 35 (12, 23) | 0.23 | 0.96 |

- **One body throughout**, one opening, no closure, water ledger closed (≤ 5 × 10⁻⁵ pL), no body on the surface.
- **The cavity no longer stops at 3 pL.** It grows at about 10 pL per time unit (roughly 80–90 pL per hour), reaching 104 pL (28% of the embryo) 80 minutes after the pump starts. I have not checked this rate against embryos; it looks fast and depends on the membrane permeability and the one-hour pump ramp.
- **The cavity moves to the centre** (depth 0.13–0.36) and becomes round. A real blastocoel is eccentric, with trophectoderm on one side. The rule keeping bodies off the surface, and the absence of a distinct inner cell mass in the mechanics, probably cause this; it is the next thing to examine.
- **A solver defect surfaced and was fixed.** With an ambient pressure that rises from the first cubic micrometre, a seed opened, sat a hair above the gap pressure, drained and closed, 824 times on one contact (1 pL of seed water turned over). The opening test now counts the candidate's seed in the ambient pressure. Runs with the archived term are unchanged by the fix (checked on 1314).

## Not done

- T₀ needs a verified source. The growth rate needs a comparison with measured cavity expansion.
- The mechanics still charges a constant cost for envelope expansion (model wall tension 1.0), not this law; the two should be tied to one tension scale.
- No registered study uses the shell law yet.

## Correction and placement scan, 6 December (later)

**Correction.** I wrote above that the cavity "moves to the centre". That was wrong. I judged placement from the depth of the cavity's centre, which shrinks for any large cavity. Measured as tissue thickness on each side, the cavity is eccentric.

Development scan, shell law, step 0.25, bodies, to t = 30 (not registered). Near and far are the tissue thickness between the cavity (as a sphere of its volume) and the embryo surface along the line through both centres.

| History | Cavity (pL) | Pressure (Pa) | Near (µm) | Far (µm) | Inner cells opposite (cosine) |
|---|---|---|---|---|---|
| 1311 | 98 | 467 | 10.9 | 21.0 | −1.00 |
| 1312 | 98 | 471 | 5.6 | 26.3 | −1.00 |
| 1313 | 104 | 492 | 5.3 | 25.9 | −0.99 |
| 1314 | 97 | 469 | 3.3 | 28.8 | −1.00 |
| 1315 | 97 | 470 | 4.1 | 27.9 | −0.99 |

One opening, one body, no closure, ledger closed (5 × 10⁻⁵ pL) in every run.

Variants on histories 1311 and 1313 (near / far in µm at t = 30):

| Variant | 1311 | 1313 |
|---|---|---|
| baseline | 10.9 / 21.0 | 5.3 / 25.9 |
| enclosure rule off | 10.9 / 21.0 (identical run) | 5.2 / 26.0 (surface touched briefly, area ≤ 0.05) |
| cavity faces with outer cells at 0.7 tension | 2.3 / 29.5 | 2.5 / 28.7 |
| inner–inner contacts at 0.8 tension | 3.6 / 28.3 | 3.7 / 27.3 |
| both | 1.6 / 30.2 | 3.1 / 27.8 |

- The enclosure rule is nearly inert. The cavity stays inside because its tension against the outside (2.60) is 2.6 times a cell's (1.00); that ratio is an assumption.
- Either tension change makes 1311 as eccentric as the others. Both are plausible biologically and neither is measured here.
- Identity class counts at t = 30 differ between variants of the same history (for example 33:16:15 against 37:24:3 in 1311). Cavity mechanics feeds back on identity; not examined.

## One tension scale (item 4)

Taking the mechanics' outer cell wall tension (1.00 model units) as the envelope's resting tension (0.4 mN/m) fixes the scale at 0.4 mN/m per unit. The cavity–cell face tension (0.85) is then 0.34 mN/m, and the measured mechanical cost of a body, 2 × 0.85 / R, equals the hydraulic sphere law at that tension exactly. The hydraulics had used 0.5 mN/m.

With `wall_tension_mN_m=0.34`, all five histories to t = 30: the same contact opens, 0.8 time units earlier (19.7–19.9 against 20.5–20.7); one body; 100.6–107.5 pL against 97.1–104.0 (3% more); pressure and placement unchanged within 0.4 µm. The results are insensitive to this choice, so the tied value can be adopted without changing conclusions.

Still not tied: the mechanics does not stiffen the outer surface with strain (the shell law does), and small bodies cost up to 20% more than the sphere value.
