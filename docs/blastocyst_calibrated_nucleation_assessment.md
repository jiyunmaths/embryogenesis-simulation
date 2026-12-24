# Calibrated nucleation on the live contact network: assessment

Claude session, 6 December 2026. Assessment of `blastocyst-calibrated-nucleation-v1`. It was registered at 12:54:33 EST and run once, finishing at 13:03, with five histories on six low-priority workers. [Protocol](blastocyst_calibrated_nucleation_protocol.md) · [Runner](../benchmarks/blastocyst_calibrated_nucleation.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-calibrated-nucleation-v1/` (`summary.json`, `verification.json`, `runs/`, `snapshots/`).

## Result in brief

**The number of contacts that open is set by the gap between cells, and it falls from nearly all of them to one as the gap widens from 5 nm to 100 nm.** With an open 50 nm gap, one to three contacts open at realistic pump strengths, always between two outer cells, and spaced apart.

- **Gap thickness controls the count.** At a pump strength four times the opening pressure, 90–93% of contacts open with a 5 nm gap, about 42% at 10 nm, about 10% at 20 nm, three at 50 nm and one at 100 nm. All five histories agree closely.
- **The suppression comes from drainage.** An opened pocket at a tenth of its opening pressure holds its neighbours down. If opened pockets stay at their opening pressure, 109–164 contacts open at 50 nm instead of three.
- **The first contact to open is always between two outer cells,** at 0.81–0.92 of the embryo radius.
- **Openings repel each other.** The first five are 1.15–1.41 times farther apart in the contact graph than random sets of five.
- **Forecasts: 6 of 7 held, Brier 0.201.**

This is a quasi-static calculation on recorded geometry. It does not show a cavity forming.

## Qualification

- **Gate:** with the observer hook added, the module reproduced the archived dt 0.25 run on all 53 keys.
- **All five histories completed** with no cell crossings. All 15 snapshots qualified: 186–309 contacts, a connected contact graph, and a seal factor of 1.0.
- **Independent re-computation** (`reviews/2026-12-06-claude-calibrated-nucleation-verify.py`, written before the run finished) re-solves the primary stage with a separate dense solver. Every opening count at Π = 4 matches the runner, and it agrees on the six forecasts it recomputes (N6 depends on the runner's random null and was not recomputed).

## Forecasts

Primary stage (t = 17.75, 64 cells), sink fraction φ = 0.1.

| | Statement | p | Outcome |
|---|---|---:|---|
| N1 | 50 nm gap: at most 5 contacts open by Π = 4, every history | 0.65 | **Yes** (3 in every history) |
| N2 | 5 nm gap: at least half open by Π = 4, every history | 0.60 | **Yes** (272–288 of 299–309) |
| N3 | The count at Π = 4 never increases as the gap widens | 0.85 | **Yes** |
| N4 | 50 nm gap: first opener at radius ≥ 0.5 in at least four histories | 0.70 | **Yes** (0.81–0.92 in all five) |
| N5 | 50 nm gap: first opener in the lowest quarter of thresholds, every history | 0.80 | **No** (quantiles 0.01, 0.05, 0.25, 0.32, 0.35) |
| N6 | 20 nm gap: first five openings farther apart than random, at least four histories | 0.65 | **Yes** (ratios 1.19–1.41, all five) |
| N7 | 50 nm gap: φ = 1 gives at least ten times the openings of φ = 0.1 at Π = 4 | 0.50 | **Yes** (109–164 against 3) |

**Why N5 failed.** I expected the gap pressure to be nearly uniform at 50 nm, so that the lowest threshold would open first. It is not uniform: the resource supply falls to 0.43 in the interior, which lowers the pump drive and the pressure there. The first opener is an outer contact with full supply and a fairly low threshold, not the lowest threshold in the embryo.

## Openings at Π = 4, primary stage

| Gap | Gap-to-membrane conductance | Contacts open (of 299–309) | Share |
|---|---|---|---|
| 5 nm | 0.08–0.09 | 272–288 | 90–93% |
| 10 nm | 0.64–0.73 | 124–134 | 41–43% |
| 20 nm | 5.1–5.8 | 28–31 | 9–10% |
| 50 nm | 80–91 | 3 | 1% |
| 100 nm | 640–730 | 1 | 0.3% |
| 200 nm | 5,100–5,800 | 1 | 0.3% |

- **The first opening comes at Π = 0.79–0.85** in every case, because the lowest thresholds are 0.78 (contacts between two G-high cells).
- **Raising the pump further adds openings slowly at wide gaps.** At 50 nm the count is 1 at Π = 1.5, 2 at Π = 2, 3 at Π = 4, 7–8 at Π = 10 and 16–18 at Π = 25.
- **The stage barely matters.** Counts at t = 12 (44 cells) and t = 15 (56 cells) follow the same pattern.
- **The sink's depth matters a great deal.** At 50 nm and Π = 4: 3 openings with φ = 0.1, 5 with φ = 0.5, and 109–164 with φ = 1.

For scale, Π is about 3.5 when the pump can just hold the measured 2 kPa and seeds are 1 µm across at 0.5 mN/m, and about 0.9 for 0.25 µm seeds.

## Where the first opening is

- **Always a contact between two outer cells** (15 of 15 snapshots at 50 nm), at 0.80–0.92 of the radius.
- **This is partly built in.** The supply field is 1.0 near the surface and falls inward, so outer contacts are pumped hardest. That field was designed for the depletion hypothesis.
- **It is not where the blastocoel forms.** The movies put cavity onset at 0.67–0.77 of the radius, and the blastocoel lies between outer and inner cells. A contact between two outer cells is a different place.

## What this means

- **Nucleation is not forced after all.** With contacts coupled through the gap, the number of sites depends on one physical quantity, the gap's conductance relative to the membrane's, and it changes from hundreds to one across the plausible range.
- **There is a conflict with the published picture, and it is informative.** Dumortier et al. report hundreds of microlumens before coarsening. In this calculation that requires either an effective gap of about 5–10 nm (a 50 nm space filled with adhesion molecules could conduct like that), or pockets that stay near their opening pressure while the others are still opening (φ near 1), or many seeds per contact.
- **The second reading points at dynamics.** If the pump ramps up faster than a newly opened pocket can grow and drop its pressure, many contacts open before any sink forms. The count is then set by a race between pump ramp and pocket growth. This study assumed the sink forms instantly, so it cannot resolve that race.
- **Hydraulic lateral inhibition is a real candidate for symmetry breaking.** At wide gaps it selects a few well-separated sites without any coarsening. Whether the embryo is in that regime is the open question.

## Limits

- **Quasi-static, with a fixed-pressure sink.** Pocket growth is not integrated. The φ scan shows the result depends strongly on this.
- **One-way coupling** to geometry and gates from the archived model at the 50 Pa scale.
- **One seed per contact,** with the same radius everywhere. A spread in seed size would add to the 22% spread in thresholds and change which contacts open first.
- **The supply field** drives the outer preference and has no independent support.
- **Gap conductance** uses a smooth open slit of uniform thickness along each shared edge. Real gaps are filled and tortuous.
- **Histories 1311–1313 and 1315** have not been checked for timestep convergence in this module.

## Next

1. **Integrate the race.** Give each opened pocket a volume, let its pressure fall as it grows, and ramp the pump at the rate the seal matures. This turns φ from an assumption into an output and gives a microlumen count to compare with Dumortier.
2. **Pin down the gap conductance.** The Dumortier paper (still unread) and the Le Verge-Serandour screening length of about 84 µm are the two anchors. The second corresponds to a wide, well-conducting gap.
3. **Replace the supply field** with a pump gate that has independent support (polarity or position), and check whether the first opening moves to an outer–inner contact.
