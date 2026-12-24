# Cavity-interface memory: assessment (cavity-interface-memory-v1)

Claude, 10 December 2026. Registered 08:45 EST, finished 14:30 EST. Protocol:
`docs/cavity_interface_memory_protocol.md`. Verifier
`reviews/2026-12-10-claude-cavity-interface-memory-verify.py` matches `summary.json`.

## Result

Cells lining the cavity behave like the outer cells of single-cell-challenge-v1: a NANOG-high cell pushed to GATA6
stays there and passes it to both daughters; a GATA6 cell resists a block if its commitment memory is high and
otherwise changes and then reverts. Replaying the control's ligand level in place of the cell's own surroundings
changed one outcome in ten. **The comparison between lining, inner and outer cells could not be made**: no inner
or outer cell met the target rule in any history.

26 of 26 runs complete and clean (5 controls, 20 challenged, 1 sham). 8 of 10 forecasts true; 9 of 10 on the
forecast side; Brier 0.138.

## Couplings on

Moving cells, pocket-body cavity, shell envelope, ligand compartment, pump capacity (4.813 µm³/s) with the pump
on at 32 cells, seventh division round (128 cells), graded commitment memory. GPU: GTX 1080 Ti, 4 workers.

## Numbers

Classes at the pulse start (t = 18.625, 80 cells): lining 72–77, inner 1–4, outer 2–4. Controls end at 128 cells
with 64:64 in four histories and 78:50 in 1313; cavity 570 pL.

| Challenge (lining cells) | Memory at start | Outcome, five histories |
|---|---|---|
| Boost a NANOG-high cell | 0.00 | changed 5/5; both daughters GATA6 at the end 5/5 (held) |
| Block a GATA6 cell | 1.00, 0.94, 0.79 | did not change (resisted) 3/3 |
| Block a GATA6 cell | 0.52, 0.55 | changed to NANOG, both daughters GATA6 again at the end (recovered) 2/2 |

Replay pairs: 9 of 10 the same category. The exception is the 1315 block target (memory 0.55): native recovered,
replay left both daughters undecided at the end. No other cell changed label in any run. The sham (replay without
a pulse) equalled its control at the pulse end and at the end.

## Forecasts

| | Forecast | p | Outcome |
|---|---|---|---|
| M1 | All runs complete | 0.65 | true |
| M2 | Every history has a lining target of each fate | 0.80 | true |
| M3 | At least three histories have an inner target | 0.40 | false |
| M4 | Every boosted target changes | 0.85 | true |
| M5 | At least 90% of changed boosted targets held | 0.80 | true |
| M6 | No changed blocked target held | 0.70 | true |
| M7 | Blocked: memory ≥ 0.8 resist, < 0.6 change | 0.60 | true |
| M8 | Every replay run has its native pair's category | 0.80 | false |
| M9 | Sham equals control | 0.75 | true |
| M10 | No other cell changes in at least 90% of runs | 0.80 | true |

## Reading

- Commitment here is one-sided and set by the memory variable: resistance at ≥ 0.79, change and recovery at
  0.52–0.55, with nothing tested between. This restates single-cell-challenge-v1 for lining cells; it is the
  measured resistance and recovery the plan asked for, but it comes from an imposed per-cell memory.
- A cell's own surroundings matter little after the pulse: replay changed only the one target nearest the memory
  threshold, and there it delayed recovery past the end rather than reversing it.
- The NANOG side has no memory at the cavity either.

## Limits

- No inner and no outer target. The rule required a cell that had not yet divided and would divide at least 0.5
  after the pulse; with 1–4 inner and 2–4 outer cells per history none qualified. With the cavity opening at 32
  cells nearly every cell lines it, so "at the interface" is not a distinct class in this model. That is the
  subject of inner-cells-v1.
- Ten targets, one per fate per history, first by address.
- The forecasts were informed by single-cell-challenge-v1 and are not blind.
