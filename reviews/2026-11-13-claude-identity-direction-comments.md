# Where the cell-identity line stands and what to do next

Claude session, 13 November 2026. Comments given in conversation after the
enclosure mechanism review and the `enclosure-fold-v1` scan. Nothing here is
registered and no study was launched. The user declined the proposed next
study for now.

## Summary

The identity line is stuck because the recent studies answer questions raised
by the previous study, not by the identity objective, and the model as
configured never produces two fates in the first place.

## Why it is stuck

- **The population does not resolve.** Every formation run ends with roughly
  20% N-dominant cells and a coactive majority, with almost no G-dominant
  cells. In an embryo the coexpressing cells disappear. The recent work
  dissects how one N-dominant cell is lost on a ring while this larger
  mismatch is untouched.
- **The mechanism chain is narrow.** Enclosure on a two-neighbour ring, with
  uncalibrated noise and the same 24 preparations, cannot count toward
  identity however carefully it is done. `enclosure-fold-v1` suggests the ring
  is also the most sensitive geometry tested.
- **Nothing can be compared with data.** The observation map is still missing,
  and two calibration attempts on the early Saiz litters were rejected.
- **Identity has never been tested as the README defines it:** a persistent
  profile with reproducible responses. Bands at fixed times have been
  measured; persistence, autonomy and inheritance have not.

## Scratch calculation: where each single-cell state exists

One cell at constant ligand input, following each state as the input changes
(BDF, the relaxation routine of `embryo/enclosure_fold.py`, started from the
uniform background state for the coactive branch). The N and G limits are from
the registered scan; the coactive limits are from an unregistered scratch run
on a coarse grid and are approximate.

| Cell state | Exists for ligand input | Source |
|---|---|---|
| N-dominant | below 0.103155 | `enclosure-fold-v1` |
| G-dominant | above 0.0533 | `enclosure-fold-v1` |
| Coactive | roughly 0.054 to 0.068 | scratch, grid spacing about 0.003 to 0.005 |

Along the coactive branch the cell is graded: G/B 0.44 and N/B 0.81 at input
0.0585, G/B 0.68 and N/B 0.55 at 0.0645. At 0.0705 it has become G-dominant;
at 0.0537 it has become N-dominant.

The uniform population settles at input 0.0585, inside the narrow coactive
window. So the coactive majority is not a slow transient: the population's
own ligand level holds it there, and a modest shift either way would send
those cells to N or G.

Limits: one starting state, one solver, coarse grid, no bracket on the
coactive limits, not registered. It should be repeated properly before being
cited.

## Recommended order of work

1. **Map the states before any more interventions.** Register the single-cell
   state diagram against ligand input, then find which mixtures of N, G and
   coactive cells are self-consistent as ligand secretion and loss vary.
   Deterministic, minutes of computing. It says whether a two-fate outcome
   exists in this circuit and where.
2. **Test identity directly on whatever that map gives.** One bounded battery
   with pass criteria fixed in advance: persistence after the cue is removed;
   retention when a cell is moved to a different neighbourhood; inheritance
   through a division with unequal partitioning.
3. **Use proportions as the data target.** Fractions of each fate, and their
   recovery after cells are added or removed, need a classifier but not a full
   intensity map. That is a smaller request than the observation map and it is
   what the published embryo experiments report.
4. **Move off the ring.** Repeat any population result on a contact graph with
   6 to 12 neighbours before interpreting it.

Stop the noise and enclosure line, including replay variants. It has given one
useful fact (the enclosed host sits at the one-cell threshold and coupling
holds it there) and further studies there will not change what is done next.

## Decisions that belong to the user

- **The ligand law.** Step 1 treats secretion and loss rates as free. I do not
  know which of those values come from the published model and which were
  chosen in this project. If they are the project's, tuning them to resolve
  the coactive cells is fair; if they are published, it is a departure that
  should be declared.
- **The held-out late Saiz data.** There is one unopened set. It should not be
  spent until step 1 shows the model can produce two fates at all.

## Related files

- `reviews/2026-11-13-enclosure-mechanism-chain-review.md`
- `docs/enclosure_fold_assessment.md`

## Later note, 13 November, 23:16

The state map has since been run by another session (`identity-state-map-v1`).
Two scratch numbers above are superseded. The coactive branch runs over ligand
0.05751–0.06628, not 0.054–0.068. "G above 0.0533" is the G-biased branch; it
enters the strict G band only above about 0.0555. See
`reviews/2026-11-13-state-map-and-progenitor-formation-review.md`.
