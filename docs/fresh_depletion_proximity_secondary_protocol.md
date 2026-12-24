# Secondary analysis of separatrix proximity in histories 1304–1306

Registered on 29 November 2026 during the geometry stage of the
matched-schedule holdout. At the 16:29:47 EST registration check,
histories 1304 and 1305 were generating geometry, 1306 was queued, and
the campaign had written neither frozen candidate forecasts nor depletion
outcomes. The older 1202–1203 results motivated this secondary score.

The [primary protocol](fresh_depletion_matched_schedule_protocol.md)
retains signed saddle distance, starting NANOG/GATA6 balance, and early
ligand change. Both analyses use the same strict recruitment outcome.
Both daughters must carry the depleted profile at birth and retain it
through t = 31.5, with at least one sham daughter ending in a different
profile. Candidate eligibility and all numerical settings remain those
of the primary analysis.

For each candidate, take the signed saddle distance d directly from
`predictions-before-depletion.json` and score proximity as `-abs(d)`.
Higher values rank mothers nearer the frozen-ligand separatrix first.
Use every eligible intermediate mother whose frozen saddle distance is
defined, and compare all four scores on that same set. Sham data enter
only through the primary recruitment outcome. Use no fitted cutoffs.

At each chemistry step, report the proportion of responder–nonresponder
pairs ranked correctly within the same depletion, giving half credit
for ties within 1e-12 score units. Pool comparable pairs across
depletions for this statistic, and report an across-depletion pooled
ranking separately. Include candidate and recruit coverage, pair counts,
and any outcome disagreement between steps. Report a ranking as
unavailable when it has zero comparable pairs. Cases and pairs are
nested within the three developmental histories.

The standalone scorer reads the completed primary files and writes only
to standard output. Run it after primary completion with
`python -m benchmarks.stage_response.fresh_depletion_proximity_secondary`.
It verifies the primary registration fingerprint and the frozen score
fingerprint before reporting.

- Primary registration SHA-256 `5ab0900929839fd6020aa54a55908c83d508de0af9bebdcd1546b1b764b3a164`.
- [Secondary scorer](../benchmarks/stage_response/fresh_depletion_proximity_secondary.py) SHA-256 `79cf2e57eb88d6686bd055ce8d7749362d7297ff5adf2d4ae89034356ed7e640`.
