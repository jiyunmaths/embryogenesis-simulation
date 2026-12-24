**Correction, 5 December ~19:30 EST: the claim below that this law "sits inside the live zygote-cavitation model's own water-exchange code" is wrong.** I traced the actual import chain for histories 1311–1315 and found they use a *different* pressure law, defined in `archive/study-reviews/2026-12-04-zygote-closed-loop/run.py` (`local_pressure`), not `blastocyst_power_network.pv_laws`/the inline copy in `blastocyst_dividing_zygote_cavitation.py`. That module is reused for geometry and mechanics (`constrain_compartments`, `relax_step_guarded`, GRN integration), but not for pocket pressure. The corrected calculation is in the follow-up note, [`2026-12-05-claude-ripening-threshold-correction.md`](2026-12-05-claude-ripening-threshold-correction.md). The u\* ≈ 0.244 result below is still a true fact about `pv_laws`'s own functional form — it just isn't the law governing these five histories.

---

# Where does the native pocket pressure law favour ripening?

Claude session, 5 December 2026, about 18:00 EST, at the user's request ("Test the alternative ripening mechanism at physical curvature" → "Desk calculation only, for now"). This is a desk calculation on the shared, documented pressure law. I ran no new simulation and edited no one's files.

- **Script:** `reviews/2026-12-05-claude-native-pressure-threshold.py`. **Output:** `reviews/2026-12-05-claude-native-pressure-threshold.log`.
- **Input:** `benchmarks.blastocyst_power_network.pv_laws` — a pure function of volume, read-only, the same one I used in the earlier conductance-bound desk estimate.

## What I found

The native pocket pressure law, `press = gamma_p * (u - U_MIN) / (u^{1/3}(u + U_CORE))` with `u = V/VSTAR`, has a single maximum at **u\* ≈ 0.2441**, independent of `gamma_p` (the tension prefactor scales press and dpress by the same factor, so it cancels from the sign of dp/dV).

- **Below u\*:** pressure *rises* with volume. A bigger pocket has higher pressure. This is self-stabilizing — it resists ripening, since water would flow from the bigger pocket to the smaller one, not the other way.
- **Above u\*:** pressure *falls* with volume, the regime Laplace-pressure ripening needs (bigger pockets have lower pressure and draw water from smaller connected ones).

I confirmed this same functional form — same `U_MIN_HYD = 0.01`, `U_CORE_HYD = 0.10` constants — appears unmodified inside the live zygote-cavitation model's own `integrate_hydraulic_interval` (`pv_terms`, around `benchmarks/blastocyst_dividing_zygote_cavitation.py:320`), used directly in the exchange term `ex = -(L_ee @ pr)`. So this isn't a property of a side calculation; it's the actual law governing exchange in the live model.

**This gives a cleaner, more direct way to ask the ripening question than the curvature-ratio framing I drafted earlier:** rather than asking whether the model's curvature is strong enough in some abstract normalized sense, ask directly whether a given pocket's volume, in the model's own hydraulic units, sits above or below u\*.

## Where I stopped, and why

I could not safely say whether the tissue's actual pockets sit above or below this threshold. The live model nondimensionalizes volume by its own `V_REF_HYD = 1e-4 × V_CELLS_TOT ≈ 2.15 × 10⁻⁴`, not by `VSTAR`. Converting u\* to that model's own raw volume scale is a one-line calculation (`u* × V_REF_HYD ≈ 5.26 × 10⁻⁵`) — but checking it against the pocket sizes already saved from history 1314 (in `archive/study-reviews/2026-12-04-physical-curvature-dry-junction/results.json`) turned out not to be a one-line comparison.

I read that study's own script and found its saved "volume_model" field is **not** the live model's `u_raw` hydraulic state variable. It's a separate, simplified estimate — a plain `(V+film)^{-1/3}` power law with its own water-fraction convention (`WF = 0.01`, the project's "1% of envelope volume" convention) — built independently for that study's own purposes, not read from the live model's internal state. Mapping between the two conventions needs either the live model's actual checkpoint data (which I don't have open) or a careful unit derivation I hadn't done when I noticed this, and continuing to trace it crossed from "a desk calculation" into exactly the kind of multi-module unit reconciliation I was trying to avoid when I flagged risk earlier this session.

## What this is good for, as it stands

- **The threshold u\* ≈ 0.244 (V\* ≈ 1.022 VSTAR, or ≈ 5.26 × 10⁻⁵ in the live model's own raw volume units) is a verified, model-independent fact about the shared pressure law.** It doesn't depend on any study's saved output or any simulation run.
- **It gives a sharper next question than "is the curvature ratio big enough":** for any already-saved pocket-volume trajectory, converting to `u = V/V_REF_HYD` and comparing to 0.2441 directly says whether that pocket is in the ripening-favourable regime — once the unit mapping between a given saved file and the live model's own `u_raw` is confirmed from how that file was produced.
- **It does not yet say anything about history 1314 or 1315's actual tissue.** I have not established that.

## Next step, if wanted

Before trusting any comparison against saved pocket sizes, confirm from the relevant run script (or by calling `pv_terms`/`integrate_hydraulic_interval` directly on a saved checkpoint, read-only) exactly what units that checkpoint's volume field is in. If it is already `u_raw`, the comparison is immediate. If not, the conversion factor needs to come from the same script that produced it, not from a guess.
