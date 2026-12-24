**Second correction, 5 December ~19:15 EST: the sign of the stability conclusion below is reversed.** For this law, dp/dv = 1.5 − (A/3)(v+F)^{−4/3} is *negative* below v\* (curvature dominates: a larger pocket has lower pressure, so ripening is favourable) and *positive* above v\* (the 1.5v compliance term dominates: stabilizing). I carried the orientation over from `pv_laws`, where it is the other way round, without re-deriving it. The law, the units and the value of v\* in this note are right; the statements about which side is stabilizing are wrong and are struck through below. Saved-trajectory results with the corrected sign are in [`2026-12-05-claude-saved-trajectory-ripening.md`](2026-12-05-claude-saved-trajectory-ripening.md).

---

# Correcting the ripening threshold: the live histories use a different pressure law

Claude session, 5 December 2026, about 19:40 EST, continuing from [the native-pressure-threshold note](2026-12-05-claude-native-pressure-threshold.md) earlier today. This corrects a wrong claim in that note. Still a desk calculation: I ran no new simulation and edited no one's files.

- **Script:** `reviews/2026-12-05-claude-ripening-threshold-correction.py`. **Output:** `reviews/2026-12-05-claude-ripening-threshold-correction.log`.

## The correction

I claimed earlier today that the live histories (1311–1315) use `blastocyst_power_network.pv_laws`'s rational pressure law, because I found that same functional form, unmodified, inside `benchmarks/blastocyst_dividing_zygote_cavitation.py`. That part was true. What I hadn't checked was whether the study chain that actually runs these five histories *calls* that function.

Tracing the import chain (`physical-curvature-dry-junction` → `live-contact-films` → `live-curvature-cavity` → `pocket-pressure-feedback` → ... → `all-pocket-necks` → `moving-pocket-neck` → `zygote-closed-loop`), I found `zygote-closed-loop/run.py` imports `benchmarks.blastocyst_dividing_zygote_cavitation` (as `ref`) and reuses it for geometry, mechanics and GRN integration (`constrain_compartments`, `relax_step_guarded`, `advance_polarity`, `integrate_grn_interval`, and others) — **but not for pocket pressure.** It defines its own:

```python
def local_pressure(v, rho):
    gamma = 45 * (.025 + FILM)**(4 / 3)
    local = .25 + 1.5*v + gamma*(1. + .22*rho)*((v + FILM)**(-1 / 3) - FILM**(-1 / 3))
    return np.maximum(0., local + 30. * max(v.sum() - .8, 0.))
```

with `FILM = 0.025`. This is the same `p0 + κV + A(V+Vf)^{-1/3}` family the synthetic 12-pocket competition studies used, not the rational `U_MIN/U_CORE` form. The `30 * max(v.sum() - .8, 0.)` term is the same envelope-confinement penalty as the separate `envelope-limited-competition` study.

**A cross-check that this is the right law and the right units:** `gamma = 45*(0.025+0.025)^{4/3} = 0.828907...`, which matches `"nominal_A": 0.8289070871940871` in `archive/study-reviews/2026-12-04-physical-curvature-dry-junction/results.json` to ten significant figures. That study's saved `"volume_model"` quantiles are therefore in this law's own raw `v` units, not a separately-invented convention — the ambiguity I flagged this morning is resolved, and in the opposite direction from my guess: it was the *right* data, just the *wrong law* I was about to compare it against.

## The corrected threshold

For `p(v) = p0 + κv + A(v+Vf)^{-1/3}` (dropping the constant reference term, which doesn't affect the derivative), `dp/dv = κ - (A/3)(v+Vf)^{-4/3}`, zero at

```
v* = (A / (3κ))^{3/4} - Vf
```

With `κ = 1.5`, `Vf = 0.025`, and `A = γ(1 + 0.22ρ)` depending on the marker level `ρ`:

| ρ | A | v\* (raw units) | v\* (≈ pL, at the 40 µm dry-radius convention) |
|---:|---:|---:|---:|
| 0.0 | 0.8289 | 0.2562 | 0.687 |
| 0.5 | 0.9201 | 0.2791 | 0.749 |
| 1.0 | 1.0113 | 0.3014 | 0.808 |

~~Below v\*, pressure rises with volume (self-stabilizing); above it, pressure falls with volume (ripening-favourable).~~ **Corrected:** below v\*, pressure falls with volume (ripening-favourable); above it, pressure rises with volume (stabilizing). This is the opposite orientation to `pv_laws`.

## Comparing against what's already been measured

The saved t=18 and t=24 quantiles for history 1314 (`physical-curvature-dry-junction/results.json`, same raw units confirmed above):

| Time | Quantile volumes (raw v units) | Max sampled, as a fraction of v\*(ρ=0) |
|---|---|---:|
| t=18 | 0.0014, 0.0027, 0.0201, 0.0423, 0.1055 | 41% |
| t=24 | 0.0014, 0.0141, 0.0288, 0.0588, 0.1445 | 56% |

**Every sampled pocket, including the largest, sits below v\* at both times.** ~~At t=18–24, the tissue's pockets are too small for Laplace-pressure ripening to be thermodynamically favourable at all.~~ **Corrected:** every sampled pocket is on the ripening-favourable branch, so the pressure law favours coarsening among them.

**But this changes over the longer runs.** The `zygote-cavity-merger` notebook entry reports the largest pocket eventually holding 42.7–45.6% of a total that "stabilized near 0.865% of the original embryo volume." Converting: 0.865% of embryo volume ÷ `VUNIT_FRACTION` (0.01) ≈ 0.865 raw units total; the largest pocket at ~43–46% of that is **≈ 0.37–0.39 raw units — above v\*(ρ=0) ≈ 0.256.** So by the time that history's largest pocket has grown that far (around t=120, under core-concentrated depletion forcing, not the plain native run), it has ~~crossed into the ripening-favourable regime~~ **crossed onto the stabilizing branch** (corrected).

~~**This is consistent with, and sharpens, everything found since:** pockets start in the self-stabilizing regime;~~ (Reasoning in this paragraph used the wrong sign; see the saved-trajectory note for the corrected interpretation.) the largest one can cross the threshold as water accumulates; but even past that point, dominance still doesn't complete in the plain live model (three separate pockets persisted in that same history). That's exactly the connectivity limitation the synthetic nearest-neighbour studies predicted, now with the volume condition itself checked and shown to be satisfiable — the bottleneck is topology, not the pressure law's regime.

## Caveats

- **The 0.865%/42.7–45.6% figures are a notebook summary**, not numbers I pulled from raw saved data myself; the comparison is approximate (consistent to the right order, not verified to the precision the t=18/24 table has).
- **The dry-embryo radius (40 µm) used for the pL conversion** is the convention `physical-curvature-dry-junction` used for history 1314 specifically; I have not checked whether `zygote-cavity-merger`'s histories (1311–1313) use the same radius.
- **This resolves the law and the threshold, not the earlier "extend past t=36" question.** Whether real cell rearrangement creates enough new contacts for a crossed-threshold pocket to actually finish draining its neighbours is still untested, and still carries the engineering risk I flagged pausing on this afternoon.
