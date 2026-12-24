# Review of the overnight blastocyst studies

Claude session, 1 December 2026, about 06:30 EST, at the user's request ("review my new updates").

**New since my first-tests review (30 Nov, about 21:20):**
- residual channel (written 21:03, just after my review);
- pressurized doublet, coupled pockets, shared cells;
- Dumortier drainage screen;
- pumped shared cells (runs v1 and v2);
- September movie screen;
- 64-cell power-diagram network (runs v1, v2 and v3);
- `blastocyst_test_plan.md`, revised at 00:15.

**My checks** are in [`archive/study-reviews/2026-12-01-blastocyst-updates/`](../archive/study-reviews/2026-12-01-blastocyst-updates/). They are read-only, CPU only, at low priority, and import the study's own reconstruction and solver unmodified. All of them were chosen after the outcomes were seen.

## Summary

- **The small mechanics fixtures are careful and honestly reported.** Residual channel, doublet, coupled pockets, shared cells and the Dumortier screen all state their limits. Together they show that passive transfer through realistic apertures is slow.
- **The power-network headline rests on a conductance those fixtures contradict.** Its Plateau-border backbone is about two million times more conductive than the resolved slit it cites as grounding.
- **The power-network protocol was changed twice after full outcomes.** Run v2 failed the tissue-shell gate for 6 of 7 embryos. The gate threshold was then lowered from 0.35 to 0.20 for v3. Neither change is disclosed in the assessment.
- **The "N/G steering" result is forced by the tension law, and the reported site is not robust.** The cavity lands on one of 88 tied lowest-tension G–G contacts, and which one depends on the tension gain.
- **The "spontaneous symmetry breaking" contrast is a numerical artifact.** Equal-volume uniform tension also breaks symmetry once any perturbation exists. Run v1 did so from round-off, and my 1e-9 perturbations give a different winner for each seed.
- **The pumped shared-cell "yes" depends on a level added after v1 showed no dominance.** In the same edit, the justification range was widened to include that level.
- **The September screen keeps the November embryos unopened.** But its peak volume and late eccentricities come from frames its own QC rule marks as clipped.

## 1. Power-diagram network (the main result)

### Provenance: two undisclosed gate changes after outcomes

The run code refuses to overwrite a summary, so each protocol edit produced a new run folder:

| Run | Protocol copied | Summary written | Result | What changed before the next run |
|---|---|---|---|---|
| v1 | 23:29 | 23:42 | 238/241: `h1305_zero_holes` and two `h1307` equal-volume checks failed | AR redefined: polyhedron inertia λmax/λmin became √ of the occupancy covariance. The hole check became "<1% void". The equal-volume code was changed (see below). |
| v2 | 23:48 | 00:00 | 235/241: `compact_shell` failed for 1301–1306, with 2–6 tissue components at Σ(φ+carry) > 0.35 | Shell threshold lowered from 0.35 to 0.20 |
| v3 | 00:02 | 00:14 | 241/241 | — |

The assessment and the plan cite only v3. Two points matter beyond disclosure.

**First, the v2 failure confirms the resolution limit.** At 0.35 the archived tissues are not one connected body. The assessment's own sentence, that the linear sum "forms a single connected 64-cell shell", is true only at the threshold chosen after that failure.

**Second, the AR redefinition decided a headline comparison.**
- Under v1's registered AR, the claim "cavity eccentricity exceeded exterior axis excess in every history" fails in 3 of 7: 1304 (0.220 vs 0.253), 1305 (0.317 vs 0.409) and 1306 (0.285 vs 0.306).
- Under the redefined AR it holds in all seven.
- The hydraulic outcomes themselves are identical across runs, except the equal-volume control.

### The equal-volume control was made exactly symmetric, which hides that it is unstable

- **v1:** `unif_0` (uniform tension, equal volumes) coarsened to 99.02% at `[78, 124]` from round-off, failing the symmetry check.
- **v2:** the right-hand side subtracts a reference pressure (`K_eff @ (p − p_ref)`), so equal volumes stay exactly equal.
- **That fix is numerically fine**, but the equal state is an unstable fixed point. My check (`power_winner_check_dynamic.txt`) adds 1e-9 volume noise:

| Seed | Winner | Share |
|---|---|---|
| 1 | [101, 102] | 99.0% |
| 2 | [105, 106] | 99.0% |
| 3 | [63, 110] | 56.0% |

So "N/G tension breaks symmetry from 0% bias while uniform tension stays equal" compares an exactly balanced unstable state with one that has a deterministic pressure contrast. Any perturbation breaks the symmetry. The N/G map simply supplies one. "Spontaneous" should be removed.

### What decides the winner

**Uniform tension, +1% area seed** (`power_winner_rank.txt`): the winner is among the 8 largest-area contacts in every history (area ranks 0–7 of about 330). It usually also has a high port conductance. As in the tetrahedral fixture, a sealed Laplace network coarsens to a large initial pocket. This is near-forced.

**N/G tension** (`power_winner_check_static.txt`, `gg_pocket_spread.txt`):
- **The tension law is close to binary at these concentrations.** γ_i = 1 + 0.25 tanh(ln(N/N*)) saturates, so 88 of 328 pockets tie at the minimum pocket tension γ_p = 1.50001. Those are contacts between two G-high cells.
- Since p ∝ γ_p, water must collect in one of them. "Toward the softer G-enriched contact" follows directly from the law and its sign. With the opposite sign the cavity would go to N-high contacts.
- **[83, 84] is not otherwise special.** Among the 88 tied pockets it ranks 19th by area and 18th by port conductance.
- **The site changes with the tension gain** (+1% seed throughout):

  | Tension contrast | Winner | Share |
  |---|---|---|
  | ×1 (registered) | [83, 84] | 99.1% |
  | ×0.1 | [83, 84] | 73% |
  | ×0.03 | [67, 114] | 99.0% |
  | ×0.01 | [67, 114] | 58% |

  [67, 114] is also a tied G–G contact, 1.08 R_env from [83, 84].
- **The tied G–G pockets span the embryo.** Their RMS spread is 0.67 R_env, against 0.69 for all contacts, and their centroid is only 0.23 R_env off-centre. 72 of the 88 are within founder 0, the G-rich founder from the 3:1 zero-cue bias.
- **The robust statement** is: with any N-dependent tension contrast of about 0.25% or more, the cavity forms on a G–G contact, mostly in the G-rich founder. The specific site and the "1.35–1.40 R_env shift" are one draw that depends on the gain.
- **"Overrides the geometric seed" is weak evidence.** A contrast of 0.01 × 0.25 already overrides a 1% radius seed.

### Off-centre is the default for any single winner

- Every winning cavity sits at one contact's centroid. Across histories the median contact eccentricity is 0.69 R_env (buried contacts 0.55), and 97–99% of contacts lie at ≥ 0.22.
- So "internal eccentricity exceeds exterior axis excess" is guaranteed by single-pocket dominance plus a nearly round envelope. It is not evidence of an axis.
- Comparing an eccentricity with an axis-ratio excess is also a comparison of two different quantities.

### The backbone conductance is not grounded in the residual-channel result

- The assessment says the open Plateau-border backbone is "grounded in" the residual-channel study. I converted that study's conditional times to 80% into an effective two-reservoir conductance, using the same normalisation (p = 2/R, g = π baseline) (`slit_vs_pi.txt`):

  | Path | Effective conductance |
  |---|---|
  | Resolved narrow slit | 1.6 × 10⁻⁴ π |
  | Resolved wide slit | 6.9 × 10⁻⁴ π |
  | Power-network port (per pocket) | 320 π |
  | Power-network segment (per segment) | 450 π × L̄/L |

  The backbone is therefore about 2 × 10⁶ times the resolved narrow slit.
- **The other fixtures point the same way.**
  - The doublet's held opening supplied 0.008% of the conductance needed for 80%.
  - The pumped shared-cell fixture at its upper "physically bounded" fluidity (Λ = 3 × 10⁴, g ≈ 0.44 in its own units) needed until t = 32.5 to make three pockets reach 80%.
  - Those normalisations differ, so that comparison is order-of-magnitude only.
- **Consequence:** dominance at t = 11–16 among about 330 pockets is a consequence of the assumed conductance. With anything near the resolved values, the same network would not coarsen within the 36-unit window. The pinched-versus-backbone contrast is the real content, and it is a contrast between two imposed connectivity rules.
- **What is still missing:** the plan's stage 3 asks whether three-cell junctions stay open and conductive. No study here has shown that.

### Other points

- **The six-pocket patch checks are not geometry tests.** All seven embryos give the same 99.167% sealed share as the four-cell fixture, identical to five digits. With equal conductances and fixed traversal-order weights, the embryo does not enter. "588 checks passed" is verification of the fixture's code, not of embryo topology.
- **The leaky and pinched arms are forced by their rules,** as in the four-cell fixture.
  - With an outer-vertex leak of 2 against a pump of 0.015, the lumen drains.
  - With channels gated shut as faces drain, the network fragments.
- **The power reconstruction itself is useful.** It gives a watertight complex with 10–14 enclosed cells and reproduces cell volumes to 1e-11. Its face areas correlate with the archived chemical conductances (r = 0.73–0.82). It is the resolved representation I suggested for stage 4.
- **The envelope is synthetic.** It is a convex 42-face polyhedron padded around centroids, not the phase-field boundary. So "exterior AR" and "R_env" describe that construct.

## 2. Pumped shared cells: an extension after outcomes

**Timeline:**
- **v1 (22:36):** complete, 344/344 checks passed. It used Λ ≤ 10⁴, with a justification range of "Λ ~ 10³–10⁴". The best arm reached 67.75% with no dominance.
- **Protocol edit (22:43):** it adds Λ = 3 × 10⁴ to every arm and widens the cleft factor from (h/d₀)³ ~ 10⁻³ to 10⁻³–10⁻² in the same paragraph, so that the justified range becomes 10³–3 × 10⁴.
- **v2 (22:48):** the new level crosses 80% at t = 32.5 of 36.

The assessment does link v1 as the "initial Λ ≤ 10⁴ screen". It does not say that the decisive level and its justification were added after v1 failed. The headline "Yes" should read: dominance occurred only at a fluidity level added after the registered levels showed none, at the edge of a range widened at the same time, and only 3.5 units before the end of the window.

The compliant-versus-stiff "switch" is the sign of the relaxed pressure–volume slope (−2.39 vs +0.89). Its direction is predicted by the linear analysis, so it is near-forced. The informative parts are the rates and the stranding under hard-port closure.

## 3. September movie screen

**Sound:**
- November paths are blocked by assertions and were not opened;
- one rule was applied to all 62 stacks;
- QC by extreme-plane bright area;
- synthetic phantoms.

**It also answers my earlier question about 200907_e4.** Its 3.5 → 5 h drop coincides with z = 0 clipping that breaks enclosure (z₀ = 990–2,782 µm² at every burst). It is not evidence of collapse.

**The headline uses clipped frames:**
- **200909_e1 is untruncated only at 0–4.5 h.** From 5.0 h, z₀ = 127–816 µm², and from 6.0 h, z₄₀ = 299–2,831 µm².
  - The cited peak (63,259 µm³ at 7.5 h), the "monotonic growth" after 4.5 h and the eccentricity of 0.292 all come from frames the registered rule calls truncated.
  - Only 3.0–4.5 h is both cavitated and untruncated. Over that window the eccentricity falls from 0.77 to 0.48.
- **200909_e2 fails the untruncated rule at every burst.** Early z₀ is small (3–13 µm²), but from 3.5 h it is 725–2,112 µm².
  - The 6.5 h "contraction" coincides with a z₀ change, so by the screen's own rule contraction cannot be separated from clipping there.
  - Collapse and re-inflation cycles are known in mouse blastocysts, so a real event is plausible, but it is not shown.
- **Volumes are threshold-sensitive.** At onset, e1 gives 1,185 / 2,188 / 3,062 µm³ at τ = 1.5 / 1.8 / 2.1, a 2.6-fold spread. "Threshold-robust" applies to existence, not volume.

**For the observation model:**
- Use untruncated bursts for eccentricity.
- Report volumes as threshold intervals.
- The onset eccentricity of 0.75–0.77 (two embryos) is calibration data. The model's contact-centroid eccentricities (0.22–0.78) need the same detector and resolution before any comparison.

## 4. Small fixtures (brief)

- **Residual channel:** good. It reports the failed 6-cell duct check and the registered refinement. Its key number, about 42,000 units to 80% through the narrow slit, is the one the power network should carry.
- **Pressurized doublet:** good. The distinction between debonded radius and actual gap is useful for image interpretation. Its result: transfer scales with the time the path is open (4.46× conductance gave 4.46× transfer), and even a held opening is far too small.
- **Coupled pockets:** good, and it states the asymmetric middle-lens route (2.76×) that makes the two bias directions differ. Its time scales (10⁴ units) agree with the shared-cell and residual results.
- **Shared cells:** good. The rate matches the relaxed slope.
- **Dumortier screen:** careful.
  - I checked the parallel-plate capacities: 0.40 µm³/min at 20 nm and 10 Pa, 50 µm³/min at 100 nm.
  - It correctly avoids treating the Figure 1B pair as donor and recipient.
  - It is the only place where a physical aperture range (20–100 nm) enters. The power network's conductances should be converted into that range.

## 5. Plan revision (00:15)

- **Stage 4** now cites the power-network result as confirmation of single-cavity dominance and of "1.35–1.40 R_env steering". Given sections 1 and 2, it should instead say that dominance is conditional on an assumed backbone conductance far above the resolved values, and that steering follows from the sign of the tension law. It should also include the v1/v2 history.
- **Stage 4 TE/ICM** improved: a supplied trophectoderm-like boundary and an outer/inner definition, to be checked against independent labels. The power network's "inner = no envelope wall" is that supplied definition, not an emergent one.
- **Stage 2** still reports the "none of seven" screen without the reason. Section 1 of the power-network assessment now gives part of it.

## Suggestions

1. **Disclose the v1 → v2 → v3 history in the power-network assessment.** Report v1's AR comparison (3/7 fail) alongside v3's, and state that the 0.20 shell threshold followed the 0.35 failure.
2. **Rerun the backbone at conductances implied by the residual channel and doublet,** registered before running. Report whether any history reaches dominance within the window. Without that, the result is a statement about an assumed conductance.
3. **Replace "spontaneous symmetry breaking" with a perturbation ensemble.** Use uniform tension with tiny random volume noise (several seeds) and report the distribution of winners and eccentricities. That is the real null for both "off-centre" and "steering".
4. **For N/G steering, register the gain dependence** and report which of the tied G–G set wins across gains and seeds. Score the claim as "cavity on a G–G / G-rich-founder contact", which is what the law implies. Include a sign-reversed tension law as a control.
5. **Pumped shared cells:** state in the headline that Λ = 3 × 10⁴ was added after v1. Ideally, register a fresh fluidity derivation from Dumortier's aperture range before any further Λ levels.
6. **September screen:** restrict trajectories and eccentricity to untruncated bursts, or add a registered correction for clipping. Report e2's contraction as unresolved.

I edited none of the reviewed files, launched no studies and committed nothing.
