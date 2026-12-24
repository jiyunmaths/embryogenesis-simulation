# Ligand-rescaled strong NANOG self-activation: DRAFT protocol

> **Superseded by registration, 21 November 2026:** `docs/ligand_rescaled_self_activation_protocol.json`, with runner
> `benchmarks/stage_response/ligand_rescaled_self_activation.py`. The open choices were taken at their defaults: all
> three g values, and the seeded n = 1 replicate as a separate study. The registered protocol holds the exact rule and
> forecast definitions; this draft is kept as the design record.

Claude session, 21 November 2026. Draft (now registered; see above). Proposed version name
`ligand-rescaled-self-activation-v1`. This is a control for `self-activation-plasticity-v1`
(`docs/self_activation_plasticity_assessment.md`).

## Why this study

self-activation-plasticity-v1 did not qualify: BDF and Radau disagreed in three arms. Post hoc, its solver-robust
n = 3 arms (NANOG self-activation maximum rate vsn2 × 3, any g) showed the late-embryo direction:
- 5 units of ERK inhibition turn every cell N-high, and the population stays all-N-high after release;
- double-dose excess ligand for 100 units converts no N-high cell.

But NANOG drives ligand production, prod = vsf·N⁴/(Kaf⁴ + N⁴), and at N ≈ 3 that raised the pool 7–9×: patterned
pool 0.46 and all-N-high pool 0.87, against about 0.07 and 0.10 in the published circuit. The question is whether the
direction comes from strong self-activation or from that extra ligand.

## Rescaling rule (parameter-only, fixed before any dynamics)

The ligand reads NANOG relative to its range: **Kaf′ = Kaf × Nmax(arm) / Nmax(published)**, where
Nmax = (vsn1 + vsn2)/kdn.
- For n = 3: Nmax 3.856 against 1.856, so Kaf′ = 5 × 2.0776 = 10.388. A cell at the same fraction of its N range
  then secretes exactly what a published cell does.
- Everything else in the ligand law is unchanged (vsf 0.6, z 4, kdf 0.0825, basal 0).
- Because N ≪ Kaf′, production sits in the N⁴ regime, so this is close to scaling vsf down by 2.08⁴ ≈ 18.6. A
  separate vsf-scaled arm would not add a distinct test.

## Arms

| Arm | g | n | Kaf | Role |
|---|---:|---:|---:|---|
| g0.7_n3_L | 0.7 | 3 | 10.388 | rescaled |
| g0.8_n3_L | 0.8 | 3 | 10.388 | rescaled |
| g1_n3_L | 1.0 | 3 | 10.388 | rescaled |
| g1_n3 | 1.0 | 3 | 5 | replication of the self-activation-plasticity-v1 arm (gate) |

The three g values pair one-to-one with the v1 n = 3 arms.

## Design-stage disclosures (computed before drafting)

Uniform equilibria of the 16-cell shared pool (projected Newton, 600 seeded starts per condition, not a complete
enumeration). U/u = stable/unstable as a whole population; S/s = stable/unstable to cells drifting apart. The result
is identical for all three g values to the shown precision, except the G of the all-G-high state.

| Condition | Rescaled n = 3 arms | v1 n = 3 arms (unscaled, from v1 Part A) |
|---|---|---|
| zero source | all-N-high (G 0.001, N 3.849, F 0.135) US | all-N-high (G 0.18, N 3.04, F 0.87) US |
| inhibition | all-N-high (N 3.855, F 0.135) US | all-N-high (N 3.855, F 1.90) US |
| excess 0.008 | all-G-high (G 2.09–2.10, N 0.03, F 0.097) US; intermediate us; all-N-high (N 3.823, F 0.228) US | same three, with all-N-high F 0.965 |

- Rescaling keeps the stable zero-source all-N-high population. Its pool ligand (0.135) sits at the published
  circuit's inhibited level (0.133), not 0.87.
- Excess ligand still leaves all-G-high and all-N-high populations both stable. So for uniform states, the persistence
  and the refractoriness survive rescaling.
- Not known: whether the two-box **pattern** survives relaxation under the lower pool. G-high cells need ERK, which
  needs ligand. That is the main thing the dynamics test.

## Design

- **Part A (descriptive):** as in self-activation-plasticity-v1 (2000 seeded projected-Newton starts per arm and
  condition), using each arm's ligand law.
- **Part B:** unchanged from self-activation-plasticity-v1 and receptor-split-plasticity-v1-corrected:
  - same starting states (identity-window-withdrawal-v1 abrupt-sham endpoints), boxes, schedule (relax 600;
    inhibit, excess 0.008 or excess_double 0.016 for d ∈ {5, 20, 100}; follow-up 600), integrators and readouts
    (maintenance, c, p, R_GN, A, erasure, recovery, both-boxes);
  - also report the pool ligand at relaxation end per start, compared with the published arm.
- **Paths:** 4 arms × 4 starts × 10 schedules × 2 solvers = **320**.

## Qualification: per arm, fixed in advance (a change from v1)

v1 showed that a single path re-splitting from an unstable state, seeded by rounding error, can fail the whole study.
Here:
- each arm qualifies on its own if solver path ≤ 1e-6 (own bounds), 0 box disagreements, budget ≤ 1e-9 and physical
  slack ≤ 1e-9 over its 80 paths;
- the interpretation rules apply only to qualified arms;
- the study qualifies if the replication gate passes and every rescaled arm qualifies;
- an arm that does not qualify is reported, with the time and place where the solvers diverge.

## Interpretation, fixed before outcomes (qualified rescaled arms)

1. **Self-activation, not ligand.** Some rescaled arm has maintains_90 and, for some d, A(d) > 0 with R_GN(d) ≥ 0.5,
   and its pool at relaxation end is at most twice the published arm's. The v1 n = 3 direction survives at a
   published-like pool, so strong NANOG self-activation supplies it.
2. **Maintenance needed the ligand.** Every rescaled arm keeps fewer than half of either box through relaxation. The
   v1 n = 3 pattern depended on the high pool; the direction is not tested.
3. **Direction needed the ligand.** Some rescaled arm has maintains_90 but no d with A(d) > 0 and R_GN(d) ≥ 0.5.
4. **Exposure threshold (descriptive).** In any arm satisfying 1, report p_GN(5). p_GN(5) = 1 means the shortest
   tested pulse is already irreversible: an all-or-nothing response, unlike the minimum exposure seen in embryos.
5. **Mixed outcomes across g** are reported per arm. No pooling.

## Gates

- Per-arm gates as above.
- **Replication:** g1_n3 matches the v1 g1_n3 paths to ≤ 1e-8 normalised state (80 paths).
- **Part A:** residual ≤ 1e-10.

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| replication gate passes | 0.97 |
| every rescaled arm qualifies | 0.80 |
| at least one rescaled arm maintains ≥ 90% of both boxes | 0.50 |
| some rescaled arm satisfies interpretation 1 | 0.45 |
| every rescaled arm keeps fewer than half of G-high (interpretation 2 via G) | 0.30 |
| p_GN(5) = 1 in every arm satisfying interpretation 1 (if any) | 0.60 |
| all three rescaled arms give the same interpretation flags | 0.75 |

## Runner plan (not written)

- A wrapper over `benchmarks/stage_response/self_activation_plasticity.py`. Arms carry (g, n, Kaf scale).
  `B.shared_model` is patched to assign a rescaled copy of `model.ligand` (`MeanLigandCircuit` reads `self.ligand` live;
  never mutate the shared reference dict).
- Part A uses each arm's ligand dict.
- Assessment reuses `S.assess`, plus per-arm gates and pool readouts.
- Smoke run: g1_n3_L and g1_n3 with 10-unit clocks; print gates only.

## Resources

- About 320 × 7.3 s / 2 workers ≈ 20 min (v1: 720 paths in 44 min).
- 2 workers, nice 19, single-threaded BLAS, 6 GiB per worker, external hard wall 3600 s, no GPU.
- New output directory `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/ligand-rescaled-self-activation-v1`.
- Pins generated after the draft is final, including the 80 v1 g1_n3 replication files.

## Limits

- Uncalibrated units; one 16-cell shared pool; two compositions; no division, mechanics, noise or stage.
- The rescaling is one principled choice, not a measured FGF4–NANOG relation.
- Per-arm qualification is a design response to the v1 failure, decided before any outcome of this study.
- The design-stage map was seen before drafting, and v1 outcomes are known.

## Open choices before registration

1. Keep all three g values (the design stage shows no g effect on uniform states), or run g = 1 only (160 paths)?
2. Add the second follow-up from the v1 assessment, a seeded-perturbation replicate of the g < 1, n = 1 arms, here or
   as its own study?
