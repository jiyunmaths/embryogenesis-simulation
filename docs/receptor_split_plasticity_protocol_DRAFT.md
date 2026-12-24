# DRAFT: receptor wiring and the direction of plasticity (receptor-split-plasticity-v1; superseded by registration)

**Registered on 21 November 2026** as [receptor_split_plasticity_protocol.json](receptor_split_plasticity_protocol.json). The registered protocol changes the reference to the exact uniform equilibrium, refines window edges on the joint condition, starts dynamic confirmation on the continued branch, and drops the published-window forecast item after a smoke run observed it. See its `changes_from_draft` and `pre_registration_disclosures`. This file is kept as the pre-registration draft.

Claude session, 20 November 2026. The design-stage computations listed under Disclosure were run while drafting.

## Why

The circuit ([published_circuit.md](published_circuit.md), De Mot et al. 2016) has a single receptor R that combines two production terms:

$$\dot R = \underbrace{v_{fr2}\frac{G}{K_{afr}+G}}_{\text{GATA6-induced, FGFR2-like}} + \underbrace{v_{fr1}\Big(1-\frac{N}{K_{ifr}+N}\Big)}_{\text{NANOG-repressed, FGFR1-like}} - k_{dfr}R$$

Both coefficients are 2.8 and both half-saturation constants are 0.5 ([embryo/tristable.py:81](../embryo/tristable.py)). So receptor production varies about sevenfold across states: 4.74 in G-high cells, 3.28 at the coexpressing reference and 0.65 in N-high cells.

**Two literature findings conflict with this wiring and with one project result:**

1. **Which receptor matters.** FGFR1 is expressed in all ICM cells and is the receptor critical for PrE identity. FGFR2 becomes PrE-biased only later (about 65–100 cells), and losing it delays PrE rather than reducing it ([Kang et al. 2017](https://doi.org/10.1016/j.devcel.2017.05.003); [Molotkov et al. 2017](https://doi.org/10.1016/j.devcel.2017.05.004)). Neither paper reports NANOG repressing *Fgfr1*.

2. **Which state is plastic.** In embryos, epiblast precursors are *less* plastic than PrE precursors ([Grabarek et al. 2012](https://doi.org/10.1242/dev.067702)). Live imaging sees PrE→Epi reversals but never Epi→PrE ([Xenopoulos et al. 2015](https://doi.org/10.1016/j.celrep.2015.02.010)). A 4 h FGF/ERK inhibition just before E3.75 converts almost all ICM cells to epiblast ([Bessonnard et al. 2017](https://doi.org/10.1038/s41598-017-12120-0)).

   In [identity-window-withdrawal-v1](identity_window_withdrawal_assessment.md) the model shows the opposite asymmetry: G-high cells stay G-high after the added source is withdrawn, while coexpressing cells become N-dominant.

**Hypothesis.** The G→R→ERK→G loop helps lock G-high cells. Making the FGFR1-like term state-independent would then move the model toward the experimental direction.

**Alternative.** Intracellular G autoactivation locks G-high cells whatever the receptor law. In that case no receptor variant changes the direction.

The literature fixes only the *direction* (PrE-like states are more redirectable than Epi-like states late in specification). It gives no doses or times in model units, so this is a qualitative development check, not a blind quantitative prediction.

## Model variants

[embryo/receptor_variants.py](../embryo/receptor_variants.py) defines `ReceptorVariantCircuit`, a subclass of `TristableCircuit`.

- **How a feedback is removed.** It is replaced by the constant value that term takes at a reference cell state (G\*, N\*). That reference is the uniform held state of the 16-cell shared pool at source 0.00516: G\* = 1.674739, N\* = 0.750882 (window-hold-v1, shared, BDF, t = 500).
- **Why that matters.** At the reference, every variant has exactly the same right-hand side as the published cell. A uniform equilibrium there is an equilibrium of every variant, and differences arise only away from it.
- **Inhibition.** `erk_scale` multiplies ERK activation. Setting it to 0 models complete FGFR/MEK inhibition.
- **How it is used.** It is swapped into `MeanLigandCircuit` as `model.cell`. No pinned module is edited.
- **Tests:** [tests/test_receptor_variants.py](../tests/test_receptor_variants.py), 4 passing. They check that:
  - the published law is reproduced bitwise;
  - all variants agree at the reference;
  - Jacobians and signal derivatives match finite differences for every variant, including `erk_scale` 1, 0.3 and 0.

| Variant | GATA6 → R | NANOG ⊣ R | Receptor production in a G-high / N-high cell |
|---|---|---|---|
| `published` | on | on | 4.740 / 0.653 |
| `fgfr1_constant` (literature-motivated) | on | fixed at 1.119 | 3.359 / 1.174 |
| `fgfr2_constant` | fixed at 2.156 | on | 4.656 / 2.755 |
| `constant` | fixed | fixed | 3.275 in every cell |

The G-high and N-high values are computed at representative withdrawal endpoint states (G = 2.0, N = 0.06; G = 0.01, N = 1.84). They illustrate the change; they are not per-cell values.

## Part A: does each variant still break symmetry, and where?

**Disclosure.** While drafting, I computed the largest real eigenvalue of the single-cell Jacobian at the reference with the ligand fixed at 0.066248. In the shared pool, this is the growth rate of perturbations that differ between cells and sum to zero.

| Variant | Growth rate at u = 0.00516 |
|---|---:|
| `published` | +0.0244 (window-hold-v1 measured +0.0239) |
| `fgfr1_constant` | **−0.2081** |
| `fgfr2_constant` | −0.0001 |
| `constant` | −0.2401 |

So at this source, the existing symmetry breaking comes almost entirely from the NANOG-repressed receptor term. These four numbers are the only variant outcomes seen before registration.

**Design.**

- **Continuation.** For each variant, continue the uniform equilibrium of the 16-cell shared pool over external source u from 0 to 0.012 per unit capacity. Use step 2.5e-5, with refinement to 1e-7 at any sign change.
- **Eigenvalues.** At each point, report two quantities:
  - the largest real eigenvalue of the full population Jacobian restricted to uniform perturbations;
  - the largest real eigenvalue for perturbations that differ between cells (the single-cell Jacobian at fixed ligand).
- **Window.** A window is a source interval where the uniform state is stable to uniform perturbations and unstable to cell-differing ones.
- **Confirmation by simulation.** For every variant with a window, simulate the window-hold design at the window's midpoint: the same four spatially nonuniform profiles, a 1e-4 receptor seed, BDF and Radau, and t to 3000. Report the endpoint states, the boxes below, the fitted growth rate against the eigenvalue, and the number of distinct end states.

## Part B: direction of plasticity from a common two-state profile

**Starting states.** The native-copy sham endpoints at t = 1200 of identity-window-withdrawal-v1, abrupt arm, BDF: `alternating_plus`, `alternating_minus`, `long_plus` and `long_minus`.

- They contain 8 G-high + 8 N-high cells (alternating) or 5 + 11 (long).
- In a shared pool, plus and minus profiles are relabellings of the same composition. So there are two distinct compositions, not four independent ones.
- The full state is used: every cell's G, N, R and E, plus the shared ligand. There is no added source.

**Boxes.**
- G-high: G ≥ 1.80 and N ≤ 0.20 (the existing box).
- N-high: N ≥ 1.60 and G ≤ 0.20. This box was set from the reported withdrawal endpoint ranges (G 0.0045–0.0143, N 1.831–1.843), so it is informed by those outcomes.
- Any other state is unresolved.

**Schedule.** For each variant and starting state:

1. **Relax (0–600).** Swap in the variant law at t = 0 with no added source and run 600 units. Report how many cells keep their original box. This is the variant's maintenance result.
2. **Challenge (600 to 600 + d), with d ∈ {5, 20, 100}:**
   - *inhibition:* `erk_scale` = 0, then restored to 1;
   - *excess ligand:* add a uniform source of 0.008 per unit capacity, the peak of identity-high-source-ramp-v1;
   - *excess ligand, double dose:* add 0.016, as a dose check;
   - *sham:* continue unchanged.
3. **Follow-up.** Run 600 units after the challenge ends.

All ligand dynamics stay on throughout. Model kinetics are otherwise unchanged.

**Count.** 4 variants × 4 starting states × (1 sham + 3 durations × 3 challenges) = 160 paths per solver, or 320 in total.

**Primary readouts.** These are computed on cells that kept their original box at t = 600 under that variant's relaxation; the excluded count is reported.

- p_GN(d): the fraction of G-high-origin cells in the N-high box at the end of follow-up after inhibition of duration d.
- p_NG(d): the fraction of N-high-origin cells in the G-high box at the end of follow-up after excess ligand (0.008) of duration d.
- **Asymmetry** A(d) = p_GN(d) − p_NG(d). The literature direction is A > 0.

Report every cell's trajectory summary, not only box labels. Report sham drift, the double-dose excess arm, and whether converted cells stay converted through follow-up.

**Interpretation, fixed before outcomes:**

| Outcome | Reading |
|---|---|
| `published` gives A ≤ 0 at every d, and `fgfr1_constant` gives A > 0 at some d | The receptor wiring is responsible for the wrong-direction lock. Adopt FGFR1-constant wiring for further identity work, subject to Part A. |
| No variant gives A > 0 | The lock is not in the receptor law. Next, test the strength of G autoactivation (the circuit has an autoactivation switch). |
| `published` already gives A > 0 | The withdrawal result's asymmetry came from leaving endogenous ligand on, not from the circuit's attractors. Revise the review framing. |
| `fgfr1_constant` loses the two-state profile during relaxation | The two states depended on the NANOG-repressed receptor term. Report this as a finding; Part B is then uninformative for that variant. |

The comparison of inhibition with excess ligand is not dose-matched: inhibition is complete, while excess ligand is a finite dose. A(d) is therefore only a directional readout, and the double-dose arm shows how sensitive p_NG is to dose.

## Numerical gates (as the parent)

- BDF and Radau, rtol 1e-10, atol 1e-12, maximum step 1.0, sampling every 5 units.
- Largest box-normalised path difference between solvers ≤ 1e-6, and no disagreement on endpoint box labels.
- Relative ligand budget residual ≤ 1e-9.
- Physical-box slack ≤ 1e-9, with bounds recomputed for the source-adjusted ligand.
- Every path completes and is saved.
- Part A: continuation residual ≤ 1e-10. Each eigenvalue sign change is confirmed at both bracketing points and repeated with half the step size.

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| Part A reproduces the published window (0.005124 to about 0.005203) to 1e-5 | 0.97 |
| `fgfr1_constant` has a window anywhere in u ∈ [0, 0.012] | 0.25 |
| `constant` has a window anywhere in u ∈ [0, 0.012] | 0.15 |
| `fgfr1_constant` keeps both original boxes in ≥ 90% of cells through relaxation | 0.40 |
| `published`: p_GN(100) ≥ 0.5 | 0.40 |
| `published`: A(d) > 0 for some d | 0.35 |
| `fgfr1_constant`: A(d) > 0 for some d (if scorable) | 0.50 |
| `fgfr1_constant` has p_GN(100) greater than `published` | 0.55 |
| Every variant keeps G-high cells under complete inhibition for d = 5 | 0.70 |
| All numerical gates pass | 0.85 |

## Before registration

- [ ] **Runner.** `benchmarks/stage_response/receptor_split_plasticity.py` does not exist yet. It would load the parent endpoints, swap `model.cell`, run Parts A and B, and refuse to run until `docs/receptor_split_plasticity_protocol.json` exists.
- [ ] **Pins.** Generate them with `benchmarks/pin_imports.py`. Include the parent withdrawal endpoint arrays, the window-hold reference record, the circuit parameters and the new module and test. Recheck the parent hashes against the recorded `identity-window-withdrawal-v1` results.
- [ ] **Resources.** 2 workers, 1 thread each, `nice 19`, 6 GiB, and a hard wall of 1800 s. Expect minutes.
- [ ] **Concurrent work.** Check that Codex is not running an overlapping receptor or plasticity study.

## Limits

- This uses uncalibrated model units, with no division, mechanics, noise or stage.
- The literature direction is a late-specification property. The model has no stage clock, so A > 0 is a necessary feature, not evidence of developmental timing.
- Fixing a term at the reference value keeps the uniform reference state but changes every other state's receptor level. It is not the same as separate FGFR1 and FGFR2 variables with their own measured kinetics. A two-receptor model with independent ERK coupling would be the next step if Part B is positive.
- The four starting profiles are two compositions on one graph. They are not independent embryos.
