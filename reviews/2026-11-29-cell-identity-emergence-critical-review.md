# Critical review: latest cell identity emergence results

**29 November 2026 (~15:30 EST).** Read-only critical audit of the 28–29 November cell-identity emergence, plasticity, depletion, early-cleavage, and tension-feedback studies logged in [lab_notebook.md](../docs/lab_notebook.md). No running jobs, checkpoints, protocols, or producer files were modified during this review.

---

## Executive summary

1. **Actionable scoring flaw in both depletion holdouts (`1202–1203` and running `1304–1306`):** The registered `saddle_score` (`-target * distance` to the frozen-ligand separatrix) is mathematically misspecified for an unfiltered recruitment label. Because mothers already destined for the target profile in the sham (`at_risk = False`) sit deep in the positive target basin (`+0.18` to `+0.62`) yet are scored as non-recruiters, a monotonic signed score systematically ranks impossible-to-recruit cells *above* true boundary recruiters. Recalculating on the **already-frozen `1202–1203` predictions** using unsigned separatrix proximity (`-|saddle_score|`, 100% pre-depletion, zero sham leakage) raises unfiltered within-depletion ranking from **`14/29` (`0.483`) to `29/29` (`1.000`)** and pooled ranking from **`0.528` to `0.961` (`173/180`)**. Without adding `-|saddle_score|` alongside the locked signed score, the active `1304–1306` holdout will hit the same artifact.
2. **Genuine mechanistic advances:** The recent cohort cleanly establishes that (a) intercellular ligand exchange is necessary for emergence (`15/15` failure without exchange) and neighbor ligand histories can redirect developing cells (`20/288` flips, `20/20` heritable after switchback), (b) active `32 → 64` cytokinesis does not break emergence (`9/9`) or resolved-mother inheritance (`156/156`), and (c) slow `NANOG` is the dominant intracellular memory carrier while fast `GATA6` matters mainly near the separatrix across three independent reset paradigms.
3. **Where elaborate multi-study chains collapse to simple ODE mechanics:** The 5-study lineage-isolation/reconnection chain reduces to linear 2-cell relaxation vs. lateral amplification (brief isolation decays the `1e-4` cue into the `2e-5–3e-5` intact mixed-founder band). Similarly, after two genuinely informative `partial_sham` mechanistic studies (`two_variable` and `terminal_hold`), five follow-up studies spent high precision (`54.687%` vs. `54.686%`) characterizing a single frozen-volume daughter (`100011`) from one simulated tissue.
4. **Substantive mechanical and empirical limits remain open:** All cell-depletion studies operate on frozen recorded 3D geometries (leaving chemical "holes" with no wound closure) and show sparse compensation (`4/21` intact; doubling dose worsens mean proportion error `3.33 → 5.98` percentage points). In the tension-feedback campaign (`8/9` branches complete at review time), `cg = 0.25` produces `5.3%–9.4%` contact-conductance changes via passive rounding of stiffer `N-high` cells, **`0/512` endpoint fate changes**, and **no heterotypic segregation** (`N–G` contact share slightly increases in `7/8` arms). Meanwhile, the underlying noise-free, fast-`GATA6` ($\tau_G = 0.1$) circuit still fails the empirical mouse MEK-inhibition benchmarks in [plan.md](../docs/plan.md).

---

## 1. High-priority catch: sign-misspecification in the depletion holdout predictor

In [fresh_depletion_saddle_holdout_assessment.md](../docs/fresh_depletion_saddle_holdout_assessment.md), the preregistered strict criterion (birth-resolved target retention through `t = 26.5`) had `0/49` responders across seven eligible depletions in `1202–1203`. Four mothers replenished after birth (`intermediate → target`), and on that exploratory endpoint ranking, signed `saddle_score` and signed `marker_score` each scored **`14/29` (`0.483`)** within-depletion against **`22/29` (`0.759`)** for early ligand change.

Inspecting the actual frozen candidate table in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-depletion-saddle-holdout-v1/comparison.json` reveals why this apparent failure is an artifact of [fresh_depletion_saddle_holdout.py](../benchmarks/stage_response/fresh_depletion_saddle_holdout.py#L147):

* **Recruitment is a band-pass event centered on the separatrix, not a monotonic function of basin depth:**
  * A cell is labeled `recruited = True` only if it ends in the depleted profile *and* would **not** have done so in the sham (`at_risk = True`).
  * Mothers with large positive `saddle_score` (`+0.18` to `+0.62`) are already deep inside the target basin, so they become target in the sham (`at_risk = False`) and are **always scored as non-recruiters (`0`)**.
  * Mothers with large negative `saddle_score` (`-0.18` to `-0.82`) are too far inside the opposite basin for a two-cell loss to flip them (`0`).
  * **Every single one of the four delayed responders sits right next to the separatrix (`|saddle_score| ≤ 0.1060`):**
    * `1202`, `3e-5 favor 1`, lineage 1 (`N_high` depleted): responder `11110` has `saddle_score = -0.0400` (`#1` closest to `0`; non-recruiters sit at `+0.3815, +0.3640, -0.1774, -0.8164`).
    * `1203`, `3e-5 favor 0`, lineage 0 (`G_high` depleted): responders `01111` (`-0.0845`) and `01110` (`-0.1060`) are **`#1` and `#2` closest to `0`** (all 10 non-recruiters sit at `|saddle_score| ∈ [0.2321, 0.6195]`).
    * `1203`, `3e-5 favor 0`, lineage 1 (`N_high` depleted): responder `11110` has `saddle_score = +0.0665` (`#1` closest to `0`; all 5 non-recruiters sit at `+0.1794` to `+0.4775`).

* **Exact recalculation on the locked `1202–1203` predictions (`predictions-before-depletion.json`):**

| Predictor | Within-depletion (all 49, unfiltered) | Pooled (all 49, unfiltered) | Within-depletion (`at_risk` only) | Pooled (`at_risk` only) |
|---|---:|---:|---:|---:|
| Signed `saddle_score` *(registered)* | `14/29` (`0.4828`) | `95/180` (`0.5278`) | `14/14` (`1.0000`) | **`92/92` (`1.0000`)** |
| **Unsigned `-\|saddle_score\|` *(separatrix proximity)*** | **`29/29` (`1.0000`)** | **`173/180` (`0.9611`)** | `14/14` (`1.0000`) | **`92/92` (`1.0000`)** |
| Signed `marker_score` (`N/G` balance) | `14/29` (`0.4828`) | `88/180` (`0.4889`) | `14/14` (`1.0000`) | `74/92` (`0.8043`) |
| `ligand_score` (first `0.30`-unit shift) | `22/29` (`0.7586`) | `90/180` (`0.5000`) | `13/14` (`0.9286`) | `38/92` (`0.4130`) |

* **Why this matters immediately:**
  * On `at_risk` candidates, `saddle_score` achieves **`92/92` (`1.000`)** pooled across both histories and both depletion directions—substantially outperforming raw `marker_score` (`74/92 = 0.804`, which does not normalize for local ligand) and `ligand_score` (`38/92 = 0.413`).
  * On **unfiltered candidates (using zero sham information)**, unsigned separatrix proximity `-|saddle_score|` achieves **`29/29` (`1.000`)** within-depletion and **`173/180` (`0.961`)** pooled. Even the 7 pooled inversions come almost entirely from the *same* boundary cells (`01111`, `01110`, `11110`) appearing in the opposite depletion arm at the exact same `|saddle_score|` with opposite sign.
  * The exact same sign artifact also explains why in [fresh_intact_depletion_assessment.md](../docs/fresh_intact_depletion_assessment.md) (`1301–1303`), signed `marker_score` jumped from `0.533` (`16/30`, winning `16/16` against `at_risk = True` and `0/14` against `at_risk = False`) to `16/16` (`1.000`) once sham-target mothers were excluded.
  * Because the currently running `1304–1306` holdout ([fresh_depletion_matched_schedule.py](../benchmarks/stage_response/fresh_depletion_matched_schedule.py)) calls `holdout.evaluate(...)` with the same signed `saddle_score` on unfiltered candidates, it will mechanically repeat this inversion. Keep the registered signed score intact for protocol auditability, and report `-|saddle_score|` alongside it as the geometrically well-posed unfiltered predictor.

---

## 2. What the latest emergence results genuinely establish

Across the 28–29 November cohort (`1301–1303`), four mechanistic claims are now tightly verified across paired chemistry timesteps (`0.001875` and `0.0009375`, ligand budget residuals $\le 1.66 \times 10^{-13}$):

1. **Symmetry-breaking origin and circuit requirement:**
   * Under zero cue, unequal between-birth volume histories seed differentiation starting at the **3-cell stage** ([fresh_zero_cue_volume_assessment.md](../docs/fresh_zero_cue_volume_assessment.md)): matching fractional volume growth eliminates differentiation (`0/0/32` across all three histories), `dilution` alone reproduces `28–31/32` native assignments, `production` alone and `uptake` alone produce opposite maps at `30–31/32` addresses, and combining `dilution + production + uptake` recovers `32/32` at `t = 24` and `64/64` at `t = 31.5`.
   * Halving the local `G → N` inhibition slope at the uniform zygote state abolishes differentiation in `9/9` zygote arms and destroys `N-high` bistable retention at `t = 24` (`0/136` vs. `136/136` intact), while leaving `149/149` `G-high` recovery intact ([fresh_g_inhibition_assessment.md](../docs/fresh_g_inhibition_assessment.md)).
2. **Intercellular exchange is necessary for emergence, and neighbor history can instruct fate:**
   * Zeroing exchange leaves all cells `intermediate` in `15/15` arms ([fresh_neighbor_signal_formation_assessment.md](../docs/fresh_neighbor_signal_formation_assessment.md)).
   * Swapping only the incoming neighbor ligand history redirects `20/288` developing cells (`10` each direction) under zero/weak cues, and all `20/20` switched mothers and both daughters retain the redirected state through `t = 31.5` after native signaling is restored at `t = 24` ([fresh_neighbor_signal_switchback_assessment.md](../docs/fresh_neighbor_signal_switchback_assessment.md)) or as early as `t = 21.39375` while `8` mothers are still `intermediate` ([fresh_neighbor_signal_earliest_return_assessment.md](../docs/fresh_neighbor_signal_earliest_return_assessment.md)).
3. **Active `32 → 64` cleavage preserves emergence and resolved-mother inheritance:**
   * Shifting the division wave `7.65` units earlier into the `t = 17.5–18.15` formation window preserves formation in `9/9` arms with `9–10` cells actively in cytokinesis, yields `156/156` continuous two-daughter retention for resolved mothers, and matches `286/288` late-wave control addresses at `t = 23.85` ([fresh_division_during_formation_assessment.md](../docs/fresh_division_during_formation_assessment.md)).
   * Inspecting the two zero-cue exceptions clarifies the pre- vs. post-resolution boundary: `1302 zero / 10010` is a minor timing lag (`N = 7.07, 6.77` approaching `N-high` vs. control `7.88`), whereas `1303 zero / 10000` is a genuine post-division separatrix split of an *unresolved* mother (`t = 19.30`, `N = 4.054, G = 0.234`) whose two initially identical daughters diverge toward opposite attractors (`100000`: `N = 1.374, G = 1.373` `G-high`; `100001`: `N = 4.746, G = 0.188` climbing toward `N-high`) as their local ligand separates (`4.143` vs. `4.115` by `t = 20.025`). By contrast, `0/156` already-resolved mothers split.
4. **Slow `NANOG` carries state memory; fast `GATA6` modulates near-separatrix boundary crossings:**
   * Resetting `NANOG` abolishes the induced outcome in `8/8` neighbor-handoff mothers ([fresh_neighbor_signal_marker_reset_assessment.md](../docs/fresh_neighbor_signal_marker_reset_assessment.md)), `6/6` early-reconnection embryos ([fresh_lineage_early_reset_assessment.md](../docs/fresh_lineage_early_reset_assessment.md)), and `3/3` depletion ligand-prefix mothers ([fresh_lineage_ligand_prefix_reset_assessment.md](../docs/fresh_lineage_ligand_prefix_reset_assessment.md)), whereas resetting `GATA6` preserves the endpoint in `4/8`, `3/6`, and `2/3` cases respectively. This directly reflects $\tau_N = 1$ vs. $\tau_G = \tau_F = 0.1$.

---

## 3. Where elaborate multi-study chains collapse to simple ODE mechanics

### A. The 5-study lineage-isolation chain (`10:00–10:31`) is linear 2-cell cue attenuation
Taken in sequence, [fresh_lineage_isolation_assessment.md](../docs/fresh_lineage_isolation_assessment.md), [fresh_lineage_reconnection_timing_assessment.md](../docs/fresh_lineage_reconnection_timing_assessment.md), [fresh_lineage_early_reset_assessment.md](../docs/fresh_lineage_early_reset_assessment.md), [fresh_lineage_nanog_gap_assessment.md](../docs/fresh_lineage_nanog_gap_assessment.md), and [fresh_lineage_gata6_gap_addback_assessment.md](../docs/fresh_lineage_gata6_gap_addback_assessment.md) can read like a specialized two-cell "reconnection competence" mechanism. The handoff concentrations in `fresh-lineage-early-reset-v1/comparison.json` show a much simpler explanation:

* At first cleavage (`t ≈ 3.2`), the `1e-4` transfer creates an initial two-cell gap $\Delta N \approx 8.4 \times 10^{-4}$.
* By `t = 3.99375` in history `1301`:
  * Under **intact exchange**, lateral amplification *grows* the gap to `ΔN = 1.041 × 10⁻³` (`4.204010` vs. `4.202968`).
  * Under **isolation**, each blastomere relaxes toward its locally stable uniform state, *decaying* the gap to `ΔN = 2.464 × 10⁻⁴` (`4.203612` vs. `4.203366`)—just **`24–37%`** of the intact gap across histories.
* Reconnecting at `t = 3.99375` therefore re-enters intact exchange with an effective cue equivalent to `~2.4–3.7 × 10⁻⁵`—the exact band (`2e-5` and `3e-5`) where [fresh_intact_intermediate_cue_assessment.md](../docs/fresh_intact_intermediate_cue_assessment.md) independently showed **intact embryos already produce mixed founder lineages `6/6` with no isolation at all**.
* Likewise, continuous lineage isolation yielding identical per-address maps under opposite `±1e-4` cues simply reflects that a uniform `±0.01%` offset inside a closed lineage relaxes rapidly before the 2→32 volume-dilution cascade breaks symmetry identically in both cue directions.

### B. Diminishing returns in the `partial_sham` terminal-pulse cluster (`08:38–09:20`)
The first two studies in this morning's `partial_sham` series were high-value:
* [zygote_partial_sham_two_variable_assessment.md](../docs/zygote_partial_sham_two_variable_assessment.md) proved the 2-variable `(VN, VG)` ODE reproduces all `32` mothers and `64` daughters (`0` mismatches) and that `45.5%` exits occur *above* the static lower fold ($S_{\text{fold}} = 2.088119$) and persist without continuous dilution.
* [zygote_partial_sham_terminal_hold_assessment.md](../docs/zygote_partial_sham_terminal_hold_assessment.md) proved that `3/64` daughters (`100011`, `001110`, `000111`) were already on the `N-high` side of their fixed-ligand saddles at `t = 36`, explaining why `45.6%` passes at `t = 36` yet fails in `3/32` families by `t = 48` ([zygote_granddaughter_assessment.md](../docs/zygote_granddaughter_assessment.md)).

However, the five subsequent studies (`terminal_dose`, `terminal_duration`, `pulse_strength`, `matched_exposure`, `matched_threshold`) spent five protocols resolving 5–6 significant digits (`54.687%` vs. `54.686%` for `1.521294` time units) driven entirely by **one daughter (`100011`) from one frozen `t = 36` state of one simulated tissue**. That measures one deterministic 2D trajectory's exact separatrix crossing rather than an emergent multicellular property.

---

## 4. Substantive mechanical, statistical, and empirical limitations

### A. Chemical-only depletion on frozen mechanical "holes" and weak compensation
All four depletion studies ([fresh_lineage_compensation_assessment.md](../docs/fresh_lineage_compensation_assessment.md), [fresh_lineage_double_depletion_assessment.md](../docs/fresh_lineage_double_depletion_assessment.md), [fresh_intact_depletion_assessment.md](../docs/fresh_intact_depletion_assessment.md), [fresh_depletion_saddle_holdout_assessment.md](../docs/fresh_depletion_saddle_holdout_assessment.md)) ablate cells purely chemically by zeroing their edges on **unchanged recorded 3D geometries**—with no mechanical wound closure, no new neighbor contacts bridging the cavity, and no cell-volume adjustment.

Even under two-cell removal, compensation is sparse and fragile:
* Recruitment occurred in only **`4/21` intact depletions** (`1301–1303`), **`6/20` isolated-lineage double depletions**, and **`0/7` birth-resolved** (`4` delayed) in `1202–1203`.
* Doubling ablation from one to two cells actually **worsened** mean endpoint proportion error from **`3.33` to `5.98` percentage points** in [fresh_lineage_double_depletion_assessment.md](../docs/fresh_lineage_double_depletion_assessment.md).
* In short, the model exhibits **selective separatrix-neighbor tipping** (a single borderline cell flipping to replace 2 of 4 lost daughters), not robust regulative ratio homeostasis.

### B. Cortical tension feedback (`8/9` complete) yields passive rounding, not sorting or fate coupling
Although the interim assessment covered the first 3 branches, **8 of 9 branches have now completed** (as of `15:33 EST`, `h1303/minus` is at `t = 19.26`, `51` cells). Auditing all 8 completed endpoint files against the feedback-off early-wave controls shows the results below. The [final assessment](../docs/fresh_division_tension_feedback_assessment.md) covers all 9 branches.

| Branch | Endpoint agreement | Coexistence onset (fb / ctrl) | End relative $\|\Delta G\|_F / \|G\|_F$ | Max rel. $\Delta V$ | Heterotypic `N–G` share (ctrl → fb) | Mean total conductance ratio `degN / degG` (ctrl → fb) |
|---|---:|---:|---:|---:|---:|---:|
| `1301 / zero` | `64/64` | `17.700 / 17.700` | `5.40%` | `0.59%` | `0.3698 → 0.3734` (`+0.0036`) | `1.145 → 1.107` |
| `1301 / plus` | `64/64` | `17.500 / 17.500` | `5.62%` | `0.59%` | `0.3804 → 0.3813` (`+0.0010`) | `1.116 → 1.078` |
| `1301 / minus` | `64/64` | `17.925 / 17.925` | `5.28%` | `0.59%` | `0.4242 → 0.4279` (`+0.0037`) | `1.118 → 1.085` |
| `1302 / zero` | `64/64` | `17.900 / 17.900` | `7.88%` | `0.69%` | `0.3505 → 0.3545` (`+0.0041`) | `1.104 → 1.043` |
| `1302 / plus` | `64/64` | `17.775 / 17.775` | `9.36%` | `0.70%` | `0.3739 → 0.3735` (`-0.0005`) | `0.990 → 0.934` |
| `1302 / minus` | `64/64` | `18.075 / 18.075` | `7.80%` | `0.68%` | `0.3796 → 0.3825` (`+0.0029`) | `1.153 → 1.094` |
| `1303 / zero` | `64/64` | `17.925 / 17.925` | `6.30%` | `0.66%` | `0.3502 → 0.3535` (`+0.0033`) | `1.095 → 1.049` |
| `1303 / plus` | `64/64` | `18.100 / 18.150` | `6.47%` | `0.61%` | `0.4057 → 0.4084` (`+0.0027`) | `1.129 → 1.083` |

* **Key mechanical diagnosis:**
  * All 32 division birth times per arm shifted by **`0.000000`**, max relative volume shift stayed `0.59%–0.70%`, and endpoint labels changed in **`0/512` cells**.
  * The `5.3%–9.4%` conductance change is primarily **passive cell rounding**: higher-tension `N-high` cells ($\gamma \approx 1.15$) round up and reduce their contact patches (`degN / degG` drops in **8/8 arms**; `N–N` conductance falls and `G–G` rises), while **heterotypic `N–G` contact fraction actually increases slightly in `7/8` arms** (`+0.0010` to `+0.0041`).
  * Thus, `cg = 0.25` without differential adhesion (`ca = 0`) over `~5` post-formation time units tests robustness of chemical identity to mild rounding—not active EPI/PrE spatial sorting or two-way mechanochemical morphogenesis.
  * Note also that [`assess`](../benchmarks/stage_response/fresh_division_tension_feedback.py#L121-L191) checks saved observations only; the full post-run comparison script (`fresh_division_tension_feedback_compare.py`) should be re-run once `h1303/minus` finishes to complete the `9/9` paired CPU chemistry audit.

### C. Small independent geometry sample and the unresolved empirical bottleneck
* Nearly 20 of today's studies reuse the same **`N = 3` mechanical trajectories (`1301–1303`)**, plus two legacy trajectories (`1202–1203`) with an earlier division wave. Generating `1304–1306` right now ([fresh_depletion_matched_schedule_protocol.md](../docs/fresh_depletion_matched_schedule_protocol.md)) is the right step toward broader sampling, though note `1304–1306` still share the same fixed `32 → 64` division-schedule seed (`1301064`) and feedback-off mechanics.
* At the project level ([plan.md](../docs/plan.md)), all of today's emergence and memory results belong to a **deterministic, noise-free, fast-`GATA6` ($\tau_G = \tau_F = 0.1$) circuit** whose zero-cue symmetry breaking is seeded deterministically by `10⁻⁵` numerical/mechanical between-birth volume differences from the 3-cell stage. That same fast-`GATA6` structure is what forces the rigid inverse curve $G \approx S / (1 + N^2)$ ($\rho = -1$ vs. experimental $-0.39$ to $-0.68$) and misses the Bessonnard MEK-inhibition stage-response benchmarks.

---

## 5. Prioritized recommendations

1. **Add unsigned separatrix proximity (`-|saddle_score|`) to the `1304–1306` evaluation report** alongside the locked signed `saddle_score` so protocol provenance is preserved while avoiding the `at_risk = False` sign-inversion artifact.
2. **Stop further single-cell ODE precision sweeps (`100011`) and frozen-geometry micro-ablations** on `1301–1303`; the 2D saddle dynamics of the current fixed-parameter circuit are already well understood.
3. **Move from passive-rounding checks to genuine mechanochemical coupling:** Once `h1303/minus` completes and `fresh-division-tension-feedback-v1` is closed at `9/9`, test either (a) combined cortical tension + differential adhesion (`ca > 0`) over a longer post-formation window to see whether active spatial sorting emerges, or (b) **live 3D mechanical cell ablation** (allowing surviving neighbors to close the cavity and remodel contacts) to test whether mechanical reorganization enables real proportion homeostasis.
4. **Reconnect emergence to the empirical mouse benchmarks:** Test whether incorporating biologically realistic transcriptional noise and/or slower `GATA6` / modified FGF4 dynamics preserves zygote-to-64-cell emergence, bistable inheritance, and depletion plasticity while resolving the $\rho = -1$ and late MEK-inhibition benchmark failures.
