# Ninth follow-up: zygote-to-tissue pilot (history 1307) and the tension-belt challenge

Claude session, 30 November 2026, about 17:55 EST, at the user's request ("review my new updates").

**New since `followup8.md` (08:16):**
- `zygote_to_tissue` (history 1307): protocol, code, a GPU workspace, a test, and outputs.
  - `v1` was stopped after first cleavage, before the feedback branches, and marked superseded.
  - `v2` reached `mechanics_complete` at 17:38, and `comparison.json` was written at 17:39.
  - **There is no assessment document yet.** The notebook only has the registration entry, so I review the raw comparison.
- `zygote_tension_belt`: protocol, code and test, registered at 17:50 and running (native arm). **I have not opened any outcome.** My forecasts for it are in section 2.

## 1. Zygote-to-tissue pilot

### Provenance

- **Current files match the registered hashes:** protocol 57ba4fd5…, code f0cc9cca…, scorer 5b071ff9…, workspace .py 60e09922… and .cu 7eecf648…, parent spatial-cue code 9e3c9ce0… and protocol 0f2b1a8e….
- **The restart is clean:**
  - `cue.json` is byte-identical between v1 and v2;
  - the registrations differ only in backend name, code, protocol and the added workspace hashes;
  - v1 stopped before any feedback branch existed, so nothing outcome-bearing was seen before the restart.
- **The scorer pins the edited shared integrator** (838ee31c…). Its two-step chemistry replay has no differences at either step in any branch (ledger budgets ≤3e-13). So 1307 is internally consistent with the current integrator; the ten earlier studies are still unchecked against it.

### The numbers reproduce

I recomputed the late-window shape statistics from the saved covariances, using the scorer's ratio, sqrt(λmax/λmin).

| Feedback arm | Ratio, t 24–27 | Excess over feedback-off | Max rotation | Shape criterion |
|---|---|---|---|---|
| zero cue | 1.0907–1.0942 | 0.0027–0.0037 | 0.43° | Fails (ratio, excess) |
| plus cue | 1.0916–1.0947 | 0.0033–0.0045 | 0.28° | Fails (ratio, excess) |
| minus cue | 1.0904–1.0941 | 0.0026–0.0034 | 0.51° | Fails (ratio, excess) |

Other results:
- **No fate change from feedback:** feedback-on endpoint labels equal the feedback-off labels in all three cue arms, with `changed_endpoint_profiles` empty.
- **Retention:** every resolved mother keeps its profile in both daughters (8/8 N-high, 11/11 G-high). 13 mothers were intermediate at the last wave.
- **Coexistence:** sustained in every arm; endpoints are 32/32, 30/34 and 34/30 (N/G).

**The registered developmental result is shape-negative.** At these gains, the material-law feedback adds about 0.003–0.005 to a tissue ratio of about 1.09. That is far below the 0.05 excess threshold.

### The tissue axis that exists is inherited from cleavage, not from chemistry

The feedback-off control has the same axis, so it is not an effect of identity:
- **The axis follows the first spindle.** The control's long axis stays within 0–5° of the first-cleavage axis from the 2-cell stage to t = 27.
- **The anisotropy decays steadily:**

  | Stage / time | Control ratio |
  |---|---|
  | 4-cell, t ≈ 8 | 1.41 |
  | 32-cell, t ≈ 17 | 1.25 |
  | t = 21 | 1.10 |
  | t = 27 | 1.087 |

  It is still falling by about 0.001 per time unit at the end.
- **What feedback adds:** the 0.003–0.005 excess is about 4–5% of the remaining anisotropy, ratio − 1.

The stability criteria (identifiable axis, rotation ≤15°, relative range ≤5%) therefore pass trivially, for a slowly relaxing geometric memory. **The excess-over-control criterion is what correctly rejects it.** The assessment should say the axis is a cleavage-geometry residue, so the passing stability checks are not read as partial success.

### Identity: the zero-cue development, not the cue, decides which founder is which

**Without any cue, each founder is already biased 3:1:**
- founder 0: 8 N-high, 24 G-high;
- founder 1: 24 N-high, 8 G-high.

That is the same roughly 75% lineage predictability the neighbour series found at zero cue (followup).

**The ±1.8e-6 inherited dose reverses only 4 of 64 cells.** All four (`011000`–`011011`) are in one granddaughter family of founder 0. Plus makes them G-high, minus makes them N-high. Founder 1 is identical in all three cues.

So:
- the plus cue reinforces the existing bias;
- the minus cue cannot overturn it;
- the cue acts as a near-separatrix perturbation of one family, as the proximity account predicts.

**This matters for the "one early fluctuation, then development" strategy.** In 1307 the decisive asymmetry is whatever the zero-cue development itself produces: cleavage geometry, grid discretisation of an oblique first plane, or both. The zygote fluctuation is not it.

Two things would settle which:
1. Report the zero-cue 2-cell asymmetry directly: daughter volumes, contact areas and marker amounts just after abscission. Convert it to an equivalent cue dose using the entry-cue ladder.
2. Check whether the zero-cue founder bias survives a grid shift or a reflected first plane. If it flips or vanishes, the current "spontaneous" bias is numerical, and the real fluctuation must exceed it, roughly 1e-5 or more by the earlier ladder, to be the cause.

### Contact demixing without relocation

Adhesion favouring similar cells, together with tension, does reduce unlike contacts. These are the scorer's numbers, which I checked against the JSON:
- **Within-founder unlike-contact share, relative to a random permutation:**
  - founder 0: 0.86 → 0.66 (zero cue), 0.76 → 0.56 (plus), 0.73 → 0.57 (minus);
  - founder 1: 0.57 → 0.49.
- **Cross-founder conductance fraction:** 0.189 → 0.150–0.161.

That is the opposite sign to the tension-only runs (followup7), where heterotypic share rose. It is the first contact-level sorting tendency in this line.

**Post hoc check of cell positions** (`zygote_sorting_check.py`, output in `.txt`; chosen after outcomes):
- **Nearest-neighbour distances shift slightly.** The mean nearest-unlike to nearest-like centroid distance rises by about 4%: 1.15 → 1.20, 1.17 → 1.23, 1.20 → 1.25.
- **Radial positions do not change.** The mean radial positions of N-high and G-high cells change by ≤0.002. N-high cells are slightly inner in both the control and feedback arms, so this is not an effect of feedback.
- **Reading:** cells mostly re-partition shared interfaces rather than move. The protocol's caution, that contact correlation is not physical sorting, is borne out.

### Half-embryo polar asymmetry (my followup8 suggestion), checked post hoc

The axis-ratio readout is symmetric under reflection, so it cannot see one half differing from the other. `zygote_halves_check.py` (output in `.txt`, chosen after outcomes) uses the t = 27 phase fields. Founder 0 (G-rich) and founder 1 (N-rich) occupy opposite halves along the first spindle axis, with centroids at about ±0.11.

| Branch | Skewness along spindle axis | Transverse RMS radius, founder 0 / founder 1 |
|---|---|---|
| Control (feedback off) | 0.027 | 0.1845 / 0.1849 |
| Feedback, zero cue | 0.010 | 0.1833 / 0.1844 |
| Feedback, plus cue | 0.005 | 0.1827 / 0.1845 |
| Feedback, minus cue | 0.010 | 0.1834 / 0.1844 |

**The half-to-half difference is under 1%.** The softer, G-rich half narrows by 0.6–1.0% and the N-rich half by about 0.3%. So even with founder-biased halves (75:25, not pure), the registered law produces no meaningful polar shape asymmetry.

A pure clonal map would roughly double the mean contrast between halves. That still projects to a 1–2% effect at most. **Taken with the tension-only runs, this bounds scalar, identity-driven tension and adhesion at these gains as an objective-3 mechanism:** about 1% tissue-level effects, whatever the arrangement. A shape break probably needs a directional ingredient, such as polarised or apical tension, differential growth, or a lumen, not a stiffness contrast.

## 2. Tension-belt challenge: provenance and forecasts

**Provenance:**
- The protocol (1856c76b…) and code (7540814b…) match the registration.
- The source checkpoint `zygote-to-tissue-v2/zero/latest.npz` matches its pinned hash (bf5b54f2…).
- Assignments were written at 17:50:41, before stepping. The two belts have equator−pole contrast 0.432, against native 0.053/−0.054 and shuffled 0.109/−0.162 on the same axes.

**Design comments:**
- **The belt is not a contractile ring.** Tension is a whole-cell scalar, so a belt here is a band of rounder, stiffer equatorial cells. It is not a circumferential actomyosin cable pulling the equator in. The test is still informative, but a negative result would not rule out real ring-like belts.
- **"Persistence" will measure relaxation time, not a new stable shape.** All arms return to the native map at 28.5, and the tissue's own relaxation is slow: the cleavage anisotropy took several time units to decay. So a qualifying forced effect will probably still exceed 0.1 pp at the final release samples just because it has not yet relaxed. Persistence would need something that holds the shape after release; this design cannot show that.
- **The bar is low but appropriate for a feasibility probe.** 0.1% is about the size of the feedback effects seen so far. Requiring both axes is a good control against axis-specific geometry.

**My forecasts, written at 17:53, before any belt outcome exists** (only `native/` was being written; I opened nothing in it):

| # | Forecast | Confidence |
|---|---|---|
| B1 | At t = 28.5, each belt's fractional axial length change along its own axis exceeds native, shuffled and uniform (signed effect positive), for both axes. | Moderate–high |
| B2 | The full forced criterion (≥0.1% extension from entry, ≥0.1 pp over each control, rising axial-to-transverse ratio, at all final five forced samples) holds for both axes. | Moderate (about 55%) |
| B3 | Each belt's axial excess over native shrinks from t = 28.5 to t = 30. It does not grow after release. | High |
| B4 | If B2 holds, the persistence comparison also passes at the final five release samples, because of slow relaxation, not a retained shape. | Moderate |
| B5 | No cell changes N-high, G-high or intermediate label between arms by t = 30. | High |
| B6 | Any belt-induced change in the whole-tissue principal ratio is below 0.05, so it would not reach the developmental shape scale. | High |

## Status of earlier comments

| Comment | Status |
|---|---|
| 1. Saddle-chasing threshold studies | No new studies. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Regulation | No new data. |
| Objective 3 (shape) | 1307 is shape-negative. Its only tissue axis is cleavage-geometry memory. Adhesion gives contact demixing (unlike contacts −15 to −25%) but no relocation and <1% half asymmetry. The belt test is running; forecasts B1–B6 registered. |
| Identity strategy | In 1307 the zero-cue development sets a 3:1 founder bias, and the 1.8e-6 cue flips one family (4 cells). Whether the zero-cue bias is physical or numerical is the next question. |
| Provenance | 1307 chemistry is audited with the current integrator (838ee31c…). The ten earlier studies are still unchecked against it. No zygote-to-tissue assessment document yet. |
