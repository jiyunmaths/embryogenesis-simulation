# Live cavity module (`embryo/live_cavity.py`)

Consolidated 6 Dec 2026 (Claude session, step 3 of "fix the pressure scale; converge the developmental path; consolidate the live model"). It replaces the chain of archived study layers that ran the 5 Dec persistent-compartment reference: history 1314, zygote to 64 cells and on to t = 48, dt 0.5. No code from `archive/study-reviews` is imported. The module still depends on:

- `benchmarks/blastocyst_dividing_zygote_cavitation.py` (power-cell geometry, cleavage plan, polarity, gene-network integration);
- `embryo/extracellular_amount.py` (the amount gene network).

## Structure

| Part | Replaces (archived layer) |
|---|---|
| `LiveCavityParams` | constants scattered over ~20 modules, the cap-angle `params` calls and the Motion constructors |
| `CapShape`, `Contacts`, `extract`, `envelope`, `descendant_remap`, `section_polygon` | `zygote-closed-loop/geometry.py`, `zygote-cavity-merger` |
| `Scenario`, `supply_load` | `demand-driven-cavitation`, `zygote-closed-loop` |
| `division_schedule`, `split`, `move_cells`, `signal_network`, `kinetics`, `marker_readout`, `LiveCavity.run` | `zygote-closed-loop/run.py` |
| `Slit`, `Section`, `start_and_direction` | `zygote-merger-neck` |
| `ContactNetwork` (neck lifts, slit storage, feasible-slit projection, film banks) | `all-pocket-necks/neck_network.py`, `volume-constrained-slits`, `moving-constrained-donor-supply`, `parallel-physical-drainage`, `sparse-film-drainage`, `unsupported-film-drainage` |
| `LiveCavity.hydraulics`, `rates`, `native_rates`, `film_exchange`, `ranked_routes`, `readout`, `move` | `early-pocket-necks`, `all-pocket-necks`, `moving-pocket-neck`, `parallel-physical-drainage`, `sparse/unsupported-film-drainage`, `donor-only-replenishment`, `fixed-contact-donor-supply` |
| `RetainingRemap`, `distribute` | `parallel-physical-drainage/retaining_remap.py` |
| `Registry`, `LiveCavity.persistent_remap` | `persistent-cavity-compartments` |
| `reduce_routes`, `liquid_network`, `film_geometry`, `charge`, `advance_gap`, `feed_pockets` | `pocket-drainage-reach`, `unsupported-film-drainage`, `live-contact-films`, `sparse-film-drainage`, `donor-only-replenishment` |

The ten-class Motion hierarchy, the `inspect.currentframe()` reads of `t`, `normals` and `offsets`, and the `patch.object` overrides of `hydraulic`, `move`, `pocket_readout`, `remap`, `rates`, `physical_exchange`, `local_pressure` and `EdgeNetwork.solve_group` are now explicit calls. The archived module globals `THETA`, `CAP_HEIGHT` and `CAP_COEFF` (switched from 45° to 35° at t = 18) are one shared `CapShape` object.

One developmental step (`LiveCavity.run`): divisions and contact extraction from 16 cells → polarity and seal → `hydraulics` (100 substeps of dt/100: reconstruct free water after film banks and slit storage, pressure driver, membrane/slit/film exchange, optional donor water, neck-lift relaxation) → `move` (pocket traction, envelope strain, power-cell relaxation) → contact re-extraction and `remap` → `readout` → gene-network interval.

## Units

| Quantity | Value | Parameter |
|---|---|---|
| Length | geometry normalized by the envelope radius R0; `length_um_per_unit(dry_volume)` = 40 µm per unit at 40 µm dry radius | `dry_radius_um` |
| Water unit | 0.01 × dry volume = 2.68 pL | `water_fraction`, `water_pl` |
| Time unit | 400 s | `time_unit_s` |
| Native pressure unit | 50 Pa (membrane flux, slit force, cell traction) | `pressure_unit_pa` |
| Wall tension | 0.5 mN/m = 500 Pa µm | `wall_tension_mN_m` |
| Laplace coefficient | 41.6 Pa per (water unit)^(-1/3) at 35° (0.832 native units) | `laplace_pa` |
| Osmotic coefficient | 50 Pa per unit concentration excess (archived) | `osmotic_pa` |

Film quantities (Laplace heads, wall loads and stiffness, film gaps) are in Pa and µm, as in the archived film layers.

## Osmotic coefficient

Wall water flux is `membrane_permeability × face share × ((osmotic_pa/pressure_unit_pa)(c − 1) − p)`, with c the luminal salt concentration relative to the bath and p in 50 Pa units. Archived: 50 Pa per unit excess (ratio exactly 1.0, so archived arithmetic is unchanged). `LiveCavityParams.calibrated()` sets `osmotic_pa = 0.70 MPa` (van 't Hoff, 37 °C, 250–290 mOsm; `reviews/2026-12-05-claude-pressure-scale-calibration.md`). Nothing else is retuned and no calibrated cavity run has been done. Per that note, these must be re-derived before calibrated studies (also in `RETUNE_WITH_CALIBRATED_OSMOSIS`):

1. salt pump and leak (`pump_rate`, `pump_gain`): steady luminal excess 0.1–0.3%;
2. water permeability (`membrane_permeability`): growth at kPa heads;
3. compliance term (`compliance`, ≈75 Pa per unit): needs a physical origin or should be dropped;
4. envelope term (`envelope_stiffness`, ≈1.5 kPa per unit): re-derive from TE/zona mechanics;
5. junction opening thresholds (neck resistance, film wall load, film entry);
6. inter-pocket osmotic differences then rival Laplace differences.

## Switches

| Switch | `archived()` | `physical()` | Meaning |
|---|---|---|---|
| `external_donor_supply` | on | off | unlimited external water: replaces each pocket's realized net film export (`donor_fraction`) and, with `donor_maintenance`, its native export, at source concentration |
| `persistent_compartments` | on | off | a wet pocket whose contact disappears stays as a fluid compartment with a stable `cavity-NNNN` name, advected with the envelope |
| `adaptive_film_routes` | on | off | charged films along up to eight ranked donor-to-leader routes, re-chosen every half time unit |
| `pressure_law` | `local` | `local` | `local`: archived driver `0.25 + 1.5v + γ(1+0.22ρ)((v+f)^(-1/3) − f^(-1/3)) + 30 max(W − 0.8, 0)` and film heads `Λ v^(-1/3)`; `continuous`: `P = (1+0.22ρ) Λ v/(v+v0)^(4/3)` in Pa with `v0 = A l² h_c / V_unit`, used as `P/50` for native fluxes and as `P` for film heads |

The `physical()` preset only turns the scaffolding off. Constitutive values stay archived until retuned. With `adaptive_film_routes` off there is no film network at all, so the donor supply has nothing to replace. The `continuous` option ports only the pressure law of `2026-12-05-continuous-hydraulic-wetness`, not its finite-port film network or fractional wetness. It is untested against that study.

## Reproduction evidence

`reviews/2026-12-06-claude-live-cavity-reproduction.py` runs `LiveCavity(LiveCavityParams.archived()).run()` and compares it, after a JSON round trip, with the archived qualified output `archive/study-reviews/2026-12-05-persistent-cavity-compartments/qualified/persistent/branches/0.5-1.json`. The comparison is exact equality of `snapshots`, `tail`, `final_bulk`, `liquid_end`, `externally_added` and `native_budget`, and since a second check also `families`, `all_families` (with the end-of-run `final_inner`/`final_match` family scoring) and `remap_error`. The same archived run, rerun on 6 Dec through the archived chain, also reproduced that file (the comparison baseline).

- Snapshot prefix to t = 20 (past the t = 18 activation of necks, films, donor water and persistence): exact (68 s).
- Full run to t = 48 (6 Dec, 266 s): **exact for all six keys** (3,401 tail rows, 97 snapshots, final pocket `cavity-0084` share 0.86403). These diagnostics are also identical: projections (39), projection events, persistent events, compartment count (1), identity and former maps, film-route choices, half-unit trace, charged/released/external/native-support water, neck failures (none), max crossing. `remap_events` and `remap_error` follow the archived convention: with persistence on, compartment events, and the maximum of the compartment remap budget error and the retaining-remap residual.
- Rerun after adding the family scoring and `remap_error` (6 Dec, 250 s): **exact for all nine keys** (the six plus `families`, `all_families`, `remap_error` = 2.6645352591003757e-15).

`tests/test_live_cavity.py` covers units, presets, the calibrated switch, both pressure laws and the absence of archive imports (fast). The prefix check runs with `LIVE_CAVITY_SLOW=1`, the full check with `LIVE_CAVITY_FULL=1`.

## Not ported

These are diagnostics only; none feeds back into the dynamics.

- Archived recorders for edge episodes, mergers, scores (`persistent_cavity`, `measurable_edges`, ...), the inventory trace, gap statistics and peak counts.
- The geometry hashes of `moving-constrained-donor-supply`.
- The run-level `cavity` flag of `zygote-closed-loop` (the family scoring `families`/`all_families` is ported).
- The `dry_scaffold` and frozen-signal arms of `zygote-closed-loop` (only the `full` arm is ported). Its other arm switches (`identity`, `pumping`, `slit`) were unused by the live run.
- The archived `volume_constraint` solved each slit group twice (once to decide whether to save a fixture). The port solves it once; the solver is pure, so results are identical. Fixture saving is off unless `fixture_dir` is set.
- The `fixed-contact-donor-supply` frozen-geometry anchor, which the moving layer bypassed.
