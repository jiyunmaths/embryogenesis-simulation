# Equal-amount stimulation of retained chemical states: frozen stage

Registered before execution. New simulation outputs go to `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/equal-amount-state-response`.

## Question and controls

Do low/high preparations respond differently when the same absolute activator amount is delivered? Use the accepted moving-response experiment's unperturbed t330 starts for histories 1101–1103, low/high preparations, refined source only. Those starts are the same inherited arrays used for both prior clocks; frozen ODE integration has no mechanics timestep. Volumes and transport remain frozen separately for each preparation. Thus amount is matched, but baseline chemistry, volume and network context are not forced to match.

For each history define the reference target amount m* = min(V_low a_low, V_high a_high). Apply signed pulses Q = ±0.05 m* and ±0.10 m* to the target activator only: a_target becomes a_target + Q/V_target. Inhibitor and all other cells are unchanged. Both preparations receive exactly the same signed Q. Negative pulses remove at most 10% of either initial target amount, preserving positivity. Controls receive zero dose. Five trajectories per preparation, six preparations = 30 trajectories, nested within three independent histories. These are external additions/removals, not redistribution.

## Measurements

Sample 0–24 every 0.15 model units. Primary window 0–6, secondary 0–24. Each pulse is compared with its own unperturbed continuation. Save raw concentration differences, raw log responses and target amount changes. The primary response waveform is V_target(c_pulsed-c_control)/|Q| for each species. Low/high separation is the time-weighted two-species RMS difference in these dose-normalized amount responses. Do not divide by the different fractional pulse sizes as the primary comparison, which would reintroduce preparation-dependent scaling. Raw log responses are secondary descriptive evidence.

Report normalized waveforms, peak absolute gains, integrated absolute response, endpoint deviations, neighbor responses, actual fractions and delivered amounts. Compare the 5% and 10% reference doses as a descriptive nonlinearity check; do not presume linear response or treat dose conditions as independent histories. A descriptively resolved response difference must exceed max(0.01, five times the sum of the two preparations' RMS intersolver waveform discrepancies), and both solver classifications must agree. This is a numerical resolution rule, not a statistical test or identity label.

## Numerical gates

Pin accepted source histories and response arrays against the prior saved-data review; verify chemistry, IDs, volumes and transport. Require positive finite states/volumes, conservative transport and unchanged target identity. Require amount matching within 1e-10 relative to |Q|, with other entries unchanged. Independently integrate every control/pulse with DOP853 and Radau (rtol=1e-12, atol=1e-14), requiring full-path log discrepancy <=1e-5 and dose-normalized waveform discrepancy <=1e-5. Controls must agree as well. Stop on failure; do not widen tolerances or replace failed evidence. A separate BDF saved-data audit precedes acceptance.

## Interpretation and next step

This is an inexpensive frozen-network scientific test, not GPU-backend qualification. It addresses unequal absolute dose in the earlier fractional assay; it does not isolate cell-intrinsic state from geometry/neighbors, establish autonomy or prove biological identity. The original GPU implementation remains the choice for later moving checks. Use the frozen results to select declared moving follow-ups, reporting any selection as outcome-informed rather than an unbiased replication. No moving jobs are automatically launched by this stage.
