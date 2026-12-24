# Repairing the implicit 1314 hydraulic replay

The water/salt, pressure, wetting, pumping, donor and wall laws are unchanged from the predecessor's **continuous-native-wetness branch**. The original exact-positive native-force law remains unqualified. The repair concerns numerical coordinates, constraints, trial-state extensions and event handling.

## Why the original solve failed

The saved t=44.5 state is reconstructed from the first three predecessor intervals with zero initial-state discrepancies. The original solve fails at approximately t=44.5000000151.

A finite-difference Newton probe creates a tiny candidate film at an empty owner. The predecessor then scales **all** film banks by the most restrictive owner ratio; one zero ratio erases unrelated established films. The resulting film-charge Jacobian contains a spurious entry near 9.96e13. This is a discontinuity in a numerical trial-state extension, not a physical drainage event.

There are additional boundary difficulties. A closing film at zero has zero constrained velocity but a finite unconstrained closing rate immediately above zero. Bulk liquid reconstructed as owned water minus held film water loses precision at a dry owner. Zero-film/zero-port junction pressures may change at first wetting, so a generic event finder can return the initial time without identifying the correct edge. Moving an implicit method to these boundaries without handling them explicitly is insufficient.

## Amount coordinates and conservation

Write `U_i = (W_i, S_i)` for owned water/salt and `B_e = (w_e, s_e)` for film water/salt. Let `T` assign half of each film's amount to each owner. Free bulk coordinates are

```math
V = U - T B.
```

If `N` denotes native exchange and membrane sources, `F` film-mediated exchange, `E` external donor replacement, `C` film charging, `R` film closure (nonpositive), and `Q` supplier debit, the existing equations are

```math
\dot B = C + R,
\qquad
\dot U = N + F + E + T C - Q.
```

Integrate the algebraically equivalent free-bulk equation directly:

```math
\dot V = N + F + E - Q - T R.
```

Then reconstruct owned amounts as `U = V + T B`. This avoids cancellation of large inventory/derivative terms at dry owners. The rate-transformation fixture closes to about 5.6e-17. Internal exchange and film charging conserve owned amounts; all actual external water/salt sources remain explicit ODE ledgers. Export both owned and bulk arrays. Do not infer full-state convergence from the dominant cavity alone.

## Trial states and unilateral film constraints

A Newton trial may lie outside the feasible domain. Evaluate pressure/concentration from each local nonnegative bulk amount; do not rescale unrelated film banks. This extension agrees with the physical rate function in its feasible interior. Rejected trials never contribute source ledgers or mutate native blocking state.

A constrained dry film has both amounts fixed at zero until pressure allows opening. Use edge-specific opening events. A closing film reaching the existing ten-film-atol threshold releases its residual water/salt to its already-owned bulk; record that release explicitly. There is no positive conductance floor or prescribed minimum film height.

At a first-wetting boundary, use a short conservative startup before implicit integration. Compare one step with two half-steps and reduce duration until the scaled componentwise discrepancy is <=0.05. The startup advances physical time and debits actual suppliers. Correct film overshoot by returning liquid conservatively and correcting its release ledger. Count releases at the existing dry threshold. This is a tolerance-controlled boundary treatment, not water created at zero time. Its duration and residuals shrink with the registered tighter-tolerance branch.

## Clocks, events and accepted-state checks

Use elapsed time within each fixed-source interval. Mechanical source activation, route renewal and geometry changes retain their original physical times. Finite-difference increments scale with each state and its componentwise tolerance. Preserve internal bulk coordinates across within-interval restarts and validate actual accepted states directly, including stages whose physical timestamps round to the same float. Fixed observations are exported separately.

Restart from the exact accepted local endpoint, rather than evaluating dense output after converting its local time to the absolute clock and back. In v2 the latter round trip displaced the tighter restart by 3.74e-15 in the state and repeatedly retriggered a first-wetting event. This is large relative to the relevant dry-film event boundary despite being tiny in absolute amount. V3 retains the exact accepted state; the cold BDF and Radau restarts test the same saved tighter checkpoint. V2's three completed standard replays remain archived but are not substituted into the v3 comparison.

The registered accepted bulk-water error allowance is ten bulk atols. Native geometry reconstruction uses the nearest feasible owned water only within that allowance and records its maximum displacement. Raw amounts and conservation ledgers remain unchanged. This geometry-only extension is not a physical water source. Larger ownership errors fail the run.

Native slit lifts are integrated against the core trajectory with separate error control. This triangular solve is valid only while native slit liquid storage remains zero at every accepted/observed geometry check. A native water bridge stops the method; general implicit bridge-storage coupling is not qualified.

## Qualification and scope

V4 also preserves an exact dry-bulk invariant. With zero bulk water, no incident selected film and no mechanically open face, wetness and all bulk water/salt rates vanish identically. A positive roundoff seed can nevertheless grow rapidly (47.45 per time unit at the diagnosed initial compartment), so merely reducing generic ODE tolerances does not preserve the specified zero initial condition. Hold these exact invariant coordinates fixed within each mechanical-switch segment and use its tangent trial extension. Recompute at events and geometry/switch boundaries; any real positive amount, incident film or mechanical opening unlocks the coordinate. Do not introduce a wetness threshold or round positive amounts to zero. Fixtures test the original rate function under perturbations of other compartments and verify release by actual mechanical forcing. Export the constrained node lists for the full-array audit.

The invariant follows directly from the existing rates. At zero bulk water, wetness and outgoing free-water factors vanish. Without a mechanically opened face, membrane area and inward eligibility vanish too. Zero port wetness disconnects hydraulic reservoir exchange. There is no incident film to release its stored water, and zero reservoir pressure gives zero allocation debit. Thus both bulk rates are identically zero while these conditions hold. Mechanical switches are already explicit interval boundaries; film incidence and geometry are reconsidered on reconstruction. The implementation raises an error if the original evaluated rates on a locked coordinate are nonzero, rather than silently discarding real transport.

Preserving the specified exact-zero initial state does not establish robustness to physically supplied, positive water seeds. Those perturbations remain allowed and can grow. A water-conserving physical nucleation/seed model would be a separate constitutive and sensitivity test.

Repeat maximum steps 0.01, 0.005 and 0.0025, plus tenfold tighter tolerances at 0.005, from the same original t=43 checkpoint through t=48. Compare complete owned/bulk water and salt arrays, film amounts, native lifts and source ledgers at 0.005 observations. Retain the 1e-6 state gate, 0.01 percentage-point share gate, water/salt budget gate 1e-9 and film ledger gate 1e-10. Check the same enclosed cavity above 80% at accepted nodes, observations and geometry boundaries. Run Radau from the identical saved final-interval start as an independent method comparison, as well as at the formerly failing restart.

These are sampled numerical checks, not certification of every point of the dense solution. The experiment concerns maintenance of an inherited cavity on prescribed geometry, with unlimited donor supply and an inherited wall/pumping-area proxy. It does not demonstrate new coalescence from a zygote, an explicit lumen wall, excluded cell volume or biological shape qualification.
