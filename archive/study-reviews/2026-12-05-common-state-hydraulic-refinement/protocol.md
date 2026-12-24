# Common-state hydraulic refinement of independent cavity persistence

Freeze history 1314's coarse developmental state at t=43, immediately before its dominant cell contact disappears at t=43.5. Regenerate that state and the subsequent moving geometry through t=48 with the pinned persistent-compartment runner. Require the regenerated reference to reproduce the archived coarse branch before interpreting a replay.

Save the initial fluid amounts, stress, native slit modes, film banks, adaptive route state, compartment registry and cumulative source ledgers. Record the ten subsequent half-unit geometry intervals, their outer envelopes, affine transformations, raw contact graphs and per-cell identity inputs. The replay will use those identical recorded inputs and geometry update times. Fluid amounts, stress, film banks, slit openings, pressures, donor-only supply and adaptive route choices remain evolving. Chemistry and mechanics do not respond anew to replayed fluid differences in this diagnostic.

Restart all branches from the same checkpoint at hydraulic dt = 0.005, 0.0025, 0.00125 and 0.000625. Keep the 256-interval native slit discretization fixed. Use the existing native water constraint, counted film water and salt, stronger donor-only replenishment and retained spatial compartments. The donor source has unlimited cumulative external inventory. Do not change the physical parameters or closure rule.

The primary gate is the same enclosed compartment holding at least 80% of total liquid, with films in the denominator, at every hydraulic observation and every geometry boundary from t=43 through t=48. Require zero wet exterior crossings, zero native slit rejections, compartment identity continuity, and water/salt/film ledger closure. Also report the final share, minimum clearance, number of wet compartments, conversion time and volume, and differences between successive timestep results. Passing this finite-time binary gate does not by itself prove asymptotic convergence.

The dt=0.005 replay must reproduce the regenerated reference including the post-contact-loss snapshots, final bulk state and fluid inventory. All replays must share exactly the same serialized starting state and raw geometry/input sequence. Compare different clocks at common observation times in addition to their own microstep minimum scores.

This is a conditional hydraulic diagnostic on one recorded developmental path. The existing inherited cap wall, pressure/pumping attachment and candidate neighbor corridor proxies remain. Outer-envelope containment does not resolve a deformable lumen wall or liquid/cell excluded volume. No physical merger or cross-history conclusion is implied.

## Bounded extension after the four registered clocks

The initial four-clock panel passed at 0.005 and 0.000625 but failed the 80% minimum at 0.0025 and 0.00125. Before opening further outcomes, add two successive halvings, 0.0003125 and 0.00015625, with the identical saved checkpoint and forcing. Retain the same scoring rule and report all six outcomes. This extension probes the observed non-monotonicity; it must not erase failed clocks or turn one positive finest result into a convergence claim. No additional parameter tuning is authorized by this extension.

The baseline restart comparison was corrected to normalize tuple-valued compartment names to JSON lists before equality testing. The corrected baseline exactly reproduces all 1000 reference microsteps, its final dominant compartment and its final liquid inventory. This is a serialization correction to the audit, with no solver or parameter change.
