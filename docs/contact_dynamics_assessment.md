# Mechanical contact timing passes in the reduced dry-contact model

The [registered test](contact_dynamics.md) completes **21 mechanical paths and
three uncertainty controls in 1.28 seconds on four CPU workers**. All paths,
seven refinement groups, 62 focused tests and the independent amount-based
Radau audit pass.

This establishes mechanically generated contact timing and conservative passive
exchange **under the imposed dry, linear-compliance law**. It does not establish
that real cell membranes exclude medium when reference shapes approach, nor
that the production phase fields supply the required material topology.
No production mechanics or scientific chemistry is changed.

## What now comes from mechanics?

Inputs are stiffness, mobility, reference radii/volumes, initial approach,
permeability and applied force segments. The candidate receives no contact
labels, event times or reference areas. Signed approach evolves by
`x_dot = mu*(F-k*max(x,0))`; contact area is the imposed proxy
`A = pi*R_eff*max(x,0)`.

Contact onset, loss and recontact times are computed from the evolving state.
Events split the numerical steps, remove/recreate the exchange edge, preserve
accumulated area exposure and keep chemical amount continuous. Positive
contact is not deleted at a small-distance/area cutoff. Exactly located
transitions have zero area; uncertain intervals spanning zero remain unresolved.

| Registered protocol, each at three timesteps | Outcome |
| --- | --- |
| Compression followed by separating load | One onset and one loss; exchange occurs only during positive indentation |
| Two loading cycles | Two distinct contact episodes; no stale conductance or amount reset |
| Zero-force release | One onset, no finite detachment; positive indentation decays as required by the law |
| Initially separated, no force | No contact; exactly zero exposure/exchange |
| Insufficient compression | No contact; exactly zero exposure/exchange |
| Initially contacting, separating load | One loss; subsequent gap has exactly zero additional exposure |
| Zero-permeability matched cycle | Same mechanical events; concentrations remain exactly unchanged |
| Three declared uncertain intervals | All UNRESOLVED; exchange rejected even at P=0 |

Across the 21 paths there are 30 event markers and 18 positive-area episodes.
These are repeated numerical force protocols and timestep limits, not independent
developmental histories. A separately tested exact force-boundary graze can have
same-clock opposite markers, but has no positive-area episode or chemical flux.

## Accuracy and conservation

The length normalization is the larger of initial gap/indentation magnitude
and max applied force divided by stiffness. Time is normalized by tau=1/(mu*k).
Exposure error is divided by final positive analytic area exposure. Reporting
uses accepted states and 201 common clocks, evaluated by the within-step
numerical flow rather than linear interpolation or extra mechanical steps.

| Maximum error | All three timestep limits | Finest limit | Registered limit |
| --- | ---: | ---: | ---: |
| Normalized approach | 1.511e-6 | 5.640e-9 | 1e-5 |
| Normalized event time | 2.107e-6 | 8.042e-9 | 1e-5 |
| Relative accumulated area exposure | 4.924e-6 | 1.838e-8 | 1e-5 |
| Concentration, absolute | 2.094e-8 | 7.584e-11 | 1e-6 |
| Relative chemical amount | 1.489e-16 | 1.489e-16 | 1e-12 |
| Fixed-exposure matrix exponential agreement | 1.110e-16 | 1.110e-16 | 1e-12 |

All seven protocols show nonincreasing motion, event, exposure and concentration
errors under refinement with the declared roundoff slack. This is bounded
three-step agreement, not general stability of a tissue mechanics solver.
Constant-force energy decreases; force-change work is treated separately.
Every gap substep has exactly zero area-exposure increment. Concentrations
remain nonnegative, and the no-exchange controls remain exactly unchanged.

For the nominal cycle, analytic onset is 0.125 and loss is 0.6845140254 in
model time units. The load reverses at 0.55, so loss is a mechanical outcome,
not an immediate response to a prescribed contact flag. Integrated area is
0.0002497517202; passive contrast retains 89.34284% of its initial value at
the chosen permeability. This is tracer equilibration, not differentiation.

In zero-force release, approach remains approximately 2.17559e-10 at the final
clock, after sixteen relaxation times following release. Its persistence is
an analytic property of this law, not evidence for permanent biological
contact. At F=0 the proxy has no finite-area equilibrium: area tends to zero.
It therefore cannot stand in for adhesive or cortical compaction mechanics.

## Independent audit and interpretation

A separate implementation imports neither candidate nor harness functions.
It integrates approach, cumulative area and the two compartment **amounts**
with adaptive Radau, using seven independent force-program solutions to audit
their three timestep realizations. All 21 paths and all three uncertainty
controls pass the frozen gates. Independent ODE/reference discrepancies are
at most 1.51e-12 normalized approach, 1.25e-12 normalized event time and
2.25e-12 relative exposure. The audit checks all four source pins and binds
the exact protocol, review and auditor hashes; it takes 1.56 seconds.

The numerical result separates two issues. The event/transport code can
implement a stated mechanical rule without supplied timing or contact tags.
The rule itself still assumes dry apposition, a linear reaction and an
indentation-to-area relation. It neither predicts fluid-film drainage nor
establishes adhesion, molecular junction formation, true deformed-cell area,
closed-cell mechanics, division or tissue topology from phase fields.

## Decision

Close this numerical event panel. Do not expand its force/timestep sweep or
promote this proxy into developmental simulations. The next scientific gate is
the **physical contact/medium closure**: tie interfacial energy, surface/contact
tensions and adhesion or fluid-film behavior to a mechanically calibrated
doublet, then test a loading/unloading prediction excluded from calibration.
The known failure to sustain finite zero-load contact makes the present proxy
unsuitable for that role by itself.

Keep production phase-field topology unqualified until that physical law and
its state-to-interface mapping are established. Existing moving-material
timestep, stationarity and extra-phase failures remain open. No new embryo
history, identity result, cavity or shape-symmetry claim follows from this test.

## Evidence and reproduction

```bash
python benchmarks/contact_dynamics.py prepare \
  --config docs/contact_dynamics_config.json --output /path/to/new-run
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python benchmarks/contact_dynamics.py run --output /path/to/new-run --workers 4
python -m pytest -q tests/test_contact_dynamics.py
```

Records, exact source snapshots, independent audit, test log and explanatory
PNG/PDF figure:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mechanical-contact-events-v1/`.
No GPU job is launched. The figure explicitly separates the force input,
mechanical response, imposed area law and passive chemical response.
