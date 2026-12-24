# How does a contact's conductance change as its pocket grows? A resolved Stokes calculation

**Status: REGISTERED by a Claude session on 3 December 2026 at about 07:35 EST, at the user's request ("Register it"). Drafted 2 December, built 3 December (see the build record at the end). Not run; the run needs its own go-ahead.** Study name: `blastocyst-opening-contact-stokes-v1`. The hashes of this file and the runner are in `output/benchmarks/blastocyst-opening-contact-stokes-v1/registration.json`. This file was named `..._protocol_DRAFT.md` until registration and must not be edited after it.

This is suggestion 1 of the [two-day findings review](../reviews/2026-12-02-claude-two-day-findings-review.md).

## Why

Every network result depends on how well a pocket is connected to the junctions at the edge of its contact.

- The published network assumes a fixed port conductance, about a million times the value from the project's [rigid slit calculation](blastocyst_residual_channel_assessment.md).
- My [contact-opening study](blastocyst_contact_opening_shell_assessment.md) assumed a power law, conductance ∝ volume^m. It found a dominant pocket only at m = 3 and none at m = 2.11.
- Neither exponent comes from a calculation of an opening contact. The value 2.11 came from doubling the height of a rectangular duct whose height is half its width. For that duct the analytic exponent is 2.30, and it reflects the duct's side walls. It says nothing about how a pocket's growth changes its connection.

No calculation in the project gives the law itself. This study computes it for the simplest defensible geometry.

## The geometry

One circular contact of radius R_c between two cells, treated as rigid walls.

- **Pocket:** a symmetric lens at the centre of the contact, bounded by two spherical caps that meet the contact plane at contact angle θ. Its footprint radius is a, with a < R_c.
- **Film:** outside the footprint the two membranes are separated by a uniform film of thickness h_f, out to the rim at r = R_c.
- **Rim:** the edge of the contact, where the junction channels run. It is held at zero pressure.
- **Drive:** water enters through the lens walls at a uniform normal velocity, which represents pumping across the membranes. It leaves through the film to the rim.

The conductance is G = Q / (p̄ − 0), where Q is the total flux and p̄ is the volume-averaged pressure in the lens. Lengths are in units of R_c and conductance in units of R_c³/μ.

At fixed θ the lens is self-similar, so its volume is proportional to a³. Growth of the pocket is therefore a sweep of a/R_c.

**What lubrication theory predicts.** For a thin film, radial flow between parallel plates gives

G ≈ π h_f³ / (6 μ ln(R_c / a)).

- This rises only logarithmically as the pocket grows.
- The equivalent exponent on volume is m_eff = 1 / (3 ln(R_c/a)): 0.14 at a/R_c = 0.1, 0.48 at 0.5 and 1.16 at 0.75.
- It diverges as the footprint reaches the rim. At that point the pocket touches the junction and the film no longer limits it.

If the resolved calculation agrees, the opening law is a slow logarithmic rise followed by a threshold at a = R_c. It is then not a power law in volume, and it implies an opening volume proportional to R_c³, so small contacts open first.

## The solver

A new axisymmetric (r, z) Stokes solver, because the existing 3D voxel solver cannot resolve a thin film around a wide lens at affordable cost.

- Staggered-grid finite volumes on a uniform r–z mesh with no-slip walls. The two velocity blocks are factored directly and the pressure is found by conjugate gradients.
- The film walls are flat and lie on grid lines, so the film is represented exactly. The curved lens walls are stair-stepped.
- The existing solver `benchmarks/blastocyst_channel_stokes.py` is not edited or used.

**Verification gates, all against exact or asymptotic solutions:**

| Gate | Reference | Tolerance |
|---|---|---:|
| V1 | Poiseuille flow in a circular pipe | 1% |
| V2 | Plane radial flow between two discs with a ≤ r ≤ R_c prescribed (no lens), h_f/R_c = 1/32 | 2% |
| V3 | Discrete mass balance: inflow through the lens walls equals outflow at the rim | 10⁻¹⁰ relative |
| V4 | Residual of the full discrete system after the pressure iteration | 10⁻¹⁰ relative |

V1 and V2 use no lens and reveal nothing about the question.

## Conditions

**A. Footprint sweep (primary).**
- a/R_c ∈ {0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95}.
- Film thickness h_f/R_c ∈ {1/32, 1/16, 1/8}.
- Contact angle θ ∈ {30°, 60°, 90°}. The primary case is θ = 60°, h_f/R_c = 1/32.
- 90 geometries.

**B. Drive control.** At θ = 60° and all three films, replace the uniform wall inflow with inflow through a small disc at each lens apex (radius 0.2 a). 30 geometries. If the lens is close to uniform pressure, the result should not depend on where water enters.

**C. Rim control.** At the primary case, extend the domain beyond r = R_c into an open annular chamber of height 8 h_f, with the zero-pressure boundary moved to r = 1.5 R_c. 10 geometries. This tests whether the outlet condition at the rim matters.

**Resolution.** 640 cells per contact radius in the primary grid and 1,280 in the fine grid. That is 20 and 40 cells across the thinnest film, and every footprint radius falls on a grid line. Every geometry is solved on both.

**Qualification.** A geometry is qualified if the primary and fine conductances differ by less than 3%, and the fine solve has a mass imbalance and a system residual below 10⁻⁸. The fine value is reported. Unqualified geometries are reported and excluded from scoring. No rerun with changed settings.

**Size.** The largest fine grid has 1.19 million fluid cells (3.56 million unknowns). It solves in 101 s and uses 4 GB. Most geometries are far smaller. CPU only, `nice -n 19`, one thread per worker, 4 workers by default.

## Outcomes

For every geometry:
- G in units of R_c³/μ, and Ĝ = G μ / h_f³;
- the ratio of G to the lubrication value π h_f³ / (6 μ ln(R_c/a));
- the pressure non-uniformity inside the lens, (p_max − p_min) / p̄, taken over the cap region above the film;
- m_eff = (1/3) d ln G / d ln a, by centred differences along the sweep. The two end footprints (0.10 and 0.95) have no centred value.

For each (h_f, θ):
- the total gain G(0.90) / G(0.10);
- the exponent in film thickness, d ln G / d ln h_f, between adjacent films at a/R_c = 0.5.

## Forecasts

Frozen at registration. Each is scored on qualified geometries only, and is void if any geometry it needs is unqualified.

| | Forecast | p | Reasoning |
|---|---|---:|---|
| H1 | Primary case: G within 15% of the lubrication value for every a/R_c ≤ 0.70 | 0.75 | The film is long compared with its thickness there. The lens-edge wedge adds a small entry correction. |
| H2 | m_eff < 0.70 at a/R_c ≤ 0.50 in all nine (h_f, θ) cases | 0.85 | Lubrication gives at most 0.48. Entry effects should not triple the slope. |
| H3 | m_eff < 2.11 at a/R_c = 0.70 in all nine cases | 0.80 | Lubrication gives 0.93. |
| H4 | Total gain G(0.90)/G(0.10) between 5 and 40 in all nine cases | 0.75 | Lubrication gives 21.9. Thick films shorten the annulus to about one film thickness, where end effects grow. |
| H5 | Film exponent between 2.7 and 3.1 from 1/32 to 1/16 at a/R_c = 0.5, for all three angles | 0.85 | Parallel plates give 3. No side walls here. |
| H6 | Film exponent below 2.7 from 1/16 to 1/8 for at least one angle | 0.35 | A thick film may show entry losses. I think it mostly will not. |
| H7 | Lens pressure non-uniformity below 5% in the primary case for every a/R_c | 0.85 | The lens is far wider than the film. |
| H8 | Drive control: apex inflow changes G by less than 5% in all 30 geometries | 0.80 | Follows from H7. Thick films at small footprint are the risk. |
| H9 | Rim control: the open chamber changes G by less than 10% for a/R_c ≤ 0.80 | 0.75 | The film dominates the resistance until the footprint nears the rim. |

Scoring is by Brier score over the forecasts that are not void.

## What each outcome would mean

- **H1–H4 hold.** Pocket growth at a fixed film raises conductance by a factor of tens at most, against the factor of about 10⁵ the network needs. Growth alone cannot open a contact. The cavity then requires one of two things: the footprint reaching the rim, or the film itself thickening. The network's port law should become a slow rise with a threshold at a volume proportional to contact area^(3/2).
- **H2 or H3 fails.** The resolved slope is steeper than lubrication near the lens edge. A power law with a larger exponent would then be defensible, and its measured value would replace the assumed 2.11 and 3.
- **H5 holds.** The correct exponent in film thickness is 3. The value 2.11 belongs to the rectangular duct. This matters only if some mechanism thickens the film.
- **H9 fails.** The connection is limited by what lies beyond the rim, and the junction channel must be resolved together with the contact.

## Limits

- **The walls are rigid and the shape is prescribed.** Pressure and tension do not move the membranes. Whether a real film thickens or the rim peels under load is the mechanics question the residual-channel assessment already named, and this study does not answer it.
- **The film thickness is a free parameter.** The study gives how conductance scales with it, not its value in an embryo.
- **One contact, axisymmetric, pocket centred.** Real contacts are polygons and pockets may sit off-centre, which shortens the path to the nearest edge.
- **Mapping to the network.** The network's pocket volumes are not in geometric units, so the starting footprint a₀/R_c for a network pocket is not fixed by this study. Any network run that uses the resulting law would need its own protocol and would have to sweep a₀/R_c.

## Build record (3 December 2026, 00:07 EST)

- **Runner and solver:** `benchmarks/blastocyst_opening_contact_stokes.py`, self-contained. **Tests:** `tests/test_blastocyst_opening_contact_stokes.py`, 11 passing.
- **Verification before registration** (fixtures without a lens):
  - Pipe flow: error 1.56%, 0.39% and 0.098% at 8, 16 and 32 cells per radius, which is second-order convergence.
  - Radial disc flow at film 1/32: error 2.04% at 10 cells across the film and 0.52% at 20. The pressure profile agrees to 0.39% at 20.
  - Mass balance and system residual are below 10⁻¹² in both.
- **What I have seen.** The fixtures above, and the cost of two lens solves whose conductance was computed and not printed. The unit tests solve one coarse lens at film thickness 1/4, which is outside the registered set, and assert only conservation, linearity and geometry. I have seen no conductance of any lens.
- **Changes from the first draft**, all made before any lens outcome:
  - **Solver.** A direct factorization of the combined velocity–pressure system did not finish in 8 minutes on a quarter-size grid. The velocity blocks are now factored separately and the pressure solved by conjugate gradients, the approach the project's 3D solver uses. The largest geometry needs 28 iterations.
  - **V4** was an energy identity that is not exact for this discretization with wall inflow. It is replaced by the residual of the full discrete system.
  - **Resolution** is 20 and 40 cells across the thinnest film, up from 16 and 32, so that every footprint lies on a grid line.
  - **Qualification** additionally requires mass balance and residual below 10⁻⁸.
- **Details the draft left open:**
  - The lower half of the lens is solved, with a symmetry plane at mid-film. Flux is doubled for the whole lens.
  - The rim is a zero-pressure boundary exactly at r = R_c. The outlet faces own half a control volume, which keeps the system symmetric.
  - p̄ is the volume-weighted mean over the cap region. The lens walls are stair-stepped, and the prescribed inflow is weighted by the true wall normal so that flux per true wall area is uniform. The discrete inflow matches unit velocity times the analytic cap area to 3% on a coarse test grid.
  - The apex drive in control B uses the wall faces within 0.2 a of the axis.
  - The rim chamber in control C has half-height 4 h_f and ends at r = 1.5 R_c.
  - H2 is scored at footprints 0.20 to 0.50, and H2 and H3 need the neighbouring footprints qualified as well, because the exponent uses centred differences.
  - The run starts by repeating gates V1–V4 and stops if any fails. It refuses to start twice.
- **Pins at registration:** this protocol and the runner. The study uses no other project code or data.
