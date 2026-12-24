# Where is the noise-free threshold for losing an enclosed N-dominant cell?

Registered 13 November 2026 (Claude session), before any population sweep was
run. [Protocol and forecast](enclosure_fold_protocol.json).

## Why

A review scratch calculation found that one cell at constant ligand input
loses its N-dominant state between inputs 0.10315 and 0.103175, while the
noise-free enclosed host in the saved ring populations sits at 0.103117.
The noise-dependence reported for enclosure may therefore rest on a margin of
about 0.05%. This study asks whether that closeness is specific to edge
conductance 0.0825 on a ring, and what happens with more neighbours.

## Calculation

No noise. Kinetics, ligand law and activity bands are those of the noise
studies.

**One cell.** Bisect the constant input at which the N-dominant fixed point
disappears, starting from the N-dominant fixed point at input 0.09, to a
bracket of 1e-6. Do the same downward for the G-dominant state.

**Clusters.** Sixteen cells on circulant graphs of degree 2, 3, 4 and 6.
Cell 0 is the host. The host and k of its neighbours start N-dominant; every
other cell starts at the uniform steady state. k runs from 0 to the degree,
giving 19 conditions. Each is relaxed at twice the reference conductance and
the conductance is then lowered in 70 steps of 2.5% of the reference down to
a quarter of it, relaxing from the previous state each time.

Two solvers (BDF, Radau; relative tolerance 1e-10) run every condition. A
point is settled when the largest rate is below 1e-9.

## Readouts and decisions

At each conductance: the host's band and ligand input, the margin below the
one-cell threshold, and how many starting N-dominant cells remain.

- **Tuned:** on the ring with k=2, the host is lost at 0.9 of the reference
  conductance or above, and the margin exceeds 1% at 1.1 or below.
- **Held near threshold:** at least 10 consecutive sweep points with the host
  N-dominant and margin below 1%.
- Anything else is reported as intermediate.
- For each degree: the smallest k that loses the host at the reference
  per-edge conductance, and at the conductance nearest 2/degree (equal total
  conductance per cell).

Numerical gates: every point settled, exchange sums to zero, no negative
state, solvers agree on the threshold, on every event and on reference inputs.
A separate correspondence check compares ring inputs at the reference
conductance with the saved noise-free inputs (0.103117 enclosed, 0.0944 one
side). If it fails, the idealised background does not stand in for the saved
preparations, and that is reported.

## Limits

Deterministic, idealised and path-dependent (downward sweep from one
preparation). The higher-degree graphs have neighbours that are neighbours of
each other. Per-edge conductance and unit capacity are modelling choices.
The matrix stops after these 19 sweeps; nothing is added after outcomes.
