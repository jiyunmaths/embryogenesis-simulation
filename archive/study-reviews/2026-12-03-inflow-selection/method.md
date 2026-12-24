# Reproducing the unequal-inflow comparison

The [registered protocol](../../../docs/blastocyst_inflow_selection_protocol.md) defines the five inflow rules, the nine forecasts and their scoring. The original draft remains in the repository. Seven archived 64-cell histories supply the independent geometries. Each geometry, pump assignment and initial state is identical across its two solver tolerances.

## Water accounting

For pocket $i$, the code advances its volume $V_i$ and a second variable $U_i$ that integrates the water supplied locally from the beginning of the run. In matrix form the equations are

$$
\dot{\mathbf V}=\mathbf q-sK\mathbf p,\qquad
\dot{\mathbf U}=\mathbf q .
$$

Here $q_i$ is the instantaneous local supply. It depends on the supplying cells, pocket wall area and the inflow rule. $K$ gives the fluxes through the sealed network under a vector of pocket pressures. It is constant because contacts and channel apertures are fixed. A common pressure produces no flux. Eliminating the channel pressures once gives the same operator as solving the channel pressures at every step. The water transferred to a pocket through its ports is $V_i(t)-V_i(0)-U_i(t)$. This quantity is signed. The sum across pockets must vanish. A positive net transfer does not identify the original source pocket.

## Execution

Run from the repository root in the project Python environment, with the archived input checkpoints mounted. The first two commands require a new, empty output directory so that they cannot overwrite a registered run.

```bash
D=archive/study-reviews/2026-12-03-inflow-selection
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$D/prepare.py" "$NEW_EMPTY_OUTPUT"
python "$D/panel.py" "$NEW_EMPTY_OUTPUT" --workers 7
python "$D/assess.py" "$NEW_EMPTY_OUTPUT"
python "$D/lsoda_check.py" "$NEW_EMPTY_OUTPUT"
python "$D/verify.py" "$NEW_EMPTY_OUTPUT"
python "$D/report.py" "$NEW_EMPTY_OUTPUT"
```

Preparation compares contact pairs, starting volumes and the conductance matrix with the previously frozen tissue study. The runner writes a registration with file and checkpoint hashes before calculating new outcomes. It then compares lead share and pocket identity at time 36 with the unit-conductance and 0.1-conductance reference in every history. Its BDF integrations use coarse relative/absolute tolerances of $10^{-6}/10^{-8}$ and fine tolerances of $10^{-8}/10^{-10}$. The solver evaluates the same equations at both tolerances. A separate full channel-pressure solve checks a preregistered heterogeneous condition. The supplemental `check_solver.py` checks the reduction and scoring on synthetic cases.

## Saved evidence

Each case JSON contains both clocks' readouts and the reasons for its qualification decision. The matching NPZ stores all pocket volumes and cumulative local supplies at times 36 and 90 for the fine clock. The seven geometry files identify the cells at each contact. The assessment reconstructs endpoint shares, coexistence, pump-versus-transfer measures and rank correlations from these arrays. A second implementation recomputes the nine forecast outcomes from the flat table. The archive stores endpoints and sampled summaries. Exact trajectories between saved endpoints can be regenerated from the pinned inputs.
