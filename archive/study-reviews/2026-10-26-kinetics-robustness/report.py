"""Write scoped assessment from completed, separately reconstructed results."""
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/kinetics-robustness')
audit=json.loads((HERE/'review.json').read_text())
science=json.loads((HERE/'science-summary.json').read_text())
assert audit['passed']
rows=science['variants']
saturation=next(r for r in rows if r['rho']==0 and r['kappa']==.1)
approx_error={rho:max(r['relative_error'] for r in science['small_rho_fold_approximation'] if r['rho']==rho) for rho in [.0001,.001]}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

table='| Basal production rho | Saturation kappa | Two stable states at full coupling | Distinct crossed outcomes | Contexts with a detected fold | Fold coupling range |\n| --- | --- | --- | --- | --- | --- |\n'
for r in rows:
    interval='none detected' if not r['fold_range'] else '–'.join(f'{x:.6g}' for x in r['fold_range'])
    table+=f"| {r['rho']:g} | {r['kappa']:g} | {r['two_stable_full']}/72 | {r['distinct_crossed']}/72 | {r['folds']}/72 | {interval} |\n"

selected=science['selected_withdrawal_contexts']
threshold='| History | Fold at rho=0.0001 | Fold at rho=0.001 | Fold at rho=0.01 |\n| --- | --- | --- | --- |\n'
for h in [1101,1102,1103]:
    vals=[next(r for r in selected if r['history']==h and r['rho']==rho and r['kappa']==0)['folds'][0] for rho in [.0001,.001,.01]]
    threshold+=f'| {h} | '+ ' | '.join(f'{v:.7f}' for v in vals)+' |\n'

# Require the central interpretation to follow from each relevant recorded case.
for r in selected:
    if r['kappa']==0 and r['rho'] in [.001,.01]:
        assert all(t['outcome']=='single' for t in r['withdrawals'])
assert all(r['distinct_crossed']==72 for r in rows if r['kappa']==0 and r['rho']<=.01)
assert next(r for r in rows if r['rho']==.1 and r['kappa']==0)['converged_crossed']==72

text=f'''# Basal production changes the weak-coupling memory claim

The registered CPU screen passes its numerical checks. **Coexistence at maintained
supply survives small and moderate basal production, but retention at arbitrarily
weak supply does not.** Adding basal activator production makes the low branch
end at finite coupling. The zero-basal result is a property of that kinetic law,
not a general explanation of robust cellular memory.

This is a target-only assay with held neighbors on accepted fresh-origin
endpoints. It uses **three existing histories (1101–1103), zero new histories**.
There are 144 contexts including both source clocks, eight kinetic variants and
{audit['trajectories']:,} logical trajectories. These are nested interventions;
they are not thousands of independent biological replicates. Neighbors retain
their historical concentrations rather than re-equilibrating under new kinetics.

## What changed and what survived

The table reports the refined source clock only: 24 contexts per history,
72 total. The other source clock agrees. Each context combines mechanical branch,
background preparation and selected target. Full coupling means s=1.

{table}

At rho=0.1 without saturation, both historical starts reach the same sole stable
equilibrium in every context. This does not mean all contexts have identical
equilibria. At rho up to 0.01 without saturation, the two crossed starts still
reach distinct stable equilibria at full coupling despite the finite lower
coupling threshold.

Saturation is a separate sensitivity: with kappa=0.1 and rho=0, only
{saturation['distinct_crossed']}/72 contexts retain distinct crossed outcomes at
full coupling; {saturation['converged_crossed']}/72 converge. The scan also detects
upper-coupling root losses in {saturation['root_count_decreases']} contexts.
Thus saturation does more than regularize the weak-coupling limit. Where a
context has both lower and upper folds, the table counts that context once;
the machine-readable summary records the number and direction of fold points.

## Withdrawal separates attractor loss from rate effects

The preselected first target in each untouched polarity context is tested from
each available stable s=1 equilibrium. Ramps last 0, 1, 10, 100 or 1000 units;
the waiting control holds for 1000 units before abrupt withdrawal. All end at
s=0.01 and share a 960-unit post-withdrawal window.

{threshold}

For rho=0, the historical rate dependence is reproduced: in histories 1101/1102,
ramps of 10 units or longer retain the low state while abrupt/1-unit withdrawal
and the waiting control switch high; history 1103 retains low throughout. At
rho=0.0001, this classification is retained and the fold lies below s=0.01.
At rho=0.001 and 0.01, **all schedules and both starting branches approach the
single remaining equilibrium in all three selected histories**. Their folds
lie above the final coupling. Slower withdrawal cannot preserve an equilibrium
that has disappeared. The high-start controls are not evidence of low-state
retention; at rho=0.1 a low s=1 equilibrium is absent.

![Low branches and finite folds](../archive/study-reviews/2026-10-26-kinetics-robustness/kinetics-low-branch.png)

## A small calculation explains the change

At weak coupling, the low branch has small activator and inhibitor. With beta
fixed, eliminating inhibitor and retaining the leading terms gives

$$
0\\simeq\\rho+sp-a+\\frac{{\\beta a^2}}{{sq}}.
$$

The low and intermediate roots meet when this quadratic has zero discriminant:

$$
s_{{\\mathrm{{fold}}}}\\simeq
\\frac{{4\\beta\\rho}}{{q-4\\beta p}},\\qquad q>4\\beta p.
$$

Thus a positive basal source produces a finite lower coupling threshold in
these contexts; the threshold tends to zero with rho. This is a leading-order
approximation, not the fold solver used for the reported thresholds. Exact
folds solve the original equilibrium and zero-eigenvalue equations. Saturation
does not change this leading small-a argument, although it changes finite-a
equilibria. At complete isolation and no saturation, the unique positive state
is a=1+rho, b=(1+rho)^2; the zero boundary is excluded.

Across the 72 refined unsaturated contexts, this leading approximation differs
from the exact fold by at most {100*approx_error[.0001]:.3g}% at rho=0.0001 and
{100*approx_error[.001]:.3g}% at rho=0.001. No coefficient was fitted to the folds.

## Checks and limitations

- Fourteen focused software tests passed before registration. Production used
  DOP853 and Radau, each carrying its own endpoint through schedule boundaries.
  Maximum sampled log disagreement: {audit['max_production_solver_log_error']:.3g}
  against 1e-5.
- A separately implemented rational-equation bracketing calculation checked
  {audit['roots_checked']:,} positive roots; maximum log discrepancy
  {audit['max_root_log_error']:.3g}. Fold residual/zero-eigenvalue error is at most
  {audit['max_fold_residual']:.3g}. This is a numerical search, not exhaustive
  interval-certified exclusion of additional bifurcations.
- Independent BDF integration checked all withdrawal trajectories plus a
  metadata-selected subset of crossed trajectories ({audit['bdf_paths']} total).
  Maximum sampled log discrepancy: {audit['max_bdf_log_error']:.3g}. All saved
  endpoints were separately reclassified; unresolved endpoints: {audit['unresolved']}.
- Source-clock endpoints and classifications agree; maximum endpoint log error
  {audit['max_pair_endpoint_log_error']:.3g} against 0.001. The rho=kappa=0
  reference reproduces historical crossed endpoints and all withdrawal labels,
  with maximum endpoint log difference {audit['max_baseline_endpoint_log_error']:.3g}.
- Production took {science['production_seconds']/60:.2f} minutes on four CPU
  workers; the separate audit took {audit['seconds']/60:.2f} minutes. No GPU or
  new moving-mechanics simulation was required.

The held neighbors are externally maintained. This screen does not show whether
the complete 16-cell system retains its patterns with basal production, whether
modified kinetics still forms patterns during development, or whether cells
inherit identities. All changes are nondimensional sensitivity choices without
molecular calibration. Historical outcomes remain valid for their original
equations; extrapolation to arbitrary weak-coupling memory is withdrawn.

## Decision and next test

Proceed to **full-network continuation with re-equilibrated chemistry**, using
uniform, inherited-pattern and exchanged-pattern starting branches on the
frozen 16-cell graphs. Use the same parameterized kinetics. Establish where
stable branches and basins differ before adding more transfer/withdrawal assays.
Existing-data predictors, shape, division inheritance and scale remain the next
scientific objectives in the [revised plan](plan.md).

[Nakao & Mikhailov (2010)](https://doi.org/10.1038/nphys1651) provide the network
multistability/hysteresis context. [Ashwin et al. (2012)](https://doi.org/10.1098/rsta.2011.0306)
distinguish attractor loss from rate-dependent tipping without a bifurcation.
Our finite-fold cases are evidence of the former; the old rate dependence alone
is not a full characterization of a rate-induced tipping boundary.

Evidence: [registered protocol](kinetics_robustness.md),
[configuration](kinetics_robustness_config.json),
[separate audit](../archive/study-reviews/2026-10-26-kinetics-robustness/review.json),
[scientific summary](../archive/study-reviews/2026-10-26-kinetics-robustness/science-summary.json).
Raw outputs: `{ROOT}`.
'''
Path('docs/kinetics_robustness_assessment.md').write_text(text)
assessment=dict(scoped_numerical_acceptance=True,scope='Target-only kinetics sensitivity under historical held-neighbor supply; not full-network continuation',
                independent_histories=[1101,1102,1103],new_histories=0,kinetics_variants=8,
                finite_coupling_low_branch_loss_with_basal_production=True,
                arbitrary_weak_supply_memory_generalization_supported=False,
                full_network_robustness_established=False,live_gpu_equations_changed=False,
                root=str(ROOT),protocol_sha256=sha(ROOT/'protocol.json'),review_path=str(HERE/'review.json'),review_sha256=sha(HERE/'review.json'),
                trajectories=audit['trajectories'],variants=rows)
Path('docs/kinetics_robustness_assessment.json').write_text(json.dumps(assessment,indent=2)+'\n')
