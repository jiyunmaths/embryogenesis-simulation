import importlib.util
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

PATH = Path(__file__).parents[1] / 'benchmarks/stage_response/observation_bridge.py'
spec = importlib.util.spec_from_file_location('observation_bridge', PATH)
b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b)


def sample_rows():
    return [dict(Experiment=e, Embryo_ID=e+str(j), Cell_ID=str(i),
                 **{'CH5.ebLogCor': n, 'CH4.ebLogCor': g, 'Identity.km': label})
            for e in ['A', 'B'] for j in range(2)
            for i, (n,g,label) in enumerate([(1,1,'DN'), (5,5,'DP'), (1,5,'PRE'), (5,1,'EPI')])]


def test_classifier_transfer_and_marker_bounds():
    rows = sample_rows()
    bridge = b.fit([r for r in rows if r['Experiment'] == 'A'])
    result = b.evaluate([r for r in rows if r['Experiment'] == 'B'], bridge)
    assert result['metrics']['balanced_accuracy'] == 1
    assert all(m['bounded'] and m['matches_raw_classes'] for m in result['mappings'])
    assert max(result['concentration_range_across_widths']['median_NG']) > 0


def test_nested_weighting_not_pooled_cell_counts():
    rows = sample_rows()
    duplicate_embryo_cells = [r.copy() for r in rows if r['Embryo_ID'] == 'A0'] * 9
    expanded = rows + duplicate_embryo_cells
    w = b.nested_weights(expanded)
    for e in ['A', 'B']:
        assert np.isclose(sum(v for v, r in zip(w, expanded) if r['Experiment'] == e), .5)
    assert b.fit(expanded)['thresholds'] == b.fit(rows)['thresholds']


def test_omitted_labels_cannot_change_fit_or_mapping():
    rows = sample_rows()
    train = [r for r in rows if r['Experiment'] == 'A']
    test = [r for r in rows if r['Experiment'] == 'B']
    bridge = b.fit(train)
    before = b.evaluate(test, bridge)
    changed = [dict(r, **{'Identity.km': 'EPI'}) for r in test]
    after = b.evaluate(changed, bridge)
    assert before['mappings'] == after['mappings']
    assert [r['predicted_EPI'] for r in before['cells']] == [r['predicted_EPI'] for r in after['cells']]


def test_complete_blockade_reaches_pure_epi_inside_invariant_box():
    # Independent retained full-ligand ODE: bounded readout has no old 0.778 ceiling.
    alpha, tg, tf = 10., .1, .1
    def rhs(t, y):
        n, g, f = y
        return [alpha-n, -g/tg, (n-f)/tf]
    sol = solve_ivp(rhs, (0, 20), [.01, 9.99, .01], method='Radau', rtol=1e-10, atol=1e-12)
    assert sol.success
    assert np.min(sol.y) >= -1e-10 and np.max(sol.y) <= alpha+1e-10
    assert b.model_class(sol.y[:2,-1][None, :])[0]
    assert not b.model_class(np.array([[0., 10.]]))[0]


def test_class_errors_are_separate_from_fraction_error():
    rows = sample_rows()
    _, y = b.arrays(rows)
    pred = np.roll(y, 1)
    m = b.metrics(rows, pred)
    assert all(r['error'] == 0 for r in m['litters'])
    assert m['balanced_accuracy'] < .8
