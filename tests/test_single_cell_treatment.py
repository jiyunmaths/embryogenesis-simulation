"""Treatment restricted to named cells: other cells read the untreated signal."""
import numpy as np

from embryo import reference_model as rm


def run(**changes):
    m = rm.model(1316, dt=.5, end=7., **changes)
    r = m.run()
    return r['snapshots'][-1]


def test_one_cell_treated_others_not():
    plain = run()
    everyone = run(signal_treatment=((5., 7., 1., 3.),))
    one = run(signal_treatment=((5., 7., 1., 3.),), signal_treatment_cells=('000',))
    none = run(signal_treatment=((5., 7., 1., 3.),), signal_treatment_cells=('zzz',))
    g = lambda s: np.array(s['state'])[:, 1]
    hit = np.array([a.startswith('000') for a in one['addresses']])
    assert hit.sum() >= 1 and one['addresses'] == plain['addresses']
    np.testing.assert_allclose(g(none), g(plain), rtol=1e-9)
    assert np.all(g(one)[hit] > 1.5 * g(plain)[hit])                    # the treated lineage responds
    assert np.all(np.abs(g(one)[~hit] - g(plain)[~hit]) < .25 * np.abs(g(everyone)[~hit] - g(plain)[~hit]))
