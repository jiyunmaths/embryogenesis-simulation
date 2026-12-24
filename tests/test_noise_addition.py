import json
from pathlib import Path
import numpy as np
from embryo import noise_addition as na

REPO = Path(__file__).resolve().parents[1]
CFG = json.loads((REPO/'docs/noise_addition_protocol.json').read_text())


def small():
    return dict(CFG, addition_time=1.0, duration=2.0, readout_times=[1.5, 2.0], readout_window=0.25, populations=3)


def test_donors_cycle_lowest_index_first():
    mask = np.array([[False, True, False, True], [False, False, False, False], [True, False, False, False]])
    idx, ok = na.donor_indices(mask, 5)
    assert idx[0].tolist() == [1, 3, 1, 3, 1] and idx[2].tolist() == [0]*5
    assert ok.tolist() == [True, False, True]


def test_branches_layout_copies_and_determinism():
    c = small()
    d = na.simulate(c)
    names = na.branches(c)
    assert [b[0] for b in names] == ['untouched', 'add_N_4', 'add_N_8', 'add_coactive_4', 'add_coactive_8']
    assert d['alive'].sum(-1)[0, :, 0].tolist() == [16, 20, 24, 20, 24]
    assert np.isfinite(d['final_state']).all()
    assert np.array_equal(d['final_state'], na.simulate(c)['final_state'])
    r = na.summarize(c, d, na.simulate(c, coarse=True))
    assert len(r['conditions']) == 3 and r['checks'][0]['passed']


def test_untouched_hosts_match_removal_runner():
    from embryo import noise_removal as nr
    c = small()
    rc = dict(json.loads((REPO/'docs/noise_removal_protocol.json').read_text()), omega_levels=c['omega_levels'], removal_time=1.0,
              duration=2.0, readout_times=[1.5, 2.0], readout_window=0.25, populations=3)
    a, b = na.simulate(c), nr.simulate(rc)
    assert np.allclose(a['final_state'][:, 0, :, :16], b['state'][-1][:, 0], rtol=0, atol=1e-12)
