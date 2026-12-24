"""Dilution of the commitment memory at division: daughters start with a share of the mother's value."""
import numpy as np

from embryo import reference_model as rm


def run(**changes):
    m = rm.model(1316, dt=.5, end=6., commit_spread=0., **changes)
    m.run()
    return m


def test_default_is_whole_inheritance_and_dilution_lowers_daughters():
    whole, half, reset = run(), run(commit_dilution=.5), run(commit_dilution=1.)
    assert whole.p.commit_dilution == 0.
    last = lambda m: np.array(m.commit_trace[-1]['memory'])
    assert len(last(whole)) == len(last(half)) == len(last(reset)) >= 4
    assert np.all(last(half) < last(whole)) and np.all(last(reset) < last(half)) and np.all(last(reset) >= 0.)


def test_first_step_after_division_starts_from_the_kept_share():
    m = run(commit_dilution=.5)
    rows = m.commit_trace
    k = next(i for i in range(1, len(rows)) if len(rows[i]['memory']) > len(rows[i - 1]['memory']))
    mother, rate = max(rows[k - 1]['memory']), 1. - np.exp(-.5 / 8.)
    # a daughter's first value lies between the kept share and the kept share relaxed one step toward 1
    assert all(.5 * min(rows[k - 1]['memory']) - 1e-12 <= x <= .5 * mother + rate + 1e-12 for x in rows[k]['memory'])
