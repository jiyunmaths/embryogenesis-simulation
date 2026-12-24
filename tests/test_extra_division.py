"""An extra division round after the 64-cell stage: schedule, and a full coarse run to 128 cells."""
import os

import numpy as np
import pytest

from embryo import live_cavity as lc, reference_model as rm


def test_default_schedule_is_unchanged_and_extra_round_divides_every_cell_once():
    plan0, base = lc.division_schedule(1316)
    plan1, more = lc.division_schedule(1316, 1)
    assert {t: more[t] for t in base} == base and plan0['tie_vectors'].keys() <= plan1['tie_vectors'].keys()
    extra = {t: v for t, v in more.items() if t not in base}
    cells = [a for _, (wave, group) in sorted(extra.items()) for a in group]
    assert all(wave == 6 for wave, _ in extra.values()) and len(cells) == len(set(cells)) == 64
    assert min(extra) > max(base) and abs(max(extra) - max(base) - 8.) < 1e-9
    born = {a + bit: t for t, (wave, group) in base.items() if wave == 5 for a in group for bit in '01'}
    cycle = [t - born[a] for t, (_, group) in extra.items() for a in group]
    assert 7. <= min(cycle) and max(cycle) <= 8.5
    assert all(abs(np.linalg.norm(plan1['tie_vectors'][a]) - 1.) < 1e-12 for a in cells)
    _, two = lc.division_schedule(1316, 2)
    assert sum(len(g) for _, (w, g) in two.items() if w == 7) == 128


@pytest.mark.skipif(not os.environ.get('LIVE_CAVITY_SLOW'), reason='slow')
def test_coarse_run_reaches_128_cells_and_keeps_the_64_cell_state():
    plain = rm.model(1316, dt=.5, end=16.5); a = plain.run()
    more = rm.model(1316, dt=.5, end=26., extra_division_rounds=1); b = more.run()
    at = lambda r, t: next(s for s in r['snapshots'] if abs(s['t'] - t) < 1e-9)
    assert at(a, 16.5)['labels'] == at(b, 16.5)['labels'] and at(a, 16.5)['addresses'] == at(b, 16.5)['addresses']
    end = b['snapshots'][-1]
    assert len(end['labels']) == 128 and len(set(end['addresses'])) == 128 and all(len(x) == 7 for x in end['addresses'])
    assert not b['lens_status'] and b['envelope_vol_error'] < 1e-9
