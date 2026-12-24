import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import progenitor_repair as R
from embryo.noise_formation import cell_terms

ROOT = Path(__file__).resolve().parents[1]


def test_endpoints_and_band_totals():
    c = Counter()
    for s in range(R.SPREADS):
        for pop in range(R.POPS_PER_SPREAD):
            x, F = R.endpoint(s, pop)
            assert 0.06 < F < 0.0663
            c.update(R.bands(x[:, 0], x[:, 1]).tolist())
    assert c['N'] == 441 and c['G'] == 271 and c['C'] == 440


def test_pool_matches_formation_drift():
    x, F = R.endpoint(2, 5)
    pool = R.X.Pool([R.make_cell() for _ in range(16)], R.ligand())
    y = np.r_[x.ravel(), F, 0., 0.]
    t = cell_terms(R.params(), *x.T, np.full(16, F))
    drift = np.c_[t[0]-t[1], t[2]-t[3], t[4]-t[5], t[6]].ravel()
    assert np.allclose(pool.rhs(0., y)[:64], drift, rtol=0, atol=1e-15)
    q = R.ligand()['vsf']*x[:, 1]**4/(R.ligand()['Kaf']**4+x[:, 1]**4)
    assert pool.rhs(0., y)[64] == pytest.approx(q.mean()-R.ligand()['kdf']*F, abs=1e-15)


def test_perturb_rules():
    x, F = R.endpoint(2, 5)
    cells = [R.make_cell() for _ in range(16)]
    b = R.bands(x[:, 0], x[:, 1])
    nc, Xn, keep, ob = R.perturb(cells, x, 'remove_N', 2)
    assert len(nc) == 14 and set(np.flatnonzero(b == 'N')[:2]).isdisjoint(keep)
    nc, Xn, keep, ob = R.perturb(cells, x, 'add_G', 4)
    if (b == 'G').any():
        assert len(nc) == 20 and np.allclose(Xn[-1], x[b == 'G'].mean(0))
    assert R.perturb(cells, x, 'remove_N', 17) is None
    nc, Xn, keep, ob = R.perturb(cells, x, 'sham', 0)
    assert len(nc) == 16 and np.array_equal(keep, np.arange(16))


def test_task_count_and_gains():
    ts = R.tasks()
    assert len(ts) == 72*11*2+2*3*2*11 and len(set(ts)) == len(ts)
    g = R.gains(1, 3)
    assert np.allclose(g, R.gains(1, 3)) and not np.allclose(g, 1) and abs(np.log(g).std()-.1) < .06


def test_short_run_and_fates(tmp_path, monkeypatch):
    monkeypatch.setattr(R, 'FOLLOW', 150.)
    monkeypatch.setattr(R, 'HET_RELAX', 20.)
    (tmp_path/'cases').mkdir()
    R.worker_init(str(tmp_path))
    sham = R.run_task(('R', 'identical', 2, 5, 'sham', 0, 'BDF'))
    row = R.run_task(('R', 'identical', 2, 5, 'remove_G', 2, 'BDF'))
    assert sham['op_bands'] == sham['end_bands'] and sham['budget_relative'] < 1e-9
    if not row.get('skipped'):
        f = R.fates(row, sham)
        assert sum(f[f'sham_{a}'] for a in 'NGCO') == 14
    het = R.run_task(('R', 'hetero', 0, 0, 'add_N', 2, 'BDF'))
    assert het['physical_slack'] < 1e-9 and len(het['end_bands']) == 18


def test_refuses_without_protocol(tmp_path):
    if R.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.progenitor_repair', '--output', str(tmp_path/'x')],
                       cwd=ROOT, capture_output=True, text=True, env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
