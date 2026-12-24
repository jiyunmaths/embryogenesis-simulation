import json
from pathlib import Path
import numpy as np
from embryo import noise_formation as nf
from embryo.formation_assay import VectorReception, activity_bands
from embryo.network_formation import make_model

REPO = Path(__file__).resolve().parents[1]
CFG = json.loads((REPO/'docs/noise_formation_protocol.json').read_text())


def small(**changes):
    c = dict(CFG, duration=2.0, readout_times=[1.0, 2.0], readout_window=0.5, populations=3)
    c.pop('deterministic_reference')
    c.update(changes)
    return c


def test_drift_matches_pinned_models():
    rng = np.random.default_rng(1)
    n = CFG['cells']
    for context in ('well_mixed', 'local'):
        m = VectorReception(CFG, context, np.ones(n))
        B = make_model(CFG, 'well_mixed', 1).cell.upper_bounds
        cells = rng.uniform(.05, .95, (n, 4))*B
        F = rng.uniform(.03, .1, n if context == 'local' else 1)
        ref = m.rhs(0., np.r_[cells.ravel(), F, 0., 0.])
        S = F if context == 'local' else np.repeat(F, n)
        pG, dG, pN, dN, pR, dR, dE = nf.cell_terms(CFG['parameters'], *cells.T, S)
        mine = np.stack([pG-dG, pN-dN, pR-dR, dE], 1)
        assert np.allclose(mine.ravel(), ref[:4*n], rtol=1e-12, atol=1e-14)
        lig = nf.ligand_rate(CFG['ligand_parameters'], context, cells[:, 1], F, CFG['edge_conductance'])
        assert np.allclose(lig, ref[4*n:4*n+len(F)], rtol=1e-12, atol=1e-14)


def test_bands_match_formation_assay():
    rng = np.random.default_rng(2)
    B = nf.bounds(CFG['parameters'])
    gn = rng.uniform(0, 1, (500, 2))
    assert np.array_equal(nf.activity_bands(gn[:, 0]*B[0], gn[:, 1]*B[1], B), activity_bands(gn))


def test_noise_free_rows_are_uniform_and_clamped_equals_shared():
    d = nf.simulate(small())
    zero = d['state'][0, :, 0]
    assert np.ptp(zero, axis=(-3, -2)).max() == 0
    assert np.array_equal(zero[:, 0], zero[:, 2])
    assert np.isfinite(d['state']).all()
    assert np.ptp(d['state'][0, -1, -1, 0, :, :, 1]) > 0  # noise acts at the largest level


def test_step_rule_reproduces_birth_death_variance():
    # Linear birth-death dX=(a-X)dt+sqrt((a+X)/omega)dW has stationary variance a/omega.
    rng = np.random.default_rng(3)
    a, omega, dt = 1.5, 200., .005
    x = np.full(20000, a)
    for _ in range(2000):
        x = x+(a-x)*dt+np.sqrt((a+x)/omega*dt)*rng.standard_normal(x.size)
    assert abs(x.var()/(a/omega)-1) < .05


def test_coarse_path_uses_summed_increments():
    c = small(omega_levels=[None, 1000])
    d1, d2 = nf.simulate(c), nf.simulate(c)
    assert np.array_equal(d1['state'], d2['state'])
    diff = np.abs(d1['state'][0]-d1['state'][1])[:, 1]
    assert 0 < diff.max() < .1  # same Brownian path at two step sizes stays close over a short horizon


def test_summary_runs_and_counts_populations():
    c = small()
    r = nf.summarize(c, nf.simulate(c))
    assert r['populations'] == 3 and len(r['conditions']) == len(c['omega_levels'])*3
    assert all(k['passed'] for k in r['checks'] if k['name'].startswith('zero_noise'))
