"""The frozen reference model: its settings, and (slow) that a coarse run still gives the stored cell labels."""
import json
import os
from pathlib import Path

import pytest

from embryo import reference_model as rm

FIXTURE = Path(__file__).parent / 'fixtures/reference_model_1316.json'


def test_settings_are_the_registered_w15_variant():
    assert rm.SETTINGS == dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34,
                               cavity_ligand='compartment', cavity_ligand_decay=0., commit_strength=3., commit_threshold=1.,
                               commit_time=8., commit_spread=1.5)
    p = rm.params(1311)
    assert (p.dt, p.end, p.gradient_device, p.signal_treatment, p.commit_lock_nanog) == (.125, 34.5, '', (), 0.)
    from benchmarks import control_split, commitment_graded
    assert control_split.COMMON == rm.SETTINGS
    tau, spread, lock = commitment_graded.VARIANTS['w15']
    assert (tau, spread, lock) == (rm.SETTINGS['commit_time'], rm.SETTINGS['commit_spread'], 0.)


@pytest.mark.skipif(not os.environ.get('LIVE_CAVITY_SLOW'), reason='about three minutes on one core')
def test_coarse_run_reproduces_stored_labels():
    want = json.loads(FIXTURE.read_text())
    result = rm.model(1316, dt=.5, end=want['end']).run()
    got = rm.labels(result, [float(t) for t in want['labels']])
    assert {str(t): v for t, v in got.items()} == want['labels']
    assert abs(result['snapshots'][-1]['water'] - want['water']) < 1e-6 * max(1., want['water'])
