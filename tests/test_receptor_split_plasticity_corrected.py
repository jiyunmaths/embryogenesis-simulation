import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import receptor_split_plasticity_corrected as C

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def constant_branch():
    ref, _, _ = B.reference_state()
    return ref, C.continue_branch('constant', ref)


def test_continuation_stops_at_the_fold_v1_stepped_over(constant_branch):
    # v1 (assessment, post hoc): the constant-law branch converges at 0.0054275 and jumps
    # to N ~ 0.257 at 0.005435. The corrected continuation must stop between those.
    ref, (pts, folds, cell, lig, sign) = constant_branch
    up = [f for f in folds if f['direction'] == 1]
    assert len(up) == 1 and 0.0054275 <= up[0]['last_source'] < 0.005435
    S = np.array([p['state'] for p in pts])
    assert np.max(np.abs(np.diff(S, axis=0))) <= C.DZ_MAX
    assert all(C.det_sign(cell, lig, np.array(p['state'])) == sign for p in pts)
    assert max(p['source'] for p in pts) == up[0]['last_source']
    assert min(p['state'][1] for p in pts if p['source'] > B.REFERENCE_SOURCE) > 0.5  # never on the low-N branch


def test_grid_is_anchored_and_downward_scan_reaches_zero(constant_branch):
    ref, (pts, folds, *_) = constant_branch
    src = np.array([p['source'] for p in pts])
    assert src[0] == 0.0 and not any(f['direction'] == -1 for f in folds)
    on_grid = [p['source'] for p in pts if not p.get('reference') and not p.get('substep')]
    assert np.allclose(np.array(on_grid)/B.DU, np.round(np.array(on_grid)/B.DU), atol=1e-6)


def test_edge_bisection_returns_a_number_when_tracking_fails(constant_branch):
    ref, (pts, folds, cell, lig, sign) = constant_branch
    last = max(pts, key=lambda p: p['source'])
    beyond = {**last, 'source': last['source']+B.DU, 'uniform_max_real': 1., 'differing_max_real': -1.}
    edge, flagged = C.refine_boundary(cell, lig, last, beyond, sign)
    assert isinstance(edge, float) and last['source'] <= edge <= beyond['source']
    assert flagged or not B.in_window(last)


def test_windows_never_have_missing_edges(constant_branch):
    ref, (pts, folds, cell, lig, sign) = constant_branch
    for w in C.windows(pts, folds, cell, lig, sign):
        assert isinstance(w['lower'], float) and isinstance(w['upper'], float) and w['lower'] <= w['upper']


def test_refuses_without_protocol(tmp_path):
    if C.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.receptor_split_plasticity_corrected',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
