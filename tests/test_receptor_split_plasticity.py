import subprocess
import sys
from pathlib import Path

import numpy as np

from benchmarks.stage_response import receptor_split_plasticity as R

ROOT = Path(__file__).resolve().parents[1]


def test_task_count_and_design():
    tasks = R.part_b_tasks()
    assert len(tasks) == 320 and len(set(tasks)) == 320
    assert sum(t[2] == 'sham' for t in tasks) == 32


def test_boxes():
    assert R.boxes([2.0, 0.01, 1.0], [0.05, 1.84, 1.0]).tolist() == [1, -1, 0]


def test_reference_is_exact_uniform_equilibrium_for_all_variants():
    ref, res, _ = R.reference_state()
    assert res < 1e-12
    model, _ = R.M.make_model(R.parameters(), 'shared', R.N)
    for v in R.VARIANTS:
        cell = R.make_cell(v, ref)
        assert np.max(np.abs(R.uniform_rhs(cell, model.ligand, ref, R.REFERENCE_SOURCE))) < 1e-12


def test_refuses_without_protocol(tmp_path):
    if R.PROTOCOL.exists():
        return
    p = subprocess.run([sys.executable, '-m', 'benchmarks.stage_response.receptor_split_plasticity',
                        '--output', str(tmp_path/'x')], cwd=ROOT, capture_output=True, text=True,
                       env={'PYTHONPATH': str(ROOT), 'PATH': '/usr/bin:/bin'})
    assert p.returncode != 0 and 'register' in (p.stdout+p.stderr) and not (tmp_path/'x').exists()
