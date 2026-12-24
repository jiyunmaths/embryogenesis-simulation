"""Small meshes only. Run isolated from other archived modules named shared/study."""
import json
import os
from pathlib import Path
import subprocess
import sys

def test_unloading_mesh_contact_and_flow(tmp_path):
    folder = Path(__file__).resolve().parents[1] / 'archive/study-reviews/2026-12-03-local-contact'
    subprocess.run([sys.executable, str(folder / 'checks.py'), str(tmp_path)], check=True,
                   env={**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'})
    values = json.loads((tmp_path / 'checks.json').read_text())
    assert values['plug']['components'] == 2
    assert abs(values['plug']['conductance']) < 1e-10
    assert 0 < values['bypass']['conductance'] < values['open']['conductance']
