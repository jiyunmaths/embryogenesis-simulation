from fractions import Fraction
import numpy as np

from benchmarks.curved_contact_force_pilot import initialize
from benchmarks.rim_strip_continuation import run_case


def test_short_run_records_real_clock_and_every_accepted_mesh(tmp_path):
    model=initialize(2.4)
    result=run_case(model.initial_vertices,model.cell_faces,model.interface_faces,
                    model.target_volumes,1/64,tmp_path/'path.npz')
    assert result['complete'] and all(result['gates'].values())
    assert Fraction(int(result['clock_numerator']),int(result['clock_denominator'])) == Fraction(1,8)
    assert len(result['records'])==len(result['accepted_audits'])==result['steps']
    with np.load(tmp_path/'path.npz',allow_pickle=False) as z:
        assert len(z['states'])==result['steps']+1
