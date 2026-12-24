import json
from unittest.mock import patch

from benchmarks.stage_response import identity_mode_ramp_refine as refinement


def test_refinement_forwards_tighter_solver_tolerances():
    with patch.object(refinement, 'base_solve', return_value='checked') as solve:
        assert refinement.refined_solve('f', 'j', [0.], 'BDF', t_end=4.) == 'checked'
    assert solve.call_args.kwargs == {'t_end': 4., 'rtol': 1e-10, 'atol': 1e-12}


def test_refinement_preserves_scientific_design_and_numeric_gates():
    original = json.loads(refinement.original.PROTOCOL.read_text())
    refined = json.loads(refinement.PROTOCOL.read_text())
    for key in ('contexts', 'cells', 'ring_edge_conductance', 'ramp', 'profiles',
                'forcing_arms', 'solvers', 'cases', 'numeric_gates', 'readout'):
        assert refined[key] == original[key]
