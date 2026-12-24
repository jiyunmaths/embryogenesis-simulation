import inspect
import json
from benchmarks.stage_response import identity_high_source_ramp_refine as refined


def test_refined_wrapper_tolerances_match_registered_protocol():
    cfg=json.loads(refined.PROTOCOL.read_text())
    signature=inspect.signature(refined.refined_solve)
    assert signature.parameters['rtol'].default == cfg['relative_tolerance'] == 1e-11
    assert signature.parameters['atol'].default == cfg['absolute_tolerance'] == 1e-13
    assert cfg['ramp']['source_max_per_capacity'] == .008
    assert cfg['numeric_gates']['max_relative_ligand_budget_residual'] == 1e-9
