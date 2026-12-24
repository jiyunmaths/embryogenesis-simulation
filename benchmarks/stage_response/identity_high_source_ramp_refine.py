"""One post-failure full-panel numerical refinement of high-source study."""
import argparse
import multiprocessing as mp
import json
from pathlib import Path
from benchmarks.stage_response import identity_high_source_ramp as base

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT/'docs/identity_high_source_ramp_refinement_protocol.json'
DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
ORIGINAL = DATA/'identity-high-source-ramp-v1/result.json'
DIAGNOSTIC = DATA/'identity-high-source-budget-diagnostic-v1/result.json'
base_solve=base.solve_segments


def refined_solve(fun,jac,y0,method,t_end=400.,rtol=1e-11,atol=1e-13):
    return base_solve(fun,jac,y0,method,t_end=t_end,rtol=rtol,atol=atol)


def main(output,workers):
    prior=json.loads(ORIGINAL.read_text())
    diagnostic=json.loads(DIAGNOSTIC.read_text())
    if (prior.get('version') != 'identity-high-source-ramp-v1'
        or prior.get('case_count') != 48 or prior.get('mode_count') != 40
        or prior.get('decision',{}).get('failed_checks') != ['ligand_budget']
        or not all(diagnostic.get(k) is True for k in ('replay_matches','fine_residual_smaller','pins_unchanged'))):
        raise ValueError('original failure or diagnostic gate mismatch')
    # Workers must inherit the verified solver-tolerance wrapper.
    mp.set_start_method('fork', force=True)
    base.solve_segments=refined_solve
    base.PROTOCOL=PROTOCOL
    base.SOURCES=base.SOURCES+(Path(__file__).resolve(), ROOT/'tests/test_identity_high_source_refinement.py', PROTOCOL, ORIGINAL, DIAGNOSTIC)
    base.main(output,workers)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--workers',type=int,choices=(1,2),default=2)
    a=p.parse_args();main(a.output,a.workers)
