"""Repeat the saved-data audit and reject two actual falsified outcome fields."""
import json
from pathlib import Path
import sys
import tempfile
import time

REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO))
from benchmarks.stage_response.growing_identity_challenge import assert_frozen,sha,write
from benchmarks.stage_response.growing_identity_challenge_audit import audit

ARCHIVE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-identity-challenge-v1')
CHALLENGES={
    'formation':'reported/prefix_observations/shared-undivided/rows/0/capacity_opposing_count',
    'response':'reported/grouped_rows/0/recovered_count'}


def inventory(root):
    return {str(p.relative_to(root)):sha(p) for p in sorted(Path(root).rglob('*')) if p.is_file()}


def canonical(receipt):return {k:v for k,v in receipt.items() if k!='elapsed_seconds'}


def shadow(original,temporary):
    for child in original.iterdir():
        target=temporary/child.name
        if child.name=='result.json':target.write_bytes(child.read_bytes())
        else:target.symlink_to(child,target_is_directory=child.is_dir())


def verify(root=ROOT,archive=ARCHIVE):
    root,archive=Path(root),Path(archive);started=time.perf_counter()
    saved=json.loads((root/'independent_audit.json').read_text())
    if not saved['qualified']:raise ValueError('Qualified saved audit required')
    before=inventory(root);assert_frozen(root)
    preflight=json.loads((archive/'preflight.json').read_text());frozen=json.loads((root/'sources.json').read_text())
    if not preflight['passed'] or preflight['sources']!=frozen:raise ValueError('Preflight and production sources differ')
    repeated=audit(root)
    if not repeated['qualified'] or canonical(saved)!=canonical(repeated):raise ValueError('Audit repeat differs beyond elapsed time')
    challenges=[]
    for stage,expected in CHALLENGES.items():
        with tempfile.TemporaryDirectory(prefix='growing-identity-false-count-',dir='/tmp') as tmp:
            view=Path(tmp);shadow(root,view);path=view/'result.json';data=json.loads(path.read_text())
            if stage=='formation':data['prefix_observations']['shared-undivided']['rows'][0]['capacity_opposing_count']+=1
            else:data['grouped_rows'][0]['recovered_count']+=1
            path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');failed=audit(view)
            if failed['qualified'] or expected not in {r['name'] for r in failed['failed_checks']}:
                raise ValueError('Independent audit did not reject exact false count: '+expected)
            challenges.append(dict(stage=stage,rejected=True,specific_path=expected,exact_failures=failed['failed_checks']))
    if inventory(root)!=before:raise ValueError('Original inventory changed during read-only verification')
    assert_frozen(root)
    result=dict(version='growing-identity-challenge-verification-v1',passed=True,
        repeated_audit_identical_except_elapsed_seconds=True,repeat_qualified=True,
        false_count_challenges=challenges,original_artifacts_unchanged=True,original_inventory_coverage_unchanged=True,
        frozen_sources_unchanged=True,preflight_and_production_sources_identical=True,
        result_sha256=sha(root/'result.json'),independent_audit_sha256=sha(root/'independent_audit.json'),
        verified_artifacts=before,parent_manifest_counts=repeated['provenance']['parent_manifest_counts'],
        saved_check_count=saved['check_count'],elapsed_seconds=time.perf_counter()-started,new_integrations=0,new_root_searches=0,
        scope='Solve-free exact audit repeat and two private copied-result false-count challenges. Original sources, data and reports remain byte-identical.')
    write(archive/'verification.json',result);write(root/'verification.json',result)
    return result


if __name__=='__main__':
    result=verify();print(json.dumps({k:v for k,v in result.items() if k not in ('verified_artifacts','false_count_challenges')}))
