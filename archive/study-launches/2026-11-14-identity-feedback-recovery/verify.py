"""Read-only full audit repeat and two temporary falsified-count challenges."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time

REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO))
from benchmarks.stage_response.identity_feedback_recovery import assert_frozen,sha,write
from benchmarks.stage_response.identity_feedback_recovery_audit import audit

ARCHIVE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-feedback-recovery-v1')


def inventory(root):
    return {str(p.relative_to(root)):sha(p) for p in sorted(Path(root).rglob('*')) if p.is_file()}


def canonical(receipt):
    return {k:v for k,v in receipt.items() if k!='elapsed_seconds'}


def shadow(original,temporary):
    for child in original.iterdir():
        target=temporary/child.name
        if child.name in ('history_replay','recovery'):
            target.mkdir()
            for item in child.iterdir():
                if item.name=='result.json':
                    (target/item.name).write_bytes(item.read_bytes())
                else:(target/item.name).symlink_to(item,target_is_directory=item.is_dir())
        else:target.symlink_to(child,target_is_directory=child.is_dir())


def verify(root=ROOT):
    root=Path(root);started=time.perf_counter()
    saved=json.loads((root/'independent_audit.json').read_text())
    if not saved['qualified']:raise ValueError('Qualified saved audit required')
    before=inventory(root);assert_frozen(root)
    preflight=json.loads((ARCHIVE/'preflight.json').read_text())
    frozen=json.loads((root/'sources.json').read_text())
    if not preflight['passed'] or preflight['sources']!=frozen:
        raise ValueError('Preflight and production sources differ')
    repeated=audit(root)
    if not repeated['qualified'] or canonical(saved)!=canonical(repeated):
        raise ValueError('Read-only audit repeat differs beyond elapsed time')
    challenges=[]
    specs=[('history_replay','history_replay/reported/observations/cross_replay/rows/0/retained_opposing_count'),
           ('recovery','recovery/reported/robust_rows/0/both_source_solver_count')]
    for stage,expected in specs:
        with tempfile.TemporaryDirectory(prefix='identity-feedback-recovery-false-count-',dir='/tmp') as tmp:
            view=Path(tmp);shadow(root,view)
            path=view/stage/'result.json';data=json.loads(path.read_text())
            if stage=='history_replay':data['observations']['cross_replay']['rows'][0]['retained_opposing_count']+=1
            else:data['robust_rows'][0]['both_source_solver_count']+=1
            path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
            failed=audit(view)
            names={x['name'] for x in failed['failed_checks']}
            if failed['qualified'] or expected not in names:
                raise ValueError('Specific false count was not detected: '+expected)
            challenges.append(dict(stage=stage,rejected=True,specific_path=expected,
                exact_failures=failed['failed_checks']))
    after=inventory(root)
    if before!=after:raise ValueError('Original study inventory changed during verification')
    assert_frozen(root)
    result=dict(version='identity-feedback-recovery-verification-v1',passed=True,
        repeated_audit_identical_except_elapsed_seconds=True,repeat_qualified=True,
        false_count_challenges=challenges,original_artifacts_unchanged=True,
        original_inventory_coverage_unchanged=True,frozen_sources_unchanged=True,
        preflight_and_production_sources_identical=True,
        result_sha256=sha(root/'result.json'),independent_audit_sha256=sha(root/'independent_audit.json'),
        verified_artifacts=before,parent_manifest_counts=repeated['provenance']['parent_manifest_counts'],
        saved_check_count=saved['check_count'],elapsed_seconds=time.perf_counter()-started,
        new_integrations=0,new_root_searches=0,
        scope='Saved-state audit repeat plus two altered stagecounts in private symlink views. Original sources/data/reports remain unchanged. Both numerical contexts and their independent observed counts are audited; no new scientific trajectories.')
    write(ARCHIVE/'verification.json',result);write(root/'verification.json',result)
    return result


if __name__=='__main__':
    result=verify()
    print(json.dumps({k:v for k,v in result.items() if k not in ('verified_artifacts','false_count_challenges')}))
