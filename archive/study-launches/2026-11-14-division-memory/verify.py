"""Repeat the independent reader and reject an altered robust memory count.

The qualified study is read-only.  A private temporary directory links its
unchanged artifacts and holds the sole changed result.json, restored byte for
byte in finally before that temporary directory is removed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import time

from benchmarks.stage_response.division_memory_audit import audit


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):
            digest.update(block)
    return digest.hexdigest()


def inventory(root):
    return {str(path.relative_to(root)):sha(path)
            for path in root.rglob('*') if path.is_file()}


def verify(root):
    root=Path(root).resolve();started=time.perf_counter()
    saved=json.loads((root/'independent_audit.json').read_text())
    if not saved.get('qualified',False):
        raise ValueError('An independently qualified completed study is required')
    before=inventory(root)
    original_result=(root/'result.json').read_bytes()
    comparable=lambda value:{key:item for key,item in value.items() if key!='elapsed_seconds'}
    repeated=audit(root)
    identical=comparable(saved)==comparable(repeated)
    failures=[];specific=False;rejected_qualified=True;temporary_restored=False
    try:
        with tempfile.TemporaryDirectory(prefix='division-memory-false-count-') as directory:
            temporary=Path(directory)
            for path in root.iterdir():
                if path.name!='result.json':
                    (temporary/path.name).symlink_to(path,target_is_directory=path.is_dir())
            temporary_result=temporary/'result.json'
            temporary_result.write_bytes(original_result)
            try:
                changed=json.loads(original_result)
                changed['robust_rows'][0]['certified_memory_with_response_both_count']+=1
                temporary_result.write_text(json.dumps(changed,indent=2,allow_nan=False)+'\n')
                rejected=audit(temporary)
                rejected_qualified=rejected['qualified']
                failures=[item for item in rejected['checks'] if not item['passed']]
                specific=any(item['name']=='reported/robust_rows/0/certified_memory_with_response_both_count'
                             for item in failures)
            finally:
                temporary_result.write_bytes(original_result)
                temporary_restored=temporary_result.read_bytes()==original_result
    finally:
        # The original report is never overwritten, including on audit failure.
        after=inventory(root)
        original_unchanged=(before==after and (root/'result.json').read_bytes()==original_result)
    frozen=(json.loads((root/'preflight.json').read_text())['frozen_sources']
            ==json.loads((root/'sources.json').read_text()))
    passed=(saved['qualified'] and repeated['qualified'] and identical
            and not rejected_qualified and specific and temporary_restored
            and original_unchanged and frozen)
    return dict(passed=bool(passed),repeated_checks_identical=identical,
        repeat_qualified=bool(repeated['qualified']),
        false_count_rejected=not rejected_qualified,specific_false_count_detected=specific,
        false_count_failures=failures,temporary_report_restored_exactly=temporary_restored,
        original_artifacts_unchanged=original_unchanged,
        original_inventory_coverage_unchanged=set(before)==set(after),
        preflight_and_production_sources_identical=frozen,verified_artifacts=before,
        result_sha256=sha(root/'result.json'),independent_audit_sha256=sha(root/'independent_audit.json'),
        verifier_sha256=sha(__file__),elapsed_seconds=time.perf_counter()-started,new_integrations=0,
        scope='Read-only independent audit repeat and one temporary altered robust preparation count. Exact original bytes, complete artifact inventory, sources and acceptance limits remain unchanged.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=verify(args.root)
    with (Path(args.root)/'verification.json').open('x') as stream:
        stream.write(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({key:item for key,item in result.items() if key!='verified_artifacts'}))
    raise SystemExit(0 if result['passed'] else 1)
