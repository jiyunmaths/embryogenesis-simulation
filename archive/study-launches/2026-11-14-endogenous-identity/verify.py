"""Repeat qualification and reject one false positive without changing the study.

The independent reader is called without its writing CLI.  A private temporary
view links the unchanged study and holds the only altered result.json.  No
trajectory, root search, source edit or original-result rewrite is performed.
"""
import argparse
import gc
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
FALSE_COUNT_PATH = 'reported/robust_rows/0/context_both_source_count'


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    with Path(path).open() as stream:
        return json.load(stream)


def digest_json(value):
    """Canonical streaming digest; do not construct a second huge JSON string."""
    digest = hashlib.sha256()
    encoder = json.JSONEncoder(sort_keys=True, separators=(',', ':'), allow_nan=False)
    for block in encoder.iterencode(value):
        digest.update(block.encode('utf-8'))
    return digest.hexdigest()


def comparable_audit(value):
    # The reader exposes one clock only.  Nothing scientific is excluded.
    return {key: item for key, item in value.items() if key != 'elapsed_seconds'}


def inventory(root):
    root = Path(root)
    return {str(path.relative_to(root)): sha(path)
            for path in sorted(root.rglob('*')) if path.is_file()}


def source_inventory(root, repo, preflight):
    pins = read(root / 'sources.json')
    frozen = read(preflight)['sources']
    files = {name: dict(expected=pin, current=sha(repo / name),
                        saved=sha(root / 'source' / name))
             for name, pin in sorted(pins.items())}
    return dict(preflight_sha256=sha(preflight), preflight_matches_production=frozen == pins,
                files=files, passed=bool(frozen == pins and all(
                    value['expected'] == value['current'] == value['saved']
                    for value in files.values())))


def reference_inventory(registration):
    """Stream registered parent files, including each full pinned manifest."""
    result = {}
    for name, spec in [('fresh_identity', registration['source'])]:
        root = Path(spec['root'])
        expected = dict(spec['hashes'])
        if 'manifest.json' in expected:
            manifest = read(root / 'manifest.json')
            for relative, value in manifest['files'].items():
                pin = value['sha256'] if isinstance(value, dict) else value
                if relative in expected and expected[relative] != pin:
                    raise ValueError('Conflicting reference pin: ' + name + '/' + relative)
                expected[relative] = pin
        files = {relative: dict(expected=pin, actual=sha(root / relative))
                 for relative, pin in sorted(expected.items())}
        result[name] = dict(root=str(root), files=files, count=len(files),
                            passed=all(value['expected'] == value['actual']
                                       for value in files.values()))
    return result


def audit_summary(report):
    return dict(qualified=bool(report['qualified']),
                checks=len(report['checks']), numerical_checks=len(report['numerical_checks']),
                maxima=report['maxima'], parent_manifest_files=report['parent_manifest_files'])


def verify(root, *, audit_fn=None, repo=REPO, preflight=ARCHIVE / 'preflight.json'):
    """Return a receipt; write neither original artifacts nor qualification files.

    The injectable reader and paths permit manufactured helper tests.  Production
    always uses the independently implemented endogenous_identity_audit.audit reader.
    """
    started = time.perf_counter()
    root, repo, preflight = Path(root).resolve(), Path(repo).resolve(), Path(preflight).resolve()
    if audit_fn is None:
        sys.path.insert(0, str(repo))
        from benchmarks.stage_response.endogenous_identity_audit import audit
        audit_fn = audit
    result = read(root / 'result.json')
    if not (result.get('complete', False) and result.get('numerical_pass', False)):
        raise ValueError('A numerically passing completed producer is required')
    saved = read(root / 'independent_audit.json')
    if not saved.get('qualified', False):
        raise ValueError('An independently qualified completed study is required')
    saved_digest = digest_json(comparable_audit(saved))
    saved_summary = audit_summary(saved)
    del saved
    gc.collect()
    original_result = (root / 'result.json').read_bytes()
    del result
    registration = read(root / 'registration.json')
    sources_before = source_inventory(root, repo, preflight)
    references_before = reference_inventory(registration)
    if not sources_before['passed'] or not all(v['passed'] for v in references_before.values()):
        raise ValueError('Frozen source or registered parent hashes do not match')
    if len(sources_before['files']) != 19 or references_before['fresh_identity']['count'] != 662:
        raise ValueError('All 19 scientific sources and 662 immutable parent files are required')
    if saved_summary['parent_manifest_files'] != 661:
        raise ValueError('The qualified reader must preserve the full 661-file parent manifest')
    before = inventory(root)
    repeated = audit_fn(root)
    repeated_digest = digest_json(comparable_audit(repeated))
    repeated_summary = audit_summary(repeated)
    identical = saved_digest == repeated_digest
    del repeated
    gc.collect()
    failures, specific = [], False
    rejected_qualified, temporary_restored = True, False
    try:
        with tempfile.TemporaryDirectory(prefix='endogenous-identity-false-count-') as directory:
            temporary = Path(directory)
            for path in root.iterdir():
                if path.name != 'result.json':
                    (temporary / path.name).symlink_to(path, target_is_directory=path.is_dir())
            temporary_result = temporary / 'result.json'
            temporary_result.write_bytes(original_result)
            try:
                changed = json.loads(original_result)
                old_count = changed['robust_rows'][0]['context_both_source_count']
                if isinstance(old_count, bool) or not isinstance(old_count, int):
                    raise TypeError('The registered robust count must be an integer')
                changed['robust_rows'][0]['context_both_source_count'] = old_count + 1
                temporary_result.write_text(json.dumps(changed, indent=2, allow_nan=False) + '\n')
                del changed
                rejected = audit_fn(temporary)
                rejected_qualified = bool(rejected['qualified'])
                failures = [item for item in rejected['checks'] if not item['passed']]
                specific = any(item['name'] == FALSE_COUNT_PATH for item in failures)
                del rejected
                gc.collect()
            finally:
                temporary_result.write_bytes(original_result)
                temporary_restored = temporary_result.read_bytes() == original_result
    finally:
        # The producer result has never been opened in a writing mode.
        after = inventory(root)
        sources_after = source_inventory(root, repo, preflight)
        references_after = reference_inventory(registration)
    original_unchanged = before == after and (root / 'result.json').read_bytes() == original_result
    sources_unchanged = sources_before == sources_after
    references_unchanged = references_before == references_after
    passed = bool(saved_summary['qualified'] and repeated_summary['qualified'] and identical
                  and not rejected_qualified and specific and temporary_restored
                  and original_unchanged and sources_unchanged and references_unchanged
                  and sources_after['passed']
                  and all(value['passed'] for value in references_after.values()))
    return dict(version='endogenous-identity-verification-v1', passed=passed,
        repeated_checks_identical=identical, repeated_audit_identical_except_elapsed_seconds=identical,
        repeat_qualified=repeated_summary['qualified'],
        saved_audit_digest_without_elapsed_seconds=saved_digest,
        repeated_audit_digest_without_elapsed_seconds=repeated_digest,
        saved_audit=saved_summary, repeated_audit=repeated_summary,
        false_count_rejected=not rejected_qualified, specific_false_count_detected=specific,
        specific_false_count_path=FALSE_COUNT_PATH, false_count_failures=failures,
        temporary_report_restored_exactly=temporary_restored,
        original_artifacts_unchanged=original_unchanged,
        original_inventory_coverage_unchanged=set(before) == set(after),
        frozen_sources_unchanged=sources_unchanged,
        reference_inventories_unchanged=references_unchanged,
        preflight_and_production_sources_identical=sources_after['preflight_matches_production'],
        verified_artifacts=before, verified_sources=sources_before,
        verified_references=references_before,
        result_sha256=sha(root / 'result.json'),
        independent_audit_sha256=sha(root / 'independent_audit.json'),
        verifier_sha256=sha(__file__), elapsed_seconds=time.perf_counter() - started,
        new_integrations=0, new_root_searches=0,
        scope='Read-only qualification repeat and one temporary false robust preparation count. '
              'Only audit elapsed time is excluded from repeat equality. Original study artifacts, '
              'frozen scientific sources and all registered parent-manifest files remain unchanged.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args = parser.parse_args()
    destinations = [Path(args.root) / 'verification.json', ARCHIVE / 'verification.json']
    if any(path.exists() for path in destinations):
        raise FileExistsError('Verification receipts are exclusive; an output already exists')
    receipt = verify(args.root)
    if not receipt['passed']:
        print(json.dumps({k: v for k, v in receipt.items()
                          if k not in ['verified_artifacts', 'verified_sources', 'verified_references']}))
        return 1
    text = json.dumps(receipt, indent=2, allow_nan=False) + '\n'
    # Both destinations are created only after every read-only gate passes.
    # Exclusive creation prevents overwriting a prior qualification receipt.
    for path in destinations:
        with path.open('x') as stream:
            stream.write(text)
    print(json.dumps({k: v for k, v in receipt.items()
                      if k not in ['verified_artifacts', 'verified_sources', 'verified_references']}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
