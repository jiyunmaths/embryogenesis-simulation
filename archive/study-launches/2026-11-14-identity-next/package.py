"""Seal the reviewed identity battery without changing any scientific result.

Run only after production, independent audit, read-only verification and exact
document/figure review. Existing study files, the failed first launch, all four
sealed parent inventories and all41 frozen scientific files remain unchanged.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
from urllib.parse import unquote


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-next-v1-relaunch1')
DOCS = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md',
        'docs/lab_notebook.md', 'docs/identity_next_assessment.md',
        'docs/identity_next_external_gates.md']
FIGURES = {'identity-next-outcomes.png', 'identity-next-outcomes.svg'}
REVIEWER = '/root/identity_next_design_audit'
VISUAL_REVIEWERS = {'/root', '/root/identity_scope_gates'}
METHOD = 'docs/identity_next.md'
PROTOCOL = 'docs/identity_next_protocol.json'
PRECHECK = 'docs/identity_next_precheck.json'
EVIDENCE = {'registration.json': 'registration_sha256', 'result.json': 'result_sha256',
            'independent_audit.json': 'independent_audit_sha256',
            'verification.json': 'verification_sha256'}


def require(condition, message):
    if not condition: raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def relative(name):
    path = Path(name)
    require(isinstance(name, str) and bool(name) and not path.is_absolute() and '..' not in path.parts,
            'Safe archive-relative filename required: '+str(name))
    return path


def inventory(root, excluded=()):
    root = Path(root); excluded = set(excluded)
    return {str(path.relative_to(root)): sha(path) for path in sorted(root.rglob('*'))
            if path.is_file() and str(path.relative_to(root)) not in excluded}


def verify_files(base, files, label):
    require(isinstance(files, dict), label+' must contain file hashes')
    for name, expected in files.items():
        path = Path(base)/relative(name)
        require(isinstance(expected, str) and re.fullmatch('[a-f0-9]{64}', expected)
                and path.is_file() and sha(path) == expected, label+' changed: '+str(name))


def copy_exact(source, destination):
    source, destination = Path(source), Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        require(sha(source) == sha(destination), 'Refuse conflicting existing copy: '+str(destination))
    else:
        shutil.copy2(source, destination)
    require(sha(source) == sha(destination), 'Copy hash mismatch: '+str(destination))


def text_exact(path, text):
    path = Path(path)
    if path.exists():
        require(path.read_text() == text, 'Refuse conflicting existing text: '+str(path))
    else:
        with path.open('x') as stream: stream.write(text)


def write_new(path, value):
    with Path(path).open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False); stream.write('\n')


def markdown_links(text):
    return re.findall(r'!?\[[^\]]*\]\(([^)]+)\)', text)


def missing_links(path, text=None, prospective=()):
    path = Path(path); planned = {Path(item).resolve() for item in prospective}
    absent = []
    for raw in markdown_links(path.read_text() if text is None else text):
        if raw.startswith(('https:', 'http:', 'mailto:', '#')): continue
        target = unquote(raw.split('#', 1)[0].strip('<>'))
        if target and not (path.parent/target).exists() and (path.parent/target).resolve() not in planned:
            absent.append(raw)
    return absent


def portable(text, archive=ARCHIVE):
    """Change known link targets only; source documents remain exact snapshots."""
    archive_prefix = '../archive/study-launches/'+Path(archive).name+'/'
    mappings = {
        Path(METHOD).name: 'method.md', Path(PROTOCOL).name: 'registration.json',
        Path(PRECHECK).name: 'precheck.json',
        'identity_next_external_gates.md': 'documents/docs/identity_next_external_gates.md',
        'identity_next_forecast_precheck.json': 'source/docs/identity_next_forecast_precheck.json',
        'identity_next_design_review.md': 'source/docs/identity_next_design_review.md',
        'independent_growing_identity_assessment.md': '../independent-growing-identity-v1/assessment.md',
        'growing_identity_challenge_assessment.md': '../growing-identity-challenge-v1/assessment.md',
        'identity_feedback_recovery_assessment.md': '../identity-feedback-recovery-v1/assessment.md',
        'fresh_identity_assessment.md': '../fresh-identity-v1/assessment.md',
        **{'images/'+filename: filename for filename in FIGURES}}
    def replace(match):
        raw = match.group(1); target, separator, anchor = raw.partition('#')
        bare = target.strip('<>')
        replacement = bare[len(archive_prefix):] if bare.startswith(archive_prefix) else mappings.get(bare, bare)
        if not replacement: replacement = './'
        if target.startswith('<') and target.endswith('>'): replacement = '<'+replacement+'>'
        return match.group(0).replace(raw, replacement+(separator+anchor if separator else ''), 1)
    return re.sub(r'!?\[[^\]]*\]\(([^)]+)\)', replace, text)


def verify_parents(cfg, expected):
    """Recheck exact whole-file inventories, not just representative parent pins."""
    parent = cfg['parent']; parent_cfg = read(Path(parent['root'])/'registration.json')
    specs = [('independent_growing', parent), *parent_cfg.get('references', {}).items()]
    wanted = {str(Path(row['root']).resolve()): row for row in expected}
    require(len(wanted) == len(expected) == 4, 'Four distinct verified parent inventories required')
    found = []
    for label, spec in specs:
        base = Path(spec['root']); absolute = str(base.resolve())
        require(absolute in wanted, 'Unverified parent inventory: '+absolute)
        verify_files(base, spec['hashes'], 'Registered parent '+label)
        manifest = read(base/'manifest.json')['files']
        files = {name: pin['sha256'] if isinstance(pin, dict) else pin for name, pin in manifest.items()}
        files['manifest.json'] = sha(base/'manifest.json')
        require(inventory(base) == files, 'Complete parent inventory changed: '+absolute)
        row = wanted[absolute]
        require(row['label'] == label and row['manifest_sha256'] == files['manifest.json']
                and row['manifest_files'] == len(manifest) and row['unique_files'] == len(files),
                'Parent coverage differs from read-only verification: '+label)
        found.append(dict(label=label, root=str(base), manifest_sha256=files['manifest.json'],
                          manifest_files=len(manifest), unique_files=len(files)))
    require(len(found) == len(wanted), 'A verified parent was omitted')
    return found


def verify_figures_before_copy(root, repo, files):
    """Review binds repository images; root images may legitimately be absent.

    The verifier leaves the study inventory untouched. Figure copies are new
    packaging artifacts, so only pre-existing root copies must already match.
    Every root figure is required and rechecked after copying.
    """
    require(set(files) == FIGURES, 'Both final PNG/SVG hashes must be reviewed')
    verify_files(Path(repo)/'docs/images', files, 'Exactly reviewed repository figure')
    existing = {name: pin for name, pin in files.items() if (Path(root)/name).exists()}
    verify_files(root, existing, 'Conflicting pre-existing root figure')


def verify_case_inventory(root, expected_bindings=None):
    """Bind every raw path and per-case receipt to the verified case index.

    A hash of case_index.json alone does not certify that its referenced NPZ
    files are still present and unchanged. Recompute each pinned raw-file hash
    and independently require the exact full index entry in its own receipt.
    This check runs before mutation, after copies and after manifest creation.
    """
    root = Path(root); index = read(root/'case_index.json')
    require(isinstance(index, list) and len(index) == 1440, 'Exactly1440 indexed raw cases required')
    raw, receipts = {}, {}
    for row in index:
        filename = row['file']; path = relative(filename)
        require(path.parts[0] == 'cases' and path.suffix == '.npz', 'Indexed path is not a raw case NPZ')
        require(filename not in raw, 'Duplicate indexed raw case filename: '+filename)
        raw[filename] = row['sha256']
        receipt_name = 'case_receipts/'+row['key']+'.json'
        relative(receipt_name)
        require(receipt_name not in receipts, 'Duplicate indexed per-case receipt: '+receipt_name)
        receipt = root/receipt_name
        require(receipt.is_file() and read(receipt) == row,
                'Per-case receipt differs from the complete pinned case index: '+receipt_name)
        receipts[receipt_name] = sha(receipt)
    actual_raw = {str(path.relative_to(root)) for path in (root/'cases').rglob('*') if path.is_file()}
    actual_receipts = {str(path.relative_to(root)) for path in (root/'case_receipts').rglob('*') if path.is_file()}
    require(actual_raw == set(raw), 'Raw case-file inventory differs from the complete case index')
    require(actual_receipts == set(receipts), 'Per-case receipt inventory differs from the complete case index')
    verify_files(root, raw, 'Every indexed raw NPZ case')
    bindings = dict(raw, **receipts)
    if expected_bindings is not None:
        require(bindings == expected_bindings, 'Indexed raw cases or per-case receipt bindings changed during packaging')
    return bindings


def verify_evidence(root, repo, archive):
    cfg, result = read(root/'registration.json'), read(root/'result.json')
    audit, verified = read(root/'independent_audit.json'), read(root/'verification.json')
    review = read(archive/'scientific_document_review.json')
    require(result.get('complete') is True, 'Producer has not completed')
    require(audit.get('passed') is True and audit.get('failures') == [], 'Independent audit failed')
    require(verified.get('passed') is True, 'Read-only verification is absent or failed')
    require(audit.get('new_integrations') == audit.get('new_root_searches') == 0,
            'Independent audit must use saved arrays only')
    require(verified.get('new_integrations') == verified.get('new_root_searches') == 0,
            'Read-only verification must add no integrations/root searches')
    for field in ('repeated_audit_exact_except_elapsed', 'repeated_audit_passed',
                  'original_files_unchanged', 'frozen_sources_unchanged', 'parents_unchanged'):
        require(verified.get(field) is True, 'Missing read-only verification condition: '+field)
    challenges = verified.get('private_false_counts', [])
    require(len(challenges) == 2 and {row['panel'] for row in challenges} == {'replay', 'reverse'},
            'Both exact private falsified-count challenges are required')
    for row in challenges:
        field = 'conditional_memory_count' if row['panel'] == 'replay' else 'persistent_G_count'
        require(row['rejected'] is True and row['private_copy_deleted'] is True
                and row['path'][0] == 'grouped' and row['path'][2] == field
                and row['exact_rejection'] == 'reported/grouped/'+str(row['path'][1])+'/'+field,
                'Private false-count test did not reject the exact registered field')
    verify_files(root, verified['verified_artifacts'], 'Read-only-verified production evidence')
    cases = verify_case_inventory(root)
    require(set(cases).issubset(verified['verified_artifacts']),
            'Read-only verification must bind every raw NPZ and exact per-case receipt, not only JSON indexes')
    require(all(verified['verified_artifacts'][name] == pin for name, pin in cases.items()),
            'A raw case or per-case receipt changed since read-only verification')
    require(audit['registration_sha256'] == sha(root/'registration.json')
            and audit['result_sha256'] == sha(root/'result.json')
            and audit['case_index_sha256'] == sha(root/'case_index.json'), 'Audit evidence hashes differ')
    require(verified['repeated_audit_check_count'] == audit['check_count'], 'Different audit check inventory')
    require(review.get('reviewer') == REVIEWER and review.get('approved') is True
            and review.get('issues') == [], 'Final independent document review has not approved exact evidence')
    require(set(review.get('reviewed_files', {})) == set(DOCS), 'Exactly six final documents must be reviewed')
    verify_files(repo, review['reviewed_files'], 'Exactly reviewed repository document')
    for filename, field in EVIDENCE.items():
        require(review.get(field) == sha(root/filename), 'Document review evidence changed: '+filename)
    require(review.get('numerical_pass_reported') is result.get('numerical_pass'),
            'Document review must explicitly preserve the producer numerical status')
    if result.get('numerical_pass') is not True:
        require(review.get('limitations_explicit') is True, 'Failed numerical gates require explicit reviewed limitations')
    require(review.get('new_integrations') == 0 and review.get('new_root_searches') == 0,
            'Final document review must be solve-free')
    require(VISUAL_REVIEWERS.issubset(set(review.get('figures_visually_reviewed_by', []))),
            'Root and independent scope-agent actual visual QA required')
    require(set(review.get('figure_hashes', {})) == FIGURES, 'Both final PNG/SVG hashes must be reviewed')
    verify_figures_before_copy(root, repo, review['figure_hashes'])
    frozen, precheck = read(root/'sources.json'), read(root/'precheck.json')
    require(len(frozen) == 41 and verified['frozen_source_file_count'] == 41, 'Exactly41 frozen scientific files required')
    require({METHOD, PROTOCOL, PRECHECK, DOCS[-1]}.issubset(frozen), 'Required frozen method/registration/gates absent')
    verify_files(repo, frozen, 'Live frozen scientific file')
    verify_files(root/'source', frozen, 'Frozen source snapshot')
    require(precheck['passed'] is True and precheck['new_scientific_paths'] == precheck['new_root_searches'] == 0,
            'Source-only precheck failed or added scientific outcomes')
    require(precheck['scientific_source_hashes'] == {name: pin for name, pin in frozen.items() if name != PRECHECK},
            'Precheck does not bind every scientific source')
    require(precheck['protocol_sha256'] == sha(root/'registration.json') == frozen[PROTOCOL]
            and sha(root/'precheck.json') == frozen[PRECHECK], 'Frozen precheck/registration mismatch')
    require(result['suffix_cases'] == 1440 and result['segments'] == 2496,
            'Registered path/recipient-segment coverage differs')
    parents = verify_parents(cfg, verified['parent_inventories'])
    return cfg, result, audit, verified, review, frozen, parents, cases


def runtime_plan(root, archive, frozen):
    """Preserve the zero-path failed launch and the exact runtime-only repair."""
    runtime = read(archive/'runtime_preflight.json')
    require(runtime['passed'] is True and runtime['all_library_threads_one'] is True
            and runtime['address_space_cap'] == 8*1024**3 and runtime['scientific_source_unchanged'] is True,
            'Real spawned-worker memory/thread runtime preflight must pass')
    require(runtime['threadpoolctl_version'] == '3.6.0' and runtime['scientific_paths_in_failed_launch'] == 0
            and runtime['new_scientific_integrations'] == 0, 'Runtime repair changed the registered science')
    require(runtime['source_precheck_sha256'] == sha(root/'precheck.json'), 'Runtime preflight bound to different science')
    failed = Path(runtime['failed_launch_root'])
    require(failed.resolve() != root.resolve(), 'Failed first launch must remain distinct')
    before = inventory(failed)
    require(not list((failed/'cases').glob('*.npz')), 'First launch contained scientific paths')
    for name, field in [('result.json', 'failed_launch_result_sha256'), ('failure.json', 'failed_launch_failure_sha256')]:
        require(sha(failed/name) == runtime[field], 'Preserved failed-launch evidence changed: '+name)
    require(read(failed/'sources.json') == frozen, 'Relaunch changed scientific source inventory')
    dependency = Path(runtime['dependency_path'])
    require(sha(dependency) == runtime['dependency_sha256'], 'Runtime dependency bytes differ from preflight')
    copies = [(dependency, root/'runtime_dependency'/dependency.name)]
    metadata = dependency.parent/'threadpoolctl-3.6.0.dist-info'
    require(metadata.is_dir(), 'Pinned runtime dependency metadata is absent')
    copies += [(path, root/'runtime_dependency'/metadata.name/path.relative_to(metadata))
               for path in sorted(metadata.rglob('*')) if path.is_file()]
    selected = [name for name in ('registration.json', 'sources.json', 'result.json', 'failure.json', 'progress.json', 'provenance.json')
                if (failed/name).is_file()]
    copies += [(failed/name, root/'failed_first_launch'/name) for name in selected]
    receipt = dict(passed=True, failed_root=str(failed), failed_launch_files=before,
                   copied_failed_evidence={name: sha(failed/name) for name in selected},
                   scientific_paths=0, runtime_dependency_version='3.6.0',
                   runtime_dependency_sha256=runtime['dependency_sha256'],
                   original_failed_launch_unchanged=True, new_integrations=0, new_root_searches=0)
    return copies, failed, before, receipt


def package(root=ROOT, repo=REPO, archive=ARCHIVE):
    root, repo, archive = Path(root), Path(repo), Path(archive)
    cfg, result, audit, verified, review, frozen, parents, cases = verify_evidence(root, repo, archive)
    for directory in (root, archive):
        for name in ('documentation_review.json', 'manifest.json'):
            require(not (directory/name).exists(), 'Archive already sealed: '+str(directory/name))
    require(not missing_links(repo/DOCS[-2]) and not missing_links(repo/METHOD),
            'Repository assessment or frozen method has broken local links')
    report = portable((repo/DOCS[-2]).read_text(), archive)
    method = portable((repo/METHOD).read_text(), archive)
    required = {'method.md', 'registration.json', 'precheck.json', 'verification.json',
                'independent_audit.json', 'documents/docs/identity_next_external_gates.md',
                'identity-next-outcomes.png'}
    require(required.issubset({link.strip('<>').split('#', 1)[0] for link in markdown_links(report)}),
            'Assessment must link the complete method/evidence/figure/external-gate set')
    runtime_copies, failed, failed_before, runtime_receipt = runtime_plan(root, archive, frozen)
    copies = [(path, root/path.relative_to(archive)) for path in sorted(archive.rglob('*'))
              if path.is_file() and '__pycache__' not in path.parts and path.suffix != '.pyc'
              and path.name not in ('manifest.json', 'documentation_review.json')]
    copies += [(repo/name, root/'documents'/name) for name in DOCS]
    copies += [(repo/'docs/images'/name, root/name) for name in FIGURES]
    copies += runtime_copies
    destinations = [path for _, path in copies]+[root/'assessment.md', root/'method.md', root/'failed_launch_preservation.json']
    require(len(destinations) == len(set(destinations)), 'Conflicting archive destinations')
    for source, destination in copies:
        require(not destination.exists() or sha(source) == sha(destination), 'Conflicting planned copy: '+str(destination))
    for name, text in [('assessment.md', report), ('method.md', method)]:
        for link in markdown_links(text):
            if not link.startswith(('https:', 'http:', 'mailto:', '#')):
                require(not Path(unquote(link.split('#', 1)[0].strip('<>'))).is_absolute(),
                        'Portable report retains absolute local link: '+link)
        require(not missing_links(root/name, text, destinations),
                'Broken prospective portable links: '+str(missing_links(root/name, text, destinations)))
        require(not (root/name).exists() or (root/name).read_text() == text,
                'Conflicting existing portable document: '+name)
    require(not (root/'failed_launch_preservation.json').exists(), 'Failed-launch preservation receipt already exists')
    if (root/'documents').exists():
        require(set(inventory(root/'documents')).issubset(DOCS), 'Unexpected document snapshots')
    # No output mutation has occurred before this point.
    original, archive_original = inventory(root), inventory(archive)
    for source, destination in copies: copy_exact(source, destination)
    text_exact(root/'assessment.md', report); text_exact(root/'method.md', method)
    write_new(root/'failed_launch_preservation.json', runtime_receipt)
    require(inventory(root/'documents') == review['reviewed_files'], 'Reviewed six-document snapshot differs')
    require(not missing_links(root/'assessment.md') and not missing_links(root/'method.md'), 'Portable report links failed after copying')
    verify_files(root, original, 'Original study artifact')
    verify_files(archive, archive_original, 'Original helper/receipt/log')
    require(inventory(failed) == failed_before, 'Original failed launch changed')
    require(verify_parents(cfg, verified['parent_inventories']) == parents, 'Parent inventory changed during packaging')
    verify_case_inventory(root, cases)
    verify_files(root, verified['verified_artifacts'], 'Final read-only-verified production evidence')
    verify_files(repo, frozen, 'Live frozen scientific source')
    verify_files(root/'source', frozen, 'Frozen source snapshot')
    verify_files(repo, review['reviewed_files'], 'Exactly reviewed document')
    verify_files(root, review['figure_hashes'], 'Exactly reviewed figure')
    documentation = dict(version='identity-next-documentation-v1', passed=True,
        utc=datetime.now(timezone.utc).isoformat(), scientific_review=review,
        exact_six_document_snapshots=True, document_snapshot_hashes=review['reviewed_files'],
        figure_hashes=review['figure_hashes'], figures_visually_reviewed_by=review['figures_visually_reviewed_by'],
        original_artifacts_unchanged=True, original_helper_artifacts_unchanged=True,
        failed_first_launch_unchanged=True, runtime_only_dependency_preserved=True,
        frozen_scientific_file_count=41, qualified_parent_inventories=parents,
        indexed_raw_case_files=1440, exact_per_case_receipts=1440,
        raw_cases_rechecked_before_mutation_after_copies_and_after_manifest=True,
        producer_numerical_pass=result['numerical_pass'], independent_audit_passed=audit['passed'],
        verification_passed=verified['passed'], portable_assessment_sha256=sha(root/'assessment.md'),
        portable_method_sha256=sha(root/'method.md'), exact_frozen_method_sha256=frozen[METHOD],
        local_and_portable_assessment_and_method_links_pass=True,
        portable_changes='Only known Markdown link targets change. All six repository documents are copied byte-for-byte. The exact external-gate snapshot retains its original repository-relative secondary links.',
        new_integrations=0, new_root_searches=0,
        scope='Same24 chemical preparations; first6 for later birth. No new independent histories, empirical prediction or qualified general3D development. All missing-input and spatial-mechanics failures remain explicit.')
    write_new(root/'documentation_review.json', documentation)
    files = inventory(root, excluded={'manifest.json'})
    write_new(root/'manifest.json', dict(version='identity-next-archive-v1', files=files,
        scope='SHA256 inventory of every study archive file except this manifest. The direct parent and three older sealed ancestors remain separate immutable inventories.'))
    require(inventory(root, excluded={'manifest.json'}) == files, 'Final archive coverage changed')
    verify_files(root, files, 'Final manifested artifact')
    verify_files(root, original, 'Final original production artifact')
    verify_case_inventory(root, cases)
    verify_files(root, verified['verified_artifacts'], 'Final manifested read-only-verified production evidence')
    verify_files(archive, archive_original, 'Final original helper artifact')
    verify_files(repo, frozen, 'Final live frozen scientific source')
    verify_files(repo, review['reviewed_files'], 'Final reviewed repository document')
    verify_files(root, review['figure_hashes'], 'Final manifested exactly reviewed figure')
    require(inventory(failed) == failed_before, 'Failed launch changed after manifest')
    require(verify_parents(cfg, verified['parent_inventories']) == parents, 'Parent changed after manifest')
    copy_exact(root/'documentation_review.json', archive/'documentation_review.json')
    copy_exact(root/'manifest.json', archive/'manifest.json')
    return dict(passed=True, inventoried_files=len(files), unique_files_including_manifest=len(files)+1,
                document_snapshot_count=6, figure_file_count=2, frozen_scientific_file_count=41,
                parent_inventories_unchanged=parents, failed_first_launch_paths=0,
                documentation_review_sha256=sha(root/'documentation_review.json'),
                manifest_sha256=sha(root/'manifest.json'), new_integrations=0, new_root_searches=0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--repo', type=Path, default=REPO)
    parser.add_argument('--archive', type=Path, default=ARCHIVE)
    args = parser.parse_args()
    print(json.dumps(package(args.root, args.repo, args.archive)))
