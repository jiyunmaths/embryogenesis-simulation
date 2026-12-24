"""Package qualified growing-graph instruction evidence and exactly reviewed documents.

This helper changes no scientific source or outcome. It runs only after the
independent audit, exact audit repeat, two false-count challenges, six-figure
visual QA and independent five-document review. All parent files and original
study artifacts remain byte-identical. Portable Markdown rewrites links only;
the original frozen method remains untouched in source/docs and the repo.
"""
from datetime import datetime, timezone
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
from urllib.parse import unquote


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-identity-challenge-v1')
DOCS = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md',
        'docs/lab_notebook.md', 'docs/growing_identity_challenge_assessment.md']
FIGURES = ['growing-identity-outcomes', 'growing-identity-preparations', 'growing-identity-trajectories']
REQUIRED_QA = {'/root', '/root/communication_formation'}
INDEPENDENT_REVIEWER = '/root/communication_audit'
EXPECTED_PARENTS = {'fresh': (661, 662), 'feedback_recovery': (679, 680)}
VERIFICATION_FLAGS = [
    'repeated_audit_identical_except_elapsed_seconds', 'repeat_qualified',
    'original_artifacts_unchanged', 'original_inventory_coverage_unchanged',
    'frozen_sources_unchanged', 'preflight_and_production_sources_identical']
CHALLENGES = {
    'formation': 'reported/prefix_observations/shared-undivided/rows/0/capacity_opposing_count',
    'response': 'reported/grouped_rows/0/recovered_count'}
EVIDENCE = {'registration.json': 'registration_sha256', 'result.json': 'result_sha256',
            'independent_audit.json': 'independent_audit_sha256',
            'verification.json': 'verification_sha256'}
METHOD = 'docs/growing_identity_challenge.md'
PROTOCOL = 'docs/growing_identity_challenge_protocol.json'
PRECHECK = 'docs/growing_identity_challenge_precheck.json'
DEFAULT_SETTINGS = dict(documents=DOCS, figures=FIGURES, expected_parents=EXPECTED_PARENTS,
    challenges=CHALLENGES, method=METHOD, protocol=PROTOCOL, precheck=PRECHECK,
    parent_assessments={
        'fresh_identity_assessment.md': '../fresh-identity-v1/assessment.md',
        'identity_feedback_recovery_assessment.md': '../identity-feedback-recovery-v1/assessment.md'},
    scope='Fixed-kinetics growing-graph formation and local instruction/withdrawal in 24 reused chemical '
          'preparations. Clocks, solvers and descendants are not independent preparations. No physical '
          'three-dimensional movement, new zygote histories or experimentally established cell identities.')


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def relative(name):
    require(isinstance(name, str) and bool(name), 'Nonempty relative filename required')
    path = Path(name)
    require(not path.is_absolute() and '..' not in path.parts,
            'Expected archive-relative filename: '+str(name))
    return path


def verify_files(base, files, label):
    require(isinstance(files, dict), label+' must be a hash dictionary')
    for name, expected in files.items():
        path = Path(base)/relative(name)
        require(isinstance(expected, str) and re.fullmatch(r'[a-f0-9]{64}', expected)
                and path.is_file() and sha(path) == expected,
                label+' changed or missing: '+str(name))


def inventory(root, excluded=()):
    root = Path(root)
    return {str(path.relative_to(root)): sha(path) for path in sorted(root.rglob('*'))
            if path.is_file() and str(path.relative_to(root)) not in excluded}


def links(text):
    return re.findall(r'!?\[[^\]]*\]\(([^)]+)\)', text)


def missing_links(path, text=None, prospective=()):
    path = Path(path); planned = {Path(p).resolve() for p in prospective}
    missing = []
    for target in links(path.read_text() if text is None else text):
        if target.startswith(('https:', 'http:', 'mailto:', '#')):
            continue
        filename = unquote(target.split('#', 1)[0].strip('<>'))
        destination = path.parent/filename
        if filename and not destination.exists() and destination.resolve() not in planned:
            missing.append(target)
    return missing


def copy_exact(source, destination):
    """A retry may reuse identical copies, never overwrite different bytes."""
    source, destination = Path(source), Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        require(sha(source) == sha(destination), 'Conflicting copy destination: '+str(destination))
    else:
        shutil.copy2(source, destination)
    require(sha(source) == sha(destination), 'Copy hash mismatch: '+str(destination))


def write_new(path, value):
    with Path(path).open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')


def write_text_exact(path, value):
    path = Path(path)
    if path.exists():
        require(path.read_text() == value, 'Conflicting portable document: '+str(path))
    else:
        with path.open('x') as stream:
            stream.write(value)


def portable(text, settings=DEFAULT_SETTINGS, archive=ARCHIVE):
    """Preserve prose/equations and change only known relative link targets."""
    archive_prefix = '../archive/study-launches/'+Path(archive).name+'/'
    mappings = {
        Path(settings['method']).name: 'method.md',
        Path(settings['protocol']).name: 'registration.json',
        Path(settings['precheck']).name: 'precheck.json',
        **settings['parent_assessments'],
    }
    for name in settings['figures']:
        for ext in ('png', 'svg'):
            mappings[f'images/{name}.{ext}'] = f'{name}.{ext}'

    def replace(match):
        original = match.group(1)
        target, separator, anchor = original.partition('#')
        normalized = target.strip('<>')
        if normalized.startswith(archive_prefix):
            replacement = normalized[len(archive_prefix):] or './'
        else:
            replacement = mappings.get(normalized, normalized)
        if target.startswith('<') and target.endswith('>'):
            replacement = '<'+replacement+'>'
        return match.group(0).replace(original, replacement+(separator+anchor if separator else ''), 1)
    return re.sub(r'!?\[[^\]]*\]\(([^)]+)\)', replace, text)


def required_method_links(source, settings=DEFAULT_SETTINGS):
    """Retain the frozen method's actual references without inventing prose.

    The assessment must link every parent. A method written before outcomes
    needs only registration and the parent links it already contains; adding
    missing citations to that frozen source would invalidate its qualification.
    """
    actual = {target.strip('<>').split('#', 1)[0] for target in links(source)}
    return {'registration.json'} | {
        target for original, target in settings['parent_assessments'].items()
        if original in actual or target in actual}


def verify_parents(cfg, expected_parents=EXPECTED_PARENTS):
    """Check every complete declared parent inventory, including its manifest."""
    require(set(cfg['references']) == set(expected_parents), 'Exactly the declared immutable parents required')
    counts, files = {}, {}
    for name, spec in cfg['references'].items():
        parent = Path(spec['root']); verify_files(parent, spec['hashes'], 'Parent pins '+name)
        manifest = read(parent/'manifest.json')['files']; expected = dict(spec['hashes'])
        for filename, value in manifest.items():
            pin = value['sha256'] if isinstance(value, dict) else value
            require(filename not in expected or expected[filename] == pin,
                    'Conflicting registered/manifest parent pin: '+name+'/'+filename)
            expected[filename] = pin
        verify_files(parent, expected, 'Parent manifest '+name)
        expected_manifest, expected_unique = expected_parents[name]
        require(len(manifest) == expected_manifest and len(expected) == expected_unique,
                'Changed complete parent inventory coverage: '+name)
        counts[name] = dict(registered_pins=len(spec['hashes']), manifest_files=len(manifest),
                            unique_files=len(expected), manifest_sha256=sha(parent/'manifest.json'))
        files[name] = expected
    return counts, files


def verify_receipts(root, repo, archive, cfg, result, audit, verification, review,
                    settings=DEFAULT_SETTINGS):
    require(result['complete'] is True and result['numerical_pass'] is True
            and audit['qualified'] is True and verification['passed'] is True,
            'Complete, independently qualified and verified evidence required')
    require(audit['passed'] is True and audit['failed_checks'] == [], 'Independent audit has failures')
    require(audit['new_integrations'] == audit['new_root_searches'] == 0,
            'Independent saved-data audit must not add scientific solves')
    for name in VERIFICATION_FLAGS:
        require(verification.get(name) is True, 'Read-only verification missing: '+name)
    require(verification['new_integrations'] == verification['new_root_searches'] == 0,
            'Verification must not add integrations or root searches')
    challenges = verification['false_count_challenges']
    require(len(challenges) == 2 and {r['stage'] for r in challenges} == set(settings['challenges']),
            'Both separate falsified-count challenges are required')
    for row in challenges:
        expected = settings['challenges'][row['stage']]
        require(row['rejected'] is True and row['specific_path'] == expected
                and any(f['name'] == expected and f.get('passed') is False for f in row['exact_failures']),
                'Exact independent false-count failure absent: '+expected)
    verified = verification['verified_artifacts']
    required_inputs = {'result.json', 'independent_audit.json', 'registration.json', 'sources.json', 'precheck.json',
        'provenance.json', 'initial0.npz', 'targets100.npz', 'prefix_qualification.json', 'tasks.json', 'reference_index.json',
        'case_index.json', *(f'prefix-{context}-{count}.npz' for context in cfg['contexts'] for count in cfg['counts'])}
    require(required_inputs
            .issubset(verified), 'Verification omitted required production inputs')
    verify_files(root, verified, 'Verified original production artifact')
    for filename, key in [('result.json', 'result_sha256'), ('independent_audit.json', 'independent_audit_sha256')]:
        require(verification[key] == sha(root/filename), 'Verification uses changed evidence: '+filename)
    require(verification['saved_check_count'] == audit['check_count'], 'Verification audited a different check inventory')
    require(review.get('approved') is True and review.get('evidence_qualified') is True and review.get('issues') == [],
            'Final independent five-document scientific review has not approved the evidence')
    require(review.get('reviewer') == INDEPENDENT_REVIEWER,
            'Final scientific review by the independent audit agent is required')
    require(set(review['reviewed_files']) == set(settings['documents']), 'Exactly the five final repository documents must be reviewed')
    verify_files(repo, review['reviewed_files'], 'Exactly reviewed repository document')
    for filename, key in EVIDENCE.items():
        require(review.get(key) == sha(root/filename), 'Scientific review uses changed evidence: '+filename)
    require(review.get('new_integrations') == 0 and review.get('new_root_searches', 0) == 0,
            'Scientific document review must be solve-free')
    reviewers = review.get('figures_visually_reviewed_by')
    require(isinstance(reviewers, list) and all(isinstance(v, str) and v for v in reviewers)
            and REQUIRED_QA.issubset(set(reviewers)), 'Root and formation-agent visual QA required')
    required_figures = {name+'.'+ext for name in settings['figures'] for ext in ('png', 'svg')}
    require(set(review.get('figure_hashes', {})) == required_figures,
            'Scientific review must bind all six final PNG/SVG figure hashes')
    verify_files(root, review['figure_hashes'], 'Exactly visually reviewed figure')
    for filename in required_figures:
        require(sha(root/filename) == sha(repo/'docs/images'/filename), 'Repository figure differs: '+filename)
    return required_figures


def package(root=ROOT, repo=REPO, archive=ARCHIVE, *, settings=None):
    """Package without new solves; explicit settings support a later cohort.

    Root/repo/archive may be temporary fixture paths. Later studies can override
    the complete named contract (documents, figures, exact parent counts and
    portable parent links), while retaining every qualification/review check.
    """
    settings = dict(DEFAULT_SETTINGS, **({} if settings is None else settings))
    require(set(settings) == set(DEFAULT_SETTINGS), 'Unknown or missing packaging contract field')
    documents, figures = settings['documents'], settings['figures']
    method_name, protocol_name, precheck_name = (settings[k] for k in ('method', 'protocol', 'precheck'))
    require(len(documents) == len(set(documents)) == 5 and len(figures) == len(set(figures)) == 3,
            'Exactly five document snapshots and three PNG/SVG figures required')
    require(documents[:4] == DOCS[:4], 'README and the three current science records must be reviewed')
    for name in [*documents, method_name, protocol_name, precheck_name]: relative(name)
    require(len(settings['challenges']) == 2 and settings['expected_parents'], 'Two false counts and explicit parent coverage required')
    root, repo, archive = Path(root), Path(repo), Path(archive)
    cfg, result = read(root/'registration.json'), read(root/'result.json')
    audit, verification = read(root/'independent_audit.json'), read(root/'verification.json')
    review = read(archive/'scientific_document_review.json')
    required_figures = verify_receipts(root, repo, archive, cfg, result, audit, verification, review, settings)

    frozen, preflight, precheck = read(root/'sources.json'), read(archive/'preflight.json'), read(root/'precheck.json')
    require(preflight['passed'] is True and preflight['sources'] == frozen and len(frozen) > 0,
            'The exact dynamic preflight-qualified scientific source inventory must remain frozen')
    require({method_name, protocol_name, precheck_name}.issubset(frozen), 'Frozen method/protocol/precheck absent')
    verify_files(repo, frozen, 'Live frozen scientific source')
    verify_files(root/'source', frozen, 'Archived frozen scientific source')
    require({f'source/{name}' for name in frozen}.issubset(verification['verified_artifacts']),
            'Read-only verification omitted frozen source snapshots')
    require(precheck['passed'] is True and precheck['new_integrations'] == precheck['new_root_searches'] == 0,
            'Passing source-only precheck required')
    require(all(c['passed'] is True and c['value'] <= c['limit'] for c in precheck['checks']),
            'Source-only precheck contains failed or untruthful gates')
    require(sha(root/'precheck.json') == sha(root/'source'/precheck_name) == preflight['precheck_sha256'],
            'Precheck differs from frozen preflight receipt')
    require(precheck['protocol_sha256'] == sha(root/'registration.json') == sha(root/'source'/protocol_name),
            'Protocol changed after the source-only precheck')
    expected_precheck_sources = {k: v for k, v in frozen.items() if k != precheck_name}
    require(precheck['scientific_source_hashes'] == expected_precheck_sources,
            'Source-only precheck does not bind every scientific source')
    require(precheck['reference_pins'] == {k: v['hashes'] for k, v in cfg['references'].items()},
            'Precheck parent references differ from registration')
    parent_counts, parent_files = verify_parents(cfg, settings['expected_parents'])
    for name, (manifest_count, unique_count) in settings['expected_parents'].items():
        require(precheck['parent_inventories'][name]['manifest_entries'] == manifest_count
                and precheck['parent_inventories'][name]['unique_files'] == unique_count
                and precheck['parent_inventories'][name]['manifest_sha256'] == parent_counts[name]['manifest_sha256'],
                'Precheck/verification parent inventory differs: '+name)
        coverage = verification['parent_manifest_counts'][name]
        if isinstance(coverage, dict):
            require(coverage == dict(manifest_entries=manifest_count, unique_files=unique_count,
                    manifest_sha256=parent_counts[name]['manifest_sha256']),
                    'Read-only verification parent coverage differs: '+name)
        else:
            require(coverage == manifest_count, 'Read-only verification parent count differs: '+name)

    metrics_path = archive/'assessment_metrics.json'
    require(metrics_path.is_file(), 'Qualified assessment metrics absent')
    metrics = read(metrics_path)
    require(metrics['qualified'] is True and metrics['new_integrations'] == metrics['new_root_searches'] == 0,
            'Qualified solve-free assessment metrics required')
    metric_inputs = metrics['input_hashes']
    require(set(EVIDENCE).union({'prefix_qualification.json', 'targets100.npz', 'reference_index.json', 'case_index.json'})
            .issubset(metric_inputs), 'Assessment metrics omitted registered evidence inputs')
    verify_files(root, metric_inputs, 'Assessment metrics input')
    if 'assessment_metrics_sha256' in review:
        require(review['assessment_metrics_sha256'] == sha(metrics_path), 'Metrics differ from final scientific review')
    for filename in ('verification.json', 'independent_audit.json'):
        require((archive/filename).is_file() and sha(root/filename) == sha(archive/filename),
                'Local/root qualification receipt differs: '+filename)
    if (root/'assessment_metrics.json').exists():
        require(sha(root/'assessment_metrics.json') == sha(metrics_path), 'Conflicting pre-existing assessment metrics')

    local_report, local_method = repo/documents[-1], repo/method_name
    require(not missing_links(local_report), 'Broken repository assessment links: '+str(missing_links(local_report)))
    require(not missing_links(local_method), 'Broken frozen repository method links: '+str(missing_links(local_method)))
    require(sha(local_method) == sha(root/'source'/method_name), 'Frozen method changed')
    method_source = local_method.read_text()
    report, method = portable(local_report.read_text(), settings, archive), portable(method_source, settings, archive)
    required_links = {'method.md', 'registration.json', 'precheck.json',
                      *settings['parent_assessments'].values(),
                      'assessment_metrics.json', 'verification.json', *(name+'.png' for name in figures)}
    normalized_links = {target.strip('<>') for target in links(report)}
    require(required_links.issubset(normalized_links),
            'Portable assessment omits evidence: '+str(sorted(required_links-normalized_links)))
    required_method = required_method_links(method_source, settings)
    require(required_method.issubset({target.strip('<>').split('#', 1)[0] for target in links(method)}),
            'Portable method omits an existing parent/registration link')

    copies = [(p, root/p.relative_to(archive)) for p in sorted(archive.rglob('*')) if p.is_file()
              and '__pycache__' not in p.relative_to(archive).parts and p.suffix != '.pyc'
              and str(p.relative_to(archive)) not in ('manifest.json', 'documentation_review.json')]
    copies += [(repo/name, root/'documents'/name) for name in documents]
    destinations = [p for _, p in copies]+[root/'assessment.md', root/'method.md']
    require(len(destinations) == len(set(destinations)), 'Conflicting planned archive destinations')
    for source, destination in copies:
        require(not destination.exists() or sha(source) == sha(destination), 'Conflicting planned archive copy: '+str(destination))
    for filename, text in [('assessment.md', report), ('method.md', method)]:
        path = root/filename
        for target in links(text):
            if not target.startswith(('http:', 'https:', 'mailto:', '#')):
                require(not Path(unquote(target.split('#', 1)[0].strip('<>'))).is_absolute(),
                        'Portable report retains an absolute local file link: '+target)
        require(not path.exists() or path.read_text() == text, 'Conflicting existing portable document: '+filename)
        missing = missing_links(path, text, destinations)
        require(not missing, 'Broken prospective '+filename+' links: '+str(missing))
    expected_docs = set(documents)
    if (root/'documents').exists():
        require(set(inventory(root/'documents')).issubset(expected_docs), 'Unexpected document snapshots in archive')
    for directory in (root, archive):
        for filename in ('documentation_review.json', 'manifest.json'):
            require(not (directory/filename).exists(), 'Completed archive artifact already exists: '+str(directory/filename))

    # No mutation above this point. In particular, no package work is allowed
    # during the read-only verifier; a passing bound receipt is mandatory.
    original, local_original = inventory(root), inventory(archive)
    for source, destination in copies:
        copy_exact(source, destination)
    write_text_exact(root/'assessment.md', report); write_text_exact(root/'method.md', method)
    snapshots = inventory(root/'documents')
    require(snapshots == review['reviewed_files'], 'Exactly reviewed five-document snapshot differs')
    require(not missing_links(root/'assessment.md') and not missing_links(root/'method.md'),
            'Broken portable links after copying')
    for source, destination in copies:
        require(sha(source) == sha(destination), 'Final copied artifact differs: '+str(destination))
    verify_files(root, original, 'Original study artifact retained during packaging')
    verify_files(archive, local_original, 'Original local archive artifact')
    require(verify_parents(cfg, settings['expected_parents']) == (parent_counts, parent_files), 'Parent files changed during packaging')
    verify_files(repo, frozen, 'Final live frozen source')
    verify_files(root/'source', frozen, 'Final archived frozen source')
    verify_files(root, verification['verified_artifacts'], 'Final verified original production artifact')
    verify_files(repo, review['reviewed_files'], 'Final exactly reviewed repository document')
    verify_files(root, review['figure_hashes'], 'Final exactly reviewed figure')
    for filename, key in EVIDENCE.items():
        require(review[key] == sha(root/filename), 'Reviewed evidence changed during packaging: '+filename)
    figure_hashes = {name: sha(root/name) for name in sorted(required_figures)}
    version_stem = cfg['version'].removesuffix('-v1')
    documentation = dict(version=version_stem+'-documentation-v1', passed=True,
        utc=datetime.now(timezone.utc).isoformat(), independent_review=review,
        document_snapshot_hashes=snapshots, figure_hashes=figure_hashes,
        figures_visually_reviewed_by=review['figures_visually_reviewed_by'],
        assessment_metrics_sha256=sha(root/'assessment_metrics.json'),
        portable_assessment_sha256=sha(root/'assessment.md'), portable_method_sha256=sha(root/'method.md'),
        exact_frozen_method_sha256=sha(root/'source'/method_name),
        portable_changes='Only relative Markdown link targets are rewritten; frozen source method retains exact original bytes.',
        original_artifacts_unchanged=True, original_local_archive_artifacts_unchanged=True,
        qualified_parent_file_counts=parent_counts, frozen_scientific_file_count=len(frozen),
        copied_archive_artifact_count=len(copies)-len(documents),
        local_and_portable_assessment_and_method_links_pass=True,
        exact_five_document_snapshots=True, new_integrations=0, new_root_searches=0,
        scope=settings['scope']+' Every original study artifact and every registered parent-manifest file '
              'remains unchanged. Snapshots bind the exact five reviewed documents. Portable reports change links only.')
    write_new(root/'documentation_review.json', documentation)
    files = inventory(root, excluded={'manifest.json'})
    write_new(root/'manifest.json', dict(version=version_stem+'-archive-v1', files=files,
        scope='SHA256 inventory of every archive file except this manifest itself. All complete '
              'registered parent inventories remain separately immutable.'))
    verify_files(root, files, 'Final manifested archive artifact')
    require(files == inventory(root, excluded={'manifest.json'}), 'Final manifest coverage or content changed')
    verify_files(root, original, 'Final original production artifact')
    verify_files(archive, local_original, 'Final original local archive artifact')
    verify_files(repo, frozen, 'Final live scientific source')
    verify_files(repo, review['reviewed_files'], 'Final reviewed repository document')
    verify_files(root, review['figure_hashes'], 'Final reviewed figure')
    require(verify_parents(cfg, settings['expected_parents']) == (parent_counts, parent_files), 'Parent inventory changed after manifest')
    for filename in ('documentation_review.json', 'manifest.json'):
        copy_exact(root/filename, archive/filename)
    return dict(passed=True, inventoried_files=len(files), parent_files_unchanged=parent_counts,
        document_snapshot_count=len(snapshots), frozen_scientific_file_count=len(frozen),
        documentation_review_sha256=sha(root/'documentation_review.json'),
        manifest_sha256=sha(root/'manifest.json'), new_integrations=0, new_root_searches=0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--repo', type=Path, default=REPO)
    parser.add_argument('--archive', type=Path, default=ARCHIVE)
    parser.add_argument('--settings', type=Path, help='Explicit JSON overrides for a later independently reviewed cohort')
    args = parser.parse_args()
    print(json.dumps(package(args.root, args.repo, args.archive,
                             settings=None if args.settings is None else read(args.settings))))
