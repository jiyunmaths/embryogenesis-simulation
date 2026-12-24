"""Archive qualified endogenous-identity evidence and exactly reviewed documents.

Run only after numerical qualification, the read-only false-count verification,
final independent five-document review and visual QA of all three figures. No
scientific integration, root search or change to a registered parent occurs.
"""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
from urllib.parse import unquote


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/endogenous-identity-v1')
DOCS = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md',
        'docs/lab_notebook.md', 'docs/endogenous_identity_assessment.md']
FIGURES = ['endogenous-identity-cohort', 'endogenous-identity-profiles', 'endogenous-identity-rewiring']
REQUIRED_QA = {'/root', '/root/identity_division_figures'}
VERIFICATION_FLAGS = [
    'repeated_checks_identical', 'repeated_audit_identical_except_elapsed_seconds',
    'repeat_qualified', 'false_count_rejected', 'specific_false_count_detected',
    'temporary_report_restored_exactly', 'original_artifacts_unchanged',
    'original_inventory_coverage_unchanged', 'frozen_sources_unchanged',
    'reference_inventories_unchanged', 'preflight_and_production_sources_identical']


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    with Path(path).open() as stream:
        return json.load(stream)


def safe_relative(name):
    path = Path(name)
    require(not path.is_absolute() and '..' not in path.parts,
            'Expected archive-relative filename: ' + str(name))
    return path


def verify_files(base, files, label):
    for name, expected in files.items():
        path = Path(base) / safe_relative(name)
        require(path.is_file() and sha(path) == expected, label + ' changed: ' + str(name))


def inventory(root, excluded=()):
    root = Path(root)
    return {str(path.relative_to(root)): sha(path) for path in sorted(root.rglob('*'))
            if path.is_file() and str(path.relative_to(root)) not in excluded}


def links(text):
    return re.findall(r'!?\[[^\]]*\]\(([^)]+)\)', text)


def missing_links(path, text=None, prospective=()):
    path = Path(path)
    planned = {Path(item).resolve() for item in prospective}
    missing = []
    for target in links(path.read_text() if text is None else text):
        if target.startswith(('https:', 'http:', 'mailto:', '#')):
            continue
        filename = unquote(target.split('#', 1)[0].strip('<>'))
        destination = path.parent / filename
        if filename and not destination.exists() and destination.resolve() not in planned:
            missing.append(target)
    return missing


def copy_exact(source, destination):
    """Never overwrite a conflicting artifact, including on a partial retry."""
    source, destination = Path(source), Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        require(sha(source) == sha(destination), 'Conflicting archive destination: ' + str(destination))
    else:
        shutil.copy2(source, destination)
    require(sha(source) == sha(destination), 'Copy hash mismatch: ' + str(destination))


def write_new(path, value):
    with Path(path).open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False) + '\n')


def portable_report(text):
    mappings = {
        'endogenous_identity.md': 'source/docs/endogenous_identity.md',
        'endogenous_identity_protocol.json': 'registration.json',
        'endogenous_identity_precheck.json': 'precheck.json',
        'fresh_identity_assessment.md': '../fresh-identity-v1/assessment.md',
        '../archive/study-launches/2026-11-14-endogenous-identity/assessment_metrics.json': 'assessment_metrics.json',
        '../archive/study-launches/2026-11-14-endogenous-identity/verification.json': 'verification.json',
        '../archive/study-launches/2026-11-14-endogenous-identity/': './',
    }
    for name in FIGURES:
        for extension in ['png', 'svg']:
            mappings[f'images/{name}.{extension}'] = f'{name}.{extension}'

    def replace(match):
        original = match.group(1)
        target, separator, anchor = original.partition('#')
        replacement = mappings.get(target, target)
        return match.group(0).replace(original, replacement + (separator + anchor if separator else ''), 1)

    return re.sub(r'!?\[[^\]]*\]\(([^)]+)\)', replace, text)


def verify_parents(cfg):
    """Check every pinned file and every file in every pinned parent manifest."""
    counts, inventories = {}, {}
    for name, spec in [('fresh_identity', cfg['source'])]:
        parent = Path(spec['root'])
        verify_files(parent, spec['hashes'], 'Registered reference ' + name)
        expected = dict(spec['hashes'])
        manifest_count = 0
        if 'manifest.json' in expected:
            manifest = read(parent / 'manifest.json')['files']
            manifest_count = len(manifest)
            for relative, value in manifest.items():
                pin = value['sha256'] if isinstance(value, dict) else value
                require(relative not in expected or expected[relative] == pin,
                        'Conflicting parent pin: ' + name + '/' + relative)
                expected[relative] = pin
            verify_files(parent, expected, 'Parent manifest ' + name)
        counts[name] = dict(registered_pins=len(spec['hashes']), manifest_files=manifest_count,
                            unique_files=len(expected))
        inventories[name] = expected
    return counts, inventories


def package(root=ROOT, repo=REPO, archive=ARCHIVE):
    root, repo, archive = Path(root), Path(repo), Path(archive)
    cfg, result = read(root / 'registration.json'), read(root / 'result.json')
    audit, verification = read(root / 'independent_audit.json'), read(root / 'verification.json')
    review = read(archive / 'scientific_document_review.json')
    require(result['complete'] and result['numerical_pass'] and audit['qualified']
            and verification['passed'], 'Complete independently qualified and verified evidence required')
    for name in VERIFICATION_FLAGS:
        require(verification.get(name) is True, 'Required read-only verification missing: ' + name)
    require(verification['specific_false_count_path'] ==
            'reported/robust_rows/0/context_both_source_count', 'Different false-count challenge')
    require(verification['new_integrations'] == verification['new_root_searches'] == 0,
            'Verification must not add scientific solves or root searches')
    verify_files(root, verification['verified_artifacts'], 'Verified production artifact')
    for name, key in [('result.json', 'result_sha256'), ('independent_audit.json', 'independent_audit_sha256')]:
        require(verification[key] == sha(root / name), 'Verification uses different evidence: ' + name)
    require(review.get('approved') is True and review.get('evidence_qualified') is True
            and review.get('issues') == [], 'Independent scientific review has not approved the final evidence')
    require(isinstance(review.get('reviewer'), str) and bool(review['reviewer'])
            and review['reviewer'] not in REQUIRED_QA, 'A separate independent scientific reviewer is required')
    require(set(review['reviewed_files']) == set(DOCS), 'Review must cover exactly the five final documents')
    verify_files(repo, review['reviewed_files'], 'Exactly reviewed repository document')
    for filename, key in [('registration.json', 'registration_sha256'), ('result.json', 'result_sha256'),
                          ('independent_audit.json', 'independent_audit_sha256'),
                          ('verification.json', 'verification_sha256')]:
        require(review.get(key) == sha(root / filename), 'Review uses different evidence: ' + filename)
    require(review.get('new_integrations') == 0, 'Final document review must be postprocessing only')
    reviewers = review.get('figures_visually_reviewed_by')
    require(isinstance(reviewers, list) and all(isinstance(v, str) and v for v in reviewers)
            and REQUIRED_QA.issubset(set(reviewers)), 'Root and figure-agent visual QA of final figures required')
    required_figures = {name + '.' + extension for name in FIGURES for extension in ['png', 'svg']}
    require(set(review.get('figure_hashes', {})) == required_figures,
            'Final review must bind all six PNG/SVG hashes to actual visual QA')
    verify_files(root, review['figure_hashes'], 'Exactly reviewed final figure')

    frozen, preflight = read(root / 'sources.json'), read(archive / 'preflight.json')
    require(preflight['passed'] and preflight['sources'] == frozen and len(frozen) == 19,
            'The same 19 qualified scientific sources must remain frozen')
    verify_files(root / 'source', frozen, 'Frozen scientific source')
    verify_files(repo, frozen, 'Live scientific source')
    precheck = read(root / 'precheck.json')
    require(precheck['passed'] and precheck['new_trajectory_integrations'] == precheck['new_root_searches'] == 0,
            'Qualified source-only precheck required')
    require(sha(root / 'precheck.json') == sha(root / 'source/docs/endogenous_identity_precheck.json')
            == preflight['precheck_sha256'], 'Precheck differs from its frozen preflight receipt')
    require(precheck['protocol_sha256'] == sha(root / 'registration.json')
            == sha(root / 'source/docs/endogenous_identity_protocol.json'), 'Registration changed after precheck')
    require(precheck['source_hashes'] == cfg['source']['hashes'],
            'Precheck references differ from the registered sources')
    parent_counts, parent_inventories = verify_parents(cfg)
    require(parent_counts['fresh_identity']['manifest_files'] == precheck['source_manifest_file_count'] == 661
            and parent_counts['fresh_identity']['unique_files'] == 662,
            'The immutable fresh parent must retain all 661 manifest files plus its manifest')

    # Check every prospective write and every link before mutating the archive.
    for filename in ['assessment_metrics.json', 'verification.json']:
        require((archive / filename).is_file(), 'Postprocessing receipt absent: ' + filename)
        if (root / filename).exists():
            require(sha(root / filename) == sha(archive / filename), 'Different local/root receipt: ' + filename)
    metrics = read(archive / 'assessment_metrics.json')
    require(metrics['qualified'] and metrics['new_integrations'] == metrics['new_root_searches'] == 0,
            'Qualified solve-free descriptive metrics required')
    verify_files(root, metrics['input_hashes'], 'Descriptive assessment input')
    local_assessment = repo / DOCS[-1]
    require(not missing_links(local_assessment), 'Broken repository assessment links: ' + str(missing_links(local_assessment)))
    figures = {}
    for filename in sorted(required_figures):
        require(sha(root / filename) == sha(repo / 'docs/images' / filename), 'Figure copies differ: ' + filename)
        figures[filename] = sha(root / filename)
    report = portable_report(local_assessment.read_text())
    required_links = {'source/docs/endogenous_identity.md', 'registration.json', 'precheck.json',
                      '../fresh-identity-v1/assessment.md',
                      'assessment_metrics.json', 'verification.json', *(name + '.png' for name in FIGURES)}
    require(required_links.issubset(set(links(report))),
            'Portable assessment omits evidence links: ' + str(sorted(required_links - set(links(report)))))
    copies = [(path, root / path.name) for path in sorted(archive.iterdir()) if path.is_file()
              and path.name not in ['manifest.json', 'documentation_review.json']]
    copies += [(repo / name, root / 'documents' / name) for name in DOCS]
    for source, destination in copies:
        require(not destination.exists() or sha(source) == sha(destination),
                'Conflicting prospective archive copy: ' + str(destination))
    prospective = [destination for _, destination in copies]
    require(not missing_links(root / 'assessment.md', report, prospective),
            'Broken prospective portable assessment links: ' + str(missing_links(root / 'assessment.md', report, prospective)))
    for filename in ['assessment.md', 'documentation_review.json', 'manifest.json']:
        require(not (root / filename).exists(), 'Completed archive artifact already exists: ' + filename)
    for filename in ['documentation_review.json', 'manifest.json']:
        require(not (archive / filename).exists(), 'Completed local archive artifact already exists: ' + filename)
    original = inventory(root)

    for source, destination in copies:
        copy_exact(source, destination)
    hashes = {name: sha(root / 'documents' / name) for name in DOCS}
    require(hashes == review['reviewed_files'], 'Document snapshots differ from independent review')
    with (root / 'assessment.md').open('x') as stream:
        stream.write(report)
    require(not missing_links(root / 'assessment.md'), 'Broken portable assessment links after copy')
    verify_files(root, original, 'Original artifact retained during packaging')
    require(verify_parents(cfg) == (parent_counts, parent_inventories), 'Parent inventory changed during packaging')
    documentation = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(),
        independent_review=review, document_snapshot_hashes=hashes, figure_hashes=figures,
        figures_visually_reviewed_by=reviewers, original_artifacts_unchanged=True,
        qualified_parent_file_counts=parent_counts, local_and_portable_assessment_links_pass=True,
        frozen_scientific_file_count=len(frozen), new_integrations=0, new_root_searches=0,
        scope='Postprocessing only. All original artifacts and registered parent-manifest files remain '
              'unchanged. Portable assessment links resolve within the study collection. Exactly reviewed '
              'five-document snapshots retain original bytes. No result is relabeled as a developmental history.')
    write_new(root / 'documentation_review.json', documentation)
    files = inventory(root, excluded={'manifest.json'})
    write_new(root / 'manifest.json', dict(version='endogenous-identity-archive-v1', files=files,
        scope='SHA256 inventory of every archive file except this manifest itself. All registered parent '
              'pins and every file in their pinned manifests remain separately immutable.'))
    verify_files(root, files, 'Final archive file')
    require(set(files) == set(inventory(root, excluded={'manifest.json'})), 'Final manifest coverage changed')
    verify_files(root, original, 'Final original production artifact')
    verify_files(repo, frozen, 'Final live scientific source')
    require(verify_parents(cfg) == (parent_counts, parent_inventories), 'Parent inventory changed after manifest')
    for filename in ['documentation_review.json', 'manifest.json']:
        copy_exact(root / filename, archive / filename)
    return dict(passed=True, inventoried_files=len(files), parent_files_unchanged=parent_counts,
        document_snapshot_count=len(hashes), frozen_scientific_file_count=len(frozen),
        documentation_review_sha256=sha(root / 'documentation_review.json'),
        manifest_sha256=sha(root / 'manifest.json'), new_integrations=0, new_root_searches=0)


if __name__ == '__main__':
    print(json.dumps(package()))
