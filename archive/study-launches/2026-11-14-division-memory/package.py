"""Archive reviewed division-memory evidence without new scientific solves.

Requires the qualified numerical result, independent read-only repeat and
false-count challenge, exact five-document scientific review and actual figure
QA bound to the final image hashes.  Both registered parent archives remain
immutable.  Different existing destinations are never overwritten.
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
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/division-memory-v1')
DOCS = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md',
        'docs/lab_notebook.md', 'docs/division_memory_assessment.md']
FIGURES = ['division-memory-profiles', 'division-memory-criteria',
           'division-memory-cue-regeneration']
PARENT_COUNTS = {'source': 543, 'memory_reference': 2356}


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
    return json.loads(Path(path).read_text())


def safe_relative(name):
    path = Path(name)
    require(not path.is_absolute() and '..' not in path.parts,
            'Expected archive-relative filename: '+name)
    return path


def verify_files(base, files, label):
    for name, expected in files.items():
        path = base/safe_relative(name)
        require(path.is_file() and sha(path) == expected, label+' changed: '+name)


def links(text):
    return re.findall(r'!?\[[^\]]*\]\(([^)]+)\)', text)


def missing_links(path, text=None):
    missing = []
    for target in links(path.read_text() if text is None else text):
        if target.startswith(('https:', 'http:', 'mailto:', '#')):
            continue
        filename = unquote(target.split('#', 1)[0].strip('<>'))
        if filename and not (path.parent/filename).exists():
            missing.append(target)
    return missing


def copy_exact(source, destination):
    """Preserve different files on partial retries instead of overwriting them."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        require(sha(source) == sha(destination), 'Conflicting archive destination: '+str(destination))
    else:
        shutil.copy2(source, destination)
    require(sha(source) == sha(destination), 'Copy hash mismatch: '+str(destination))


def write_new(path, value):
    with path.open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')


def portable_report(text):
    mappings = {
        'division_memory.md': 'source/docs/division_memory.md',
        'division_memory_protocol.json': 'registration.json',
        'division_memory_precheck.json': 'precheck.json',
        'intrinsic_memory_assessment.md': '../intrinsic-memory-v1/assessment.md',
        '../archive/study-launches/2026-11-14-division-memory/assessment_metrics.json': 'assessment_metrics.json',
        '../archive/study-launches/2026-11-14-division-memory/verification.json': 'verification.json',
        '../archive/study-launches/2026-11-14-division-memory/': './',
    }
    for name in FIGURES:
        for extension in ['png', 'svg']:
            mappings[f'images/{name}.{extension}'] = f'{name}.{extension}'
    def replace(match):
        original = match.group(1)
        target, separator, anchor = original.partition('#')
        replacement = mappings.get(target, target)
        return match.group(0).replace(original, replacement+(separator+anchor if separator else ''), 1)
    return re.sub(r'!?\[[^\]]*\]\(([^)]+)\)', replace, text)


def verify_parents(cfg):
    counts = {}
    for name, expected_count in PARENT_COUNTS.items():
        parent = Path(cfg[name]['root'])
        verify_files(parent, cfg[name]['hashes'], 'Registered '+name)
        inventory = read(parent/'manifest.json')['files']
        require(len(inventory) == expected_count, 'Changed parent inventory size: '+name)
        verify_files(parent, inventory, name+' manifest file')
        counts[name] = len(inventory)
    return counts


def main():
    cfg = read(ROOT/'registration.json')
    result = read(ROOT/'result.json')
    audit = read(ROOT/'independent_audit.json')
    verification = read(ROOT/'verification.json')
    review = read(ARCHIVE/'scientific_document_review.json')
    require(result['complete'] and result['numerical_pass'] and audit['qualified']
            and verification['passed'], 'Complete independently qualified and verified evidence required')
    for key in ['repeated_checks_identical', 'repeat_qualified', 'false_count_rejected',
                'specific_false_count_detected', 'temporary_report_restored_exactly',
                'original_artifacts_unchanged', 'original_inventory_coverage_unchanged',
                'preflight_and_production_sources_identical']:
        require(verification.get(key) is True, 'Required read-only verification missing: '+key)
    require(verification['new_integrations'] == 0, 'Verification must not add scientific solves')
    verify_files(ROOT, verification['verified_artifacts'], 'Verified production artifact')
    require(review['approved'] and not review.get('issues', []) and review.get('evidence_qualified'),
            'Independent scientific review must approve qualified evidence without open issues')
    require(set(DOCS) == set(review['reviewed_files']), 'Independent review must cover exactly the five final documents')
    verify_files(REPO, review['reviewed_files'], 'Exactly reviewed repository document')
    for filename, key in [('registration.json', 'registration_sha256'), ('result.json', 'result_sha256'),
                          ('independent_audit.json', 'independent_audit_sha256'),
                          ('verification.json', 'verification_sha256')]:
        require(review.get(key) == sha(ROOT/filename), 'Scientific review uses different evidence: '+filename)
    reviewers = review.get('figures_visually_reviewed_by')
    require(isinstance(reviewers, list) and reviewers and all(isinstance(v, str) and v for v in reviewers),
            'Actual final figure QA reviewers must be recorded')
    required_figures = {name+'.'+extension for name in FIGURES for extension in ['png', 'svg']}
    require(set(review.get('figure_hashes', {})) == required_figures,
            'Scientific review must bind actual figure QA to all six final PNG/SVG hashes')
    verify_files(ROOT, review['figure_hashes'], 'Exactly reviewed final figure')
    precheck = read(ROOT/'precheck.json')
    require(precheck['passed'] and precheck['manifest_file_counts'] == PARENT_COUNTS,
            'Qualified source-only precheck with both immutable inventories required')
    require(sha(ROOT/'precheck.json') == sha(ROOT/'source/docs/division_memory_precheck.json'),
            'Precheck differs from its frozen scientific receipt')
    parent_counts = verify_parents(cfg)
    frozen = read(ROOT/'sources.json')
    verify_files(ROOT/'source', frozen, 'Frozen scientific source')
    verify_files(REPO, frozen, 'Live scientific source')

    # Validate all prospective copies before any archive mutations.
    for filename in ['assessment_metrics.json', 'verification.json']:
        require((ARCHIVE/filename).is_file(), 'Required postprocessing receipt absent: '+filename)
        if (ROOT/filename).exists():
            require(sha(ROOT/filename) == sha(ARCHIVE/filename), 'Different local/root receipt: '+filename)
    local_assessment = REPO/DOCS[-1]
    require(not missing_links(local_assessment), 'Broken repository assessment links: '+str(missing_links(local_assessment)))
    figures = {}
    for filename in sorted(required_figures):
        require(sha(ROOT/filename) == sha(REPO/'docs/images'/filename), 'Figure copies differ: '+filename)
        figures[filename] = sha(ROOT/filename)
    report = portable_report(local_assessment.read_text())
    required_links = {'source/docs/division_memory.md', 'registration.json', 'precheck.json',
                      '../intrinsic-memory-v1/assessment.md', 'assessment_metrics.json', 'verification.json',
                      *(name+'.png' for name in FIGURES)}
    require(required_links.issubset(set(links(report))),
            'Portable assessment omits evidence links: '+str(sorted(required_links-set(links(report)))))
    copies = [(path, ROOT/path.name) for path in sorted(ARCHIVE.iterdir()) if path.is_file()
              and path.name not in ['manifest.json', 'documentation_review.json']]
    copies += [(REPO/name, ROOT/'documents'/name) for name in DOCS]
    for source, destination in copies:
        require(not destination.exists() or sha(source) == sha(destination),
                'Conflicting prospective archive copy: '+str(destination))
    for filename in ['assessment.md', 'documentation_review.json', 'manifest.json']:
        require(not (ROOT/filename).exists(), 'Completed archive artifact already exists: '+filename)

    for source, destination in copies:
        copy_exact(source, destination)
    hashes = {name: sha(ROOT/'documents'/name) for name in DOCS}
    require(hashes == review['reviewed_files'], 'Document snapshots differ from independent review')
    with (ROOT/'assessment.md').open('x') as stream:
        stream.write(report)
    require(not missing_links(ROOT/'assessment.md'), 'Broken portable assessment links: '+str(missing_links(ROOT/'assessment.md')))
    documentation = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(),
        independent_review=review, document_snapshot_hashes=hashes, figure_hashes=figures,
        figures_visually_reviewed_by=reviewers, original_artifacts_unchanged=True,
        qualified_parent_manifest_file_counts=parent_counts,
        local_and_portable_assessment_links_pass=True,
        scope='Postprocessing only: no new solves, kinetics, cases or thresholds. The entry assessment.md uses portable paths within the registered study collection. Exact reviewed repository snapshots retain their original links. Both parent archives remain immutable.')
    write_new(ROOT/'documentation_review.json', documentation)
    manifest = ROOT/'manifest.json'
    inventory = {str(path.relative_to(ROOT)): sha(path) for path in sorted(ROOT.rglob('*'))
                 if path.is_file() and path != manifest}
    write_new(manifest, dict(version='division-memory-archive-v1', files=inventory,
        scope='SHA256 inventory of every file except this manifest itself. Registered source543 and memory-reference2356 archives remain separately pinned and immutable.'))
    verify_files(ROOT, inventory, 'Final archive file')
    verify_files(ROOT, verification['verified_artifacts'], 'Final verified production artifact')
    require(verify_parents(cfg) == parent_counts, 'Parent inventory changed during packaging')
    for filename in ['documentation_review.json', 'manifest.json']:
        copy_exact(ROOT/filename, ARCHIVE/filename)
    print(json.dumps(dict(passed=True, inventoried_files=len(inventory),
        parent_files_unchanged=parent_counts, document_snapshot_count=len(hashes),
        documentation_review_sha256=sha(ROOT/'documentation_review.json'),
        manifest_sha256=sha(manifest))))


if __name__ == '__main__':
    main()
