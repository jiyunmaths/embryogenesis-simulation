"""Package reviewed identity-memory evidence without new scientific solves.

Run only after qualification, replay/corruption verification, actual figure QA
and independent review of the exact final documents. The older 543-file source
archive is checked before and after packaging and is never modified.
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
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/intrinsic-memory-v1')
DOCS = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md',
        'docs/lab_notebook.md', 'docs/intrinsic_memory_assessment.md']
FIGURES = ['intrinsic-memory-profiles', 'intrinsic-memory-restoration',
           'intrinsic-memory-support-response']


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
            'Expected an archive-relative filename: '+name)
    return path


def verify_files(base, files, label):
    for name, expected in files.items():
        path = base/safe_relative(name)
        require(path.is_file() and sha(path) == expected,
                label+' changed: '+name)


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
    """Never overwrite a different artifact, including on a partial retry."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        require(sha(source) == sha(destination), 'Conflicting package destination: '+str(destination))
    else:
        shutil.copy2(source, destination)
    require(sha(source) == sha(destination), 'Copy hash mismatch: '+str(destination))


def write_new(path, value):
    with path.open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')


def portable_report(text):
    mappings = {
        'intrinsic_memory.md': 'source/docs/intrinsic_memory.md',
        'intrinsic_memory_protocol.json': 'registration.json',
        'intrinsic_memory_precheck.json': 'precheck.json',
        'local_profile_challenge_assessment.md': '../local-profile-challenge-accuracy-v1/assessment.md',
        '../archive/study-launches/2026-11-14-intrinsic-memory/assessment_metrics.json': 'assessment_metrics.json',
        '../archive/study-launches/2026-11-14-intrinsic-memory/verification.json': 'verification.json',
        '../archive/study-launches/2026-11-14-intrinsic-memory/': './',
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


def verify_source(cfg):
    parent = Path(cfg['source']['root'])
    verify_files(parent, cfg['source']['hashes'], 'Registered parent source')
    verify_files(Path(cfg['uniform_source']['root']), cfg['uniform_source']['hashes'],
                 'Registered uniform-progenitor source')
    inventory = read(parent/'manifest.json')['files']
    require(len(inventory) == 543, 'Expected the registered 543-file qualified source inventory')
    verify_files(parent, inventory, 'Parent manifest file')
    return len(inventory)


def main():
    cfg = read(ROOT/'registration.json')
    result = read(ROOT/'result.json')
    audit = read(ROOT/'independent_audit.json')
    verification = read(ROOT/'verification.json')
    review = read(ARCHIVE/'scientific_document_review.json')
    require(result['complete'] and result['numerical_pass'] and audit['qualified']
            and verification['passed'], 'Complete independently qualified and verified evidence required')
    verify_files(ROOT, verification['verified_artifacts'], 'Verified production artifact')
    require(review['approved'] and not review.get('issues', []), 'Independent scientific document review must approve without open issues')
    require(set(DOCS).issubset(review['reviewed_files']), 'Independent review must cover all five final document snapshots')
    verify_files(REPO, review['reviewed_files'], 'Exactly reviewed repository file')
    require(review.get('figures_visually_reviewed_by'), 'Actual figure QA reviewers must be recorded before packaging')
    precheck = read(ROOT/'precheck.json')
    require(precheck['passed'] and precheck['source_manifest_file_count'] == 543,
            'Qualified immutable-source precheck required')
    require(sha(ROOT/'precheck.json') == sha(ROOT/'source/docs/intrinsic_memory_precheck.json'),
            'Precheck receipt differs from its frozen scientific source')
    source_count = verify_source(cfg)
    frozen = read(ROOT/'sources.json')
    verify_files(ROOT/'source', frozen, 'Frozen scientific source')
    verify_files(REPO, frozen, 'Live scientific source')

    # All checks above precede packaging mutations. Sidecars retain their exact
    # reviewed bytes; snapshots of repository documents keep original links.
    for filename in ['assessment_metrics.json', 'verification.json']:
        if (ROOT/filename).exists():
            require(sha(ROOT/filename) == sha(ARCHIVE/filename), 'Different local/root receipt: '+filename)
        else:
            require((ARCHIVE/filename).is_file(), 'Required postprocessing receipt absent: '+filename)
    local_assessment = REPO/DOCS[-1]
    require(not missing_links(local_assessment), 'Broken repository assessment links: '+str(missing_links(local_assessment)))
    figures = {}
    for name in FIGURES:
        for extension in ['png', 'svg']:
            filename = f'{name}.{extension}'
            require(sha(ROOT/filename) == sha(REPO/'docs/images'/filename), 'Figure copies differ: '+filename)
            figures[filename] = sha(ROOT/filename)
    report = portable_report(local_assessment.read_text())
    required_links = {'source/docs/intrinsic_memory.md', 'registration.json', 'precheck.json',
                      '../local-profile-challenge-accuracy-v1/assessment.md',
                      'assessment_metrics.json', 'verification.json',
                      *(name+'.png' for name in FIGURES)}
    require(required_links.issubset(set(links(report))),
            'Portable assessment omits required evidence links: '+str(sorted(required_links-set(links(report)))))
    # Metrics may still be in the local archive; verify the prospective link
    # destinations after copying the exact study sidecars.
    for path in sorted(ARCHIVE.iterdir()):
        if path.is_file() and path.name not in ['manifest.json', 'documentation_review.json']:
            copy_exact(path, ROOT/path.name)
    hashes = {}
    for name in DOCS:
        destination = ROOT/'documents'/name
        copy_exact(REPO/name, destination)
        hashes[name] = sha(destination)
        require(hashes[name] == review['reviewed_files'][name], 'Snapshot differs from independent review: '+name)
    require(not (ROOT/'assessment.md').exists(), 'A portable assessment already exists; preserve the completed archive')
    with (ROOT/'assessment.md').open('x') as stream:
        stream.write(report)
    require(not missing_links(ROOT/'assessment.md'), 'Broken portable assessment links: '+str(missing_links(ROOT/'assessment.md')))

    documentation = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(),
        independent_review=review, document_snapshot_hashes=hashes, figure_hashes=figures,
        figures_visually_reviewed_by=review['figures_visually_reviewed_by'],
        original_artifacts_unchanged=True, qualified_parent_manifest_files=source_count,
        local_and_portable_assessment_links_pass=True,
        scope='Postprocessing only: no new solves, kinetics, cases or thresholds. Repository snapshots retain repository-relative links; root assessment.md is the portable entry within the pinned study collection.')
    write_new(ROOT/'documentation_review.json', documentation)
    manifest_path = ROOT/'manifest.json'
    inventory = {str(path.relative_to(ROOT)): sha(path) for path in sorted(ROOT.rglob('*'))
                 if path.is_file() and path != manifest_path}
    write_new(manifest_path, dict(version='intrinsic-memory-archive-v1', files=inventory,
        scope='SHA256 inventory of every file except this manifest itself. The separately archived 543-file qualified source remains immutable.'))
    verify_files(ROOT, inventory, 'Final archive file')
    verify_files(ROOT, verification['verified_artifacts'], 'Final verified production artifact')
    require(verify_source(cfg) == source_count, 'Parent source inventory changed during packaging')
    for name in ['documentation_review.json', 'manifest.json']:
        copy_exact(ROOT/name, ARCHIVE/name)
    print(json.dumps(dict(passed=True, inventoried_files=len(inventory),
        parent_files_unchanged=source_count, document_snapshot_count=len(hashes),
        documentation_review_sha256=sha(ROOT/'documentation_review.json'),
        manifest_sha256=sha(manifest_path))))


if __name__ == '__main__':
    main()
