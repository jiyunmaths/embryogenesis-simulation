"""Archive the reviewed scientific assessment and verify its complete inventory."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/local-profile-challenge-accuracy-v1')
DOCS = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md',
        'docs/lab_notebook.md', 'docs/local_profile_challenge_assessment.md']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def missing_links(path):
    return [target for _, target in re.findall(r'\[([^\]]+)\]\(([^)]+)\)', path.read_text())
            if not target.startswith(('https:', 'http:', '#')) and not (path.parent/target).exists()]


def write_new(path, value):
    with path.open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')


def main():
    verification = json.loads((ROOT/'verification.json').read_text())
    audit = json.loads((ROOT/'independent_audit.json').read_text())
    assert verification['passed'] and audit['qualified']
    assert all(sha(ROOT/name) == pin for name, pin in verification['verified_artifacts'].items())
    for name in ['report_details.py', 'descriptive_details.json', 'details.log']:
        assert not (ROOT/name).exists()
        shutil.copy2(ARCHIVE/name, ROOT/name)
    hashes = {}
    for name in DOCS:
        destination = ROOT/'documents'/name
        destination.parent.mkdir(parents=True, exist_ok=True)
        assert not destination.exists()
        shutil.copy2(REPO/name, destination)
        hashes[name] = sha(destination)
    report = (REPO/DOCS[-1]).read_text()
    replacements = {
        '(local_profile_challenge.md)': '(source/docs/local_profile_challenge.md)',
        '(local_profile_challenge_accuracy.md)': '(source/docs/local_profile_challenge_accuracy.md)',
        '(local_profile_challenge_protocol.json)': '(source/docs/local_profile_challenge_protocol.json)',
        '(local_profile_challenge_accuracy_protocol.json)': '(registration.json)',
        '(local_profile_challenge_preflight.json)': '(source_preflight.json)',
        '(growing_local_formation_assessment.md)': '(../growing-local-formation-v1/assessment.md)',
        '(formed_profile_challenge_assessment.md)': '(../formed-profile-challenge-v1/assessment-source/formed_profile_challenge_assessment.md)',
        '(../archive/study-launches/2026-11-14-local-profile-challenge-accuracy/assessment_metrics.json)': '(assessment_metrics.json)',
        '(../archive/study-launches/2026-11-14-local-profile-challenge-accuracy/verification.json)': '(verification.json)',
        '(../archive/study-launches/2026-11-14-local-profile-challenge-accuracy/descriptive_details.json)': '(descriptive_details.json)',
        '(../archive/study-launches/2026-11-14-local-profile-challenge/failure_assessment.json)': '(../local-profile-challenge-v1/failure_assessment.json)',
    }
    for kind in ['targets', 'outcomes', 'network']:
        replacements[f'(images/local-profile-challenge-{kind}.png)'] = f'(local-profile-challenge-{kind}.png)'
    for old, new in replacements.items():
        if old in report:
            report = report.replace(old, new)
    with (ROOT/'assessment.md').open('x') as stream:
        stream.write(report)
    assert not missing_links(ROOT/'assessment.md'), missing_links(ROOT/'assessment.md')
    assert not missing_links(REPO/DOCS[-1]), missing_links(REPO/DOCS[-1])
    figures = {}
    for kind in ['targets', 'outcomes', 'network']:
        for extension in ['png', 'svg']:
            name = f'local-profile-challenge-{kind}.{extension}'
            assert sha(ROOT/name) == sha(REPO/'docs/images'/name)
            figures[name] = sha(ROOT/name)
    review = json.loads((ARCHIVE/'scientific_document_review.json').read_text())
    assert review['approved']
    assert all(sha(REPO/name) == pin for name, pin in review['reviewed_files'].items())
    shutil.copy2(__file__, ROOT/'package.py')
    for name in ['audit.log', 'verification.log', 'description.log', 'plot.log', 'scientific_document_review.json']:
        shutil.copy2(ARCHIVE/name, ROOT/name)
    outcome = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(), independent_review=review,
                   document_snapshot_hashes=hashes, figure_hashes=figures,
                   figures_visually_reviewed_by=['/root', '/root/identity_challenge_design'],
                   original_artifacts_unchanged=True, local_and_portable_assessment_links_pass=True,
                   scope='Postprocessing only. Original failed study remains unchanged; repository snapshots retain repository-relative links.')
    write_new(ROOT/'documentation_review.json', outcome)
    files = {str(p.relative_to(ROOT)): sha(p) for p in sorted(ROOT.rglob('*')) if p.is_file() and p.name != 'manifest.json'}
    write_new(ROOT/'manifest.json', dict(version='local-profile-challenge-accuracy-archive-v1', files=files,
                                        scope='SHA256 inventory of every file except this manifest. Original failed study remains separately archived.'))
    assert all(sha(ROOT/name) == pin for name, pin in files.items())
    assert all(sha(ROOT/name) == pin for name, pin in verification['verified_artifacts'].items())
    original_spec = json.loads((ROOT/'registration.json').read_text())['accuracy_original']
    original = Path(original_spec['root'])
    assert all(sha(original/name) == pin for name, pin in original_spec['hashes'].items())
    original_inventory = json.loads((original/'manifest.json').read_text())['files']
    assert all(sha(original/name) == pin for name, pin in original_inventory.items())
    for name in ['documentation_review.json', 'manifest.json']:
        shutil.copy2(ROOT/name, ARCHIVE/name)
    print(json.dumps(dict(passed=True, inventoried_files=len(files), original_files_unchanged=len(original_inventory),
                          manifest_sha256=sha(ROOT/'manifest.json'))))


if __name__ == '__main__':
    main()
