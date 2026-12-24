"""Archive the reviewed assessment; no integrations or scientific changes."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil


REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-local-formation-v1')
ARCHIVE = Path(__file__).resolve().parent
DOCUMENTS = [
    'README.md', 'docs/current_state.md', 'docs/results_ledger.md',
    'docs/lab_notebook.md', 'docs/growing_local_formation_assessment.md',
]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def missing_links(path):
    missing = []
    for label, url in re.findall(r'\[([^\]]+)\]\(([^)]+)\)', path.read_text()):
        if not url.startswith(('http:', 'https:', '#')) and not (path.parent / url).exists():
            missing.append(dict(label=label, target=url))
    return missing


def write_new(path, value):
    with path.open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False) + '\n')


def main():
    verified = json.loads((ROOT / 'verification.json').read_text())
    assert verified['passed']
    unchanged = all(sha(ROOT / name) == pin
                    for name, pin in verified['verified_artifacts'].items())
    assert unchanged, 'Original study artifacts changed after verification'
    originals = {}
    for name in DOCUMENTS:
        dest = ROOT / 'documents' / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        assert not dest.exists()
        shutil.copy2(REPO / name, dest)
        originals[name] = sha(REPO / name)
        assert sha(dest) == originals[name]

    assessment = (REPO / DOCUMENTS[-1]).read_text()
    replacements = {
        '(growing_local_formation_protocol.json)': '(registration.json)',
        '(growing_local_formation.md)': '(source/docs/growing_local_formation.md)',
        '(growing_local_uniform_spectrum.json)': '(source/docs/growing_local_uniform_spectrum.json)',
        '(growing_local_transport_preflight.json)': '(transport_preflight.json)',
        '(growing_profile_formation_assessment.md)': '(../growing-profile-formation-v1/assessment.md)',
        '(../archive/study-launches/2026-11-14-growing-local-formation/verification.json)': '(verification.json)',
        '(../archive/study-launches/2026-11-14-growing-local-formation/)': '(./)',
        '(images/growing-local-formation-effects.png)': '(growing-local-formation-effects.png)',
        '(images/growing-local-formation-profiles.png)': '(growing-local-formation-profiles.png)',
    }
    for old, new in replacements.items():
        assert old in assessment, old
        assessment = assessment.replace(old, new)
    with (ROOT / 'assessment.md').open('x') as stream:
        stream.write(assessment)
    figures = {}
    for kind in ['effects', 'profiles']:
        for suffix in ['png', 'svg']:
            name = f'growing-local-formation-{kind}.{suffix}'
            assert sha(ROOT / name) == sha(REPO / 'docs/images' / name)
            figures[name] = sha(ROOT / name)
    assert not missing_links(ROOT / 'assessment.md')
    assert not missing_links(REPO / DOCUMENTS[-1])
    shutil.copy2(__file__, ROOT / 'package.py')
    review = dict(
        passed=True, utc=datetime.now(timezone.utc).isoformat(),
        independent_reviewer='/root/identity_challenge_audit',
        independent_scientific_review='Approved; no material corrections. Counts, denominators, all five contrasts, numerical-table maxima and descriptive projection rates verified against qualified outputs. Individual daughter sensitivity, no local maintenance eligibility and coarse spatial limitation retained. No edits or integrations.',
        figures_visually_reviewed_by=['/root', '/root/identity_challenge_design'],
        original_study_artifacts_unchanged=unchanged,
        document_snapshot_hashes=originals, figure_hashes=figures,
        assessment_sha256=sha(ROOT / 'assessment.md'),
        local_assessment_links_pass=True, archived_assessment_links_pass=True,
        scope='Exact repository document snapshots retain repository-relative links; root assessment.md is the portable study-facing entry. Postprocessing and archival only; no new integrations, parameters or gates.',
    )
    write_new(ROOT / 'documentation_review.json', review)
    files = {str(p.relative_to(ROOT)): sha(p) for p in sorted(ROOT.rglob('*'))
             if p.is_file() and p.name != 'manifest.json'}
    manifest = dict(version='growing-local-formation-archive-v1', files=files,
                    scope='SHA256 inventory of all study files except this manifest; shared controls remain hash-pinned in their original root.')
    write_new(ROOT / 'manifest.json', manifest)
    assert all(sha(ROOT / name) == pin for name, pin in files.items())
    assert all(sha(ROOT / name) == pin
               for name, pin in verified['verified_artifacts'].items())
    for name in ['manifest.json', 'documentation_review.json']:
        shutil.copy2(ROOT / name, ARCHIVE / name)
    print(json.dumps(dict(passed=True, inventoried_files=len(files),
                          documentation_review_sha256=sha(ROOT / 'documentation_review.json'),
                          manifest_sha256=sha(ROOT / 'manifest.json'),
                          originals_unchanged=True, missing_assessment_links=0)))


if __name__ == '__main__':
    main()
