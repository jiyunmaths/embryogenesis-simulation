"""Archive the independently reviewed scientific report without new solves."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil


REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/division-mechanism-v1')
ARCHIVE = Path(__file__).resolve().parent
DOCS = ['README.md', 'docs/current_state.md', 'docs/results_ledger.md',
        'docs/lab_notebook.md', 'docs/division_mechanism_assessment.md']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def missing_links(path):
    return [target for _, target in re.findall(r'\[([^\]]+)\]\(([^)]+)\)', path.read_text())
            if not target.startswith(('https:', 'http:', '#'))
            and not (path.parent/target).exists()]


def write_new(path, value):
    with path.open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')


def main():
    verification = json.loads((ROOT/'verification.json').read_text())
    assert verification['passed']
    assert all(sha(ROOT/name) == pin for name, pin in verification['verified_artifacts'].items())
    hashes = {}
    for name in DOCS:
        destination = ROOT/'documents'/name
        destination.parent.mkdir(parents=True, exist_ok=True)
        assert not destination.exists()
        shutil.copy2(REPO/name, destination)
        hashes[name] = sha(destination)
        assert hashes[name] == sha(REPO/name)
    report = (REPO/DOCS[-1]).read_text()
    replacements = {
        '(division_mechanism_protocol.json)': '(registration.json)',
        '(division_mechanism.md)': '(source/docs/division_mechanism.md)',
        '(division_mechanism_operator_preflight.json)': '(operator_preflight.json)',
        '(growing_local_formation_assessment.md)': '(../growing-local-formation-v1/assessment.md)',
        '(../archive/study-launches/2026-11-14-division-mechanism/verification.json)': '(verification.json)',
        '(../archive/study-launches/2026-11-14-division-mechanism/assessment_metrics.json)': '(assessment_metrics.json)',
        '(../archive/study-launches/2026-11-14-division-mechanism/)': '(./)',
        '(images/division-mechanism-effects.png)': '(division-mechanism-effects.png)',
        '(images/division-mechanism-profiles.png)': '(division-mechanism-profiles.png)',
    }
    for old, new in replacements.items():
        assert old in report, old
        report = report.replace(old, new)
    with (ROOT/'assessment.md').open('x') as stream:
        stream.write(report)
    assert not missing_links(ROOT/'assessment.md')
    assert not missing_links(REPO/DOCS[-1])
    figures = {}
    for kind in ['effects', 'profiles']:
        for extension in ['png', 'svg']:
            name = f'division-mechanism-{kind}.{extension}'
            assert sha(ROOT/name) == sha(REPO/'docs/images'/name)
            figures[name] = sha(ROOT/name)
    shutil.copy2(__file__, ROOT/'package.py')
    review = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(),
                  independent_reviewer='/root/identity_challenge_audit',
                  independent_review=json.loads((ARCHIVE/'scientific_document_review.json').read_text()),
                  document_snapshot_hashes=hashes, figure_hashes=figures,
                  original_artifacts_unchanged=True,
                  figures_visually_reviewed_by=['/root', '/root/identity_challenge_design'],
                  local_and_archived_assessment_links_pass=True,
                  scope='Postprocessing only; no new integrations or acceptance limits. Repository snapshots retain repository-relative links; root assessment.md is the portable study entry.')
    assert review['independent_review']['approved']
    write_new(ROOT/'documentation_review.json', review)
    files = {str(p.relative_to(ROOT)): sha(p) for p in sorted(ROOT.rglob('*'))
             if p.is_file() and p.name != 'manifest.json'}
    write_new(ROOT/'manifest.json', dict(version='division-mechanism-archive-v1', files=files,
                                        scope='SHA256 inventory of all study files except this manifest. Reused source remains pinned in its original archive.'))
    assert all(sha(ROOT/name) == pin for name, pin in files.items())
    assert all(sha(ROOT/name) == pin for name, pin in verification['verified_artifacts'].items())
    for name in ['documentation_review.json', 'manifest.json']:
        shutil.copy2(ROOT/name, ARCHIVE/name)
    print(json.dumps(dict(passed=True, inventoried_files=len(files),
                          documentation_review_sha256=sha(ROOT/'documentation_review.json'),
                          manifest_sha256=sha(ROOT/'manifest.json'), originals_unchanged=True)))


if __name__ == '__main__':
    main()
