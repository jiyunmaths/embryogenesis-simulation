"""Thin reuse of strict packaging after the independent cohort is qualified."""
import json
from pathlib import Path
from common import ARCHIVE, REPO, ROOT, V1_ROOT, FIGURES, read, load_v1, registration_paths


def package(root=ROOT, repo=REPO, archive=ARCHIVE):
    root, repo, archive = Path(root), Path(repo), Path(archive)
    base=load_v1('package.py');cfg=read(root/'registration.json');paths=registration_paths(cfg)
    parent=cfg['references']['growing_challenge'];manifest=read(V1_ROOT/'manifest.json')['files']
    unique=set(manifest)|set(parent['hashes'])
    settings=dict(documents=['README.md','docs/current_state.md','docs/results_ledger.md',
        'docs/lab_notebook.md','docs/independent_growing_identity_assessment.md'],figures=FIGURES,
        expected_parents={'fresh':(661,662),'feedback_recovery':(679,680),
                          'growing_challenge':(len(manifest),len(unique))},
        method=paths['method'],protocol=paths['protocol'],precheck=paths['precheck'],
        parent_assessments={
            'fresh_identity_assessment.md':'../fresh-identity-v1/assessment.md',
            'identity_feedback_recovery_assessment.md':'../identity-feedback-recovery-v1/assessment.md',
            'growing_identity_challenge_assessment.md':'../growing-identity-challenge-v1/assessment.md',
            'growing_identity_challenge.md':'../growing-identity-challenge-v1/method.md'},
        scope='Fixed-kinetics independent replication in 24 new chemical preparation streams; descendants, '
              'clocks and solvers are not additional replicates. This is a changing compartment graph, '
              'not new zygote histories, physical 3D movement or biological cell identity.')
    return base.package(root=root,repo=repo,archive=archive,settings=settings)


if __name__ == '__main__': print(json.dumps(package()))
