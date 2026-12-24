"""Use the same audit, verifier and plots without overwriting prior figures."""
import json
import shutil
from common import ARCHIVE, REPO, ROOT, FIGURES, read, load_v1


def main():
    base = load_v1('postprocess.py'); base.ARCHIVE, base.ROOT, base.REPO = ARCHIVE, ROOT, REPO
    base.ENV = dict(base.ENV, PYTHONPATH=str(REPO), MPLCONFIGDIR='/tmp/independent-growing-identity-mpl')
    base.step('audit',['-m','benchmarks.stage_response.growing_identity_challenge_audit',str(ROOT)])
    shutil.copyfile(ROOT/'independent_audit.json', ARCHIVE/'independent_audit.json')
    result, audit, cfg = [read(ROOT/name) for name in ('result.json','independent_audit.json','registration.json')]
    if not (result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('Complete independently qualified evidence required')
    if cfg['cohort']['kind'] != 'independent' or result['new_independent_preparations'] != 24:
        raise ValueError('The independent cohort must retain 24 new chemical preparation units')
    (ROOT/'progress.json').write_text(json.dumps(dict(phase='qualified_complete',complete=True,
        independently_qualified=True,elapsed_seconds=result['elapsed_seconds']),indent=2)+'\n')
    base.step('verification',[str(ARCHIVE/'verify.py')])
    base.step('plot',[str(ARCHIVE/'plot.py'),str(ROOT)])
    for name in FIGURES:
        for ext in ('png','svg'):
            shutil.copyfile(ROOT/(name+'.'+ext),REPO/'docs/images'/(name+'.'+ext))
    print(json.dumps(dict(complete=True,independently_qualified=True,verification_pass=True,figures=3,
        new_chemical_preparations=24,new_developmental_histories=0)))


if __name__ == '__main__': main()
