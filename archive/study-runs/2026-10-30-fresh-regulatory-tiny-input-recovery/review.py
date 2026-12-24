"""Recovery provenance audit followed by the unchanged independent science audit."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

REPO=Path(__file__).resolve().parents[3]
HERE=Path(__file__).resolve().parent
OLD=HERE.with_name('2026-10-30-fresh-regulatory-tiny-input')
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-tiny-input')
RECOVERY=ROOT/'memory-recovery-20261030'
read=lambda f:json.loads(Path(f).read_text())


def sha(f):
    with Path(f).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def audit_internal(record,n,initial,reported_budget):
    assert record['internal_states_checked']==record['accepted_steps']+1
    assert record['internal_states_checked']>=1 and record['retained_internal_states']==1
    assert np.isfinite(record['minimum_amount']) and record['minimum_amount']>0
    y=np.array(record['worst_budget_state'])
    assert y.shape==(3*n+3,) and np.isfinite(y).all() and np.all(y[:-3]>0)
    P,B,U=y[-3:]
    budget=float(abs(y[2*n:3*n].sum()-initial-P+B+U)/max(1.,initial,abs(P),abs(B)+abs(U)))
    assert budget==record['max_budget'] and budget<=reported_budget+1e-18
    assert record['start']<=record['worst_budget_time']<=record['end']
    assert len(record['internal_trace_sha256'])==64
    return budget


def review():
    p=read(ROOT/'protocol.json');rp=read(RECOVERY/'protocol.json')
    assert sha(ROOT/'protocol.json')==rp['scientific_protocol_sha256']
    verified={}
    for manifest in (p,rp):
        for f,digest in manifest['pinned_sha256'].items():
            assert sha(f)==digest,f
            verified[f]=digest
    validation=read(HERE/'validation.json')
    assert validation['passed'] and sha(HERE/'validation.json')==rp['validation_sha256']
    for case in validation['cases']:
        for group in ('original_hashes','output_hashes'):
            for f,digest in case[group].items():
                assert sha(f)==digest,f
                verified[f]=digest
    checked=[]
    for job in rp['jobs']:
        folder=ROOT/job['key'];result=read(folder/'result.json');audit=read(folder/'stream-audit.json')
        assert result['complete'] and result['job']==job
        assert result['passed'],(job['key'],result['checks'])
        assert result['execution_adapter']['adapter_sha256']==sha(HERE/'worker.py')
        for f,digest in audit['sources'].items():assert sha(f)==digest,f
        for name,digest in result['files'].items():assert sha(folder/name)==digest
        history=read(Path(p['source'])/job['source']/'history.json')
        initial=float(np.array(history[0]['paths']['2']['amounts'])[0,2].sum())
        assert len(audit['epochs'])==32
        with np.load(folder/'native.npz') as z:
            for epoch,record in enumerate(audit['epochs']):
                t=z[f'times_{epoch}'];ids=z[f'ids_{epoch}']
                assert record['epoch']==epoch and record['native_knots']==len(t)
                assert record['start']==t[0] and record['end']==t[-1]
                audit_internal(record,len(ids),initial,result['errors']['budget'])
        assert audit['internal_states_checked']==sum(e['internal_states_checked'] for e in audit['epochs'])
        assert audit['max_internal_budget']==max(e['max_budget'] for e in audit['epochs'])
        assert audit['max_internal_budget']<p['limits']['continuous_budget']
        assert audit['minimum_internal_amount']==min(e['minimum_amount'] for e in audit['epochs'])
        assert np.array_equal(np.sum([e['counters'] for e in audit['epochs']],axis=0),
                              [result['nfev'],result['njev'],result['nlu']])
        checked.append(dict(key=job['key'],states=audit['internal_states_checked'],
            max_budget=audit['max_internal_budget'],peak_rss_kib=audit['peak_rss_kib'],
            result_sha256=sha(folder/'result.json'),stream_audit_sha256=sha(folder/'stream-audit.json')))
    assert len(checked)==6
    # The original auditor reconstructs all 16 records, all 31 birth maps,
    # the one impulse, all 24 solver pairs, and the scientific effect criteria.
    subprocess.run([sys.executable,str(OLD/'review.py')],cwd=REPO,check=True)
    report=dict(passed=True,recovery_protocol_sha256=sha(RECOVERY/'protocol.json'),
        original_review_sha256=sha(ROOT/'review.json'),verified_files=len(verified),
        internal_audits=checked,preserved_completed_cases=len(rp['preserved']),
        scope='Execution provenance and streamed internal checks; original numerical/scientific gates remain authoritative')
    (RECOVERY/'review.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':review()
