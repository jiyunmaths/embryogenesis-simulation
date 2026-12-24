"""Bounded, independent full-history amount integration."""
import resource
import time
import numpy as np
from run import R,ROOT,HERE,REPO,write
from embryo.reference_streaming import reference_adapter
from reference import solve as reference_solve


def solve(branch,key):
    resource.setrlimit(resource.RLIMIT_AS,(12*1024**3,12*1024**3))
    root=ROOT/branch;p=R.read(root/'references/protocol.json')
    job=next(j for j in p['jobs'] if j['key']==key)
    history=R.read(root/job['source']/'history.json')
    ligand=float(np.array(history[0]['paths']['2']['amounts'])[0,2].sum())
    reports=[];begin=time.monotonic();folder=root/'references'/key
    def progress(epoch,t,audit):
        write(folder/'stream-progress.json',dict(epoch=epoch+1,epochs=job['event_count']+1,
            time=t,seconds=time.monotonic()-begin,updated_utc=R.now(),**audit))
    result=reference_solve(job,root,root/'references',reference_adapter(R,ligand,reports,progress))
    assert len(reports)==job['event_count']+1
    audit=dict(epochs=reports,internal_states_checked=sum(x['internal_states_checked'] for x in reports),
        max_internal_budget=max(x['max_budget'] for x in reports),
        minimum_internal_amount=min(x['minimum_amount'] for x in reports),
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        sources={str(f):R.sha(f) for f in (HERE/'worker.py',HERE/'reference.py',REPO/'embryo/reference_streaming.py')})
    assert audit['minimum_internal_amount']>0 and audit['max_internal_budget']<=result['errors']['budget']+1e-18
    write(folder/'stream-audit.json',audit)
    result['files']['stream-audit.json']=R.sha(folder/'stream-audit.json');write(folder/'result.json',result)
    if not result['passed']:raise FloatingPointError('Independent amount reference failed: '+key)
    print(dict(reference=key,seconds=result['seconds'],passed=True),flush=True)
    return result
