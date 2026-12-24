"""Saved-array confirmation audit, independent of the integration worker."""
from pathlib import Path
from datetime import datetime,timezone
from itertools import combinations
import hashlib
import json
import numpy as np
from scipy.optimize import brentq

REPO=Path(__file__).resolve().parents[3]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-reference-confirmation')
read=lambda f:json.loads(Path(f).read_text())


def sha(f):
    with Path(f).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def review():
    p=read(ROOT/'protocol.json');a=read(ROOT/'assessment.json');c=p['chemistry'];limits=p['limits'];pins={}
    def verify(file,expected=None):
        value=sha(file)
        if expected is not None:assert value==expected,str(file)
        pins[str(file)]=value
    for file,expected in p['pinned_sha256'].items():verify(file,expected)
    verify(ROOT/'protocol.json',a['protocol_sha256']);verify(ROOT/'assessment.json')
    source=Path(p['source']);prior=Path(p['previous']);prior_audit=read(prior/'review.json')
    assert not prior_audit['reference_recovery_passed'] and read(prior/'status.json')['state']=='failed_reviewed'
    assert read(source/'status.json')['state']=='failed' and a['complete']
    fine=[x for x in prior_audit['comparisons'] if x['first'].startswith('fine_') and x['second'].startswith('fine_')]
    assert len(fine)==28 and all(x['passed'] for x in fine)
    records=a['records'];assert len(records)==8 and len(p['jobs'])==4
    assert {r['result']['job']['key'] for r in records}=={x['key'] for x in p['jobs']}|{r['result']['job']['key'] for r in p['reused']}
    folder=source/'h1201_control_refined';history=read(folder/'history.json');events=read(folder/'events.json');mechanics=read(folder/'mechanical-events.json')
    assert len(history)==161 and len(events)==len(mechanics)==31
    original=np.array(history[0]['paths']['2']['amounts'])[0];assert original.shape==(3,1)
    initial_ligand=original[2].sum()
    nstar=brentq(lambda n:c['alpha']/(1+(n*n/(c['K']**2*(1+n*n)))**2)-n,1e-12,c['alpha'])
    gstar=nstar/(1+nstar*nstar);nscale=c['alpha']/(1+(2*c['K'])**-4)
    thresholds=tuple(history[0]['profiles'])
    def classify(y,name):
        lo,hi=map(float,name.split('/'));n,g,_=y
        return np.where((n>hi*nscale)&(g<gstar),1,np.where((n<lo*nscale)&(g>gstar),-1,0))
    samples=[dict(time=h['time'],ids=h['ids'],values=np.array(h['paths']['2']['concentrations'])[0],observation=i) for i,h in enumerate(history)]
    for e in events:
        for side in ('before','after'):
            v=np.array(e['volumes_'+side]);y=np.array(e['paths']['2'][side])[0]/np.stack((v,v,c['eta']*v))
            samples.append(dict(time=e['time'],ids=e['ids_'+side],values=y,observation=None))
    archives=[];tables=[];stats=[];previous=[None]*8;histories=[[] for _ in range(8)];mother_labels=[{name:[] for name in thresholds} for _ in range(8)]
    for record in records:
        out=Path(record['folder']);result=record['result'];assert result['job']['clock']=='refined'
        verify(out/'result.json');assert read(out/'result.json')==result
        for name,digest in result['files'].items():verify(out/name,digest)
        archives.append(np.load(out/'native.npz'));tables.append(read(out/'samples.json'))
        stats.append(dict(online=0.,budget=0.,event=0.,birth=0.,volume=0.,sample_error=0.,matched=0))
    maxima={(i,j):dict(max_log=-1.) for i,j in combinations(range(8),2)};label_differences=[]
    with np.load(folder/'native-geometry.npz') as geometry:
        for epoch in range(32):
            t=geometry[f'times_{epoch}'];ids=geometry[f'ids_{epoch}'];v=geometry[f'volumes_{epoch}'];n=len(ids)
            assert n==epoch+1 and np.all(v>0) and np.all(np.diff(t)>0)
            scaling=np.concatenate((v,v,c['eta']*v),axis=1);states=[]
            matches=[s for s in samples if s['ids']==ids.tolist()]
            for k,z in enumerate(archives):
                np.testing.assert_array_equal(z[f'times_{epoch}'],t);np.testing.assert_array_equal(z[f'ids_{epoch}'],ids)
                values=z[f'amount_states_{epoch}'];assert values.shape==(len(t),3*n+3)
                assert np.isfinite(values).all() and np.all(values[:,:-3]>0)
                states.append(values[:,:-3]);m=stats[k]
                P,B,U=values[:,-3:].T;den=np.maximum(1.,np.maximum(initial_ligand,np.maximum(abs(P),abs(B)+abs(U))))
                m['budget']=max(m['budget'],float((abs(values[:,2*n:3*n].sum(1)-initial_ligand-P+B+U)/den).max()))
                if epoch==0:np.testing.assert_array_equal(values[0],np.r_[original.ravel(),0.,0.,0.])
                else:
                    e=events[epoch-1];me=mechanics[epoch-1];old=previous[k];nv=n-1
                    assert e['time']==me['time']==t[0] and e['ids_after']==ids.tolist()
                    np.testing.assert_array_equal(e['volumes_after'],v[0])
                    T=np.zeros((n,nv));children=me['children'];child_v=v[0,[list(ids).index(x) for x in children]];f=child_v[0]/child_v.sum()
                    for j,cell in enumerate(ids):
                        if cell in children:T[j,e['ids_before'].index(e['parent'])]=(f,1-f)[children.index(cell)]
                        else:T[j,e['ids_before'].index(cell)]=1.
                    np.testing.assert_array_equal(T,e['transfer'])
                    before=old[:3*nv].reshape(3,nv);after=before@T.T
                    np.testing.assert_allclose(values[0,:3*n].reshape(3,n),after,rtol=0,atol=1e-15)
                    np.testing.assert_array_equal(values[0,-3:],old[-3:])
                    m['event']=max(m['event'],float((abs(after.sum(1)-before.sum(1))/np.maximum(1.,abs(before.sum(1)))).max()))
                    old_v=np.array(e['volumes_before']);before_c=before/np.stack((old_v,old_v,c['eta']*old_v));after_c=after/np.stack((v[0],v[0],c['eta']*v[0]))
                    m['birth']=max(m['birth'],float(abs(np.log(after_c)-np.log(before_c@(T>0).T)).max()))
                    m['volume']=max(m['volume'],float(abs(T@old_v/v[0]-1).max()))
                    for name in ('q','u'):
                        np.testing.assert_allclose(T@e[name+'_before'],e[name+'_after'],rtol=0,atol=1e-13)
                    for name in thresholds:mother_labels[k][name].append(int(classify(before_c,name)[e['ids_before'].index(e['parent'])]))
                for sample in matches:
                    ix=int(np.argmin(abs(t-sample['time'])));assert abs(t[ix]-sample['time'])<1e-9
                    y=(values[ix,:-3]/scaling[ix]).reshape(3,n)
                    m['online']=max(m['online'],float(abs(np.log(y)-np.log(sample['values'])).max()))
                    saved=tables[k][m['matched']];assert saved['time']==sample['time'] and saved['ids']==sample['ids']
                    m['sample_error']=max(m['sample_error'],float(abs(y-np.array(saved['concentrations'])).max()),float(abs(values[ix,-3:]-saved['budget']).max()))
                    if sample['observation'] is not None:
                        profiles={name:classify(y,name).tolist() for name in thresholds}
                        histories[k].append(dict(time=sample['time'],profiles=profiles,sd=float(np.log(y[0]).std())))
                        for name,labels in profiles.items():
                            if labels!=history[sample['observation']]['profiles'][name]:label_differences.append(dict(job=records[k]['result']['job']['key'],time=sample['time'],threshold=name))
                    m['matched']+=1
                previous[k]=values[-1].copy()
            for (i,j),maximum in maxima.items():
                errors=abs(np.log(states[i])-np.log(states[j]));ii,jj=np.unravel_index(errors.argmax(),errors.shape)
                if errors[ii,jj]>maximum['max_log']:maximum.update(max_log=float(errors[ii,jj]),time=float(t[ii]),epoch=epoch,species=('N','G','F')[jj//n],cell_id=int(ids[jj%n]))
    for archive in archives:archive.close()
    results=[]
    for k,m in enumerate(stats):
        assert m['matched']==223 and m['sample_error']<1e-13
        for name in ('online','budget','birth','volume'):assert abs(m[name]-records[k]['result']['errors'][name])<1e-12
        checks={name:m[name]<limits[bound] for name,bound in [('online','online_reference_log'),('budget','continuous_budget'),('event','event_budget'),('birth','birth_log'),('volume','event_volume_adjustment')]}
        h=sorted(histories[k],key=lambda row:row['time']);assert len(h)==161
        formation={}
        for name in thresholds:
            onset=confirmation=start=None
            for row in h:
                labels=row['profiles'][name]
                if 1 in labels and -1 in labels:
                    if start is None:start=row['time']
                    if onset is None and row['time']-start>=1-1e-12:onset,confirmation=start,row['time']
                else:start=None
            formation[name]=dict(first_sustained_onset=onset,confirmed_at=confirmation,final_counts={str(x):h[-1]['profiles'][name].count(x) for x in (-1,0,1)},resolved_mothers=sum(x!=0 for x in mother_labels[k][name]))
        results.append(dict(job=records[k]['result']['job'],passed=all(checks.values()),checks=checks,errors=m,formation=formation,final_sd=h[-1]['sd']))
    reported={tuple(sorted((x['first'],x['second']))):x for x in a['comparisons']};pairs=[]
    for (i,j),maximum in maxima.items():
        key=tuple(sorted((records[i]['result']['job']['key'],records[j]['result']['job']['key'])))
        assert abs(maximum['max_log']-reported[key]['max_log'])<1e-12
        pairs.append(dict(first=key[0],second=key[1],passed=maximum['max_log']<limits['solver_log'],**maximum))
    assert len(pairs)==28
    passed=all(x['passed'] for x in results+pairs);assert passed==a['passed']
    gpu_pair=read(source/'pairs/control.json')
    outcome=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),review_integrity_passed=True,reference_confirmation_passed=passed,
        scoped_aggregate_trajectory_accepted=passed and gpu_pair['passed'],cell_specific_trajectory_qualified=False,
        original_failed_studies_unchanged=True,independent_histories=[1201],branch='control',new_integrations=4,reused_refined_integrations=4,
        reused_fine_passing_comparisons=28,native_comparisons=28,results=results,comparisons=pairs,
        max_pair_log=max(x['max_log'] for x in pairs),max_online_log=max(x['errors']['online'] for x in results),
        online_reference_threshold_differences=label_differences,profile_readout_agreement=not label_differences,
        scope='Bounded aggregate reference confirmation; prior physical/timestep and fine-geometry checks reused with pinned evidence; cell-specific, identity, inheritance and spatial scope limitations retained.',
        pinned_sha256=pins,verified_files=len(pins),script_sha256=sha(__file__))
    for file in (Path(__file__).with_name('review.json'),REPO/'docs/fresh_regulatory_reference_confirmation_assessment.json'):
        file.write_text(json.dumps(outcome,indent=2)+'\n')
    print(json.dumps({k:outcome[k] for k in ('reference_confirmation_passed','scoped_aggregate_trajectory_accepted','max_pair_log','max_online_log','verified_files','profile_readout_agreement')}))


if __name__=='__main__':review()
