"""Independently reconstruct the CPU recovery checks from saved arrays."""
from pathlib import Path
from datetime import datetime,timezone
from itertools import combinations
import hashlib
import json

import numpy as np
from scipy.optimize import brentq

REPO=Path(__file__).resolve().parents[3]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-reference-recovery')
SOURCE=ROOT.with_name('fresh-regulatory-pilot')
read=lambda f:json.loads(Path(f).read_text())


def sha(p):
    with Path(p).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def review():
    p=read(ROOT/'protocol.json');assessment=read(ROOT/'assessment.json');c=p['chemistry'];lim=p['limits'];pins={}
    def verify(path,expected=None):
        actual=sha(path)
        if expected is not None:assert actual==expected,str(path)
        pins[str(path)]=actual
    for file,expected in p['pinned_sha256'].items():verify(file,expected)
    verify(ROOT/'protocol.json',assessment['protocol_sha256']);verify(ROOT/'assessment.json')
    assert read(SOURCE/'status.json')['state']=='failed'
    assert assessment['complete'] and len(assessment['results'])==len(p['jobs'])==16
    assert {r['job']['key'] for r in assessment['results']}=={j['key'] for j in p['jobs']}
    nstar=brentq(lambda n:c['alpha']/(1+(n*n/(c['K']**2*(1+n*n)))**2)-n,1e-12,c['alpha'])
    gstar=nstar/(1+nstar*nstar);scale=c['alpha']/(1+(2*c['K'])**-4)
    def labels(y,threshold):
        lo,hi=map(float,threshold.split('/'));n,g,_=y
        return np.where((n>hi*scale)&(g<gstar),1,np.where((n<lo*scale)&(g>gstar),-1,0))
    reviews=[];pairs=[];threshold_differences=[]
    reported={tuple(sorted((x['first'],x['second']))):x for x in assessment['comparisons']}
    for clock in ('fine','refined'):
        rows=sorted((x for x in assessment['results'] if x['job']['clock']==clock),key=lambda x:x['job']['key'])
        folder=SOURCE/f'h1201_control_{clock}';history=read(folder/'history.json');events=read(folder/'events.json')
        mechanics=read(folder/'mechanical-events.json');n0=len(history[0]['ids']);assert n0==1
        initial=np.array(history[0]['paths']['2']['amounts'])[0];ligand=initial[2].sum()
        records=[dict(time=h['time'],ids=h['ids'],values=np.array(h['paths']['2']['concentrations'])[0],observation=i) for i,h in enumerate(history)]
        for e in events:
            for side in ('before','after'):
                v=np.array(e['volumes_'+side]);values=np.array(e['paths']['2'][side])[0]/np.stack((v,v,c['eta']*v))
                records.append(dict(time=e['time'],ids=e['ids_'+side],values=values,observation=None))
        archives=[];metrics=[];previous=[None]*8;sample_tables=[];reference_histories=[[] for _ in rows]
        for row in rows:
            out=ROOT/row['job']['key'];verify(out/'result.json')
            assert read(out/'result.json')==row
            for f,digest in row['files'].items():verify(out/f,digest)
            archives.append(np.load(out/'native.npz'));sample_tables.append(read(out/'samples.json'))
            metrics.append(dict(online=0.,budget=0.,event=0.,birth=0.,volume=0.,sample_error=0.,matched=0))
        maxima={(i,j):dict(max_log=-1.) for i,j in combinations(range(8),2)}
        with np.load(folder/'native-geometry.npz') as geometry:
            for epoch in range(32):
                t=geometry[f'times_{epoch}'];ids=geometry[f'ids_{epoch}'];v=geometry[f'volumes_{epoch}'];n=len(ids)
                assert n==epoch+1 and np.all(v>0) and np.all(np.diff(t)>0)
                scaling=np.concatenate((v,v,c['eta']*v),axis=1);arrays=[]
                indices=[r for r in records if r['ids']==ids.tolist()]
                for k,archive in enumerate(archives):
                    np.testing.assert_array_equal(archive[f'times_{epoch}'],t);np.testing.assert_array_equal(archive[f'ids_{epoch}'],ids)
                    a=archive[f'amount_states_{epoch}'];assert a.shape==(len(t),3*n+3)
                    assert np.isfinite(a).all() and np.all(a[:,:-3]>0)
                    arrays.append(a[:,:-3]);m=metrics[k]
                    P,B,U=a[:,-3:].T;den=np.maximum(1.,np.maximum(ligand,np.maximum(abs(P),abs(B)+abs(U))))
                    m['budget']=max(m['budget'],float((abs(a[:,2*n:3*n].sum(1)-ligand-P+B+U)/den).max()))
                    if epoch==0:
                        np.testing.assert_array_equal(a[0],np.r_[initial.ravel(),0.,0.,0.])
                    else:
                        e=events[epoch-1];me=mechanics[epoch-1];before=previous[k];nv=len(e['ids_before'])
                        assert e['ids_before']==me['ids_before'] and e['ids_after']==ids.tolist()
                        assert e['time']==me['time']==t[0]
                        T=np.zeros((n,nv));children=me['children'];after_v=np.array(e['volumes_after'])
                        vv=after_v[[e['ids_after'].index(child) for child in children]];fraction=vv[0]/vv.sum()
                        for j,cell in enumerate(ids):
                            if cell in children:T[j,e['ids_before'].index(e['parent'])]=(fraction,1-fraction)[children.index(cell)]
                            else:T[j,e['ids_before'].index(cell)]=1.
                        np.testing.assert_array_equal(T,e['transfer'])
                        expected=before[:3*nv].reshape(3,nv)@T.T
                        np.testing.assert_allclose(a[0,:3*n].reshape(3,n),expected,rtol=0,atol=1e-15)
                        np.testing.assert_array_equal(a[0,-3:],before[-3:])
                        m['event']=max(m['event'],float((abs(expected.sum(1)-before[:3*nv].reshape(3,nv).sum(1))/np.maximum(1.,abs(before[:3*nv].reshape(3,nv).sum(1)))).max()))
                        vold=np.array(e['volumes_before']);old=before[:3*nv].reshape(3,nv)/np.stack((vold,vold,c['eta']*vold))
                        new=expected/np.stack((v[0],v[0],c['eta']*v[0]))
                        m['birth']=max(m['birth'],float(abs(np.log(new)-np.log(old@(T>0).T)).max()))
                        m['volume']=max(m['volume'],float(abs(T@vold/v[0]-1).max()))
                        for cap in ('q','u'):
                            np.testing.assert_allclose(T@e[cap+'_before'],e[cap+'_after'],rtol=0,atol=1e-13)
                    for record in indices:
                        ix=int(np.argmin(abs(t-record['time'])));assert abs(t[ix]-record['time'])<1e-9
                        y=(a[ix,:-3]/scaling[ix]).reshape(3,n)
                        m['online']=max(m['online'],float(abs(np.log(y)-np.log(record['values'])).max()))
                        sample=sample_tables[k][m['matched']];assert sample['time']==record['time'] and sample['ids']==record['ids']
                        m['sample_error']=max(m['sample_error'],float(abs(y-np.array(sample['concentrations'])).max()),float(abs(a[ix,-3:]-sample['budget']).max()))
                        if record['observation'] is not None:
                            observation=history[record['observation']];profiles={name:labels(y,name).tolist() for name in observation['profiles']}
                            reference_histories[k].append(dict(time=record['time'],profiles=profiles,sd=float(np.log(y[0]).std())))
                            for name,ll in profiles.items():
                                if ll!=observation['profiles'][name]:
                                    threshold_differences.append(dict(job=rows[k]['job']['key'],time=record['time'],threshold=name))
                        m['matched']+=1
                    previous[k]=a[-1].copy()
                for (i,j),maximum in maxima.items():
                    errors=abs(np.log(arrays[i])-np.log(arrays[j]));a,b=np.unravel_index(errors.argmax(),errors.shape)
                    if errors[a,b]>maximum['max_log']:
                        maximum.update(max_log=float(errors[a,b]),time=float(t[a]),epoch=epoch,species=('N','G','F')[b//n],cell_id=int(ids[b%n]))
        for archive in archives:archive.close()
        for k,m in enumerate(metrics):
            assert m['matched']==223 and m['sample_error']<1e-13
            for name in ('online','budget','birth','volume'):
                assert abs(m[name]-rows[k]['errors'][name])<1e-12
            checks={name:m[name]<lim[bound] for name,bound in [('online','online_reference_log'),('budget','continuous_budget'),('event','event_budget'),('birth','birth_log'),('volume','event_volume_adjustment')]}
            h=sorted(reference_histories[k],key=lambda x:x['time']);assert len(h)==161
            final_counts={name:{str(label):values.count(label) for label in (-1,0,1)} for name,values in h[-1]['profiles'].items()}
            reviews.append(dict(job=rows[k]['job']['key'],clock=clock,passed=all(checks.values()),checks=checks,errors=m,final_counts=final_counts,final_sd=h[-1]['sd']))
        for (i,j),maximum in maxima.items():
            key=tuple(sorted((rows[i]['job']['key'],rows[j]['job']['key'])))
            assert abs(maximum['max_log']-reported[key]['max_log'])<1e-12
            pairs.append(dict(first=key[0],second=key[1],passed=maximum['max_log']<lim['solver_log'],**maximum))
    assert len(pairs)==56
    passed=all(x['passed'] for x in reviews+pairs)
    assert passed==assessment['passed']
    output=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),review_integrity_passed=True,reference_recovery_passed=passed,
        scoped_aggregate_trajectory_accepted=passed and read(SOURCE/'pairs/control.json')['passed'],
        original_attempt_stays_failed=True,cell_specific_trajectory_qualified=False,independent_histories=[1201],branch='control',
        integrations=len(reviews),native_comparisons=len(pairs),results=reviews,comparisons=pairs,
        online_reference_threshold_differences=threshold_differences,
        max_pair_log=max(x['max_log'] for x in pairs),max_online_log=max(x['errors']['online'] for x in reviews),
        scope='Independent saved-array and budget/event/readout checks; no new GPU path, no independent rerun of the old mechanical force probes; cell-specific and biological scope limitations retained.',
        pinned_sha256=pins,verified_files=len(pins),script_sha256=sha(__file__))
    for file in (Path(__file__).with_name('review.json'),REPO/'docs/fresh_regulatory_reference_recovery_assessment.json'):
        file.write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({k:output[k] for k in ('reference_recovery_passed','scoped_aggregate_trajectory_accepted','integrations','native_comparisons','max_pair_log','max_online_log','verified_files')}))


if __name__=='__main__':review()
