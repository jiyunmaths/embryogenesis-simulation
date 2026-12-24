"""Independent raw-array audit; imports neither intervention nor integration code."""
from datetime import datetime, timezone
from itertools import combinations
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import wasserstein_distance

REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-tiny-input')
read = lambda f: json.loads(Path(f).read_text())


def sha(f):
    with Path(f).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def classify(y, name, chemistry):
    c = chemistry
    star = brentq(lambda n:c['alpha']/(1+(n*n/(c['K']**2*(1+n*n)))**2)-n,1e-12,c['alpha'])
    low, high = map(float,name.split('/'))
    scale = c['alpha']/(1+(2*c['K'])**-4)
    n,g,_ = y
    return np.where((n>high*scale)&(g<star/(1+star*star)),1,
                    np.where((n<low*scale)&(g>star/(1+star*star)),-1,0))


def onset(rows, name):
    start = first = confirmed = None
    for row in rows:
        labels = row['profiles'][name]
        if 1 in labels and -1 in labels:
            if start is None:
                start = row['time']
            if first is None and row['time']-start >= 1.-1e-12:
                first, confirmed = start,row['time']
        else:
            start = None
    return dict(onset=first,confirmed=confirmed,
                final_counts={str(i):rows[-1]['profiles'][name].count(i) for i in (-1,0,1)})


def continuous_resolution(series, floor=.01, factor=5.):
    """series[clock][reference, observation], tighter Radau is first reference."""
    fine, refined = map(np.asarray,series)
    numerical = max(float(np.ptp(fine,axis=0).max()),float(np.ptp(refined,axis=0).max()))
    clock = float(abs(fine[0]-refined[0]).max())
    amplitude = min(float(abs(fine[0]).max()),float(abs(refined[0]).max()))
    threshold = max(floor,factor*(numerical+clock))
    return dict(primary_peak_by_clock=[float(abs(x[0]).max()) for x in (fine,refined)],
        within_clock_variation=numerical,between_clock_effect_disagreement=clock,
        reporting_threshold=threshold,resolved=bool(amplitude>threshold))


def review():
    p = read(ROOT/'protocol.json')
    collected = read(ROOT/'collected.json')
    assert sha(ROOT/'protocol.json') == collected['protocol_sha256']
    pins = {}
    def verify(f, expected=None):
        actual = sha(f)
        if expected is not None:
            assert actual==expected,str(f)
        pins[str(f)] = actual
    for file,digest in p['pinned_sha256'].items():
        verify(file,digest)
    verify(ROOT/'protocol.json'); verify(ROOT/'collected.json')
    records = collected['records']
    assert len(records)==16 and {r['job']['key'] for r in records}=={j['key'] for j in p['all_jobs']}
    expected_jobs={j['key']:j for j in p['all_jobs']}
    assert sum(not r['reused'] for r in records)==10
    assert sum(r['reused'] for r in records)==6
    for row in records:
        assert row['job']==expected_jobs[row['job']['key']]
    c,limits,source = p['chemistry'],p['limits'],Path(p['source'])
    trajectories,statistics,pairs = {},[],[]
    for clock in ('fine','refined'):
        folder = source/f'h1201_control_{clock}'
        history,events,mechanics = [read(folder/f'{name}.json') for name in ('history','events','mechanical-events')]
        assert len(history)==161 and len(events)==len(mechanics)==31
        assert mechanics[0]['parent_address']=='' and mechanics[0]['child_addresses']==['0','1']
        initial = np.array(history[0]['paths']['2']['amounts'])[0]
        initial_ligand = initial[2].sum()
        thresholds = tuple(history[0]['profiles'])
        rows = sorted((r for r in records if r['job']['clock']==clock),key=lambda r:r['job']['key'])
        archives,tables,stats,mothers = [],[],[],[]
        for row in rows:
            out=Path(row['folder']);result=read(out/'result.json')
            assert result['complete']
            if not row['reused']:
                assert result['job']==row['job']
            else:
                assert row['job']['epsilon']==0
                for name in ('clock','method','rtol','max_step'):
                    assert result['job'][name]==row['job'][name]
                assert abs(result['job']['atol']/row['job']['atol']-1)<1e-14
            verify(out/'result.json')
            for name,digest in result['files'].items(): verify(out/name,digest)
            archives.append(np.load(out/'native.npz'));tables.append(read(out/'samples.json'))
            stats.append(dict(budget=0.,event=0.,birth=0.,volume=0.,impulse=0.,online=0.,sample_error=0.,matched=0))
            mothers.append({name:[] for name in thresholds})
            trajectories[row['job']['key']]=[]
        maxima={(i,j):dict(max_log=-1.) for i,j in combinations(range(8),2) if rows[i]['job']['arm']==rows[j]['job']['arm']}
        previous=[None]*8
        samples=[dict(time=h['time'],ids=h['ids'],observation=index,values=np.array(h['paths']['2']['concentrations'])[0]) for index,h in enumerate(history)]
        for e in events:
            for side in ('before','after'):
                v=np.array(e['volumes_'+side])
                samples.append(dict(time=e['time'],ids=e['ids_'+side],observation=None,
                    values=np.array(e['paths']['2'][side])[0]/np.stack((v,v,c['eta']*v))))
        with np.load(folder/'native-geometry.npz') as geometry:
            for epoch in range(32):
                t,ids,v = [geometry[f'{name}_{epoch}'] for name in ('times','ids','volumes')]
                n=len(ids)
                assert n==epoch+1 and np.all(v>0) and np.all(np.diff(t)>0)
                scale=np.concatenate((v,v,c['eta']*v),axis=1)
                logs=[]
                for k,z in enumerate(archives):
                    row,st=rows[k],stats[k]
                    job=row['job'];key=job['key']
                    np.testing.assert_array_equal(z[f'times_{epoch}'],t)
                    np.testing.assert_array_equal(z[f'ids_{epoch}'],ids)
                    states=z[f'amount_states_{epoch}']
                    assert states.shape==(len(t),3*n+3) and np.isfinite(states).all() and np.all(states[:,:-3]>0)
                    logs.append(np.log(states[:,:-3]))
                    P,B,U=states[:,-3:].T
                    den=np.maximum(1.,np.maximum(initial_ligand,np.maximum(abs(P),abs(B)+abs(U))))
                    st['budget']=max(st['budget'],float((abs(states[:,2*n:3*n].sum(1)-initial_ligand-P+B+U)/den).max()))
                    if epoch==0:
                        np.testing.assert_array_equal(states[0],np.r_[initial.ravel(),0.,0.,0.])
                    else:
                        e,m=events[epoch-1],mechanics[epoch-1]
                        assert e['time']==m['time']==t[0] and e['ids_after']==ids.tolist()
                        np.testing.assert_array_equal(e['volumes_after'],v[0])
                        old_v=np.array(e['volumes_before']);nold=n-1
                        T=np.zeros((n,nold));child=m['children'];cv=v[0,[ids.tolist().index(x) for x in child]]
                        f=cv[0]/cv.sum()
                        for j,cell in enumerate(ids):
                            if cell in child:T[j,e['ids_before'].index(e['parent'])]=(f,1-f)[child.index(cell)]
                            else:T[j,e['ids_before'].index(cell)]=1.
                        np.testing.assert_array_equal(T,e['transfer'])
                        before=previous[k][:-3].reshape(3,nold)
                        ordinary=before@T.T
                        st['event']=max(st['event'],float((abs(ordinary.sum(1)-before.sum(1))/np.maximum(1.,abs(before.sum(1)))).max()))
                        bconc=before/np.stack((old_v,old_v,c['eta']*old_v))
                        aconc=ordinary/np.stack((v[0],v[0],c['eta']*v[0]))
                        st['birth']=max(st['birth'],float(abs(np.log(aconc/(bconc@(T>0).T))).max()))
                        st['volume']=max(st['volume'],float(abs(T@old_v/v[0]-1).max()))
                        for name in ('q','u'):
                            np.testing.assert_allclose(T@e[name+'_before'],e[name+'_after'],rtol=0,atol=1e-13)
                        for name in thresholds:
                            mothers[k][name].append(int(classify(bconc,name,c)[e['ids_before'].index(e['parent'])]))
                        expected=np.r_[ordinary.ravel(),previous[k][-3:]]
                        if epoch==1:
                            assert n==2
                            plus,minus=[ids.tolist().index(x) for x in child]
                            change=job['epsilon']*float(ordinary[0].sum())/2
                            expected[plus]+=change;expected[minus]-=change
                            st['impulse']=float(abs(expected[:2].sum()-ordinary[0].sum())/max(1.,ordinary[0].sum()))
                            if not row['reused']:
                                kick=read(Path(row['folder'])/'impulse.json')
                                assert kick['epsilon']==job['epsilon'] and kick['time']==t[0]
                                assert kick['plus_id']==child[0] and kick['minus_id']==child[1]
                                np.testing.assert_array_equal(kick['before'],np.r_[ordinary.ravel(),previous[k][-3:]])
                                np.testing.assert_array_equal(kick['after'],expected)
                                assert kick['delta']==change
                        np.testing.assert_allclose(states[0],expected,rtol=0,atol=1e-15)
                        np.testing.assert_array_equal(states[0,-3:],previous[k][-3:])
                    for sample in samples:
                        if sample['ids']!=ids.tolist():continue
                        ix=int(np.argmin(abs(t-sample['time'])))
                        assert abs(t[ix]-sample['time'])<1e-9
                        y=(states[ix,:-3]/scale[ix]).reshape(3,n)
                        if job['arm']=='zero':st['online']=max(st['online'],float(abs(np.log(y/sample['values'])).max()))
                        saved=tables[k][st['matched']]
                        assert saved['time']==sample['time'] and saved['ids']==sample['ids']
                        st['sample_error']=max(st['sample_error'],float(abs(y-np.array(saved['concentrations'])).max()),float(abs(states[ix,-3:]-saved['budget']).max()))
                        st['matched']+=1
                        if sample['observation'] is not None:
                            h=history[sample['observation']]
                            trajectories[key].append(dict(time=sample['time'],ids=ids.tolist(),addresses=h['addresses'],
                                y=y,amounts=states[ix,:-3].reshape(3,n),sd=float(np.log(y[0]).std()),
                                profiles={name:classify(y,name,c).tolist() for name in thresholds}))
                    previous[k]=states[-1].copy()
                for (i,j),maximum in maxima.items():
                    error=abs(logs[i]-logs[j]);ii,jj=np.unravel_index(error.argmax(),error.shape)
                    if error[ii,jj]>maximum['max_log']:
                        maximum.update(max_log=float(error[ii,jj]),time=float(t[ii]),epoch=epoch,species=('N','G','F')[jj//n],cell_id=int(ids[jj%n]))
        for archive in archives:archive.close()
        for (i,j),maximum in maxima.items():
            pairs.append(dict(clock=clock,arm=rows[i]['job']['arm'],first=rows[i]['job']['key'],second=rows[j]['job']['key'],
                passed=maximum['max_log']<limits['solver_log'],**maximum))
        for k,st in enumerate(stats):
            job=rows[k]['job'];h=sorted(trajectories[job['key']],key=lambda x:x['time']);trajectories[job['key']]=h
            assert len(h)==161 and st['matched']==223 and st['sample_error']<1e-13
            bounds=dict(budget=limits['continuous_budget'],event=limits['event_budget'],birth=limits['birth_log'],
                        volume=limits['event_volume_adjustment'],impulse=1e-14)
            if job['arm']=='zero':bounds['online']=limits['online_reference_log']
            checks={name:st[name]<bound for name,bound in bounds.items()}
            formation={name:dict(**onset(h,name),resolved_mothers=sum(x!=0 for x in mothers[k][name])) for name in thresholds}
            statistics.append(dict(job=job,passed=all(checks.values()),checks=checks,errors=st,
                formation=formation,final_sd=h[-1]['sd'],final_profiles=h[-1]['profiles'],final_addresses=h[-1]['addresses']))
    assert len(pairs)==24
    # The same physical observations and thresholds are used for every paired effect.
    order=[('Radau','tighter'),('BDF','tighter'),('Radau','reference'),('BDF','reference')]
    effects={};clock_checks=[]
    for clock in ('fine','refined'):
        effects[clock]=[]
        for method,level in order:
            zero=trajectories[f'{clock}_zero_{method}_{level}'];tiny=trajectories[f'{clock}_tiny_{method}_{level}']
            values=[];assignments={name:[] for name in thresholds}
            for z,t in zip(zero,tiny):
                assert z['time']==t['time'] and z['ids']==t['ids']
                difference=np.log(t['y']/z['y'])
                values.append(dict(time=z['time'],sd_difference=t['sd']-z['sd'],
                    distribution=[float(wasserstein_distance(np.log(z['y'][i]),np.log(t['y'][i]))) for i in range(3)],
                    homologous_log=float(abs(difference).max())))
                for name in thresholds:
                    for address,before,after in zip(z['addresses'],z['profiles'][name],t['profiles'][name]):
                        if before!=after:assignments[name].append(dict(time=z['time'],address=address,zero=before,tiny=after))
            shifts={name:(None if onset(zero,name)['onset'] is None or onset(tiny,name)['onset'] is None else onset(tiny,name)['onset']-onset(zero,name)['onset']) for name in thresholds}
            assignments={name:sorted(changes,key=lambda x:(x['time'],x['address'])) for name,changes in assignments.items()}
            effects[clock].append(dict(method=method,level=level,series=values,onset_shifts=shifts,assignment_changes=assignments))
    for arm in ('zero','tiny'):
        for method,level in order:
            fine=trajectories[f'fine_{arm}_{method}_{level}'];refined=trajectories[f'refined_{arm}_{method}_{level}']
            maxima=dict(chemical_distribution_log=0.,contrast_absolute=0.,relative_whole_amount=0.)
            for a,b in zip(fine,refined):
                assert abs(a['time']-b['time'])<1e-12
                maxima['chemical_distribution_log']=max(maxima['chemical_distribution_log'],max(wasserstein_distance(np.log(a['y'][i]),np.log(b['y'][i])) for i in range(3)))
                maxima['contrast_absolute']=max(maxima['contrast_absolute'],abs(a['sd']-b['sd']))
                aa,bb=a['amounts'].sum(1),b['amounts'].sum(1)
                maxima['relative_whole_amount']=max(maxima['relative_whole_amount'],float(abs(aa/bb-1).max()))
            clock_checks.append(dict(arm=arm,method=method,level=level,errors=maxima,passed=all(v<limits[k] for k,v in maxima.items())))
    sensitivity={}
    for metric in ('sd_difference','distribution'):
        series=[]
        for clock in ('fine','refined'):
            series.append([[x[metric] if metric=='sd_difference' else max(x[metric]) for x in row['series']] for row in effects[clock]])
        sensitivity[metric]=continuous_resolution(series,p['continuous_effect_floor'],p['uncertainty_multiplier'])
    onset_effects={}
    for name in thresholds:
        values=[[row['onset_shifts'][name] for row in effects[clock]] for clock in ('fine','refined')]
        resolved=False;bound=None
        if all(value is not None for row in values for value in row):
            a,b=np.array(values);uncertainty=max(float(np.ptp(a)),float(np.ptp(b)))+abs(a[0]-b[0])
            bound=p['uncertainty_multiplier']*uncertainty
            resolved=bool(np.all(a==a[0]) and np.all(b==b[0]) and a[0]*b[0]>0 and
                min(abs(a[0]),abs(b[0]))>=p['onset_shift_floor']-1e-12 and min(abs(a[0]),abs(b[0]))>bound)
        onset_effects[name]=dict(shifts_by_clock=values,numerical_uncertainty_bound=bound,resolved=resolved)
    assignment_agreement={name:all(row['assignment_changes'][name]==effects['fine'][0]['assignment_changes'][name]
        for clock in ('fine','refined') for row in effects[clock]) for name in thresholds}
    passed=all(row['passed'] for row in statistics+pairs+clock_checks)
    result=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),review_integrity_passed=True,numerical_passed=passed,
        independent_histories=[1201],branch='control',new_integrations=10,reused_references=6,
        comparisons=pairs,reference_checks=statistics,clock_checks=clock_checks,
        continuous_sensitivity=sensitivity,onset_sensitivity=onset_effects,
        assignment_change_agreement=assignment_agreement,effects=effects,
        cell_specific_trajectory_qualified=False,biological_identity_established=False,
        scope='One-history, one-direction tiny-input sensitivity on recorded moving feedback-off geometry; no new mechanics or population rate',
        protocol_sha256=sha(ROOT/'protocol.json'),script_sha256=sha(__file__),verified_files=len(pins),pinned_sha256=pins)
    for file in (ROOT/'review.json',Path(__file__).with_name('review.json'),REPO/'docs/fresh_regulatory_tiny_input_assessment.json'):
        file.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(numerical_passed=passed,comparisons=len(pairs),max_log=max(x['max_log'] for x in pairs),
        continuous_sensitivity=sensitivity,onset_sensitivity=onset_effects,verified_files=len(pins)),indent=2))


if __name__=='__main__':
    review()
