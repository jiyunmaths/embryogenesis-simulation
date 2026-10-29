"""Read-only saved-data review; no new simulations or changes to registered gates."""
from pathlib import Path
import hashlib,json
from datetime import datetime,timezone
import numpy as np
from scipy.optimize import brentq

REPO=Path(__file__).resolve().parents[3]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/regulatory-mechanics')
read=lambda p:json.loads(Path(p).read_text())

def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def score(g,x):
    z=np.asarray(x)-np.mean(x);den=g.sum()*(z@z)
    return None if den<=1e-24 else float(len(z)*(z@g@z)/den)


def run():
    p=read(ROOT/'protocol.json');s=read(ROOT/'summary.json');a=read(ROOT/'assessment.json');status=read(ROOT/'status.json')
    assert status['passed'] and status['state']=='complete_reviewed' and a['complete']
    assert len(s['completed_groups'])==len(p['groups'])==6 and len(p['jobs'])==12
    inputs=dict(p['pinned_sha256'])
    for f in ('protocol.json','summary.json','assessment.json','status.json','preflight.json'):
        inputs[str(ROOT/f)]=sha(ROOT/f)
    for f,digest in p['pinned_sha256'].items():assert sha(f)==digest,f
    assert read(ROOT/'preflight.json')['passed']
    c=p['chemistry'];x=brentq(lambda z:c['alpha']/(1+(z*z/(c['K']**2*(1+z*z)))**2)-z,1e-12,c['alpha'])
    gstar=x/(1+x*x);nmax=c['alpha']/(1+(2*c['K'])**-4)
    thresholds=((.15,.85),(.2,.8),(.25,.75))
    def labels(y,low,high):
        N,G,_=np.asarray(y);out=np.zeros(len(N),dtype=int)
        out[(N>high*nmax)&(G<gstar)]=1;out[(N<low*nmax)&(G>gstar)]=-1
        return out
    maxima=dict(solver_log=0.,tolerance_log=0.,online_reference_log=0.,continuous_budget=0.,
                online_budget=0.,event_budget=0.,birth_log=0.,volume_adjustment=0.,full_half_log=0.)
    pair_max={};outcomes=[];endpoint={};histories={};profiles={};recomputed_error=0.;references=0
    for group in s['completed_groups']:
        assert group['passed'] and all(group['pair']['checks'].values()) and group['audit']['passed']
        pairfile=ROOT/'pairs'/f"{group['group']}.json";reffile=ROOT/'pairs'/f"{group['group']}_reference.json"
        assert read(pairfile)==group['pair'] and read(reffile)==group['audit']
        for f in (pairfile,reffile):inputs[str(f)]=sha(f)
        for k,v in group['pair']['errors'].items():pair_max[k]=max(pair_max.get(k,0.),v)
        for path in group['paths']:
            job=path['job'];folder=ROOT/job['key'];assert read(folder/'result.json')==path and path['passed'] and all(path['checks'].values())
            inputs[str(folder/'result.json')]=sha(folder/'result.json')
            for name,digest in path['files'].items():assert sha(folder/name)==digest;inputs[str(folder/name)]=digest
            assert path['divisions']==16 and path['complete_generation']
            if job['branch']=='control':assert path['baseline_reproduced']
            for k,r in [('online_budget','budget_error'),('event_budget','event_error'),('birth_log','birth_log'),
                        ('volume_adjustment','volume_adjustment'),('full_half_log','substep_log')]:maxima[k]=max(maxima[k],path[r])
            h=read(folder/'history.json');histories[job['key']]=h
            assert len(h)==161 and h[0]['time']==258 and h[-1]['time']==270 and len(h[-1]['ids'])==32
            events=read(folder/'mechanical-events.json');assert {e['parent'] for e in events}==set(p['original']['mother_ids'])
            for j,name in enumerate(job['names']):
                initial=np.asarray(h[0]['paths']['2']['concentrations'])[j]
                for row in h:
                    v=np.asarray(row['volumes']);g=v[:,None]*np.asarray(row['delta']);np.fill_diagonal(g,0);g=(g+g.T)/2
                    y=np.asarray(row['paths']['2']['concentrations'])[j];ln=np.log(y[0]);mothers=p['original']['mother_ids']
                    family=np.array([mothers.index(t[0]) for t in row['ancestry']]);S=np.eye(len(mothers))[family].T
                    G=S@g@S.T;np.fill_diagonal(G,0);fixed=np.log(initial[0]);means=(S@(v*ln))/(S@v)
                    metrics=dict(log_N_sd=float(np.std(ln)),moran=score(g,ln),fixed_moran=score(g,fixed[family]),
                        ancestor_moran=score(G,means),ancestor_fixed_moran=score(G,fixed))
                    for k,value in metrics.items():
                        recorded=row['organization'][j][k]
                        assert (value is None)==(recorded is None)
                        if value is not None:recomputed_error=max(recomputed_error,abs(recorded-value))
                    np.testing.assert_allclose(g.sum()/2,row['conductance_sum'],rtol=0,atol=1e-13)
                metrics.update(axis_ratio=h[-1]['axis_ratio'],conductance_sum=h[-1]['conductance_sum'])
                key=(job['branch'],name,job['clock']);endpoint[key]=metrics
                order=sorted(range(32),key=lambda i:tuple(h[-1]['ancestry'][i]));labels_by_threshold={}
                family=np.array([h[0]['ids'].index(t[0]) for t in h[-1]['ancestry']]);counts={}
                last=np.array(h[-1]['paths']['2']['concentrations'])[j]
                for low,high in thresholds:
                    tag=f'{low:g}/{high:g}';L=labels(last,low,high);M=labels(initial,low,high)[family]
                    labels_by_threshold[tag]=L[order].tolist()
                    counts[tag]=dict(N_high=int((L==1).sum()),G_high=int((L==-1).sum()),intermediate=int((L==0).sum()),
                                     resolved_maternal=int((M!=0).sum()),retained_maternal=int(((M!=0)&(M==L)).sum()))
                    expected=(16,16,0) if name=='near_uniform' else (18,14,0)
                    assert tuple(counts[tag][k] for k in ('N_high','G_high','intermediate'))==expected
                    if name=='patterned':assert counts[tag]['retained_maternal']==32
                profiles[key]=labels_by_threshold
                sister_same=all(np.array_equal(labels(last,.2,.8)[family==i],np.repeat(labels(last,.2,.8)[family==i][0],2)) for i in range(16))
                outcomes.append(dict(branch=job['branch'],preparation=name,clock=job['clock'],counts=counts,
                    all_sisters_same_profile=bool(sister_same),endpoint=metrics,division_first=events[0]['time']-258,
                    division_last=events[-1]['time']-258,axis_ratio_change=metrics['axis_ratio']-h[0]['axis_ratio']))
        for case in group['audit']['cases']:
            assert case['passed'];maxima['solver_log']=max(maxima['solver_log'],case['solver_log'])
            job=next(j for j in p['jobs'] if j['key']==case['job']);h=histories[job['key']];j=job['names'].index(case['preparation'])
            y=np.asarray(h[-1]['paths']['2']['concentrations'])[j]
            for ref in case['results']:
                assert ref['passed'] and all(ref['checks'].values());references+=1
                file=Path(ref['native_file']);samples=file.with_suffix('.json')
                for f,digest in ((file,ref['native_sha256']),(samples,ref['samples_sha256'])):
                    assert sha(f)==digest;inputs[str(f)]=digest
                rows=read(samples);last=next(r for r in rows if abs(r['time']-12)<1e-9)
                assert last['ids']==h[-1]['ids']
                for low,high in thresholds:np.testing.assert_array_equal(labels(last['concentrations'],low,high),labels(y,low,high))
                maxima['online_reference_log']=max(maxima['online_reference_log'],ref['online_log']['two'])
                for k,v in [('continuous_budget','budget_error'),('event_budget','event_error'),('birth_log','birth_log'),('volume_adjustment','volume_adjustment')]:maxima[k]=max(maxima[k],ref[v])
        for ref in group['audit']['refinement']:
            assert ref['passed'];maxima['tolerance_log']=max(maxima['tolerance_log'],ref['max_log'])
    assert references==64 and recomputed_error<1e-12
    for name in ('near_uniform','patterned'):
        base=profiles['control',name,'refined']
        for branch in p['config']['branches']:
            for clock in p['config']['clocks']:assert profiles[branch,name,clock]==base
    effects=[]
    for name in ('near_uniform','patterned'):
        for b,a in [('material','control'),('combined','polarity'),('polarity','control'),('combined','material'),('combined','control')]:
            fine={k:endpoint[b,name,'fine'][k]-endpoint[a,name,'fine'][k] for k in endpoint[b,name,'fine']}
            refined={k:endpoint[b,name,'refined'][k]-endpoint[a,name,'refined'][k] for k in endpoint[b,name,'refined']}
            effects.append(dict(preparation=name,comparison=f'{b} minus {a}',fine=fine,refined=refined,
                clock_discrepancy={k:abs(fine[k]-refined[k]) for k in fine},relative_percent={k:100*refined[k]/endpoint[a,name,'refined'][k]
                    for k in ('axis_ratio','conductance_sum','log_N_sd')}))
    out=dict(passed=True,scope='one reused history 1101; t258-270; no new histories',mechanical_paths=12,
        timestep_pairs=6,chemical_conditions=16,reference_trajectories=references,source_pins=len(p['pinned_sha256']),
        consumed_hashes=inputs,maxima=maxima,pair_max=pair_max,organization_recomputation_error=recomputed_error,
        reference_labels_equal=True,all_branch_clock_labels_equal=True,outcomes=outcomes,effects=effects,
        runtime_seconds=status['seconds'],completed_utc=status['updated_utc'],reviewed_utc=datetime.now(timezone.utc).isoformat(),
        review_source_sha256=sha(__file__))
    text=json.dumps(out,indent=2)+'\n'
    (REPO/'docs/regulatory_mechanics_review.json').write_text(text)
    (Path(__file__).with_name('review.json')).write_text(text)
    print(json.dumps({k:v for k,v in out.items() if k not in ('consumed_hashes','outcomes','effects')}))
    for e in effects:
        print(e['preparation'],e['comparison'],json.dumps(dict(family_I=e['refined']['ancestor_moran'],
            fixed_family_I=e['refined']['ancestor_fixed_moran'],axis=e['relative_percent']['axis_ratio'],
            conductance=e['relative_percent']['conductance_sum'],error=e['clock_discrepancy'])))

if __name__=='__main__':run()
