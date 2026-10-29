"""Saved-data audit, using NumPy/SciPy without simulation-module imports."""
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.ndimage import label

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/inheritance-pilot')
OUT = Path(__file__).resolve().parent
began = time.monotonic()
hashes = {}


def digest(path):
    path = Path(path)
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8*1024**2), b''):
            h.update(chunk)
    hashes[str(path)] = h.hexdigest()
    return h.hexdigest()


def read(path):
    digest(path)
    return json.loads(Path(path).read_text())


def role(x, threshold):
    return np.where(x > threshold, 1, np.where(x < -threshold, -1, 0))


def scores(rows):
    a = np.log(np.array([r['chemistry'][0] for r in rows if r['elapsed'] >= 48-1e-9]))
    assert len(a) == 41
    return a-a.mean(1, keepdims=True)


p = read(ROOT/'protocol.json')
for path, expected in {**p['source_sha256'], **p['input_sha256']}.items():
    assert digest(path) == expected, path
assert read(ROOT/'status.json')['state'] == 'complete_pending_review'
summary = read(ROOT/'summary.json')
assert summary['numerical_gates_passed'] and summary['independent_histories'] == 1
assert summary['protocol_sha256'] == hashes[str(ROOT/'protocol.json')]
mothers = p['mother_ids']
source_scores = np.log(p['source_chemistry'][0]); source_scores -= source_scores.mean()
with np.load(p['source'], allow_pickle=False) as z:
    source_target = float(z['target'].sum())
    source_meta = json.loads(str(z['metadata']))

histories = {}; events = {}; metrics = {}; field_checks = []; phase_errors = {}
physical = dict(max_volume_error=0., min_radius=1e100, max_clipping=0., dilution_amount_error=0.)
max_boundary = max_conservation = max_solver = max_metric_error = 0.


def field_check(job, filename, observation):
    path = ROOT/job['key']/filename
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z['metadata'])); c = meta['config']
        n = len(z['ids'])
        assert n == (16 if job['noise'] is None else 32)
        assert not meta['divisions'] and not c['feedback'] and not c['differentiation']
        assert c['dt'] == job['dt'] and meta['time'] == observation['time']
        assert c['max_cells'] == n and meta['step_number'] == round(meta['time']/job['dt'])
        assert c['signal_partition_noise'] == (job['noise'] or 0.)
        assert (c['signal_beta'],c['signal_da'],c['signal_dh']) == (2.,.02,.55)
        assert str(z['numerical_backend']) == 'optimized-one-generation-inheritance-v1'
        assert json.loads(str(z['backend_provenance'])) == p['backend_provenance']
        assert json.loads(str(z['backend_origin']))['source_sha256'] == p['source_checkpoint_sha256']
        np.testing.assert_array_equal(z['ids'],observation['ids'])
        np.testing.assert_array_equal(z['parents'],observation['parents'])
        np.testing.assert_array_equal(np.stack((z['activator'],z['inhibitor'])),observation['chemistry'])
        np.testing.assert_array_equal(z['polarity'],observation['polarity'])
        assert np.isinf(z['due']).all() and not np.any(z['fate'])
        assert abs(float(z['target'].sum())/source_target-1) < 2e-14
        assert np.isfinite(z['chemical_correction']).all()
        assert json.loads(str(z['event_audits']))[p['source_event_count']:] == events[job['key']]
        phi=z['phi']; carry=z['phase_carry']
        assert phi.dtype == np.float32 and carry.dtype == np.float64
        assert phi.shape == carry.shape == (n,120,120,120)
        assert np.isfinite(phi).all() and np.isfinite(carry).all()
        assert phi.min() >= 0 and phi.max() <= 1
        assert [int(label(x>=.5)[1]) for x in phi] == [1]*n
        dx=2*c['extent']/c['grid']; axis=(np.arange(c['grid'])+.5)*dx-c['extent']
        h=phi*phi*(3-2*phi); mass=h.sum((1,2,3),dtype=float); volume=mass*dx**3
        center=np.column_stack([(h.sum((2,3),dtype=float)*axis).sum(1),
            (h.sum((1,3),dtype=float)*axis).sum(1),(h.sum((1,2),dtype=float)*axis).sum(1)])/mass[:,None]
        shell=(phi*(1-phi)).reshape(n,-1)
        w=(shell@shell.T).astype(float)*dx**3
        np.fill_diagonal(w,0); w=(w+w.T)/2
        w[w<c['graph_contact_cutoff']*w.max()]=0
        distance=np.linalg.norm(center[:,None]-center[None,:],axis=2)
        g=6*np.sqrt(2)*w/c['interface_width']/np.where(w>0,distance,1)
        delta=(g-np.diag(g.sum(1)))/volume[:,None]
        errors=dict(relative_volume=float(abs(volume/observation['volumes']-1).max()),
            center_abs=float(abs(center-observation['centers']).max()),
            relative_transport=float(np.linalg.norm(delta-observation['delta'])/np.linalg.norm(observation['delta'])))
        assert errors['relative_volume']<=p['prefix_limits']['relative_volume_max']
        assert errors['relative_transport']<=p['prefix_limits']['relative_transport_max']
        assert errors['center_abs']<1e-10
        field_checks.append(dict(job=job['key'],checkpoint=filename,errors=errors))
        return phi.astype(float)+carry


for job in p['jobs']:
    key=job['key']; folder=ROOT/key
    rows=read(folder/'history.json'); histories[key]=rows
    ev=read(folder/'events.json'); events[key]=ev
    assert len(rows)==201 and rows[-1]['elapsed']==60
    np.testing.assert_allclose([x['elapsed'] for x in rows],np.arange(201)*.3,rtol=0,atol=1e-10)
    assert len(ev)==(0 if job['noise'] is None else 16)
    if ev:
        assert {e['parent'] for e in ev} == set(mothers)
        assert max(e['time'] for e in ev) <= 270
    child={int(child):(int(e['parent']),side) for e in ev for side,child in enumerate(e['children'])}
    for e in ev:
        before=np.array(e['chemistry_before'])@e['volumes_before']
        after=np.array(e['chemistry_after'])@e['volumes_after']
        assert abs(after/before-1).max()<=2e-14
        assert e['daughter_components']==[1,1]
        for k, limit in [('amount_relative_jump',2e-14),('target_relative_jump',2e-14),
                         ('volume_relative_jump',1e-6),('effective_occupancy_absolute_jump',1e-14)]:
            assert e[k]<=limit
    for r in rows:
        expected=[(int(i),-1) if i in mothers else child[i] for i in r['ids']]
        assert expected==[tuple(x) for x in r['ancestry']]
        for i,parent in zip(r['ids'],r['parents']):
            if i not in mothers: assert child[i][0]==parent
        u=np.array(r['chemistry']); v=np.array(r['volumes']); d=np.array(r['delta'])
        assert np.isfinite(u).all() and u.min()>0 and v.min()>0
        residual=float(max(abs(v@d).max(),abs(d.sum(1)).max(),abs(v[:,None]*d-v[None,:]*d.T).max()))
        assert residual<=1e-10 and r['boundary_occupancy']<.01
        max_boundary=max(max_boundary,r['boundary_occupancy']);max_conservation=max(max_conservation,residual)
        assert all(x==1 for x in r['nondividing_components'])
    for filename,resultname,end in [('split.npz','short-result.json',12),('final.npz','result.json',60)]:
        result=read(folder/resultname)
        assert result['passed'] and result['stage_end']==end
        assert digest(folder/filename)==result['checkpoint_sha256']
        assert result['protocol_sha256']==hashes[str(ROOT/'protocol.json')]
        q=result['quality']
        assert q['max_volume_error']<.05 and q['min_radius']>=4 and q['max_clipping']==0 and q['dilution_amount_error']<=2e-14
        for k in physical: physical[k]=min(physical[k],q[k]) if k=='min_radius' else max(physical[k],q[k])
        state=field_check(job,filename,next(r for r in rows if abs(r['elapsed']-end)<1e-9))
        if job['level']=='fine': np.save(OUT/f'paired-{end}.npy',state)
        else:
            error=float(abs(state-np.load(OUT/f'paired-{end}.npy',mmap_mode='r')).max())
            assert error<=p['pair_limits']['effective_phase_max']
            phase_errors[f'{job["condition"]}-{end}']=error
        del state
    if job['condition']=='zero_noise':
        for tag,cp in [('initial','initial.npz'),('active','active.npz'),('postdivision','split.npz')]:
            check=read(folder/(tag+'-probe.json'))
            assert check['passed'] and check['cpu_checked'] and check['exact_restart_steps']==8
            assert digest(folder/cp)==check['checkpoint_sha256']
            for name in ('cpu_errors','original_gpu_errors'):
                assert all(value<=p['prefix_limits'][k] for k,value in check[name].items())
    saved=read(folder/'science.json'); z=scores(rows); mean=z.mean(0)
    assert np.max(abs(mean-saved['late_scores']))<1e-12
    assert abs(np.std(z,axis=1).mean()-saved['late_log_contrast_mean'])<1e-12
    family=np.array([mothers.index(x[0]) for x in rows[-1]['ancestry']])
    report=dict(late_contrast=float(np.std(z,axis=1).mean()),thresholds={})
    for cut in p['config']['deadbands']:
        sr=role(source_scores,cut)[family];lr=role(mean,cut)
        retained=(sr!=0)&(sr==lr); item=saved['deadbands'][str(cut)]
        assert retained.mean()==item['retention_fraction']
        assert int((lr==0).sum())==item['unresolved_descendants']
        np.testing.assert_array_equal(lr,item['late_roles'])
        report['thresholds'][str(cut)]=dict(retained=int(retained.sum()),switched=int(((sr!=0)&(lr!=0)&(sr!=lr)).sum()),
            unresolved=int((lr==0).sum()),total=len(lr),family_counts={str(j):sum(int(retained[family==i].sum())==j for i in range(16)) for j in (0,1,2)},
            confusion={str(s):{str(t):int(((sr==s)&(lr==t)).sum()) for t in (-1,0,1)} for s in (-1,1)})
    if ev:
        frozen=read(folder/'frozen-history.json'); start=rows[40];n=len(start['ids']);d=np.array(start['delta'])
        def rhs(t,state):
            a,b=np.exp(state.reshape(2,n));rates=np.array([a*a/b-a,2*(a*a-b)])
            rates+=np.array([.02,.55])[:,None]*(d@np.array([a,b]).T).T
            return (rates/np.array([a,b])).ravel()
        sol=solve_ivp(rhs,(0,48),np.log(start['chemistry']).ravel(),method='BDF',rtol=1e-10,atol=1e-12,t_eval=np.arange(161)*.3)
        assert sol.success
        stored=np.log(np.array([r['chemistry'] for r in frozen])).reshape(161,-1).T
        error=float(abs(sol.y-stored).max());assert error<1e-5;max_solver=max(max_solver,error)
        fz=scores(frozen).mean(0); fm=saved['frozen_context']['metrics']
        assert np.max(abs(fz-fm['late_scores']))<1e-12
        report['frozen']=dict(retained=int(((role(source_scores,.1)[family]!=0)&(role(source_scores,.1)[family]==role(fz,.1))).sum()),
            changed_roles_vs_moving=int((role(mean,.1)!=role(fz,.1)).sum()),late_contrast=fm['late_log_contrast_mean'],BDF_log_error=error)
    metrics[key]=report
    print('Verified',key,flush=True)

for condition in p['config']['conditions']:
    a,b=[histories[f'h1101_{condition}_{clock}'] for clock in ('fine','refined')]
    for end in (12,60):
        saved=read(ROOT/f'pair-{condition}-{end}.json');assert saved['passed']
        assert all(v<=p['pair_limits'][k] for k,v in saved['errors'].items())
        errors=dict(chemical_log_max=0.,polarity_abs_max=0.,relative_volume_max=0.,relative_transport_max=0.,whole_amount_relative_max=0.)
        for x,y in zip(a,b):
            if x['elapsed']>end+1e-9:break
            assert x['ancestry']==y['ancestry'] and x['ids']==y['ids']
            u,w=np.array(x['chemistry']),np.array(y['chemistry']);v,z=np.array(x['volumes']),np.array(y['volumes'])
            d,e=np.array(x['delta']),np.array(y['delta'])
            values=dict(chemical_log_max=float(abs(np.log(u/w)).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),
                relative_volume_max=float(abs(v/z-1).max()),relative_transport_max=float(np.linalg.norm(d-e)/np.linalg.norm(e)),
                whole_amount_relative_max=float(abs((u@v)/(w@z)-1).max()))
            for k,value in values.items():errors[k]=max(errors[k],value)
        for k,value in errors.items():assert abs(value-saved['errors'][k])<1e-12
        assert abs(phase_errors[f'{condition}-{end}']-saved['errors']['effective_phase_max'])<1e-12
    for cut in p['config']['deadbands']:np.testing.assert_array_equal(role(scores(a).mean(0),cut),role(scores(b).mean(0),cut))

noise={}
for clock in p['config']['clocks']:
    a,b=[histories[f'h1101_{condition}_{clock}'] for condition in ('zero_noise','standard_noise')]
    errors=[]
    for x,y in zip(a,b):
        assert x['ancestry']==y['ancestry']
        np.testing.assert_array_equal(x['volumes'],y['volumes']);np.testing.assert_array_equal(x['delta'],y['delta'])
        errors.append(float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()))
    noise[clock]=dict(maximum_log_difference=max(errors),elapsed_at_maximum=a[int(np.argmax(errors))]['elapsed'],final_log_difference=errors[-1])
    assert max(abs(np.array(e['draws'])).max() for e in events[f'h1101_standard_noise_{clock}'])>0

for file in OUT.glob('paired-*.npy'):file.unlink()
result=dict(passed=True,reviewed_utc=datetime.now(timezone.utc).isoformat(),seconds=time.monotonic()-began,
    independent_histories=1,new_histories=0,paths=6,checkpoints_reconstructed=len(field_checks),
    physical=physical,max_boundary=max_boundary,max_transport_conservation_residual=max_conservation,
    max_frozen_BDF_log_disagreement=max_solver,field_checks=field_checks,paired_phase_errors=phase_errors,
    metrics=metrics,partition_noise_comparison=noise,file_sha256=hashes,
    limitations=['One existing history; imposed one-generation schedule; original zero-basal kinetics; feedback off',
        'CPU/GPU and exact restart records verified, not independently rerun',
        'Relative chemical roles, no autonomous fate or biological lineage identity',
        'No new spatial convergence or repeated-development cohort'])
(OUT/'review.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ('file_sha256','metrics','field_checks')},indent=2))
