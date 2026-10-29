"""Separate saved-data, preparation, timestep and BDF audit; no runner imports.

The full mechanical trajectories are not rerun. Recorded CPU-prefix and exact
replay checks are checked against their limits; conclusions are independently
reconstructed from the unchanged saved arrays.
"""
import copy
import hashlib
import io
import json
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, trapezoid

R = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-crossed-age-response')
O = Path(__file__).parent
T = np.arange(41)*.15
read = lambda path: json.loads(Path(path).read_text())
cache = {}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    path = Path(path)
    stat = path.stat()
    key = str(path.resolve()), stat.st_size, stat.st_mtime_ns
    if key not in cache:
        h = hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(4194304), b''):
                h.update(block)
        cache[key] = h.hexdigest()
    return cache[key]


def member_hash(z, name):
    h = hashlib.sha256()
    with z.open(name) as stream:
        for block in iter(lambda: stream.read(4194304), b''):
            h.update(block)
    return h.hexdigest()


def rms(w):
    return float(np.sqrt(trapezoid(np.mean(w*w, axis=1), T)/6.))


began = time.monotonic()
p, status = read(R/'protocol.json'), read(R/'status.json')
check(status['state'] == 'completed_pending_review' and status['completed'] == 72, 'Incomplete')
check(digest(R/'protocol.json') == status['protocol_sha256'], 'Protocol mismatch')
check(len(p['jobs']) == len(p['reused']) == 72 and p['histories'] == [1101,1102,1103], 'Design')
check(p['duration'] == 6. and p['windows'] == [6.] and p['restart_elapsed'] == [3.], 'Window')
for path, expected in {**p['source_sha256'], **p['input_sha256']}.items():
    check(digest(path) == expected, 'Pinned source/input drift: '+path)
fp = read(Path(p['frozen_root'])/'protocol.json')
contexts = {c['key']: c for c in fp['contexts']}
native, pins = {}, {}
excluded = {'activator.npy','inhibitor.npy','chemical_correction.npy','metadata.npy','withdrawal.npy'}
for source in sorted({j['source'] for j in p['jobs']}):
    with zipfile.ZipFile(source) as z:
        members = {n: member_hash(z,n) for n in z.namelist() if n not in excluded}
    with np.load(source) as z:
        native[source] = dict(u=np.stack((z['activator'],z['inhibitor'])),
            e=z['chemical_correction'].copy(), ids=z['ids'].tolist(),
            metadata=json.loads(str(z['metadata'])), members=members)
    print(Path(source).name, 'SOURCE PASS', flush=True)


def inspect_history(h, arrays, j):
    check(len(h) == 41 and arrays['moving'].shape == arrays['frozen'].shape == (41,2,16), 'Array shape')
    np.testing.assert_allclose(arrays['times'], T, rtol=0, atol=1e-10)
    maximum, boundary = 0., 0.
    for k,x in enumerate(h):
        check(abs(x['elapsed']-T[k]) < 1e-10 and abs(x['time']-j['origin']-T[k]) < 1e-10, 'Physical clock')
        check(x['ids'] == h[0]['ids'] and x['parents'] == h[0]['parents'], 'Lineage')
        check(not x['dividing_ids'] and all(v==1 for v in x['nondividing_components']), 'Connectivity/division')
        check(x['boundary_occupancy'] < p['physical_limits']['boundary_max'], 'Boundary')
        boundary = max(boundary,x['boundary_occupancy'])
        np.testing.assert_array_equal(arrays['moving'][k],x['chemistry'])
        v,d = np.array(x['volumes']),np.array(x['delta'])
        check(np.isfinite(v).all() and (v>0).all() and np.isfinite(d).all(), 'Volumes/transport')
        mass = v[:,None]*d
        residual = max(abs(v@d).max(),abs(d.sum(1)).max(),abs(mass-mass.T).max())
        maximum = max(maximum,float(residual))
        check(residual < 1e-10, 'Conservation')
        off=d.copy();np.fill_diagonal(off,0)
        check(off.min() >= 0 and np.diag(d).max() <= 0, 'Transport signs')
        lap = -np.sqrt(v)[:,None]*d/np.sqrt(v)[None,:]
        np.testing.assert_allclose(np.linalg.eigvalsh(.5*(lap+lap.T)),x['spectrum'],rtol=0,atol=1e-11)
    for a in [arrays['moving'],arrays['frozen']]:
        check(np.isfinite(a).all() and (a>0).all(), 'Positive finite chemistry')
        np.testing.assert_array_equal(a[0],j['initial'])
    return maximum,boundary


def bdf(initial, delta):
    # Explicit Gierer-Meinhardt equation; independent of simulation RHS helpers.
    def fun(t,y):
        a,b = y.reshape(2,16)
        return np.stack((a*a/b-a+.02*(delta@a),2*(a*a-b)+.55*(delta@b))).ravel()
    sol=solve_ivp(fun,(0,6),initial.ravel(),method='BDF',t_eval=T,rtol=1e-12,atol=1e-14)
    check(sol.success and np.isfinite(sol.y).all() and (sol.y>0).all(),'Independent BDF integration')
    return sol.y.T.reshape(41,2,16)


def worker(j):
    folder=R/j['key'];r=read(folder/'result.json');pre=read(folder/'prefix.json');h=read(folder/'history.json')
    check(r['passed'] and r['job']==j and r['protocol_sha256']==digest(R/'protocol.json'),'Result identity')
    check(pre['passed'] and pre['steps']==8 and pre['exact_restore'],'Prefix')
    check(r['exact_restart_elapsed']==[3.] and abs(r['final_time']-j['origin']-6)<1e-10,'Replay/endpoint')
    check(not (folder/'failure.json').exists(),'Retained numerical failure')
    for k,v in pre['errors'].items():check(np.isfinite(v) and v<=p['prefix_limits'][k],'Prefix limit')
    localpins={}
    blob=None
    for name,expected in r['evidence_sha256'].items():
        if Path(name).name=='prepared.npz':
            blob=Path(name).read_bytes();actual=hashlib.sha256(blob).hexdigest()
        else:actual=digest(name)
        check(actual==expected,'Changed output: '+name);localpins[name]=expected
    check(blob is not None,'Missing prepared evidence')
    a=r['audit'];limits=p['physical_limits']
    check(a['max_volume_error']<=limits['volume_error_max'] and a['min_radius']>=limits['radius_min'] and
          a['max_clipping']<=limits['clipping_max'] and a['dilution_amount_error']<=limits['dilution_amount_error_max'],'Physical limits')
    with np.load(folder/'chemistry.npz') as z:arrays={k:z[k].copy() for k in z.files}
    conservation,boundary=inspect_history(h,arrays,j)
    n,dn=native[j['source']],native[j['donor_source']]
    check(digest(j['source'])==j['source_sha256'] and digest(j['donor_source'])==j['donor_source_sha256'],'Source hashes')
    check(j['origin']==j['environment_age'] and j['environment_age']!=j['state_age'],'Cross-age design')
    check(n['metadata']['time']==j['environment_age'] and dn['metadata']['time']==j['state_age'],'Donor/recipient ages')
    check(n['ids']==dn['ids']==h[0]['ids'] and j['recipient_context']=='high','Recipient identity')
    c=contexts[j['frozen_context']];cell=n['ids'].index(j['cell_id']);dc=dn['ids'].index(j['donor_cell_id'])
    check(cell==j['cell'] and dc==j['donor_cell'] and c['cell']==cell and c['dose']==j['dose'],'Correspondence/dose')
    late=next(v for v in native.values() if v['metadata']['config']['seed']==j['seed'] and v['metadata']['time']==78.)
    order=sorted(zip(late['u'][0],late['ids']))
    selected={'low':order[0][1],'high':min(zip(-late['u'][0],late['ids']))[1]}
    check(j['cell_id']==selected['high'] and j['donor_cell_id']==selected[j['state']],'Retrospective selection')
    np.testing.assert_array_equal(h[0]['volumes'],c['volumes'])
    np.testing.assert_array_equal(h[0]['delta'],c['delta'])
    tr,tc=n['u'].copy(),n['e'].copy();tr[:,cell]=dn['u'][:,dc];tc[:,cell]=dn['e'][:,dc]
    np.testing.assert_array_equal(tr,c['initial'])
    v=np.array(c['volumes'],dtype=np.longdouble)
    check(0<j['dose']<=.1*tr[0,cell]*v[cell],'Dose safety')
    with np.load(io.BytesIO(blob)) as z:
        after=np.stack((z['activator'],z['inhibitor']));ae=z['chemical_correction'].copy()
        np.testing.assert_array_equal(after,j['initial']);np.testing.assert_array_equal(ae,j['initial_correction'])
        meta=copy.deepcopy(n['metadata']);meta['config'].update(dt=j['dt'],steps=round((j['origin']+6)/j['dt']),save_every=round(.15/j['dt']));meta['step_number']=round(j['origin']/j['dt'])
        check(meta==json.loads(str(z['metadata'])),'Prepared nonchemical metadata')
        check(json.loads(str(z['withdrawal']))==dict(cell_id=j['cell_id'],origin=j['origin'],duration=0.,final_scale=1.),'Neutral schedule')
        check(str(z['numerical_backend'])=='optimized-mature-withdrawal-v1' and json.loads(str(z['backend_provenance']))==p['backend_provenance'],'Backend provenance')
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        for name,expected in n['members'].items():check(member_hash(z,name)==expected,'Nonchemical initial member changed: '+name)
    del blob
    ld=lambda x:x.astype(np.longdouble)
    transfer=np.asarray(((ld(tr)-ld(tc))-(ld(n['u'])-ld(n['e'])))*v,dtype=float)
    pulse=np.asarray(((ld(after)-ld(ae))-(ld(tr)-ld(tc)))*v,dtype=float)
    np.testing.assert_array_equal(transfer,j['transfer_amounts']);np.testing.assert_array_equal(pulse,j['delivered'])
    expected=np.zeros_like(pulse);expected[0,cell]=j['sign']*j['dose']
    check(j['pulse_amount']==expected[0,cell] and abs(pulse-expected).max()<=1e-10*j['dose'],'Amount pulse')
    for aa,bb in [(after,n['u']),(ae,n['e'])]:np.testing.assert_array_equal(np.delete(aa,cell,axis=1),np.delete(bb,cell,axis=1))
    np.testing.assert_array_equal(after[1],tr[1]);np.testing.assert_array_equal(ae[1],tc[1])
    if j['sign']==0:np.testing.assert_array_equal(after,tr);np.testing.assert_array_equal(ae,tc)
    for elapsed,name,index in [(3.,'restart-e3.npz',20),(6.,'final.npz',40)]:
        with np.load(folder/name) as z:
            meta=json.loads(str(z['metadata']))
            check(abs(meta['time']-j['origin']-elapsed)<1e-10 and meta['step_number']==round((j['origin']+elapsed)/j['dt']),'Checkpoint clock')
            check(not meta['divisions'] and meta['lineage']==n['metadata']['lineage'],'Checkpoint lineage')
            np.testing.assert_array_equal(np.stack((z['activator'],z['inhibitor'])),arrays['moving'][index])
            np.testing.assert_array_equal(z['polarity'],h[index]['polarity'])
    bf=bdf(arrays['moving'][0],np.array(h[0]['delta']))
    error=float(abs(np.log(bf/arrays['frozen'])).max())
    check(error<=1e-5 and r['frozen_solver_log_error']<=1e-5,'BDF/frozen error')
    localpins[str(folder/'result.json')]=digest(folder/'result.json')
    report=dict(case=j['key'],passed=True,bdf_log_error=error,conservation_error=conservation,boundary_max=boundary,audit=a,prefix_errors=pre['errors'])
    return j,h,arrays,bf,report,localpins


hist,arrays,bdfs,reports={},{},{},[]
with ThreadPoolExecutor(max_workers=2) as pool:
    for j,h,z,bf,report,localpins in pool.map(worker,p['jobs']):
        hist[j['key']]=h;arrays[j['key']]=z;bdfs[j['key']]=bf;reports.append(report);pins.update(localpins)
        print(j['key'],'PASS',flush=True)

# Read only the registered prefix of accepted same-age paths. Their full output
# hashes were checked above; do not count these as newly simulated paths.
for j in p['reused']:
    folder=Path(j['folder']);h=read(folder/'history.json')[:41]
    with np.load(folder/'chemistry.npz') as z:a={k:z[k][:41].copy() for k in z.files}
    inspect_history(h,a,j)
    key='reused_'+j['key']+'_age'+str(j['environment_age'])
    hist[key]=h;arrays[key]=a;j['audit_key']=key
    bf=bdf(a['moving'][0],np.array(h[0]['delta']));bdfs[key]=bf
    check(float(abs(np.log(bf/a['frozen'])).max())<=1e-5,'Reused BDF discrepancy')

pairs=[]
for i in range(0,72,2):
    js=p['jobs'][i:i+2];check([j['level'] for j in js]==['fine','refined'],'Pair order')
    check({k:v for k,v in js[0].items() if k not in ['key','dt','level']}=={k:v for k,v in js[1].items() if k not in ['key','dt','level']},'Matched initial state')
    e=dict.fromkeys(p['homologous_limits'],0.)
    for x,y in zip(hist[js[0]['key']],hist[js[1]['key']]):
        check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Paired correspondence')
        d,f=np.array(x['delta']),np.array(y['delta'])
        values=dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()),
            polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),
            relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),
            relative_transport_max=float(np.linalg.norm(d-f)/np.linalg.norm(f)))
        for k,v in values.items():e[k]=max(e[k],v)
    name=R/(js[0]['key']+'-comparison.json');saved=read(name)
    check(saved['passed'] and not saved['missing'],'Recorded pair failed')
    for k,v in e.items():check(v<=p['homologous_limits'][k] and abs(v-saved['errors'][k])<1e-14,'Paired metric')
    pins[str(name)]=digest(name);pairs.append(e)


def contrasts(w):
    e={(a,b):w[a,b,'high']-w[a,b,'low'] for a in [18,78] for b in [18,78]}
    return {**{f'state_separation_env{a}_state{b}':val for (a,b),val in e.items()},
        **{f'state_age_at_env{a}':e[a,78]-e[a,18] for a in [18,78]},
        **{f'environment_age_at_state{b}':e[78,b]-e[18,b] for b in [18,78]},
        'age_interaction':e[78,78]-e[78,18]-e[18,78]+e[18,18]}


outcomes=[];max_bdf_wave=0.;diagnostics=[]
for seed in p['histories']:
    jobs=[j for j in p['jobs']+p['reused'] if j['seed']==seed]
    index={(j['environment_age'],j['state_age'],j['state'],j['sign'],j['level']):j for j in jobs}
    check(len(index)==48,'Factorial design')
    saved=read(R/f'h{seed}-responses.json')
    for sign,label in [(-1,'minus'),(1,'plus')]:
        waves={'fine':{},'refined':{}};fw={};bw={};solver_error=0.
        for env in [18,78]:
            for age in [18,78]:
                for state in ['low','high']:
                    k=env,age,state
                    for level in ['fine','refined']:
                        j=index[(*k,sign,level)];cj=index[(*k,0,level)]
                        key=j.get('audit_key',j['key']);ck=cj.get('audit_key',cj['key'])
                        h,ch=hist[key],hist[ck];z,cz=arrays[key],arrays[ck];cell=j['cell'];dose=j['dose']
                        check(all(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10 for x,y in zip(h,ch)),'Control correspondence')
                        v=np.array([x['volumes'][cell] for x in h]);cv=np.array([x['volumes'][cell] for x in ch])
                        w=(z['moving'][:,:,cell]*v[:,None]-cz['moving'][:,:,cell]*cv[:,None])/dose
                        np.testing.assert_allclose(w[0],[sign,0],rtol=0,atol=1e-9);waves[level][k]=w
                        f=(z['frozen'][:,:,cell]-cz['frozen'][:,:,cell])*v[0]/dose
                        b=(bdfs[key][:,:,cell]-bdfs[ck][:,:,cell])*v[0]/dose
                        max_bdf_wave=max(max_bdf_wave,float(abs(f-b).max()))
                        name=f'h{seed}_high_env{env}_state{age}_{state}'
                        with np.load(Path(p['frozen_root'])/name/'paths.npz') as fz:
                            ref=(fz[label+'_radau'][:41,:,cell]-fz['control_radau'][:41,:,cell])*v[0]/dose
                        solver_error=max(solver_error,float(abs(f-ref).max()));fw[k]=ref;bw[k]=b
                        if level=='refined':
                            diagnostics.append(dict(history=seed,environment_age=env,state_age=age,state=state,sign=sign,
                                initial_chemistry=np.array(j['initial'])[:,cell].tolist(),
                                final_chemistry=z['moving'][-1,:,cell].tolist(),
                                moving_frozen_response_rms=rms(w-f),
                                unpulsed_endpoint=np.array(ch[-1]['chemistry'])[:,cell].tolist()))
        clock=max(float(abs(waves['fine'][k]-waves['refined'][k]).max()) for k in waves['fine'])
        check(clock<=p['waveform_max_error'] and solver_error<=1e-5,'Response gates')
        effects={level:contrasts(w) for level,w in waves.items()};fe,be=contrasts(fw),contrasts(bw)
        for name in effects['fine']:
            threshold=max(.01,5*rms(effects['fine'][name]-effects['refined'][name]))
            distances={l:rms(x[name]) for l,x in effects.items()}
            rec=next(x for x in saved if x['effect']==name and x['sign']==sign)
            check(all((v>threshold)==rec['resolved'] for v in distances.values()),'Classification')
            check(abs(threshold-rec['threshold'])<1e-14 and abs(clock-rec['waveform_clock_max'])<1e-14,'Classification metrics')
            for l,v in distances.items():check(abs(v-rec['distances'][l])<1e-14,'Distance')
            check(abs(rms(fe[name])-rec['frozen_distance'])<1e-14,'Frozen contrast')
            check(abs(rms(effects['refined'][name]-fe[name])-rec['moving_frozen_waveform_rms'])<1e-14,'Moving/frozen comparison')
            check(abs(solver_error-rec['frozen_solver_waveform_max'])<1e-14,'Frozen waveform gate')
            check((rms(be[name])>.01)==(rec['frozen_distance']>.01),'BDF frozen classification')
            outcomes.append(dict(rec,bdf_frozen_distance=rms(be[name])))
    pins[str(R/f'h{seed}-responses.json')]=digest(R/f'h{seed}-responses.json')
check(len(reports)==72 and len(pairs)==36 and len(outcomes)==54 and max_bdf_wave<=1e-5,'Final counts/BDF gate')
for path in [R/'protocol.json',R/'status.json']:
    pins[str(path)]=digest(path)
out=dict(passed=True,protocol_sha256=digest(R/'protocol.json'),reports=reports,pairs=pairs,outcomes=outcomes,
    diagnostics=diagnostics,max_bdf_normalized_wave_error=max_bdf_wave,
    evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,
    scope='Three existing histories, retrospective high-recipient selection, both signs, immediate six-unit challenge. Separate saved-data/checkpoint/amount/BDF/timestep/response audit; full mechanics not rerun. No new cohort, durable memory, identity or polarity-necessity claim.')
(O/'review.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print('REVIEW PASS',out['seconds'],flush=True)
