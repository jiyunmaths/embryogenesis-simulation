"""Independent partial-data audit before reporting-only recovery; no runner imports.

Hashes all retained checkpoint files. Reconstructs saved-array physical/clock
checks, pulse amounts, waiting joins and responses, and integrates frozen
references with BDF. Does not rerun full mechanics or promote an unfinished study.
"""
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, trapezoid

R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
O=Path(__file__).resolve().parent
T=np.arange(41)*.15
read=lambda p:json.loads(Path(p).read_text())
cache={}


def check(ok,message):
    if not ok:raise ValueError(message)


def digest(path):
    path=Path(path);s=path.stat();key=(str(path.resolve()),s.st_size,s.st_mtime_ns)
    if key not in cache:
        h=hashlib.sha256()
        with path.open('rb') as f:
            for block in iter(lambda:f.read(4194304),b''):h.update(block)
        cache[key]=h.hexdigest()
    return cache[key]


def integrate(initial,delta,times):
    def fun(t,y):
        a,b=y.reshape(2,16)
        return np.stack((a*a/b-a+.02*(delta@a),2*(a*a-b)+.55*(delta@b))).ravel()
    s=solve_ivp(fun,(0.,float(times[-1])),initial.ravel(),method='BDF',t_eval=times,rtol=1e-12,atol=1e-14)
    check(s.success and np.isfinite(s.y).all() and (s.y>0).all(),'BDF integration')
    return s.y.T.reshape(len(times),2,16)


def rms(x):return float(np.sqrt(trapezoid(np.mean(x*x,axis=1),T)/6.))


def checkpoint(path):
    with np.load(path) as z:
        return dict(u=np.stack((z['activator'],z['inhibitor'])),e=z['chemical_correction'].copy(),
            ids=z['ids'].tolist(),parents=z['parents'].tolist(),polarity=z['polarity'].copy(),
            target=z['target'].copy(),meta=json.loads(str(z['metadata'])))


def history_grid(h,origin,horizon):
    tt=np.arange(round(horizon/.15)+1)*.15
    check(len(h)==len(tt),'History length')
    np.testing.assert_allclose([x['elapsed'] for x in h],tt,rtol=0,atol=1e-10)
    np.testing.assert_allclose([x['time'] for x in h],origin+tt,rtol=0,atol=1e-10)
    return tt


began=time.monotonic();p=read(R/'protocol.json');stopped=read(R/'status.json')
check(stopped['state']=='failed' and stopped['error']=='StopIteration()' and stopped['completed']==64,'Exact reporting stop')
check(stopped['protocol_sha256']==digest(R/'protocol.json'),'Protocol identity')
check(not list(R.rglob('failure.json')),'Unexpected path failure')
log=(R/'run.log').read_text()
check('all_records.extend(assess(root,p,seed,jobs))' in log and '==(seed,env,age,state))' in log and log.rstrip().endswith('StopIteration'),'Recorded reporting traceback')
manifests={seed:read(R/f'h{seed}-challenges.json')['jobs'] for seed in p['histories']}
all_jobs=p['jobs']+[j for jobs in manifests.values() for j in jobs]
completed=[j for j in all_jobs if (R/j['key']/'result.json').exists()]
check(len(completed)==64 and len(p['jobs'])==24 and all(j['stage']=='wait' or j['seed']==1101 for j in completed),'Completed scope')
pins={**p['source_sha256'],**p['input_sha256']}
for j in completed:
    r=read(R/j['key']/'result.json')
    check(r['passed'] and r['job']==j and r['protocol_sha256']==digest(R/'protocol.json'),'Result identity')
    pins.update(r['evidence_sha256'])
    pins[str(R/j['key']/'result.json')]=digest(R/j['key']/'result.json')
for seed in p['histories']:
    d=read(R/f'h{seed}-dose.json');m=read(R/f'h{seed}-challenges.json')
    check(m['dose_sha256']==digest(R/f'h{seed}-dose.json'),'Manifest dose identity')
    pins.update(d['waiting_evidence_sha256'])
    f=read(R/f'h{seed}-frozen-reference'/'result.json');pins.update(f['evidence_sha256'])
    for path in [R/f'h{seed}-dose.json',R/f'h{seed}-challenges.json',R/f'h{seed}-frozen-reference'/'result.json']:
        pins[str(path)]=digest(path)


def verify_pin(item):
    path,expected=item;check(digest(path)==expected,'Evidence drift: '+path)


with ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(verify_pin,pins.items()))
print('ALL PINNED SOURCE/INPUT/COMPLETED CHECKPOINT HASHES PASS',flush=True)
hist={};arrays={};bdfs={};reports=[];max_bdf=0.;max_wave=0.
for j in completed:
    folder=R/j['key'];r=read(folder/'result.json');pre=read(folder/'prefix.json');h=read(folder/'history.json')
    tt=history_grid(h,j['origin'],j['horizon'])
    check(pre['passed'] and pre['steps']==8 and pre['exact_restore'],'Prefix')
    check(all(np.isfinite(v) and v<=p['prefix_limits'][k] for k,v in pre['errors'].items()),'Prefix metrics')
    check(r['exact_restart_elapsed']==([9.] if j['stage']=='wait' else [3.]),'Exact replay')
    check(abs(r['final_time']-j['origin']-j['horizon'])<1e-10,'Endpoint clock')
    a=r['audit'];lim=p['physical_limits']
    check(a['max_volume_error']<=lim['volume_error_max'] and a['min_radius']>=lim['radius_min'] and a['max_clipping']<=lim['clipping_max'] and a['dilution_amount_error']<=lim['dilution_amount_error_max'],'Physical audit')
    with np.load(folder/'chemistry.npz') as z:data={k:z[k].copy() for k in z.files}
    np.testing.assert_allclose(data['times'],tt,rtol=0,atol=1e-10)
    for name in ['moving','frozen']:
        check(data[name].shape==(len(tt),2,16) and np.isfinite(data[name]).all() and (data[name]>0).all(),'Positive complete chemistry')
        np.testing.assert_array_equal(data[name][0],j['initial'])
    np.testing.assert_array_equal(data['moving'],[x['chemistry'] for x in h])
    residual=0.;boundary=0.
    for x in h:
        check(x['ids']==h[0]['ids'] and x['parents']==h[0]['parents'] and not x['dividing_ids'] and all(v==1 for v in x['nondividing_components']),'Lineage/connectivity')
        boundary=max(boundary,x['boundary_occupancy']);check(boundary<lim['boundary_max'],'Boundary')
        v,d=np.array(x['volumes']),np.array(x['delta']);mass=v[:,None]*d
        check(np.isfinite(v).all() and (v>0).all() and np.isfinite(d).all(),'Geometry arrays')
        residual=max(residual,float(abs(v@d).max()),float(abs(d.sum(1)).max()),float(abs(mass-mass.T).max()))
        check(residual<1e-10,'Transport conservation')
        lap=-np.sqrt(v)[:,None]*d/np.sqrt(v)[None,:]
        np.testing.assert_allclose(np.linalg.eigvalsh((lap+lap.T)/2),x['spectrum'],rtol=0,atol=1e-11)
    source=checkpoint(j['source']);prepared=checkpoint(folder/'prepared.npz')
    check(digest(j['source'])==j['source_sha256'],'Starting checkpoint hash')
    np.testing.assert_array_equal(prepared['u'],j['initial']);np.testing.assert_array_equal(prepared['e'],j['initial_correction'])
    check(prepared['ids']==source['ids']==h[0]['ids'] and prepared['parents']==source['parents']==h[0]['parents'],'Prepared lineage')
    np.testing.assert_array_equal(prepared['polarity'],source['polarity']);np.testing.assert_array_equal(prepared['target'],source['target'])
    check(prepared['meta']['time']==j['origin'] and prepared['meta']['config']['dt']==j['dt'],'Prepared clock')
    before,ec=source['u'].copy(),source['e'].copy();cell=j['cell'];v=np.array(h[0]['volumes'])
    if j['stage']=='immediate':
        donor=checkpoint(j['donor_source']);dc=j['donor_cell']
        check(donor['ids']==source['ids'] and donor['ids'][dc]==j['donor_cell_id'],'Donor correspondence')
        before[:,cell]=donor['u'][:,dc];ec[:,cell]=donor['e'][:,dc]
    if j['stage']=='wait':
        np.testing.assert_array_equal(before,prepared['u']);np.testing.assert_array_equal(ec,prepared['e'])
    else:
        check(0<j['dose']<=.1*before[0,cell]*v[cell],'Safe pulse')
        ld=lambda x:x.astype(np.longdouble)
        amount=np.asarray(((ld(prepared['u'])-ld(prepared['e']))-(ld(before)-ld(ec)))*v.astype(np.longdouble),dtype=float)
        expected=np.zeros_like(amount);expected[0,cell]=j['sign']*j['dose']
        np.testing.assert_array_equal(amount,j['delivered'])
        check(abs(amount-expected).max()<=1e-10*j['dose'],'Pulse amount accounting')
        for x,y in [(prepared['u'],before),(prepared['e'],ec)]:
            np.testing.assert_array_equal(np.delete(x,cell,axis=1),np.delete(y,cell,axis=1));np.testing.assert_array_equal(x[1],y[1])
    for elapsed,name in [(9. if j['stage']=='wait' else 3.,'restart-e9.npz' if j['stage']=='wait' else 'restart-e3.npz'),(j['horizon'],'final.npz')]:
        cp=checkpoint(folder/name);index=round(elapsed/.15)
        check(abs(cp['meta']['time']-j['origin']-elapsed)<1e-10 and cp['meta']['step_number']==round((j['origin']+elapsed)/j['dt']),'Checkpoint time')
        np.testing.assert_array_equal(cp['u'],data['moving'][index]);np.testing.assert_array_equal(cp['polarity'],h[index]['polarity'])
        check(cp['ids']==h[0]['ids'] and not cp['meta']['divisions'],'Checkpoint cell IDs')
    bf=integrate(data['moving'][0],np.array(h[0]['delta']),tt)
    err=float(abs(np.log(bf/data['frozen'])).max());max_bdf=max(max_bdf,err)
    check(err<=1e-5 and r['frozen_solver_log_error']<=1e-5,'Frozen BDF log error')
    hist[j['key']]=h;arrays[j['key']]=data;bdfs[j['key']]=bf
    reports.append(dict(case=j['key'],passed=True,bdf_log_error=err,conservative_residual=residual,boundary_max=boundary))
    print(j['key'],'DATA PASS',flush=True)

# Entire 24-unit waits include the original accepted prefixes, with no seam reset.
waiting={}
for j in p['jobs']:
    prefix=read(Path(j['prefix_folder'])/'history.json');tail=hist[j['key']]
    history_grid(prefix,j['environment_age'],6.)
    check(prefix[-1]['ids']==tail[0]['ids'] and prefix[-1]['parents']==tail[0]['parents'],'Wait seam lineage')
    np.testing.assert_array_equal(prefix[-1]['chemistry'],tail[0]['chemistry'])
    for k in ['volumes','delta','polarity','centers']:np.testing.assert_allclose(prefix[-1][k],tail[0][k],rtol=0,atol=1e-12)
    waiting[j['key']]=prefix+[dict(x,elapsed=x['elapsed']+6.) for x in tail[1:]]
    history_grid(waiting[j['key']],j['environment_age'],24.)

pairs=[]
for i in range(0,64,2):
    js=completed[i:i+2];check([j['level'] for j in js]==['fine','refined'],'Pair order')
    hs=[waiting[j['key']] if j['stage']=='wait' else hist[j['key']] for j in js]
    e=dict.fromkeys(p['homologous_limits'],0.)
    for x,y in zip(*hs):
        check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Clock pairing')
        d,f=np.array(x['delta']),np.array(y['delta'])
        cur=dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),relative_transport_max=float(np.linalg.norm(d-f)/np.linalg.norm(f)))
        for k,v in cur.items():e[k]=max(e[k],v)
    file=R/(js[0]['key']+'-comparison.json');saved=read(file)
    check(saved['passed'] and not saved['missing'],'Recorded pair')
    for k,v in e.items():check(v<=p['homologous_limits'][k] and abs(v-saved['errors'][k])<1e-14,'Reconstructed pair')
    pins[str(file)]=digest(file);pairs.append(e)

# The moving endpoints independently determine the recorded common dose.
for seed in p['histories']:
    amounts=[]
    for j in [j for j in p['jobs'] if j['seed']==seed]:
        for h in [waiting[j['key']][0],waiting[j['key']][-1]]:amounts.append(h['chemistry'][0][j['cell']]*h['volumes'][j['cell']])
    cap=next(x['dose'] for x in p['frozen_dose_plan'] if x['history']==seed)
    expected=min(cap,.09*min(amounts));record=read(R/f'h{seed}-dose.json')
    check(record['dose']==expected and record['limiting_amount']==min(amounts),'Common dose calibration')
    check(all(j['dose']==expected for j in manifests[seed]),'Common challenge doses')

saved=read(O/'h1101-responses.json');outcomes=[];waves={};max_bdf_wave=0.
for j in manifests[1101]:
    if j['sign']==0:continue
    key=j['key'];h=hist[key];z=arrays[key];cell=j['cell'];dose=j['dose']
    if j['stage']=='delayed':
        cj=next(c for c in manifests[1101] if c['sign']==0 and (c['environment_age'],c['state_age'],c['state'],c['level'])==(j['environment_age'],j['state_age'],j['state'],j['level']))
        ch=hist[cj['key']];cz=arrays[cj['key']];bc=bdfs[cj['key']]
    else:
        folder=Path(j['prefix_folder']);ch=read(folder/'history.json')
        with np.load(folder/'chemistry.npz') as zz:cz={k:zz[k].copy() for k in zz.files}
        bc=integrate(cz['moving'][0],np.array(ch[0]['delta']),T)
    check(all(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10 for x,y in zip(h,ch)),'Response control correspondence')
    v=np.array([x['volumes'][cell] for x in h]);vc=np.array([x['volumes'][cell] for x in ch])
    w=(z['moving'][:,:,cell]*v[:,None]-cz['moving'][:,:,cell]*vc[:,None])/dose
    np.testing.assert_allclose(w[0],[j['sign'],0],rtol=0,atol=1e-9)
    waves[j['stage'],j['environment_age'],j['state_age'],j['state'],j['sign'],j['level']]=w
    bw=(bdfs[key][:,:,cell]-bc[:,:,cell])*v[0]/dose
    fw=(z['frozen'][:,:,cell]-cz['frozen'][:,:,cell])*v[0]/dose
    max_bdf_wave=max(max_bdf_wave,float(abs(bw-fw).max()))
check(max_bdf_wave<=1e-5,'Independent normalized frozen solver gate')
for stage in ['immediate','delayed']:
    for env,age in [(18,78),(78,18)]:
        for sign in [-1,1]:
            es={l:waves[stage,env,age,'high',sign,l]-waves[stage,env,age,'low',sign,l] for l in ['fine','refined']}
            threshold=max(.01,5*rms(es['fine']-es['refined']));distances={l:rms(v) for l,v in es.items()}
            clock=max(float(abs(waves[stage,env,age,state,sign,'fine']-waves[stage,env,age,state,sign,'refined']).max()) for state in ['low','high'])
            check(clock<=p['waveform_max_error'],'Normalized waveform timestep gate')
            rec=next(x for x in saved if (x['stage'],x['environment_age'],x['state_age'],x['sign'])==(stage,env,age,sign))
            check(all((v>threshold)==rec['resolved'] for v in distances.values()),'Response classification')
            for l,v in distances.items():check(abs(v-rec['distances'][l])<1e-14,'Response distance')
            check(abs(clock-rec['waveform_clock_max'])<1e-14 and abs(threshold-rec['threshold'])<1e-14,'Response metrics')
            outcomes.append(rec)
retention=read(O/'h1101-waiting-separation.json')
for rec in retention:
    js=[next(j for j in p['jobs'] if (j['seed'],j['environment_age'],j['state_age'],j['state'],j['level'])==(1101,rec['environment_age'],rec['state_age'],state,rec['level'])) for state in ['low','high']]
    a,b=[np.array([x['chemistry'] for x in waiting[j['key']]]) for j in js];cell=js[0]['cell'];log=np.log(a/b)
    np.testing.assert_array_equal(np.sqrt(np.mean(log[:,:,cell]**2,axis=1)),rec['target_log_rms'])
    np.testing.assert_array_equal(np.sqrt(np.mean(np.delete(log,cell,axis=2)**2,axis=(1,2))),rec['neighbor_log_rms'])

# Full frozen waiting reference: the BDF challenge uses its own waiting endpoint.
max_reference_log=0.;max_reference_wave=0.
for c in p['frozen_contexts']:
    seed=c['history'];dose=read(R/f'h{seed}-dose.json')['dose'];cell=c['cell'];v=c['volumes'][cell];delta=np.array(c['delta'])
    wait=integrate(np.array(c['transfer_initial']),delta,np.arange(161)*.15)
    with np.load(R/f'h{seed}-frozen-reference'/(c['key']+'.npz')) as z:
        for stage in ['immediate','delayed']:
            start=np.array(c['transfer_initial']) if stage=='immediate' else wait[-1]
            bf={}
            for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
                initial=start.copy();initial[0,cell]+=sign*dose/v;bf[label]=integrate(initial,delta,T)
                for m in ['dop','radau']:max_reference_log=max(max_reference_log,float(abs(np.log(bf[label]/z[f'{stage}_{label}_{m}'])).max()))
            for label in ['minus','plus']:
                bw=(bf[label][:,:,cell]-bf['control'][:,:,cell])*v/dose
                for m in ['dop','radau']:
                    fw=(z[f'{stage}_{label}_{m}'][:,:,cell]-z[f'{stage}_control_{m}'][:,:,cell])*v/dose
                    max_reference_wave=max(max_reference_wave,float(abs(bw-fw).max()))
check(max_reference_log<=1e-5 and max_reference_wave<=1e-5,'Full frozen-wait reference BDF error')
check(read(R/'status.json')==stopped,'Stopped state changed during review')
for f in [R/'protocol.json',R/'status.json',R/'run.log',O/'h1101-responses.json',O/'h1101-waiting-separation.json']:
    pins[str(f)]=digest(f)
out=dict(passed=True,completed_paths=64,completed_waits=24,completed_challenges=40,paired_comparisons=32,
    completed_response_histories=[1101],pending_response_histories=[1102,1103],outcomes=outcomes,
    reports=reports,pairs=pairs,max_bdf_log_error=max_bdf,max_bdf_normalized_wave_error=max_bdf_wave,
    max_full_frozen_reference_log_error=max_reference_log,max_full_frozen_reference_wave_error=max_reference_wave,
    stopped_status=stopped,protocol_sha256=digest(R/'protocol.json'),evidence_sha256=pins,
    review_source_sha256=digest(__file__),seconds=time.monotonic()-began,
    scope='Partial audit of 64 immutable completed paths, 32 saved-array timestep pairs and history1101 responses, with independent BDF references and amount checks. All completed checkpoint hashes verified; full voxel-member comparison and complete three-history acceptance remain pending. Does not rerun mechanics.')
(O/'review.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print('PARTIAL REVIEW PASS',out['seconds'],flush=True)
