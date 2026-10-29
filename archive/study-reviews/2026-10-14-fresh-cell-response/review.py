"""Third-solver review using separate equations and waveform reconstruction."""
from pathlib import Path
import json,time,hashlib
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path('archive/study-runs/2026-10-14-fresh-cell-response');HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dist(a,b,t):
    square=((a-b)**2).mean(axis=1)
    return float(np.sqrt(np.sum(np.diff(t)*(square[1:]+square[:-1])/2)/(t[-1]-t[0])))
def label(rec,don,sep):
    if sep<=.01:return 'uninformative'
    if rec-don>.001:return 'donor-nearer'
    if don-rec>.001:return 'recipient-nearer'
    return 'ambiguous'
def run():
    started=time.monotonic();p=json.loads((ROOT/'protocol.json').read_text());s=json.loads((ROOT/'summary.json').read_text());assert json.loads((ROOT/'status.json').read_text())['state']=='completed_pending_review';assert len(s['results'])==24
    pins={**p['source_sha256'],**p['input_sha256']}
    for f,h in pins.items():assert sha(f)==h
    errors=[];metric_errors=[];wave_errors=[]
    for result in s['results']:
        j=result['job'];path=ROOT/j['job_key']/'paths.npz';assert sha(path)==result['paths_sha256']
        with np.load(j['response_source']) as z:states={a:z[a][-1] for a in p['arms']};ids=z['ids'];v=z['volumes'];d=z['delta']
        n=len(ids);pair=[list(ids).index(i) for i in j['selection']['ids']];beta=j['beta'];da=j['da'];db=j['db']
        def rhs(t,y):
            a,b=y[:n],y[n:];return np.r_[a*a/b-a+da*(d@a),beta*(a*a-b)+db*(d@b)]
        def jac(t,y):
            a,b=y[:n],y[n:];return np.block([[np.diag(2*a/b-1)+da*d,np.diag(-a*a/b**2)],[np.diag(2*beta*a),-beta*np.eye(n)+db*d]])
        with np.load(path) as z:
            t=z['times'];assert np.array_equal(t,p['times']);waves={};refwaves={};refs={}
            for arm in p['arms']:
                assert abs(rhs(0,states[arm].ravel())).max()<1e-6
                assert np.linalg.eigvals(jac(0,states[arm].ravel())).real.max()< -1e-8
                keys=[arm+'_control']+[f'{arm}_{i}_{k}' for i in range(2) for k in range(2)]
                for key in keys:
                    initial=states[arm].copy()
                    if not key.endswith('control'):
                        pos,k=map(int,key.split('_')[-2:]);initial[0,pair[pos]]*=p['factors'][k]
                    saved=z[key];assert np.array_equal(initial,saved[0]);assert (saved>0).all() and np.isfinite(saved).all()
                    sol=solve_ivp(rhs,(0,240),initial.ravel(),t_eval=t,method='BDF',jac=jac,rtol=5e-13,atol=5e-15)
                    assert sol.success and (sol.y>0).all();ref=sol.y.T.reshape(saved.shape);error=float(abs(np.log(ref/saved)).max());assert error<1e-5;errors.append(error);refs[key]=ref
                    if not key.endswith('control'):
                        cell=pair[pos];amplitude=abs(np.log(p['factors'][k]));waves[key]=np.log(saved[:,:,cell]/z[arm+'_control'][:,:,cell])/amplitude;refwaves[key]=np.log(ref[:,:,cell]/refs[arm+'_control'][:,:,cell])/amplitude
                        wave_errors.append(float(abs(waves[key]-refwaves[key]).max()))
            for row in result['comparisons']:
                pos=j['selection']['ids'].index(row['cell_id']);k=p['factors'].index(row['factor']);keep=t<=row['window'];names=[f"{row['arm']}_{pos}_{k}",f'untouched_{pos}_{k}',f'untouched_{1-pos}_{k}']
                for wave in [waves,refwaves]:
                    w,rec,don=[wave[key][keep] for key in names];rd=dist(w,rec,t[keep]);dd=dist(w,don,t[keep]);sep=dist(rec,don,t[keep]);assert label(rd,dd,sep)==row['classification']
                    if wave is waves:
                        metric_errors.extend([abs(rd-row['recipient_distance']),abs(dd-row['donor_distance']),abs(sep-row['reference_separation'])])
            for trial in result['trials']:
                cell=list(ids).index(trial['cell_id']);expected=(trial['factor']-1)*states[trial['arm']][0,cell]*v[cell];assert abs(expected-trial['amount_added'])<1e-12
    for f,h in pins.items():assert sha(f)==h
    assert max(metric_errors)<1e-12
    out=dict(passed=True,independent_histories=3,contexts=24,bdf_trajectories=len(errors),max_bdf_log_error=max(errors),max_normalized_waveform_error=max(wave_errors),max_reconstructed_distance_error=max(metric_errors),all_bdf_classifications_agree=True,seconds=time.monotonic()-started,summary_sha256=sha(ROOT/'summary.json'),protocol_sha256=sha(ROOT/'protocol.json'),review_source_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
