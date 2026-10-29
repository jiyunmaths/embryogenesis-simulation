"""Independent local RHS reconstruction, BDF verification and waveform metrics."""
from pathlib import Path
import json,time,hashlib
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path('archive/study-runs/2026-10-14-fresh-clamped-neighbors');HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dist(a,b,t):
    q=np.mean((a-b)**2,axis=1);return float(np.sqrt(np.sum((q[1:]+q[:-1])*np.diff(t)/2)/(t[-1]-t[0])))
def label(rd,dd,sep):
    if sep<=.01:return 'uninformative'
    if rd-dd>.001:return 'donor-nearer'
    if dd-rd>.001:return 'recipient-nearer'
    return 'ambiguous'
def run():
    start=time.monotonic();p=json.loads((ROOT/'protocol.json').read_text());s=json.loads((ROOT/'summary.json').read_text());assert json.loads((ROOT/'status.json').read_text())['state']=='completed_pending_review';assert len(s['results'])==24
    pins={**p['source_sha256'],**p['input_sha256']}
    for f,h in pins.items():assert sha(f)==h
    errors=[];metric_errors=[];wave_errors=[]
    for r in s['results']:
        j=r['job'];file=ROOT/j['job_key']/'paths.npz';assert sha(file)==r['paths_sha256']
        with np.load(j['intact_source']) as z:intact={k:z[k].copy() for k in z.files}
        ids=intact['ids'];vol=intact['volumes'];d=intact['delta'];pair=[list(ids).index(i) for i in j['selection']['ids']];beta=j['beta'];da=j['da'];db=j['db']
        with np.load(file) as z:
            t=z['times'];assert np.array_equal(t,p['times']);waves={};refs={}
            for arm in p['arms']:
                state=intact[arm+'_control'][0]
                for pos,cell in enumerate(pair):
                    def rhs(time,y):
                        # Build whole-cell concentrations, replace only target, then read target flux.
                        u=state.copy();u[:,cell]=y;a,b=y
                        return np.array([a*a/b-a+da*sum(d[cell,k]*u[0,k] for k in range(len(ids))),beta*(a*a-b)+db*sum(d[cell,k]*u[1,k] for k in range(len(ids)))])
                    def jac(time,y):
                        a,b=y;return np.array([[2*a/b-1+da*d[cell,cell],-a*a/b**2],[2*beta*a,-beta+db*d[cell,cell]]])
                    base=next(b for b in r['baselines'] if b['arm']==arm and b['cell_id']==int(ids[cell]))
                    assert abs(float(abs(rhs(0,state[:,cell])).max())-base['rhs_max'])<1e-10
                    assert abs(float(np.linalg.eigvals(jac(0,state[:,cell])).real.max())-base['jacobian_max_real'])<1e-10
                    for suffix in ['control','0','1']:
                        key=f'{arm}_{pos}_{suffix}';initial=state[:,cell].copy()
                        if suffix!='control':initial[0]*=p['factors'][int(suffix)]
                        saved=z[key];assert np.array_equal(saved[0],initial);assert np.isfinite(saved).all() and (saved>0).all()
                        sol=solve_ivp(rhs,(0,240),initial,t_eval=t,method='BDF',jac=jac,rtol=5e-13,atol=5e-15);assert sol.success and (sol.y>0).all();ref=sol.y.T;error=float(abs(np.log(ref/saved)).max());assert error<1e-5;errors.append(error);refs[key]=ref
                        if suffix!='control':
                            amplitude=abs(np.log(p['factors'][int(suffix)]));wave=np.log(saved/z[f'{arm}_{pos}_control'])/amplitude;assert np.array_equal(wave,z[key+'_wave']);waves[key]=wave
                            rw=np.log(ref/refs[f'{arm}_{pos}_control'])/amplitude;refs[key+'_wave']=rw;wave_errors.append(float(abs(rw-wave).max()))
            for row in r['changes']:
                pos=j['selection']['ids'].index(row['cell_id']);cell=pair[pos];k=p['factors'].index(row['factor']);key=f"{row['arm']}_{pos}_{k}";keep=t<=row['window'];w=waves[key][keep];iw=np.log(intact[key][:,:,cell]/intact[row['arm']+'_control'][:,:,cell])/abs(np.log(row['factor']));iw=iw[keep];value=dist(w,iw,t[keep]);norm=dist(iw,np.zeros_like(iw),t[keep]);metric_errors.extend([abs(value-row['waveform_distance']),abs(value/norm-row['relative_waveform_change'])])
            for row in r['comparisons']:
                pos=j['selection']['ids'].index(row['cell_id']);k=p['factors'].index(row['factor']);keep=t<=row['window'];keys=[f"{row['arm']}_{pos}_{k}",f'untouched_{pos}_{k}',f'untouched_{1-pos}_{k}']
                for source in [waves,{key:refs[key+'_wave'] for key in waves}]:
                    w,rec,don=[source[key][keep] for key in keys];rd=dist(w,rec,t[keep]);dd=dist(w,don,t[keep]);sep=dist(rec,don,t[keep]);assert label(rd,dd,sep)==row['classification']
                    if source is waves:metric_errors.extend([abs(rd-row['recipient_distance']),abs(dd-row['donor_distance']),abs(sep-row['reference_separation'])])
    for f,h in pins.items():assert sha(f)==h
    assert max(metric_errors)<1e-12
    out=dict(passed=True,histories=3,contexts=24,bdf_trajectories=len(errors),max_bdf_log_error=max(errors),max_waveform_error=max(wave_errors),max_metric_error=max(metric_errors),all_bdf_classifications_agree=True,seconds=time.monotonic()-start,protocol_sha256=sha(ROOT/'protocol.json'),summary_sha256=sha(ROOT/'summary.json'),review_source_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
