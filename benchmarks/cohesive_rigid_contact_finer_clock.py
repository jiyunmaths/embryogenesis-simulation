"""Preregistered reduced force-driven cohesive contact panel."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from embryo.cohesive_rigid_contact import simulate, rhs, force, incidence
from embryo.consistent_metric_contact_event import triangle_area, signed_volume, open_mesh
from benchmarks.consistent_metric_contact_event import shell_closed, quality

ROOT=Path(__file__).resolve().parents[1]
SOURCE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-matched-clock-v1')
AUDIT=ROOT/'archive/study-reviews/2026-11-15-rim-consistent-matched-clock/panel-independent-reconciliation.json'
PROTOCOL=ROOT/'docs/cohesive_rigid_contact_finer_clock_protocol.md'
PARENT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/cohesive-rigid-contact-v2/result.json')
PARENT_AUDIT=ROOT/'archive/study-reviews/2026-11-16-cohesive-rigid-contact/independent-audit.json'
CODE=ROOT/'embryo/cohesive_rigid_contact.py'
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def json_scalar(value):
    if isinstance(value,np.generic): return value.item()
    raise TypeError(type(value).__name__)

def reference(area,volumes,branch,times):
    c=np.array([.4,.4,.4]) if branch=='uniform' else np.array([1.,.2,.3])
    y=np.r_[0.,0.,0.,c*volumes,np.zeros(3)]
    kw=dict(method='DOP853',rtol=2.3e-14,atol=1e-14,dense_output=True,max_step=.03)
    if branch in ('fixed','subthreshold'):
        s=solve_ivp(lambda t,x:rhs(t,x,area,volumes,0,branch),(0.,4.),y,**kw)
        if not s.success:raise RuntimeError(s.message)
        return s.sol(times).T,[]
    o=.5
    a=solve_ivp(lambda t,x:rhs(t,x,area,volumes,0,branch),(0.,o),y,**kw)
    def close(t,x):return x[0]
    close.direction=-1;close.terminal=True
    b=solve_ivp(lambda t,x:rhs(t,x,area,volumes,1,branch),(o,4.),a.y[:,-1],events=close,**kw)
    if len(b.t_events[0])!=1: raise RuntimeError('no closure')
    tc=float(b.t_events[0][0]); last=b.y[:,-1].copy();last[0]=0
    csol=solve_ivp(lambda t,x:rhs(t,x,area,volumes,0,branch),(tc,4.),last,**kw)
    if not all(x.success for x in (a,b,csol)):raise RuntimeError('reference failed')
    out=np.zeros((len(times),len(y)))
    for i,t in enumerate(times):out[i]=a.sol(t) if t<=o else b.sol(t) if t<=tc else csol.sol(t)
    return out,[('open',o),('close',tc)]

def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    source=json.loads((SOURCE/'result.json').read_text()); audit=json.loads(AUDIT.read_text())
    if not source['passed'] or not audit['independently_passed'] or audit.get('producer_sha256')!=sha(SOURCE/'result.json'):raise RuntimeError('source audit invalid')
    parent=json.loads(PARENT.read_text());parent_audit=json.loads(PARENT_AUDIT.read_text())
    if parent['passed'] or not parent_audit['audit_passed'] or parent_audit['producer_report_sha256']!=sha(PARENT): raise RuntimeError('original failure has not been independently verified')
    inputs=[PROTOCOL,CODE,Path(__file__),ROOT/'docs/cohesive_rigid_contact_protocol.md',ROOT/'benchmarks/cohesive_rigid_contact.py',PARENT,PARENT_AUDIT,SOURCE/'result.json',AUDIT]+[SOURCE/f'control_n{n}_dt16384.npz' for n in (16,32,64)]
    pins={str(p):sha(p) for p in inputs};result={'pins_before':pins,'meshes':{},'cases':{},'scope':'prescribed force, rigid doublet, no deformable mechanics'}
    for n in (16,32,64):
        label=f'control_n{n}_dt16384'; path=SOURCE/(label+'.npz')
        if source['cases'][label]['states_sha']!=sha(path):raise RuntimeError('source mismatch')
        with np.load(path,allow_pickle=False) as z:
            x=z['states'][0].copy();faces=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];patch=z['interface_faces'].copy()
        ids,xs,fs=open_mesh(x,faces,0.);area=triangle_area(x,patch); vols=np.array([signed_volume(x,f) for f in faces]+[4.])
        if min(vols)<=0 or not all(shell_closed(f) for f in faces+fs):raise RuntimeError('invalid geometry')
        free=sum(triangle_area(x,f) for f in faces)-2*area; u0=free+1.2*area
        np.savez_compressed(out/f'geometry_n{n}.npz',vertices=x,cell_faces_0=faces[0],cell_faces_1=faces[1],interface_faces=patch,ids_0=ids[0],ids_1=ids[1],open_faces_0=fs[0],open_faces_1=fs[1],volumes=vols)
        result['meshes'][str(n)]={'area':area,'volumes':vols.tolist(),'bonded_energy':u0,'geometry_sha256':sha(out/f'geometry_n{n}.npz'),'qualities':[quality(x,f) for f in faces]}
        for branch in ('event','impermeable','fixed','uniform','subthreshold'):
            for den in (1280,2560):
                times,states,phase,events=simulate(area,vols,branch,den)
                load=np.array([force(t)*(.25 if branch=='subthreshold' else 1.) for t in times]);eta=8*area
                velocity=np.where(phase==1,load-np.exp(-states[:,0]/.1),0.)
                traction=eta*np.exp(-states[:,0]/.1)
                reaction=np.where(phase==0,traction-eta*load,0.)
                energy=u0+.8*area*(1-np.exp(-states[:,0]/.1))
                ref,refevents=reference(area,vols,branch,times)
                delta=states[:,3:6]-states[0,3:6]-states[:,6:9]@incidence().T
                residual=energy-energy[0]-states[:,1]+states[:,2]
                concentrations=states[:,3:6]/vols
                event_verts=[]
                for _,t in events:
                    idx=np.flatnonzero(times==t)[0];g=states[idx,0]
                    event_verts.append([xs[k]+[0,0,(g/2 if k==0 else -g/2)] for k in range(2)])
                f=out/f'{branch}_n{n}_dt{den}.npz'
                np.savez_compressed(f,times=times,states=states,phases=phase,force=eta*load,velocity=velocity,reaction=reaction,energy=energy,
                    event_times=np.array([e[1] for e in events]),event_names=np.array([e[0] for e in events]),
                    event_vertices_0=np.array([v[0] for v in event_verts]).reshape((-1,len(ids[0]),3)),event_vertices_1=np.array([v[1] for v in event_verts]).reshape((-1,len(ids[1]),3)))
                event_error=max([abs(events[i][1]-refevents[i][1]) for i in range(len(events))],default=0.) if len(events)==len(refevents) else 1e9
                gaperr=float(np.max(abs(states[:,0]-ref[:,0])));cerr=float(np.max(abs((states[:,3:6]-ref[:,3:6])/vols)))
                moving=branch in ('event','impermeable','uniform')
                opened=[i for i,p in enumerate(phase) if p==1]
                directgap=float(abs(states[opened[-1],6]-states[opened[0],6])) if opened else 0.
                mediumgap=float(np.max(abs(states[opened[-1],7:9]-states[opened[0],7:9]))) if opened else 0.
                force_balance=eta*velocity-(eta*load-traction+reaction)
                row={'sha256':sha(f),'events':events,'reference_events':refevents,'max_gap':float(max(states[:,0])),'max_ag':float(area*max(states[:,0])),'gap_reference_error':gaperr,'concentration_reference_error':cerr,'event_reference_error':event_error,'max_energy_residual':float(max(abs(residual))),'work':float(states[-1,1]),'dissipation':float(states[-1,2]),'max_mass_error':float(max(abs(states[:,3:6].sum(axis=1)-sum(states[0,3:6])))),'max_flux_residual':float(np.max(abs(delta))),'max_uniform_error':float(np.max(abs(concentrations-.4))),'max_balance_residual':float(max(abs(force_balance))),'max_clock':float(max(np.diff(times))),'direct_open_flux':directgap,'medium_open_flux':mediumgap}
                row['gates']={'complete':times[-1]==4.,'events':len(events)==(2 if moving else 0),'gap':bool(min(states[:,0])>=-1e-12 and area*max(states[:,0])<4),'nonnegative':bool(np.isfinite(states).all() and np.min(states[:,3:6])>=-1e-12),'conservation':row['max_mass_error']<=1e-10,'flux':row['max_flux_residual']<=1e-10,'direct_gap':directgap==0.,'medium_control':branch!='impermeable' or mediumgap==0.,'uniform':branch!='uniform' or row['max_uniform_error']<=1e-10,'energy':row['max_energy_residual']<=1e-8,'mechanical':row['max_balance_residual']<=1e-10 and (branch=='fixed' or bool(np.min(reaction)>=-1e-10)),'work':(abs(row['work'])>1e-8 and row['dissipation']>1e-8) if moving else (row['work']==0 and row['dissipation']==0),'reference':max(gaperr,cerr,event_error)<=1e-7,'clock':row['max_clock']<=1/den+1e-14}
                result['cases'][f'{branch}_n{n}_dt{den}']=row
    result['refinement']={}
    for n in (16,32,64):
        for b in ('event','impermeable','fixed','uniform','subthreshold'):
            rows=[result['cases'][f'{b}_n{n}_dt{d}'] for d in (1280,2560)]
            errs=[max(r['gap_reference_error'],r['concentration_reference_error'],r['event_reference_error']) for r in rows]
            clocks=[r['max_clock'] for r in rows]
            result['refinement'][f'{b}_n{n}']={'errors':errs,'clocks':clocks,'passed':bool(errs[1]<=errs[0]+1e-13 and clocks[0]>clocks[1])}
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=result['pins_after']==pins
    result['passed']=bool(result['pins_unchanged'] and len(result['cases'])==30 and all(all(r['gates'].values()) for r in result['cases'].values()) and all(r['passed'] for r in result['refinement'].values()))
    (out/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False,default=json_scalar)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);args=p.parse_args();run(args.output)
