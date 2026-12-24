"""Registered shared-shape gap pilot; exact whole-patch event, not peeling."""
import argparse
import json
from pathlib import Path
import time
import traceback
import numpy as np
from scipy.linalg import expm
from scipy.optimize import bisect

from benchmarks.deformable_loaded_contact import ROOT, SOURCE, AUDIT, sha, write_json, area
from benchmarks.rim_graded_subdivision import quality, audit
from benchmarks.rim_moving_balanced_cap import clean
from embryo.curved_contact_mesh_audit import audit_mesh, BROADPHASE_PATH
from embryo.deformable_loaded_contact import load_shape
from embryo.deformable_gap_contact import SharedShapeGap
from embryo.rim_consistent_metric import ConsistentMetricDoublet

STATIC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-shared-gap-static-v2')
STATIC_AUDIT=ROOT/'archive/study-reviews/2026-11-16-deformable-shared-gap/static-independent-audit.json'
STATIC_AUDITOR=STATIC_AUDIT.with_name('static_audit.py')
H=1/128
INC=np.array([[-1.,-1.,0.],[1.,0.,-1.],[0.,1.,1.]])
EDGES=((0,1),(0,2),(1,2))

def force(t, enabled):
    if not enabled:return 0.
    s=t/H
    if s<=.25:return 128*s
    if s<=.75:return 64-128*s
    return 128*(s-1)

def advance_chem(amounts, flux, volumes, integrated_area, phase):
    """Three columns: normal, open-impermeable and initially homogeneous."""
    result=amounts.copy(); totals=flux.copy()
    for k in range(3):
        cond=np.array([.2,0,0]) if phase==0 else np.array([0,.15,.15])
        if phase==1 and k==1:cond[:]=0
        rate=np.zeros((3,3))
        for e,(i,j) in enumerate(EDGES):rate[e,i]=cond[e]/volumes[i];rate[e,j]=-cond[e]/volumes[j]
        block=np.zeros((6,6));block[:3,:3]=INC@rate;block[3:,:3]=rate
        y=expm(integrated_area*block)@np.r_[amounts[:,k],flux[:,k]]
        result[:,k]=y[:3];totals[:,k]=y[3:]
    return result,totals

def inside_vertices(points, triangles):
    """Solid-angle containment of vertices away from the zero-gap event."""
    result=[]
    for point in points:
        a,b,c=(triangles[:,i]-point for i in range(3))
        la=np.linalg.norm(a,axis=1);lb=np.linalg.norm(b,axis=1);lc=np.linalg.norm(c,axis=1)
        numerator=np.einsum('ij,ij->i',a,np.cross(b,c))
        denominator=la*lb*lc+np.einsum('ij,ij->i',a,b)*lc+np.einsum('ij,ij->i',b,c)*la+np.einsum('ij,ij->i',c,a)*lb
        winding=np.sum(2*np.arctan2(numerator,denominator))/(4*np.pi)
        result.append(abs(float(winding)))
    return max(result,default=0.)

def check_geometry(model,x,gap,phase):
    if gap==0:
        checked=audit(x,model.model.cell_faces,model.model.interface_faces)
        return bool(checked['passed']),0.
    xx,cells=model.open_geometry(x,gap)
    checked=audit_mesh({'status':'resolved','vertices':xx,'cell_faces':cells,'interface_faces':{}})
    a=inside_vertices(xx[np.unique(cells[0])],xx[cells[1]])
    b=inside_vertices(xx[np.unique(cells[1])],xx[cells[0]])
    return bool(checked['passed'] and max(a,b)<=.5),max(a,b)

def one(n, den, enabled, out):
    name=f'load{int(enabled)}_n{n}_dt{den}';start=time.monotonic()
    with np.load(SOURCE/f'control_n{n}_dt16384.npz') as z:
        x=z['states'][0].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
        patch=z['interface_faces'].copy();target=z['target_volumes'].copy()
    base=ConsistentMetricDoublet(x,cells,patch,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,mobility=.05,
       target_volumes=target,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
    model=SharedShapeGap(base,load_shape(cells,len(x)));volumes=np.r_[target,4.]
    initial=np.array([1.,.2,.3])*volumes;uniform=.4*volumes
    amounts=np.column_stack([initial,initial,uniform]);flux=np.zeros((3,3));work=0.;diss=0.;g=0.;t=0.;phase=0;events=[];issue=None
    frames=[];retractions=[];maxsteps=260 if den==8192 else 520
    def add_frame():
        info=model.solve(x,g,force(t,enabled),phase==0)
        embedded,winding=check_geometry(model,x,g,phase)
        q=base.quality(x)
        frames.append({'x':x.copy(),'gap':g,'time':t,'phase':phase,'energy':info['energy'],
            'area':area(x,patch),'work':work,'dissipation':diss,'velocity':info['velocity'].copy(),
            'multipliers':info['multipliers'].copy() if phase==0 else np.r_[info['multipliers'],0.],
            'reaction':info['reaction'],'volumes':info['volumes'].copy(),'kkt':info['kkt'],'tangent':info['constraint'],
            'amounts':amounts.copy(),'flux':flux.copy(),'embedded':embedded,'winding':winding,
            'min_quality':q['minimum_triangle_quality'],'interface_quality':float(np.min(quality(x,patch)))})
        if not embedded or not q['passed'] or frames[-1]['interface_quality']<.5:raise FloatingPointError('sampled geometry guard failed')
        return info
    def save():
        f=out/(name+'.npz');tmp=out/(name+'.tmp')
        with tmp.open('wb') as file:
            np.savez_compressed(file,**{key:np.asarray([v[key] for v in frames]) for key in frames[0]},
              cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=patch,target_volumes=target,
              load_gradient=model.b,rim=np.unique(model.rim_edges),event_times=np.array([e['time'] for e in events]),
              event_kinds=np.array([e['kind'] for e in events]))
        tmp.replace(f)
    def trial(dt,info):
        q=info['velocity'];xx,record=base.retract_volumes(x+dt*q[:-1].reshape(x.shape))
        gg=g if phase==0 else g+dt*q[-1]
        return xx,gg,record
    try:
        info=add_frame(); save();steps=0
        for grid in range(1,den//128+1):
            endpoint=grid/den
            while t<endpoint:
                if steps>=maxsteps:raise TimeoutError('accepted step cap')
                if time.monotonic()-start>=300:raise TimeoutError('300s case limit at step boundary')
                h=endpoint-t
                if h<=1e-15:raise FloatingPointError('nonadvancing interval')
                a=frames[-1]['area'];xnext,gnext,retract=trial(h,info);switch=None;bracket=None
                if phase==0:
                    endinfo=model.solve(xnext,0.,force(endpoint,enabled),True)
                    if info['reaction'] < -1e-10:raise FloatingPointError('invalid negative bonded reaction')
                    if endinfo['reaction']<0:
                        def reaction(dt):
                            xx,gg,_=trial(dt,info)
                            return model.solve(xx,0.,force(t+dt,enabled),True)['reaction']
                        bracket={'time_low':t,'time_high':endpoint,'reaction_low':info['reaction'],'reaction_high':endinfo['reaction']}
                        h=bisect(reaction,0.,h,xtol=1e-15);xnext,gnext,retract=trial(h,info);switch='open'
                elif g>0 and gnext<=0:
                    bracket={'time_low':t,'time_high':endpoint,'gap_low':g,'gap_high':gnext}
                    h=-g/info['velocity'][-1];xnext,gnext,retract=trial(h,info);gnext=0.;switch='close'
                elif g==0 and info['velocity'][-1]<-1e-10:
                    raise FloatingPointError('open phase points into forbidden gap')
                if h<=1e-15 or gnext < -1e-10:raise FloatingPointError('invalid split step or negative gap')
                if gnext<0:gnext=0.
                next_time=t+h
                nextinfo=model.solve(xnext,gnext,force(next_time,enabled),phase==0)
                anext=area(xnext,patch)
                work+=force((t+next_time)/2,enabled)*float(np.sum(model.b*(xnext-x))+gnext-g)
                diss+=h*(info['dissipation']+nextinfo['dissipation'])/2
                amounts,flux=advance_chem(amounts,flux,volumes,h*(a+anext)/2,phase)
                x,g,t=xnext,float(gnext),next_time;steps+=1;retractions.append({'time':t,**retract});info=add_frame()
                if switch:
                    events.append({'kind':switch,'time':t,'reaction':info['reaction'],'gap':g,'bracket':bracket})
                    phase=1-phase;info=add_frame()
                if steps%16==0:
                    save();write_json(out/(name+'.progress.json'),{'time':t,'step':steps,'events':events,'elapsed':time.monotonic()-start})
            if t!=endpoint:
                raise FloatingPointError('clock lost exact target')
    except Exception as exc:
        issue=f'{type(exc).__name__}: {exc}'
    if frames:save()
    if not frames:raise RuntimeError(issue or 'no initial frame')
    z=np.load(out/(name+'.npz'));es=z['energy'];w=z['work'];d=z['dissipation'];M=z['amounts'];F=z['flux'];gap=z['gap'];phases=z['phase']
    balance=es-es[0]-w+d
    exchanges=np.einsum('ij,tjk->tik',INC,F)
    delta=M-M[0]-exchanges
    time_diffs=np.diff(z['time']);duplicates=np.flatnonzero(time_diffs==0)
    open_direct=all(abs(F[i,0,0]-F[i-1,0,0])<=1e-13 for i in range(1,len(phases)) if phases[i-1]==1 and time_diffs[i-1]>0)
    medium_off=all(np.max(abs(F[i,1:,1]-F[i-1,1:,1]))<=1e-13 for i in range(1,len(phases)) if phases[i-1]==1 and time_diffs[i-1]>0)
    event_ok=([e['kind'] for e in events]==['open','close']) if enabled else not events
    gates={'complete':issue is None and t==H,'events':bool(event_ok),'clock':bool(np.all(time_diffs>=0) and np.all(time_diffs<=1/den+1e-14) and all(phases[i]!=phases[i+1] for i in duplicates)),
      'finite':bool(np.isfinite(z['x']).all() and np.isfinite(gap).all() and np.isfinite(M).all() and np.min(M)>0),
      'gap':bool(np.min(gap)>=-1e-10 and np.max(z['area']*gap)<4),'peak':not enabled or np.max(gap)>1e-7,
      'volume':bool(np.max(abs(z['volumes']/target-1))<=1e-10),'kkt':bool(np.max(z['kkt'])<=1e-10 and np.max(z['tangent'])<=1e-10),
      'reaction':bool(np.min(z['reaction'][phases==0])>=-1e-10),'embedded':bool(np.all(z['embedded'])),
      'quality':bool(np.min(z['min_quality'])>=.15 and np.min(z['interface_quality'])>=.5),
      'event_root':bool(all(abs(e['reaction'])<=1e-8 if e['kind']=='open' else abs(e['gap'])<=1e-12 for e in events)),
      'event_map':bool(all(np.array_equal(z['x'][i],z['x'][i+1]) and z['gap'][i]==z['gap'][i+1]==0 and
        np.max(abs(z['volumes'][i]-z['volumes'][i+1]))<=1e-10 and abs(es[i]-es[i+1])<=1e-10 and
        np.array_equal(M[i],M[i+1]) and np.array_equal(F[i],F[i+1]) and w[i]==w[i+1] and d[i]==d[i+1] for i in duplicates)),
      'budget':bool(np.max(abs(balance))<=1e-6),'conservation':bool(np.max(abs(M.sum(axis=1)-M[0].sum(axis=0)))<=1e-10),
      'flux':bool(np.max(abs(delta))<=1e-10),'direct_open':open_direct,'impermeable_open':medium_off,
      'uniform':bool(np.max(abs(M[:,:,2]/volumes-.4))<=1e-10)}
    row={'issue':issue,'events':events,'gates':gates,'max_energy_residual':float(np.max(abs(balance))),
      'peak_gap':float(np.max(gap)),'max_winding':float(np.max(z['winding'])),'elapsed':time.monotonic()-start,
      'steps':len(time_diffs)-len(duplicates),'retractions':retractions,'sha256':sha(out/(name+'.npz'))}
    z.close();write_json(out/(name+'.json'),clean(row));print(name,json.dumps(clean(row),allow_nan=False),flush=True)
    return row

def run(output):
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    static=json.loads((STATIC/'result.json').read_text());audited=json.loads(STATIC_AUDIT.read_text())
    if (not static['passed'] or not audited['passed'] or audited['errors'] or set(audited['cases'])!={'16','32'} or
        audited['producer_sha256']!=sha(STATIC/'result.json') or audited['auditor_sha256']!=sha(STATIC_AUDITOR)):
        raise ValueError('independent static qualification missing')
    if static['pins_before']!=static['pins_after'] or any(sha(p)!=h for p,h in static['pins_before'].items()):
        raise ValueError('static input pins changed')
    paths=[Path(__file__).resolve(),ROOT/'embryo/deformable_gap_contact.py',ROOT/'docs/deformable_shared_gap_protocol.md',
       ROOT/'benchmarks/deformable_shared_gap_static.py',ROOT/'benchmarks/deformable_loaded_contact.py',
       ROOT/'benchmarks/rim_graded_subdivision.py',ROOT/'embryo/curved_contact_mesh_audit.py',
       ROOT/'embryo/vertex_intersection.py',Path(BROADPHASE_PATH),STATIC/'result.json',STATIC_AUDIT,STATIC_AUDITOR]
    for n in (16,32):
        path=STATIC/f'static_n{n}.npz'
        if static['cases'][str(n)]['sha256']!=sha(path):raise ValueError('static case changed')
        paths.append(path)
    pins=dict(static['pins_before']);pins.update({str(p):sha(p) for p in paths})
    cases={};errors={}
    for n in (16,32):
        for den in (8192,16384):
            for enabled in (False,True):
                name=f'load{int(enabled)}_n{n}_dt{den}'
                try:cases[name]=one(n,den,enabled,out)
                except Exception as exc:errors[name]={'message':str(exc),'traceback':traceback.format_exc()}
                write_json(out/'progress.json',clean({'cases':cases,'errors':errors}))
    controls={};checks={}
    for n in (16,32):
        for den in (8192,16384):
            u=f'load0_n{n}_dt{den}';v=f'load1_n{n}_dt{den}'
            if not all(k in cases and cases[k]['gates']['complete'] for k in (u,v)):continue
            with np.load(out/(u+'.npz')) as a,np.load(out/(v+'.npz')) as b:
                rim=a['rim'];displacement=float(np.sqrt(np.mean(np.sum((a['x'][-1,rim]-b['x'][-1,rim])**2,axis=1))))
                matched=bool(np.array_equal(a['x'][0],b['x'][0]));controls[f'{n}_{den}']={'rim_rms':displacement,'matched':matched,'passed':bool(matched and displacement>1e-7)}
    for n in (16,32):
        a=f'load1_n{n}_dt8192';b=f'load1_n{n}_dt16384'
        if not all(k in cases and cases[k]['gates']['complete'] and cases[k]['gates']['events'] for k in (a,b)):continue
        with np.load(out/(a+'.npz')) as lo,np.load(out/(b+'.npz')) as hi:
            # Repeated event timestamps share the same gap, so interpolation is unambiguous.
            grid=np.arange(65)/8192
            ga=np.interp(grid,lo['time'],lo['gap']);gb=np.interp(grid,hi['time'],hi['gap'])
            max_gap_diff=float(np.max(abs(ga-gb)))
        ev=max(abs(cases[a]['events'][i]['time']-cases[b]['events'][i]['time']) for i in range(2))
        pa,pb=cases[a]['peak_gap'],cases[b]['peak_gap'];relative=abs(pa-pb)/min(pa,pb) if min(pa,pb)>0 else None
        checks[f'time_{n}']={'event_time_difference':ev,'gap_difference':max_gap_diff,'peak_difference':relative,
          'passed':bool(ev<=2/8192 and max_gap_diff<=1e-4 and relative is not None and relative<=.2)}
    for den in (8192,16384):
        a=f'load1_n16_dt{den}';b=f'load1_n32_dt{den}'
        if not all(k in cases and cases[k]['gates']['complete'] and cases[k]['gates']['events'] for k in (a,b)):continue
        ev=max(abs(cases[a]['events'][i]['time']-cases[b]['events'][i]['time']) for i in range(2))
        pa,pb=cases[a]['peak_gap'],cases[b]['peak_gap'];relative=abs(pa-pb)/min(pa,pb) if min(pa,pb)>0 else None
        checks[f'space_{den}']={'event_time_difference':ev,'peak_difference':relative,
          'passed':bool(ev<=.2*H and relative is not None and relative<=.5)}
    after={p:sha(p) for p in pins};r={'pins_before':pins,'pins_after':after,'cases':cases,'errors':errors,'controls':controls,'checks':checks}
    r['passed']=bool(after==pins and not errors and len(cases)==8 and len(controls)==4 and len(checks)==4 and
      all(all(row['gates'].values()) for row in cases.values()) and all(row['passed'] for row in controls.values()) and all(row['passed'] for row in checks.values()))
    write_json(out/'result.json',clean(r))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
