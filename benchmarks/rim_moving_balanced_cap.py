"""Bounded manufactured balanced-cap fixture and dynamics."""
import numpy as np
from scipy.spatial import Delaunay
from benchmarks.rim_young_force_diagnostic import caps
from embryo.rim_force_balance import topology

def fixture(n,k,stretch=1.):
    x,cells,fan=caps(.6,n,k)
    # Replace fan by constrained convex-hull disk triangulation, keeping old disk
    # center as an interior node. Outer rim is the existing matching polygon.
    r=.8;h=2*np.pi*r/n
    points=[]
    limit=int(np.ceil(r/h))+2
    for j in range(-limit,limit+1):
        for i in range(-limit,limit+1):
            xx=h*(i+.5*(j%2));yy=h*np.sqrt(3)/2*j
            if xx==0 and yy==0:continue
            if np.hypot(xx,yy)<r-.6*h:points.append((xx,yy,0.))
    first=len(x);x=np.vstack((x,np.array(points).reshape(-1,3)))
    ids=np.r_[np.arange(n),n,np.arange(first,len(x))]
    tri=ids[Delaunay(x[ids,:2]).simplices]
    cr=np.cross(x[tri[:,1]]-x[tri[:,0]],x[tri[:,2]]-x[tri[:,0]])[:,2]
    tri[cr>0]=tri[cr>0][:,[0,2,1]]
    patches=topology(cells);free0=patches[('free',0)];free1=patches[('free',1)]
    cells=[np.vstack((free0,tri)),np.vstack((free1,tri[:,[0,2,1]]))]
    x[:,2]*=stretch
    return x,cells,tri

from fractions import Fraction
import argparse
import hashlib
import json
from pathlib import Path
import time
from benchmarks.rim_graded_subdivision import audit,quality
from benchmarks.rim_young_force_diagnostic import edge_values
from embryo.vertex_mechanics_budgeted import VertexDoublet
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH

PROTOCOL=Path('docs/rim_moving_balanced_cap_protocol.md')
T=Fraction(1,128)
CASES=[(shape,n,k,den) for shape in ('control','stretch') for n,k in ((16,8),(32,16)) for den in (512,1024)]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def clean(v):
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,np.ndarray):return v.tolist()
    if isinstance(v,dict):return {str(k):clean(w) for k,w in v.items()}
    if isinstance(v,(list,tuple)):return [clean(w) for w in v]
    return v

def rim_metrics(x,cells):
    p=topology(cells);edges,lengths,vec=edge_values(x,p,1.2);norms=np.linalg.norm(vec,axis=1)
    return dict(rms=float(np.sqrt(np.average(norms**2,weights=lengths))),max=float(norms.max()))

def one(shape,n,k,den,out):
    x,cells,ii=fixture(n,k,1.05 if shape=='stretch' else 1.)
    targets=np.array([__import__('embryo.rim_force_balance',fromlist=['volume_gradient']).volume_gradient(x,f)[0] for f in cells])
    model=VertexDoublet(x,cells,ii,gamma_medium=1.,gamma_contact=1.2,mobility=.05,target_volumes=targets,
                        minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
    start=time.monotonic(); clock=Fraction(0); states=[x.copy()]; clocks=[0.]; records=[];attempts=[]
    audits=[audit(x,cells,ii)]; disk_q=float(np.min(quality(x,ii))); issue=None
    initial_rim=rim_metrics(x,cells)
    if not audits[-1]['passed'] or disk_q<.5:issue='initial mesh gate failed'
    while not issue and clock<T:
        if len(records)>=256:issue='accepted step limit';break
        request=min(Fraction(1,den),T-clock);req=float(request)
        if Fraction.from_float(req)>request:req=np.nextafter(req,0.)
        if req<=0:issue='nonadvancing clock';break
        try:y,record=model.step(states[-1],req)
        except Exception as e:
            attempts.extend(clean(getattr(e,'attempts',[])));issue=type(e).__name__+': '+str(e);break
        actual=Fraction.from_float(float(record['accepted_dt']))
        if not 0<actual<=request:issue='invalid accepted step';break
        clock+=actual
        attempts.extend(clean(record.pop('attempts')));records.append(clean(record));states.append(y.copy());clocks.append(float(clock))
        frame=audit(y,cells,ii);audits.append(frame)
        if not frame['passed']:issue='accepted frame failed mesh audit';break
    end=states[-1];af=audits[-1]
    energy=lambda a:float(sum(a['free_areas'])+1.2*sum(a['interface_areas'].values()))
    area=lambda a:float(sum(a['interface_areas'].values()))
    E0=energy(audits[0]); Ef=energy(af); A0=area(audits[0]); Af=area(af)
    gates=dict(completed=clock==T and not issue,embedded=all(a['passed'] for a in audits),disk_quality=disk_q>=.5,
       quality=all(r['minimum_triangle_quality']>=.15 for r in records),
       volume=all(r['maximum_volume_relative_error']<=1e-10 for r in records),
       energy=all(r['energy_change']<=1e-11 for r in records),
       accounting=all(r['energy_accounting_defect']<=r['energy_accounting_tolerance'] for r in records),
       finite=bool(np.all(np.isfinite(states))))
    name=f'{shape}_n{n}_dt{den}';p=out/(name+'.npz')
    with p.open('xb') as f:np.savez_compressed(f,states=np.asarray(states),times=np.asarray(clocks),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,gamma_medium=1.,gamma_contact=1.2,mobility=.05)
    return clean(dict(gates=gates,issue=issue,clock=str(clock),states_sha=sha(p),initial_disk_quality=disk_q,initial_quality=float(min(np.min(quality(x,f)) for f in cells)),
      initial_energy=E0,final_energy=Ef,initial_area=A0,final_area=Af,initial_volumes=targets,
      energy_loss_fraction=(E0-Ef)/E0,area_change_fraction=(Af-A0)/A0,
      initial_rim=initial_rim,final_rim=rim_metrics(end,cells),
      max_vertex_displacement=float(np.linalg.norm(end-x,axis=1).max()),
      mean_vertex_displacement=float(np.linalg.norm(end-x,axis=1).mean()),
      records=records,attempts=attempts,audits=audits,elapsed_seconds=time.monotonic()-start))

def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    paths=[Path(__file__),PROTOCOL,Path('benchmarks/rim_young_force_diagnostic.py'),Path('benchmarks/rim_graded_subdivision.py'),Path('embryo/vertex_doublet.py'),Path('embryo/vertex_mechanics_fast.py'),Path('embryo/vertex_mechanics_budgeted.py'),Path('embryo/rim_force_balance.py'),Path('embryo/curved_contact_mesh_audit.py'),Path('embryo/vertex_intersection.py'),BROADPHASE_PATH]
    pins={str(p):sha(p) for p in paths};result=dict(pins=pins,cases={},comparisons={})
    for shape,n,k,den in CASES:
        name=f'{shape}_n{n}_dt{den}';result['cases'][name]=one(shape,n,k,den,out)
        with (out/'progress.json').open('w') as f:json.dump(clean(result),f,indent=2,allow_nan=False)
        c=result['cases'][name];print(name,c['gates'],'steps',len(c['records']),'elapsed',c['elapsed_seconds'],flush=True)
    cases=result['cases'];C=result['comparisons'];gates={}
    for shape in ('control','stretch'):
        for n in (16,32):
            a,b=(cases[f'{shape}_n{n}_dt{d}'] for d in (512,1024))
            de=abs(a['energy_loss_fraction']-b['energy_loss_fraction']);da=abs(a['area_change_fraction']-b['area_change_fraction'])
            C[f'time_{shape}_{n}']=dict(energy_loss_fraction_difference=de,area_change_fraction_difference=da)
            gates[f'time_{shape}_{n}']=de<=1e-6 and da<=1e-5
        for den in (512,1024):
            a,b=(cases[f'{shape}_n{n}_dt{den}'] for n in (16,32))
            de=abs(a['energy_loss_fraction']-b['energy_loss_fraction']);da=abs(a['area_change_fraction']-b['area_change_fraction'])
            C[f'mesh_{shape}_{den}']=dict(energy_loss_fraction_difference=de,area_change_fraction_difference=da)
            gates[f'mesh_{shape}_{den}']=de<=1e-5 and da<=2e-4
    effects={(n,d):cases[f'stretch_n{n}_dt{d}']['area_change_fraction']-cases[f'control_n{n}_dt{d}']['area_change_fraction'] for n in (16,32) for d in (512,1024)}
    C['paired_effects']={f'n{n}_dt{d}':v for (n,d),v in effects.items()}
    gates['response_floor']=all(abs(v)>1e-6 for v in effects.values())
    for n in (16,32):
        a,b=effects[(n,512)],effects[(n,1024)]
        gates[f'effect_time_{n}']=min(abs(a),abs(b))>0 and abs(a-b)<=.5*min(abs(a),abs(b))
    for d in (512,1024):
        a,b=effects[(16,d)],effects[(32,d)]
        gates[f'effect_mesh_{d}']=min(abs(a),abs(b))>0 and abs(a-b)<=.5*min(abs(a),abs(b))
    gates['paths']=all(all(c['gates'].values()) for c in cases.values());gates['pins']=all(sha(p)==v for p,v in pins.items())
    result['gates']=gates
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print('gates',gates,'effects',C['paired_effects'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
