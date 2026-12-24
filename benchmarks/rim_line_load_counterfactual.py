"""Post-result static boundary-line-load counterfactual on saved cap states."""
from collections import Counter
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

from embryo.vertex_doublet import VertexDoublet, triangle_areas_gradients
from embryo.rim_force_balance import facet_conormal

OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')
LOC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-localization-v1')
AUDIT=Path('archive/study-reviews/2026-11-15-smooth-young/rim-decomposition-final-independent-audit-20261115.json')
PROTOCOL=Path('docs/rim_line_load_counterfactual_protocol.md')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def partition(x,faces):
    records=[];count=Counter()
    for f in faces:
        for k in range(3):
            edge=tuple(sorted((int(f[k]),int(f[(k+1)%3]))))
            count[edge]+=1;records.append((edge,f))
    if any(n not in (1,2) for n in count.values()):raise ValueError('non-manifold patch')
    boundary=np.zeros_like(x);internal=np.zeros_like(x)
    for edge,face in records:
        length=np.linalg.norm(x[edge[1]]-x[edge[0]])
        if length==0:raise ValueError('zero edge')
        load=-.5*length*facet_conormal(x,edge,face)
        target=boundary if count[edge]==1 else internal
        target[list(edge)]+=load
    edges={e for e,c in count.items() if c==1}
    return boundary,internal,edges

def project(grad,vg,m):
    gram=np.einsum('kij,lij,i->kl',vg,vg,1/m)
    pressure=np.linalg.solve(gram,np.einsum('kij,ij,i->k',vg,grad,1/m))
    residual=grad-np.einsum('k,kij->ij',pressure,vg)
    velocity=-.05*residual/m[:,None]
    return pressure,residual,velocity

def case(x,model):
    components=[];interior=[];errors=[];fds=[];edge_sets=[]
    rng=np.random.default_rng(20261115);direction=rng.normal(size=x.shape);direction/=np.linalg.norm(direction);h=1e-5
    for face,gamma in zip(model.free_faces+[model.interface_faces],(1.,1.,1.2)):
        b,i,e=partition(x,face)
        grad=triangle_areas_gradients(x,face)[1]
        error=float(np.max(np.abs(b+i-grad))/max(1.,float(np.max(abs(grad)))))
        plus=triangle_areas_gradients(x+h*direction,face)[0].sum()
        minus=triangle_areas_gradients(x-h*direction,face)[0].sum()
        observed=(plus-minus)/(2*h);pred=np.sum(grad*direction)
        fds.append(float(abs(observed-pred)/max(1.,abs(observed),abs(pred))))
        components.append(gamma*b);interior.append(gamma*i);edge_sets.append(e);errors.append(error)
    if not(edge_sets[0]==edge_sets[1]==edge_sets[2]):raise ValueError('patch boundaries differ')
    g=model.energy_gradient(x)[1];vg=model.volumes_and_gradients(x)[1];m=model.metric_weights(x)
    p,r,v=project(g,vg,m);pg,rg,velg=project(g-sum(components),vg,m)
    v_ref,_=model.velocity(x);area,ga=triangle_areas_gradients(x,model.interface_faces);area0=area.sum()
    if area0<=0:raise ValueError('zero area')
    raw=float(np.sum(ga*v)/area0);intervene=float(np.sum(ga*velg)/area0)
    check=max(np.max(abs(v-v_ref)),np.max(abs(g-sum(components)-sum(interior))),np.max(abs(np.einsum('kij,ij->k',vg,v))),np.max(abs(np.einsum('kij,ij->k',vg,velg))))
    arrays=dict(boundary=np.array(components),interior=np.array(interior),gradient=g,vg=vg,friction=m,pressure=p,projected=r,velocity=v,
       counter_pressure=pg,counter_projected=rg,counter_velocity=velg,area_gradient=ga)
    result={'area':float(area0),'raw_area_rate':raw,'counter_area_rate':intervene,'line_removal_rate_change':intervene-raw,
       'raw_pressure':p.tolist(),'counter_pressure':pg.tolist(),'fd_errors':fds,'patch_assembly_errors':errors,
       'identity_error':float(check),'patch_boundary_edges':len(edge_sets[0]),
       'gates':{'finite':all(np.all(np.isfinite(v)) for v in arrays.values()),'identity':bool(check<=1e-10),
                'triangle_edge':bool(max(errors)<=1e-10),'fd':bool(max(fds)<=1e-8)}}
    return result,arrays

def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    old=json.loads((OLD/'result.json').read_text());audit=json.loads(AUDIT.read_text());loc=json.loads((LOC/'result.json').read_text())
    if sha(OLD/'result.json')!=audit['producer_sha256'] or not all(audit['checks'].values()):raise ValueError('upstream audit failed')
    paths=[PROTOCOL,Path(__file__),Path('embryo/vertex_doublet.py'),Path('embryo/rim_force_balance.py'),OLD/'result.json',AUDIT,LOC/'result.json']
    pins={str(p):sha(p) for p in paths}
    for p in ('embryo/vertex_doublet.py','embryo/rim_force_balance.py'):
        if old['pins'][p]!=pins[p]:raise ValueError('upstream source mismatch '+p)
    result={'classification':'post-result exploratory instantaneous intervention','pins':pins,'cases':{},'pairs':{}}
    for n in (16,32,64):
        for c in ('control','shape','volume','combined'):
            name=f'{c}_n{n}_dt1024';path=OLD/(name+'.npz');lp=LOC/(name+'.npz')
            if sha(path)!=old['cases'][name]['states_sha'] or not audit['cases'][name]['audit_passed'] or sha(lp)!=loc['cases'][name]['arrays_sha']:raise ValueError(name+' source hash failure')
            with np.load(path) as z:x=z['states'][0].copy();faces=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];ii=z['interface_faces'].copy();targets=z['target_volumes'].copy()
            model=VertexDoublet(x,faces,ii,gamma_medium=1.,gamma_contact=1.2,mobility=.05,target_volumes=targets,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
            row,arrays=case(x,model)
            with np.load(lp) as z:le=max(np.max(abs(arrays['velocity']-z['velocity'][0])),np.max(abs(arrays['gradient']-z['gradient'][0])))
            row['localization_error']=float(le);row['gates']['localization']=bool(le<=1e-10)
            fp=out/(name+'.npz')
            with fp.open('xb') as f:np.savez_compressed(f,**arrays)
            row['input_sha']=sha(path);row['arrays_sha']=sha(fp);result['cases'][name]=row
            print(name,row['gates'],flush=True)
        reference=result['cases'][f'control_n{n}_dt1024']
        for c in ('shape','volume','combined'):
            row=result['cases'][f'{c}_n{n}_dt1024']
            raw=row['raw_area_rate']-reference['raw_area_rate'];cnt=row['counter_area_rate']-reference['counter_area_rate'];removed=raw-cnt
            result['pairs'][f'{c}_n{n}']={'raw':raw,'counter':cnt,'raw_minus_counter':removed,'ratio_to_raw':removed/raw if abs(raw)>1e-8 else None,
                'original_resolved':bool(abs(raw)>1e-8),'sign_reversal':bool(raw*cnt<0)}
    result['pins_unchanged']=all(sha(p)==h for p,h in pins.items())
    with (out/'result.json').open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
