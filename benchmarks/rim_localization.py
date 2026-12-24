"""Saved-frame, common-material-band localization of constrained area response."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

from embryo.vertex_doublet import VertexDoublet, triangle_areas_gradients, signed_volume_gradient

OLD = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')
PROTOCOL = Path('docs/rim_localization_protocol.md')
CASES = ('control','shape','volume','combined')
NS = (16,32,64)
MOBILITY = .05


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def boundary(faces):
    e = np.sort(np.vstack((faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]])),axis=1)
    unique, counts = np.unique(e,axis=0,return_counts=True)
    if not np.all((counts == 1) | (counts == 2)): raise ValueError('nonmanifold interface')
    rim=unique[counts==1]
    counts_per_vertex=np.bincount(rim.ravel())
    if len(rim)<3 or not np.all(counts_per_vertex[counts_per_vertex>0]==2): raise ValueError('invalid boundary')
    return rim


def distances(x,edges):
    start=x[edges[:,0]]; d=x[edges[:,1]]-start
    length=np.einsum('ij,ij->i',d,d)
    if np.any(length<=0): raise ValueError('zero boundary segment')
    # Block the point dimension to cap working memory and guarantee exact segment distances.
    out=[]
    for points in np.array_split(x,max(1,(len(x)+511)//512)):
        delta=points[:,None,:]-start[None,:,:]
        s=np.clip(np.einsum('bki,ki->bk',delta,d)/length,0,1)
        out.extend(np.sqrt(np.min(np.sum((delta-s[:,:,None]*d)**2,axis=2),axis=1)))
    return np.asarray(out)


def bands(distance): return np.where(distance<=.08,0,np.where(distance<=.16,1,2))


def region_sum(data, mask): return np.stack([np.sum(data[mask==j],axis=0) for j in range(3)])


def nd(v): return np.linalg.norm(v,axis=-1)


def calculate(x,model,area0,edges,material):
    faces=model.free_faces+[model.interface_faces]
    rows=[triangle_areas_gradients(x,face) for face in faces]
    patches=np.array([rows[0][1],rows[1][1],1.2*rows[2][1]])
    gradient=np.sum(patches,axis=0)
    volumes, vg=model.volumes_and_gradients(x)
    m=model.metric_weights(x)
    gram=np.einsum('kij,lij,i->kl',vg,vg,1/m)
    pressure=np.linalg.solve(gram,np.einsum('kij,ij,i->k',vg,gradient,1/m))
    press=np.einsum('k,kij->ij',pressure,vg)
    residual=gradient-press
    velocity=-MOBILITY*residual/m[:,None]
    pv, stats=model.velocity(x)
    rate_g=rows[2][1]/area0
    component_grad=np.concatenate((patches,-press[None,:,:]),axis=0)
    vcomp=-MOBILITY*component_grad/m[None,:,None]
    components=np.einsum('ij,kij->ki',rate_g,vcomp)
    node_rate=np.einsum('ij,ij->i',rate_g,velocity)
    diss=np.einsum('ij,ij->i',velocity,velocity)*m/MOBILITY
    moving=bands(distances(x,edges))
    normal=np.zeros_like(x); incident=np.zeros(len(x))
    # Free surfaces only: the rim normal is a descriptive average of opposing surfaces.
    for face in model.free_faces:
        tri=x[face]; cross=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
        np.add.at(normal,face.ravel(),np.repeat(cross,3,axis=0))
        np.add.at(incident,face.ravel(),np.repeat(nd(cross),3))
    norm=nd(normal); valid=(incident>0) & (norm>=1e-3*incident)
    unit=np.zeros_like(normal); unit[valid]=normal[valid]/norm[valid,None]
    normal2=np.einsum('ij,ij->i',velocity,unit)**2*m
    tangent2=(np.einsum('ij,ij->i',velocity,velocity)*m-normal2)
    normal2[~valid]=0.; tangent2[~valid]=0.
    scal=lambda a: float(np.max(np.abs(a)))
    err=max(scal(velocity-pv),scal(gradient-model.energy_gradient(x)[1]),
            scal(np.einsum('kij,ij->k',vg,velocity)),
            scal(np.sum(vcomp,axis=0)-velocity),scal(node_rate-np.sum(components,axis=0)))
    return dict(gradient=gradient,patches=patches,volume_gradients=vg,pressure=pressure,
       projected_gradient=residual,friction=m,velocity=velocity,area_gradient=rate_g,
       area=float(rows[2][0].sum()),energy=float(model.energy_gradient(x)[0]),volumes=volumes,
       components=components,node_rate=node_rate,dissipation=diss,material_band=material,moving_band=moving,
       moving_distance=distances(x,edges),normal2=normal2,tangent2=tangent2,normal_valid=valid,
       check=err)


def difference(a,b,mask):
    # a is baseline, b is treatment. Fractional area-gradient uses each path's A0.
    av=lambda x,y:(x+y)/2
    dh=b['area_gradient']-a['area_gradient']; dv=b['velocity']-a['velocity']
    hbar=av(a['area_gradient'],b['area_gradient']); vbar=av(a['velocity'],b['velocity'])
    shape_node=np.einsum('ij,ij->i',dh,vbar)
    velocity_node=np.einsum('ij,ij->i',hbar,dv)
    inva=1/a['friction']; invb=1/b['friction']
    rbar=av(a['projected_gradient'],b['projected_gradient'])
    force=[]
    for i in range(3):
        force.append(-MOBILITY*(b['patches'][i]-a['patches'][i])*av(inva,invb)[:,None])
    dp=b['pressure']-a['pressure']; pgbar=av(a['volume_gradients'],b['volume_gradients'])
    pbar=av(a['pressure'],b['pressure']); dpg=b['volume_gradients']-a['volume_gradients']
    pr_p=np.einsum('k,kij->ij',dp,pgbar)
    pr_g=np.einsum('k,kij->ij',pbar,dpg)
    force += [MOBILITY*pr_p*av(inva,invb)[:,None], MOBILITY*pr_g*av(inva,invb)[:,None]]
    mobility=-MOBILITY*rbar*(invb-inva)[:,None]
    v_parts=np.array(force+[mobility])
    pieces=np.einsum('ij,kij->ki',hbar,v_parts)
    check=max(np.max(np.abs(np.sum(v_parts,axis=0)-dv)),
       np.max(np.abs(np.sum(pieces,axis=0)-velocity_node)),
       np.max(np.abs(shape_node+velocity_node-(b['node_rate']-a['node_rate']))))
    return dict(total=region_sum(b['node_rate']-a['node_rate'],mask).tolist(),
      area_gradient=region_sum(shape_node,mask).tolist(),velocity=region_sum(velocity_node,mask).tolist(),
      velocity_components=region_sum(pieces.T,mask).tolist(), identity_error=float(check))


def fd(x,model,seed):
    rng=np.random.default_rng(seed); direction=rng.normal(size=x.shape);direction/=np.linalg.norm(direction)
    h=1e-5; plus=x+h*direction;minus=x-h*direction
    f=lambda q: np.r_[model.energy_gradient(q)[0],model.volumes_and_gradients(q)[0],triangle_areas_gradients(q,model.interface_faces)[0].sum()]
    obs=(f(plus)-f(minus))/(2*h)
    gradients=np.concatenate((model.energy_gradient(x)[1][None],model.volumes_and_gradients(x)[1],triangle_areas_gradients(x,model.interface_faces)[1][None]))
    pred=np.einsum('kij,ij->k',gradients,direction)
    return float(np.max(np.abs(obs-pred)/np.maximum(1,np.maximum(abs(obs),abs(pred)))))


def run(out):
    out=Path(out); out.mkdir(parents=True,exist_ok=False)
    old=json.loads((OLD/'result.json').read_text())
    audit=Path('archive/study-reviews/2026-11-15-smooth-young/rim-decomposition-final-independent-audit-20261115.json')
    audited=json.loads(audit.read_text())
    if audited['producer_sha256']!=sha(OLD/'result.json') or not all(audited['checks'].values()) or audited['errors']:
        raise ValueError('upstream independent audit failed')
    physics=Path('embryo/vertex_doublet.py')
    if sha(physics)!=old['pins'][str(physics)]:raise ValueError('physics source differs from upstream')
    paths=[PROTOCOL,Path(__file__),physics,OLD/'result.json',audit]
    pins={str(p):sha(p) for p in paths}
    if pins[str(OLD/'result.json')]!='3e6e1963a781a4b6a2ef95bc0194ce9c9d4de16512578f2f12c8b89bbae675b6':raise ValueError('old result changed')
    final={'pins':pins,'cases':{},'paired':{},'error':None,'expected_cases':12,'labels':['near','middle','far'],
           'components':['free_0','free_1','interface','pressure_coefficient','pressure_geometry','mobility']}
    for n in NS:
        runs={}
        for condition in CASES:
            name=f'{condition}_n{n}_dt1024'; path=OLD/(name+'.npz')
            if sha(path)!=old['cases'][name]['states_sha'] or not all(old['cases'][name]['gates'].values()) or not audited['cases'][name]['audit_passed']:raise ValueError('bad upstream '+name)
            with np.load(path,allow_pickle=False) as z:
                states=z['states'].copy();times=z['times'].copy();faces=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];ii=z['interface_faces'].copy();base=z['base_vertices'].copy();target=z['target_volumes'].copy()
            if times[0]!=0 or times[-1]!=1/128 or np.any(np.diff(times)<=0):raise ValueError('invalid clock '+name)
            model=VertexDoublet(states[0],faces,ii,gamma_medium=1.,gamma_contact=1.2,mobility=MOBILITY,target_volumes=target,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
            edges=boundary(ii);base_distance=distances(base,edges);material=bands(base_distance)
            area0=triangle_areas_gradients(states[0],ii)[0].sum()
            frames=[calculate(x,model,area0,edges,material) for x in states]
            rates=np.array([f['node_rate'].sum() for f in frames]);component=np.array([region_sum(f['components'].T,material) for f in frames]);regional=np.array([region_sum(f['node_rate'],material) for f in frames])
            actual=(frames[-1]['area']-area0)/area0; integral=float(np.trapezoid(rates,times))
            fint=np.trapezoid(regional,times,axis=0);cint=np.trapezoid(component,times,axis=0)
            integral_error=abs(integral-actual); integral_tol=max(1e-8,.02*max(abs(integral),abs(actual)))
            ff=fd(states[0],model,20261115)
            fail=max(f['check'] for f in frames)
            rimids=np.unique(edges);r=np.mean(np.linalg.norm(base[rimids,:2],axis=1))
            midpoint=(base[edges[:,0]]+base[edges[:,1]])/2
            sagitta=np.max(np.abs(np.linalg.norm(midpoint[:,:2],axis=1)-r))
            transformed_r=np.mean(np.linalg.norm(states[0,rimids,:2],axis=1))
            transformed_mid=(states[0,edges[:,0]]+states[0,edges[:,1]])/2
            transformed_sagitta=np.max(np.abs(np.linalg.norm(transformed_mid[:,:2],axis=1)-transformed_r))
            summaries=[]
            for f in (frames[0],frames[-1]):
                summaries.append({'material_area':region_sum(f['friction'],material).tolist(),
                  'material_nodes':np.bincount(material,minlength=3).tolist(),
                  'material_threshold_near_counts':[int(np.sum(np.abs(base_distance-b)<=.005)) for b in (.08,.16)],
                  'moving_area':region_sum(f['friction'],f['moving_band']).tolist(),
                  'moving_nodes':np.bincount(f['moving_band'],minlength=3).tolist(),
                  'moving_threshold_near_counts':[int(np.sum(np.abs(f['moving_distance']-b)<=.005)) for b in (.08,.16)],
                  'material_rate':region_sum(f['node_rate'],material).tolist(),
                  'material_dissipation':region_sum(f['dissipation'],material).tolist(),
                  'normal2':region_sum(f['normal2'],material).tolist(),'tangent2':region_sum(f['tangent2'],material).tolist(),
                  'normal_invalid_area_fraction':float(f['friction'][~f['normal_valid']].sum()/f['friction'].sum())})
            arrays={key:np.array([f[key] for f in frames]) for key in ('gradient','patches','volume_gradients','pressure','projected_gradient','friction','velocity','area_gradient','node_rate','components','dissipation','moving_band','moving_distance','normal2','tangent2','normal_valid')}
            arrays.update(times=times,material_band=material,base_distance=base_distance,edges=edges,initial_area=area0)
            outpath=out/(name+'.npz')
            with outpath.open('xb') as f:np.savez_compressed(f,**arrays)
            final['cases'][name]={'input_sha':sha(path),'arrays_sha':sha(outpath),'times_count':len(times),'base_sagitta':float(sagitta),'transformed_sagitta':float(transformed_sagitta),
              'actual_area_change_fraction':actual,'integrated_area_change_fraction':integral,'integrated_material_rate':fint.tolist(),
              'integrated_material_components':cint.tolist(),'integration_error':integral_error,'integration_tolerance':integral_tol,
              'fd_error':ff,'algebra_error':fail,'summaries':summaries,
              'gates':{'integration':bool(integral_error<=integral_tol),'fd':bool(ff<=1e-8),'algebra':bool(fail<=1e-10),
                       'finite':bool(all(np.all(np.isfinite(v)) for v in arrays.values()))}}
            runs[condition]=(frames,material)
            print(name,'frames',len(times),'gates',final['cases'][name]['gates'],flush=True)
        base,mask=runs['control']
        for condition in CASES[1:]:
            other,mask2=runs[condition]
            if not np.array_equal(mask,mask2):raise ValueError('different material bands')
            a=final['cases'][f'control_n{n}_dt1024'];b=final['cases'][f'{condition}_n{n}_dt1024']
            actual=b['actual_area_change_fraction']-a['actual_area_change_fraction'];pred=b['integrated_area_change_fraction']-a['integrated_area_change_fraction']
            tolerance=max(1e-8,.02*max(abs(actual),abs(pred)))
            final['paired'][f'{condition}_n{n}']={'initial':difference(base[0],other[0],mask),
              'final':difference(base[-1],other[-1],mask),'actual_effect':actual,'integrated_effect':pred,
              'integrated_regions':(np.array(b['integrated_material_rate'])-np.array(a['integrated_material_rate'])).tolist(),
              'integrated_components':(np.array(b['integrated_material_components'])-np.array(a['integrated_material_components'])).tolist(),
              'integral_error':abs(actual-pred),'integral_tolerance':tolerance,'integration_gate':bool(abs(actual-pred)<=tolerance)}
    final['pins_unchanged']=all(sha(p)==h for p,h in pins.items())
    with (out/'result.json').open('x') as f:json.dump(final,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
