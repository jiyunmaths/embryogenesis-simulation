"""Registered static triple-junction conormal and areal-mobility diagnostic."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import numpy as np
from embryo.rim_force_balance import topology, boundary_edges, rim_edges, facet_conormal, constrained_force
from benchmarks.rim_uniform_refinement import PARENT, uniform_refine

PROTOCOL=Path('docs/rim_young_force_protocol.md')
MOBILITY=.05

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def caps(c,n,k):
    r=np.sqrt(1-c*c); theta=np.arccos(-c)
    x=[[r*np.cos(2*np.pi*j/n),r*np.sin(2*np.pi*j/n),0.] for j in range(n)]
    center=len(x);x.append([0.,0.,0.]); disk=np.array([[center,j,(j+1)%n] for j in range(n)])
    free=[]
    for s in (1,-1):
        pole=len(x);x.append([0.,0.,s*(c+1)])
        rings=[]
        for h in range(1,k):
            t=theta*h/k
            ids=[]
            for j in range(n):
                a=2*np.pi*j/n;ids.append(len(x));x.append([np.sin(t)*np.cos(a),np.sin(t)*np.sin(a),s*(c+np.cos(t))])
            rings.append(ids)
        rings.append(list(range(n)))
        f=[[pole,rings[0][j],rings[0][(j+1)%n]] for j in range(n)]
        for left,right in zip(rings[:-1],rings[1:]):
            for j in range(n):
                jj=(j+1)%n
                f.extend([[left[j],right[j],right[jj]],[left[j],right[jj],left[jj]]])
        free.append(np.array(f,dtype=int))
    x=np.asarray(x,dtype=float)
    def orient(f, interior):
        f=np.array(f,copy=True); tri=x[f]; cr=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);d=tri.mean(axis=1)-interior
        flip=np.einsum('ij,ij->i',cr,d)<0; f[flip]=f[flip][:,[0,2,1]]
        return f
    cells=[]
    for i,s in enumerate((1,-1)):
        cells.append(orient(np.vstack([free[i],disk]),np.array([0.,0.,s*c])))
    interface=orient(disk,np.array([0.,0.,c]))
    return x,cells,interface

def closed(cells):
    for faces in cells:
        es=np.concatenate((faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]))
        _,inv,count=np.unique(np.sort(es,axis=1),axis=0,return_inverse=True,return_counts=True)
        if not np.all(count==2) or not np.all(np.bincount(inv,weights=np.where(es[:,0]<es[:,1],1,-1))==0):return False
    return True

def edge_values(x,patches,gamma):
    edges=rim_edges(patches); boundary=boundary_edges(patches[('interface',(0,1))]);
    if set(edges)!=set(boundary):raise ValueError('a rim edge lacks exactly three physical sheets')
    ids=[];lens=[];vec=[]
    for edge,rec in sorted(edges.items()):
        # facet_conormal is inward; gradient conormal is outward.
        v=-facet_conormal(x,edge,rec['free'][0])-facet_conormal(x,edge,rec['free'][1])-gamma*facet_conormal(x,edge,rec['interface'])
        ids.append(edge);lens.append(np.linalg.norm(x[edge[1]]-x[edge[0]]));vec.append(v)
    return np.array(ids),np.array(lens),np.array(vec)

def assess(x,cells,interface,gamma):
    patches=topology(cells); edges,lengths,conormals=edge_values(x,patches,gamma)
    state=constrained_force(x,cells,patches,1.,gamma);r=state['residual'];mass=state['masses']
    vel=-MOBILITY*r/mass[:,None]
    vgrad=[]
    from embryo.rim_force_balance import volume_gradient
    for faces in cells:vgrad.append(volume_gradient(x,faces)[1])
    vgrad=np.array(vgrad);constraint=np.einsum('kij,ij->k',vgrad,vel)
    y,cc,ii,mids=uniform_refine(x,cells,interface); fp=topology(cc)
    refined=constrained_force(y,cc,fp,1.,gamma)
    # Reconstruct raw (unconstrained) gradient from pressure terms.
    fg=refined['residual'].copy()
    for p,faces in zip(refined['pressures'],cc):fg+=p*volume_gradient(y,faces)[1]
    midsidx=np.array([mids[tuple(edge)] for edge in edges]);pred=lengths[:,None]*conormals/2
    err=np.linalg.norm(fg[midsidx]-pred)/max(np.linalg.norm(pred),1e-30)
    norms=np.linalg.norm(conormals,axis=1)
    areas=[]
    from embryo.rim_force_balance import area_gradient
    for f in patches.values():areas.append(area_gradient(x,f)[0])
    finite=all(np.all(np.isfinite(a)) for a in [x,r,mass,vel,norms])
    stat=dict(vertices=len(x),rim_edges=len(edges),energy=state['energy'],volumes=state['volumes'].tolist(),pressures=state['pressures'].tolist(),
      min_area=float(min(np.min(a) for a in areas)),min_metric=float(mass.min()),closed=bool(closed(cells)),
      rms_mismatch=float(np.sqrt(np.average(norms**2,weights=lengths))),max_mismatch=float(norms.max()),
      dissipation=float(np.sum(-r*vel)),max_speed=float(np.linalg.norm(vel,axis=1).max()),
      max_volume_rate=float(np.max(np.abs(constraint))),midpoint_load_relative_error=float(err),
      refine_energy_error=float(abs(refined['energy']-state['energy'])/abs(state['energy'])),
      refine_volume_error=float(np.max(np.abs((refined['volumes']-state['volumes'])/state['volumes']))),
      finite=bool(finite))
    return stat,edges,lengths,conormals,state

def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    paths=[Path(__file__),PROTOCOL,PARENT,Path('benchmarks/rim_uniform_refinement.py'),Path('embryo/rim_force_balance.py')]
    pins={str(p):sha(p) for p in paths}; report=dict(protocol_sha=sha(PROTOCOL),pins=pins,cases={},files={})
    def save(name,x,cells,ii,gamma,c=None):
        stat,edges,lengths,vec,state=assess(x,cells,ii,gamma)
        p=out/(name+'.npz')
        with p.open('xb') as f:np.savez_compressed(f,vertices=x,cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,gamma_medium=1.,gamma_contact=gamma,mobility=MOBILITY,targets=state['volumes'],rim_edges=edges,edge_lengths=lengths,edge_conormals=vec)
        report['files'][name]={'sha256':sha(p),'file':p.name};report['cases'][name]=stat
        if c is not None:stat['continuum_analytic_mismatch']=abs(gamma-2*c);stat['center_offset']=c
        print(name,'rms',stat['rms_mismatch'],'rate',stat['dissipation'],'miderr',stat['midpoint_load_relative_error'],flush=True)
    for label,c,gamma in [('balanced',.6,1.2),('inadmissible',.6,2.4),('wrong_angle',.3,1.2)]:
        for level,(n,k) in enumerate([(16,8),(32,16),(64,32)]):
            x,cells,ii=caps(c,n,k);save(f'{label}_{level}',x,cells,ii,gamma,c)
    with np.load(PARENT,allow_pickle=False) as z:x=z['vertices'].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];ii=z['interface_faces'].copy()
    for level in range(3):
        for gamma in (1.2,2.4):save(f'doublet_g{int(gamma*10)}_{level}',x,cells,ii,gamma)
        if level<2:x,cells,ii,_=uniform_refine(x,cells,ii)
    case=report['cases']; allcases=list(case.values());bal=[case[f'balanced_{i}']['rms_mismatch'] for i in range(3)]
    gates=dict(topology=all(s['closed'] for s in allcases),positive=all(s['min_area']>0 and s['min_metric']>0 and min(s['volumes'])>0 and s['finite'] for s in allcases),
      tangent=all(s['max_volume_rate']<=1e-10 for s in allcases),midpoint=all(s['midpoint_load_relative_error']<=1e-10 for s in allcases),
      refinement=all(s['refine_energy_error']<=1e-11 and s['refine_volume_error']<=1e-11 for s in allcases),
      balanced_facet=bal[2]<bal[1]<bal[0] and bal[2]<=.15,
      other_facets=all(abs(case[f'{name}_2']['rms_mismatch']-case[f'{name}_2']['continuum_analytic_mismatch'])<=.15 for name in ('inadmissible','wrong_angle')),
      pins=all(sha(p)==v for p,v in pins.items()))
    report['gates']=gates
    with (out/'result.json').open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print('gates',gates,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
