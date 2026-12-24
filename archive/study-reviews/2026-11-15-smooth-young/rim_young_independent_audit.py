"""Independent reconstruction of static Young-rim fixture geometry and forces."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def calc(x, cells, interface, gamma, mobility):
    # Build physical-sheet faces from ownership; never trust saved edge vectors.
    iface_keys = {tuple(sorted(map(int, f))) for f in interface}
    free = [[f for f in faces if tuple(sorted(map(int, f))) not in iface_keys] for faces in cells]
    patches = [np.asarray(f, int) for f in free] + [interface]
    weights = np.zeros(len(x)); grad = np.zeros_like(x); energy = 0.
    adjacency = [defaultdict(list) for _ in patches]
    for faces, tension, adj in zip(patches, [1., 1., gamma], adjacency):
        tri = x[faces]; a,b,c = tri[:,0],tri[:,1],tri[:,2]
        cross = np.cross(b-a,c-a); length = np.linalg.norm(cross,axis=1)
        if np.any(length == 0): raise ValueError('degenerate face')
        normal = cross/length[:,None]; area=length/2
        energy += tension*area.sum()
        gradients=np.stack((np.cross(normal,c-b),np.cross(normal,a-c),np.cross(normal,b-a)),axis=1)/2
        np.add.at(grad,faces.ravel(),(tension*gradients).reshape(-1,3))
        np.add.at(weights,faces.ravel(),np.repeat(area/3,3))
        for face in faces:
            for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
                adj[tuple(sorted((int(face[i]),int(face[j]))))].append(int(face[k]))
    volumes=[]; volgrad=[]; closed=True
    for faces in cells:
        edges=np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]);
        _,inverse,counts=np.unique(np.sort(edges,axis=1),axis=0,return_inverse=True,return_counts=True)
        closed &= bool(np.all(counts==2) and np.all(np.bincount(inverse,weights=np.where(edges[:,0]<edges[:,1],1,-1))==0))
        p=x[faces]; a,b,c=p[:,0],p[:,1],p[:,2]
        volumes.append(np.einsum('ij,ij->',a,np.cross(b,c))/6)
        g=np.zeros_like(x)
        for k,v in enumerate((np.cross(b,c),np.cross(c,a),np.cross(a,b))): np.add.at(g,faces[:,k],v/6)
        volgrad.append(g)
    volgrad=np.array(volgrad); mg=grad/weights[:,None]; mv=volgrad/weights[None,:,None]
    gram=np.einsum('kij,lij->kl',volgrad,mv); rhs=np.einsum('kij,ij->k',volgrad,mg)
    pressures=np.linalg.solve(gram,rhs); residual=grad-np.einsum('k,kij->ij',pressures,volgrad)
    velocity=-mobility*residual/weights[:,None]
    edges=sorted(k for k,v in adjacency[2].items() if len(v)==1)
    vectors=[]; lengths=[]
    for edge in edges:
        if any(len(adj.get(edge,[]))!=1 for adj in adjacency): raise ValueError('invalid rim incidence')
        p,q=x[list(edge)]; tangent=(q-p)/np.linalg.norm(q-p); vector=np.zeros(3)
        for adj,tension in zip(adjacency,[1.,1.,gamma]):
            # Outward in-plane conormal points from third vertex to the edge.
            w=(p+q)/2-x[adj[edge][0]];w-=np.dot(w,tangent)*tangent;vector+=tension*w/np.linalg.norm(w)
        vectors.append(vector);lengths.append(np.linalg.norm(q-p))
    vectors=np.array(vectors);lengths=np.array(lengths); norm=np.linalg.norm(vectors,axis=1)
    return dict(energy=float(energy),volumes=np.array(volumes),closed=closed,
      min_metric=float(weights.min()),dissipation=float(-np.sum(grad*velocity)),
      max_speed=float(np.linalg.norm(velocity,axis=1).max()),max_volume_rate=float(np.abs(np.einsum('kij,ij->k',volgrad,velocity)).max()),
      edges=np.array(edges),lengths=lengths,vectors=vectors,gradient=grad,rms_mismatch=float(np.sqrt(np.average(norm**2,weights=lengths))),max_mismatch=float(norm.max()))


def refined_midpoint_check(x,cells,interface,coarse,gamma,mobility):
    # Independently split every face, sharing a unique midpoint per edge.
    new=list(x.copy());mapping={}
    def mid(i,j):
        key=tuple(sorted((int(i),int(j))))
        if key not in mapping:
            mapping[key]=len(new);new.append((x[key[0]]+x[key[1]])/2)
        return mapping[key]
    def split(faces):
        out=[]
        for i,j,k in faces:
            a,b,c=mid(i,j),mid(j,k),mid(k,i)
            out.extend(((i,a,c),(a,j,b),(c,b,k),(a,b,c)))
        return np.asarray(out,dtype=int)
    fc=[split(f) for f in cells];fi=split(interface)
    fine=calc(np.array(new),fc,fi,gamma,mobility)
    ids=[mapping[tuple(edge)] for edge in coarse['edges']]
    predicted=coarse['lengths'][:,None]*coarse['vectors']/2
    rel=np.linalg.norm(fine['gradient'][ids]-predicted)/max(np.linalg.norm(predicted),1e-30)
    return float(rel),float(abs(fine['energy']/coarse['energy']-1)),float(np.max(np.abs(fine['volumes']/coarse['volumes']-1)))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);a=parser.parse_args()
    result=json.loads((a.root/'result.json').read_text());rows={}; checks={}
    checks['source_hashes_current']=all(sha(p)==h for p,h in result['pins'].items())
    for name,entry in result['files'].items():
        path=a.root/entry['file']; case=result['cases'][name]
        with np.load(path,allow_pickle=False) as f:z={k:f[k] for k in f.files}
        x=z['vertices']; cells=[z['cell_faces_0'],z['cell_faces_1']]; gamma=float(z['gamma_contact'])
        v=calc(x,cells,z['interface_faces'],gamma,float(z['mobility']))
        diffs={k:abs(float(v[k])-case[k]) for k in ('energy','dissipation','max_speed','rms_mismatch','max_mismatch','max_volume_rate')}
        diffvol=float(np.max(np.abs(v['volumes']-case['volumes'])))
        edgeok=np.array_equal(v['edges'],z['rim_edges']) and np.allclose(v['vectors'],z['edge_conormals'],atol=1e-12,rtol=1e-12) and np.allclose(v['lengths'],z['edge_lengths'],atol=1e-12,rtol=1e-12)
        analytic=None
        if 'center_offset' in case:
            c=case['center_offset']; mask=np.arange(len(x));
            upper=np.unique(cells[0]); lower=np.unique(cells[1]); rim=np.unique(z['interface_faces']);
            uniqueupper=np.setdiff1d(upper,rim); uniquelower=np.setdiff1d(lower,rim)
            sphere_error=max(np.max(np.abs(np.linalg.norm(x[uniqueupper]-[0,0,c],axis=1)-1)),np.max(np.abs(np.linalg.norm(x[uniquelower]-[0,0,-c],axis=1)-1)))
            boundary=np.unique(z['rim_edges']);rim_error=max(np.max(np.abs(x[boundary,2])),np.max(np.abs(np.linalg.norm(x[boundary,:2],axis=1)-np.sqrt(1-c*c))))
            analytic=dict(sphere_error=float(sphere_error),rim_error=float(rim_error),expected_residual=float(abs(gamma-2*c)),reported_residual=case['continuum_analytic_mismatch'])
        midpoint_error,refined_energy_error,refined_volume_error=refined_midpoint_check(x,cells,z['interface_faces'],v,gamma,float(z['mobility']))
        good=(sha(path)==entry['sha256'] and v['closed'] and v['min_metric']>0 and np.min(v['volumes'])>0 and v['max_volume_rate']<=1e-10 and edgeok and max(diffs.values())<1e-9 and diffvol<1e-9 and midpoint_error<=1e-10 and refined_energy_error<=1e-11 and refined_volume_error<=1e-11)
        if analytic: good &= analytic['sphere_error']<1e-12 and analytic['rim_error']<1e-12 and abs(analytic['expected_residual']-analytic['reported_residual'])<1e-12
        rows[name]=dict(passed=bool(good),rms=v['rms_mismatch'],rate=v['dissipation'],energy=v['energy'],volumes=v['volumes'].tolist(),max_abs_differences=diffs,volume_abs_difference=diffvol,midpoint_load_relative_error=midpoint_error,refined_energy_relative_error=refined_energy_error,refined_volume_relative_error=refined_volume_error,edge_arrays_match=bool(edgeok),analytic=analytic)
    bal=[rows[f'balanced_{i}']['rms'] for i in range(3)]
    checks['all_15_saved_states_reconstruct']=len(rows)==15 and all(v['passed'] for v in rows.values())
    checks['balanced_facet_screen']=bool(bal[2]<bal[1]<bal[0] and bal[2]<=.15)
    checks['other_facets_screen']=all(abs(rows[f'{n}_2']['rms']-rows[f'{n}_2']['analytic']['expected_residual'])<=.15 for n in ('wrong_angle','inadmissible'))
    checks['original_doublet_midpoint_energies']=all(abs(rows[f'doublet_g{g}_{i}']['energy']/rows[f'doublet_g{g}_0']['energy']-1)<1e-11 for g in (12,24) for i in (1,2))
    checks['original_doublet_midpoint_volumes']=all(np.allclose(rows[f'doublet_g{g}_{i}']['volumes'],rows[f'doublet_g{g}_0']['volumes'],rtol=1e-11,atol=1e-11) for g in (12,24) for i in (1,2))
    out=dict(result_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),checks=checks,cases=rows)
    with a.output.open('x') as f: json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(checks)); print('balanced RMS',bal)

if __name__=='__main__':main()
