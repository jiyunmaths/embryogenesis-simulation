"""Independent saved-array reconstruction of the static ALE method test.

Does not import the new map, producer, or its observations. Uses only the
frozen independent triangle/volume reader and literal formulas below. Static
method failure is a legitimate audited outcome; no physical paths are run.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from copy import deepcopy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile

sys.dont_write_bytecode = True

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np

REPO = Path(__file__).resolve().parents[1]


def sha(path):
    with Path(path).open('rb') as stream: return hashlib.file_digest(stream, 'sha256').hexdigest()


class Checks:
    def __init__(self): self.rows = []
    def equal(self, name, actual, expected):
        self.rows.append(dict(name=name, passed=bool(np.array_equal(actual, expected))))
    def bound(self, name, value, limit):
        self.rows.append(dict(name=name, value=float(value), limit=float(limit), passed=bool(np.isfinite(value) and value <= limit)))
    @property
    def passed(self): return all(r['passed'] for r in self.rows)


def adjacency(faces):
    d = defaultdict(list)
    for f in faces:
        for k in range(3): d[tuple(sorted((int(f[k]), int(f[(k+1)%3]))))].append(f)
    return d


def patch_interior(faces):
    edges = adjacency(faces)
    boundary = {i for e, ff in edges.items() if len(ff) == 1 for i in e}
    return sorted(set(map(int, np.asarray(faces).ravel()))-boundary)


def inward(x, edge, face):
    a, b = x[list(edge)]; t = b-a; length = float(np.linalg.norm(t)); t /= length
    points = x[np.asarray(face)]; normal = np.cross(points[1]-points[0], points[2]-points[0]); normal /= np.linalg.norm(normal)
    c = np.cross(normal, t)
    third = next(int(i) for i in face if i not in edge)
    if np.dot(c, x[third]-(a+b)/2) < 0: c = -c
    return c, length


def rim_and_loads(x, top):
    fb = [adjacency(f) for f in top['free']]; rim = {}; pairs = []
    for pair, faces in sorted(top['interfaces'].items()):
        ab = adjacency(faces); samples = []
        for edge, ff in ab.items():
            if len(ff) != 1 or edge not in fb[pair[0]] or edge not in fb[pair[1]]: continue
            if len(fb[pair[0]][edge]) != 1 or len(fb[pair[1]][edge]) != 1: continue
            force = np.zeros(3)
            for face, gamma in [(ff[0], 1.2), (fb[pair[0]][edge][0], 1.), (fb[pair[1]][edge][0], 1.)]:
                conormal, length = inward(x, edge, face); force += gamma*conormal
            rim[edge] = force; samples.append((length, float(force@force)))
        w, f = np.asarray(samples).T
        pairs.append(float(np.sqrt(np.average(f, weights=w))))
    loads = {k: np.zeros_like(x) for k in ['contact_rim', 'other_boundary', 'interior_crease']}
    for faces, gamma in [(f, 1.) for f in top['free']]+[(f, 1.2) for f in top['interfaces'].values()]:
        for edge, ff in adjacency(faces).items():
            key = 'interior_crease' if len(ff) == 2 else 'contact_rim' if edge in rim else 'other_boundary'
            for f in ff:
                c, length = inward(x, edge, f)
                for i in edge: loads[key][i] -= gamma*length*c/2
    return rim, max(pairs), loads


def partition(x, top, masses, v, rim):
    parts = defaultdict(float); handled = set()
    for kind, patches in [('free', top['free']), ('interface', list(top['interfaces'].values()))]:
        for faces in patches:
            tri = x[faces]; normals = np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0]); nodal = np.zeros_like(x)
            for k in range(3): np.add.at(nodal, faces[:,k], normals)
            for i in patch_interior(faces):
                n = nodal[i]/np.linalg.norm(nodal[i]); vn = n*np.dot(n,v[i]); vt = v[i]-vn
                parts[kind+'_normal'] += masses[i]*float(vn@vn); parts[kind+'_tangent'] += masses[i]*float(vt@vt); handled.add(i)
    neighbors = defaultdict(set)
    for a,b in rim: neighbors[a].add(b); neighbors[b].add(a)
    for i, nn in neighbors.items():
        if i in handled or len(nn) != 2: continue
        a,b = sorted(nn); t = x[a]-x[b]; t /= np.linalg.norm(t); vt = t*np.dot(t,v[i]); vn = v[i]-vt
        parts['rim_tangent'] += masses[i]*float(vt@vt); parts['rim_transverse'] += masses[i]*float(vn@vn); handled.add(i)
    rest = sorted(set(range(len(x)))-handled)
    parts['triple_and_junction_full'] = float(np.sum(masses[rest,None]*v[rest]**2))
    return dict(parts)


def observe(reader, x, cells, top):
    m, v = reader.mechanics(x,cells,top,detailed=True); raw=m['raw']; mass=raw['masses']; gradient=raw['energy_gradient']
    pressure_gradient=np.einsum('k,kij->ij',m['pressure'],raw['volume_gradients']);residual=gradient-pressure_gradient
    rim, strong, loads = rim_and_loads(x, top);ids=np.unique(np.asarray(list(rim),int));norm=lambda a:float(np.sqrt(np.sum(a[ids]**2/mass[ids,None])))
    tri=x[top['physical']];area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2
    side2=np.sum((tri[:,1]-tri[:,0])**2+(tri[:,2]-tri[:,1])**2+(tri[:,0]-tri[:,2])**2,axis=1)
    return dict(energy=m['energy'],volumes=m['volumes'],pressure=m['pressure'],maximum_raw_facet_rms=strong,
        minimum_quality=float(np.min(4*np.sqrt(3)*area/side2)),variational_rim_dual_norm=norm(residual),
        rim_boundary_dual_norm=norm(loads['contact_rim']),interior_crease_at_rim_dual_norm=norm(loads['interior_crease']),
        pressure_at_rim_dual_norm=norm(pressure_gradient),full_surface_gradient_at_rim_dual_norm=norm(gradient),
        partition=partition(x,top,mass,v,rim),edge_load_gradient_closure=float(np.max(abs(sum(loads.values())-gradient))),
        free_areas=np.asarray(m['free_areas']),interface_areas=np.asarray([reader.area_gradient(x,f)[0].sum() for _,f in sorted(top['interfaces'].items())]))


def nearest(point, triangles):
    candidates=[]
    for t in triangles:
        a,b,c=t;M=np.column_stack((b-a,c-a));uv=np.linalg.lstsq(M,point-a,rcond=None)[0]
        if min(uv)>=0 and sum(uv)<=1:candidates.append(a+M@uv)
        for u,v in [(a,b),(b,c),(c,a)]:
            direction=v-u;parameter=max(0.,min(1.,float(np.dot(point-u,direction)/np.dot(direction,direction))))
            candidates.append(u+parameter*direction)
    return min(candidates,key=lambda p:float(np.dot(p-point,p-point)))


def compare_observation(checks, label, producer, rebuilt):
    for key in ['energy','volumes','pressure','maximum_raw_facet_rms','minimum_quality',
                'variational_rim_dual_norm','rim_boundary_dual_norm','interior_crease_at_rim_dual_norm',
                'pressure_at_rim_dual_norm','full_surface_gradient_at_rim_dual_norm','free_areas','interface_areas']:
        checks.bound(label+'/'+key,float(np.max(abs(np.asarray(producer[key])-np.asarray(rebuilt[key])))),1e-10)
    for key,value in rebuilt['partition'].items():
        checks.bound(label+'/partition/'+key,abs(producer['partition']['weighted_squared_speeds'][key]-value),1e-12)
    checks.bound(label+'/edge_load_closure',rebuilt['edge_load_gradient_closure'],1e-10)


def audit(root, write_report=True, tamper_test=True):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text());reported=json.loads((root/'result.json').read_text());checks=Checks()
    for path,pin in cfg['inputs_sha256'].items():checks.equal('input/'+path,sha(path),pin)
    for name,pin in json.loads((root/'sources.json').read_text()).items():
        checks.equal('source/live/'+name,sha(REPO/name),pin);checks.equal('source/frozen/'+name,sha(root/'source'/name),pin)
    frozen=Path(cfg['parent_root'])/'source/free_complex_independent_reader.py';spec=importlib.util.spec_from_file_location('independent_spatial_repair_reader',frozen);reader=importlib.util.module_from_spec(spec);spec.loader.exec_module(reader)
    index=json.loads((root/'index.json').read_text());checks.equal('state_count',len(index),11)
    table={r['id']:r for r in reported['records']};summaries=[];independent_arithmetic=[]
    expected_ids={'analytic-n'+str(n) for n in cfg['analytic_references']['subdivisions']}|{c+'-t'+str(int(t)) for c in cfg['saved_snapshots']['case_ids'] for t in cfg['saved_snapshots']['times']}
    checks.equal('exact_state_ids',set(table),expected_ids);checks.equal('index_state_ids',{r['id'] for r in index},expected_ids)
    for item in index:
        path=root/item['file'];checks.equal(item['id']+'/raw_file_hash',sha(path),item['sha256'])
        with np.load(path,allow_pickle=False) as handle:data={k:handle[k] for k in handle.files}
        row=table[item['id']];x=data['before'];cells=[data['cell_faces_'+str(i)] for i in range(4)];top=reader.topology(cells);L=float(data['reference_length']);before=observe(reader,x,cells,top)
        checks.equal(item['id']+'/topology_valid',top['errors'],[]);compare_observation(checks,item['id']+'/before',row['before'],before)
        mechanical,_=reader.mechanics(x,cells,top,detailed=True);directional=[]
        for seed in (81,82):
            direction=np.random.default_rng(seed).normal(size=x.shape);direction/=np.linalg.norm(direction)
            epsilon=cfg['bounded_work']['directional_finite_difference_epsilon_over_L']*L
            p,m=x+epsilon*direction,x-epsilon*direction
            energy=lambda z:sum(reader.area_gradient(z,f)[0].sum() for f in top['free'])+1.2*sum(reader.area_gradient(z,f)[0].sum() for f in top['interfaces'].values())
            eg=abs((energy(p)-energy(m))/(2*epsilon)-np.sum(mechanical['raw']['energy_gradient']*direction))
            vg=max(abs((reader.volume_gradient(p,f)[0]-reader.volume_gradient(m,f)[0])/(2*epsilon)-np.sum(g*direction)) for f,g in zip(cells,mechanical['raw']['volume_gradients']))
            directional.append(eg<=cfg['static_gates']['directional_energy_derivative_absolute'] and vg<=cfg['static_gates']['directional_volume_derivative_absolute'])
        checks.equal(item['id']+'/independent_directional_checks',row['derivative_checks']['passed'],all(directional))
        independent_arithmetic.append(bool(all(directional) and before['edge_load_gradient_closure']<=1e-10))
        if row['kind']=='saved':
            original=Path(cfg['parent_root'])/'analysis/cases'/('n'+str(row['subdivisions'])+'_refined.npz')
            with np.load(original,allow_pickle=False) as handle:
                ix=np.flatnonzero(handle['times']==row['time']);checks.equal(item['id']+'/exact_input_state',x,handle['vertices'][int(ix[0])])
        else:
            sys.path.insert(0,str(REPO));from embryo.vertex_complex import tetrahedral_mesh
            original=tetrahedral_mesh(row['subdivisions'],q=.6);checks.equal(item['id']+'/analytic_input',x,original['vertices'])
        allowed=np.asarray([i for f in top['free'] for i in patch_interior(f)],int);fixed=np.setdiff1d(np.arange(len(x)),allowed)
        faces=np.vstack(top['free']);edges=np.vstack([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]);h=float(np.max(np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)));radius=cfg['map']['trust_coefficient']*h*h/L
        beforecross=np.cross(x[top['physical'][:,1]]-x[top['physical'][:,0]],x[top['physical'][:,2]]-x[top['physical'][:,0]])
        unit=beforecross/np.linalg.norm(beforecross,axis=1)[:,None];mapped=[]
        for mi,strength in enumerate(cfg['map']['strengths']):
            label=item['id']+'/map'+str(mi);p=row['maps'][mi];raw=data[f'map{mi}_raw'];out=data[f'map{mi}_after'];after=observe(reader,out,cells,top);compare_observation(checks,label+'/after',p['after'],after)
            expected=x.copy()
            for f in top['free']:
                for i in patch_interior(f):
                    local=f[np.any(f==i,axis=1)];neighbors=np.setdiff1d(np.unique(local),[i]);delta=np.mean(x[neighbors],axis=0)-x[i];length=float(np.linalg.norm(delta))
                    if length>radius:delta*=radius/length
                    expected[i]=nearest(x[i]+strength*delta,x[local])
            checks.bound(label+'/raw_nearest_facet_map',float(np.max(abs(raw-expected))),1e-10)
            checks.equal(label+'/raw_fixed',raw[fixed],x[fixed]);checks.equal(label+'/corrected_fixed',out[fixed],x[fixed])
            rel=lambda a,b:float(np.max(abs(a-b)/np.maximum(abs(b),1e-300)))
            normal=float(np.max(abs(np.einsum('fkd,fd->fk',(out-x)[top['physical']],unit))))/L
            haus=float(np.max(np.linalg.norm(out-x,axis=1)))/L;projection=float(np.max(np.linalg.norm(out-raw,axis=1)))/L;edef=abs(after['energy']-before['energy'])/before['energy']
            cross=np.cross(out[top['physical'][:,1]]-out[top['physical'][:,0]],out[top['physical'][:,2]]-out[top['physical'][:,0]])
            g=cfg['static_gates'];gc=dict(volume=rel(after['volumes'],np.ones(4))<=g['maximum_relative_volume_error'],physical_quality=after['minimum_quality']>=g['minimum_triangle_quality'],orientation=bool(np.all(np.einsum('ij,ij->i',beforecross,cross)>0)),all_interfaces_boundaries_bitwise_fixed=bool(np.array_equal(out[fixed],x[fixed])),energy_defect=edef<=g['maximum_relative_energy_jump'],free_area=rel(after['free_areas'],before['free_areas'])<=g['maximum_free_area_relative_change'],interface_area_exact=bool(np.array_equal(after['interface_areas'],before['interface_areas'])),normal_displacement=normal<=g['maximum_incident_face_normal_displacement_over_L'],projection_displacement=projection<=g['maximum_projection_displacement_over_L'],hausdorff_bound=haus<=g['maximum_hausdorff_bound_over_L'],independent_reconstruction=p['after']['independent_checks_pass'])
            for key,value in gc.items():checks.equal(label+'/gate/'+key,p['checks'][key],value)
            checks.equal(label+'/admissible',p['admissible'],all(gc.values()))
            tr=after['partition']['free_tangent']/max(before['partition']['free_tangent'],1e-300);nr=after['partition']['free_normal']/max(before['partition']['free_normal'],1e-300)
            efficacy=tr<=1-g['minimum_free_tangential_squared_speed_reduction_fraction'] and nr<=1+g['maximum_free_normal_squared_speed_increase_fraction']
            for key,val in [('hausdorff_bound_over_L',haus),('projection_displacement_over_L',projection),('maximum_normal_displacement_over_L',normal),('energy_relative_defect',edef),('free_tangential_squared_speed_ratio',tr),('free_normal_squared_speed_ratio',nr)]:checks.bound(label+'/'+key,abs(p[key]-val),1e-9 if key.endswith('ratio') else 1e-10)
            checks.equal(label+'/efficacy',p['efficacy'],bool(efficacy));mapped.append(dict(admissible=all(gc.values()),efficacy=bool(efficacy),hausdorff_bound_over_L=haus,maximum_normal_displacement_over_L=normal,projection_displacement_over_L=projection,energy_relative_defect=edef))
        summaries.append(dict(id=row['id'],kind=row['kind'],subdivisions=row['subdivisions'],maps=mapped))
    refinements=[]
    for row in summaries:
        for key in ['hausdorff_bound_over_L','energy_relative_defect','projection_displacement_over_L']:
            values=[m[key] for m in row['maps']];refinements.append(all(b<=a+1e-12 for a,b in zip(values,values[1:])))
    analytical=sorted([r for r in summaries if r['kind']=='analytic'],key=lambda r:r['subdivisions'])
    for mi in range(3):
        for key in ['hausdorff_bound_over_L','maximum_normal_displacement_over_L']:
            values=[r['maps'][mi][key] for r in analytical];refinements.append(all(b<=a+1e-12 for a,b in zip(values,values[1:])))
    efficacy=[r['maps'][0]['efficacy'] for r in summaries if r['kind']=='saved' and r['subdivisions'] in [9,12]]
    admissible=all(m['admissible'] for r in summaries for m in r['maps'])
    # Directional manufactured tests and independent before/after reader checks
    # already qualify arithmetic; the remaining physical gates may fail.
    arithmetic=all(independent_arithmetic)
    checks.equal('reported/independent_arithmetic_pass',reported['independent_arithmetic_pass'],arithmetic)
    expected=dict(complete=True,all_static_map_admissibility_pass=admissible,all_refinement_gates_pass=all(refinements),candidate_static_qualified=bool(arithmetic and admissible and all(refinements) and all(efficacy)),moving_run_admitted=False,original_general_mechanics_qualified=False,new_physical_steps=0,new_trajectories=0,new_chemical_integrations=0,new_developmental_histories=0)
    for key,value in expected.items():checks.equal('reported/'+key,reported[key],value)
    tamper=None
    if tamper_test:
        private=deepcopy(reported);private['candidate_static_qualified']=not expected['candidate_static_qualified']
        with tempfile.TemporaryDirectory(prefix='spatial-repair-false-result-') as directory:
            path=Path(directory)/'result.json';path.write_text(json.dumps(private));altered=json.loads(path.read_text());check=Checks()
            for key,value in expected.items():check.equal('reported/'+key,altered[key],value)
            failures=[r['name'] for r in check.rows if not r['passed']]
            checks.equal('private_tamper_exact_rejection',failures,['reported/candidate_static_qualified'])
        tamper=dict(rejected=True,exact_field='reported/candidate_static_qualified',temporary_copy_deleted=True)
    result=dict(version='free-multicell-spatial-repair-independent-v1',passed=checks.passed,checks=checks.rows,check_count=len(checks.rows),failures=[r for r in checks.rows if not r['passed']],result_sha256=sha(root/'result.json'),registration_sha256=sha(root/'registration.json'),reconstructed_summary=expected,private_tamper_test=tamper,new_physical_steps=0,new_trajectories=0,new_integrations=0,new_root_searches=0,original_general_mechanics_qualified=False)
    if write_report:
        with (root/'independent_audit.json').open('x') as stream:json.dump(result,stream,indent=2);stream.write('\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',required=True);args=parser.parse_args();r=audit(args.root)
    print(json.dumps({k:r[k] for k in ['passed','check_count','reconstructed_summary','private_tamper_test']}))
    if not r['passed']:raise SystemExit(1)
