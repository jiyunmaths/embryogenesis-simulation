"""Independent saved-array audit of the registered rim refinement screens.

Uses the reference (uncompiled) equations for dissipation and recomputes
geometry, clocks and comparisons from stored arrays; does not rerun steps.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_graded_subdivision import audit
from benchmarks.rim_strip_static_audit import values
from embryo.vertex_doublet import VertexDoublet


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    with np.load(path, allow_pickle=False) as z:
        return {key: z[key].copy() for key in z.files}


def area(x, faces):
    p = x[faces]
    return float(np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1).sum()/2)


def path_review(path, entry, baseline, cap, horizon):
    if sha(path) != entry.get('state_sha256', entry.get('states_sha256')):
        raise ValueError(f'{path}: saved-state hash mismatch')
    z = load(path)
    states = z['states']
    cells = [z['cell_faces_0'], z['cell_faces_1']]
    interface = z['interface_faces']
    if not np.array_equal(states[0], baseline):
        raise ValueError(f'{path}: mismatched initial vertices')
    records = entry['records']
    if len(states) != len(records)+1:
        raise ValueError(f'{path}: record/state count mismatch')
    volume0, _, initial_energy = values(states[0], cells, interface)
    model = VertexDoublet(states[0], cells, interface, gamma_medium=1.,
        gamma_contact=2.4, mobility=.05, target_volumes=volume0,
        minimum_triangle_quality=.05, minimum_area_scaled=1e-10,
        minimum_edge_scaled=1e-8)
    current_clock = Fraction(0)
    clocks = [current_clock]
    results = []
    initial_mesh = audit(states[0], cells, interface)['passed']
    previous = values(states[0], cells, interface)
    areas = [area(states[0], interface)]
    for i, (state, record) in enumerate(zip(states[1:], records)):
        dt = Fraction.from_float(float(record['accepted_dt']))
        current_clock += dt
        clocks.append(current_clock)
        current = values(state, cells, interface)
        areas.append(area(state, interface))
        _, velocity = model.velocity(states[i])
        loss = previous[2]-current[2]
        predicted = float(dt)*velocity['dissipation_rate']
        tolerance = .01*max(abs(loss), abs(predicted)) + 128*np.finfo(float).eps*max(1., abs(previous[2]))
        recorded_clock = Fraction(int(record['clock_numerator']), int(record['clock_denominator']))
        checks = dict(clock=recorded_clock == current_clock, cap=0 < dt <= cap,
            finite=bool(np.isfinite(state).all()), embedded=bool(audit(state,cells,interface)['passed']),
            volume=bool(np.max(np.abs((current[0]-volume0)/volume0)) <= 1e-10),
            quality=current[1] >= .05, energy=loss >= -1e-11,
            energy_report=abs(current[2]-record['energy_after']) <= 1e-10 and abs(previous[2]-record['energy_before']) <= 1e-10,
            dissipation_report=abs(velocity['dissipation_rate']-record['dissipation_rate']) <= 1e-10,
            budget=abs(loss-predicted) <= tolerance+1e-11,
            tolerance_report=abs(tolerance-record['energy_accounting_tolerance']) <= 1e-10)
        results.append({key:bool(value) for key,value in checks.items()})
        previous = current
    complete = current_clock == horizon and entry['issue'] is None
    return dict(passed=bool(initial_mesh and complete and all(all(v.values()) for v in results)),
        initial_mesh=bool(initial_mesh), complete=bool(complete), clock=str(current_clock),
        accepted_steps=len(records), min_quality=float(min(values(s,cells,interface)[1] for s in states)),
        initial_energy=initial_energy, final_energy=previous[2], areas=areas,
        clocks=[str(t) for t in clocks], step_checks=results), z


def child_key(face):
    a,b,c = map(int, face)
    return min((a,b,c), (b,c,a), (c,a,b))


def refinement_check(original, refined):
    x, y = original['vertices'], refined['vertices']
    n = len(x)
    if not np.array_equal(x,y[:n]):
        return False
    edges = set()
    for name in ('cell_faces_0','cell_faces_1','interface_faces'):
        for face in original[name]:
            for k in range(3):
                edges.add(tuple(sorted((int(face[k]),int(face[(k+1)%3])))))
    # A coordinate may be shared by different geometric edges in a degenerate
    # input. Require an unambiguous one-to-one midpoint assignment.
    lookup = {}
    for j in range(n,len(y)):
        lookup.setdefault(tuple(y[j]),[]).append(j)
    mapping = {}
    for edge in edges:
        midpoint = tuple((x[edge[0]]+x[edge[1]])/2)
        indices = lookup.get(midpoint,[])
        if len(indices) != 1:
            return False
        mapping[edge] = indices[0]
    if len(mapping)!=len(y)-n or len(set(mapping.values()))!=len(mapping):
        return False
    for name in ('cell_faces_0','cell_faces_1','interface_faces'):
        expected=[]
        for a,b,c in original[name]:
            ab=mapping[tuple(sorted((int(a),int(b))))]
            bc=mapping[tuple(sorted((int(b),int(c))))]
            ca=mapping[tuple(sorted((int(c),int(a))))]
            expected.extend(((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)))
        if sorted(map(child_key,expected)) != sorted(map(child_key,refined[name])):
            return False
    return True


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--kind', choices=('time','mesh'), required=True)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args=p.parse_args()
    root=args.root
    result_path=root/'result.json'
    source=json.loads(result_path.read_text())
    pins=source['pins_before']
    checks={'source_pins_before_after_match': source['pins_after']==pins,
            'source_pins_current': all(sha(p)==h for p,h in pins.items())}
    out={'kind':args.kind,'producer_result_sha256':sha(result_path),
         'audit_source_sha256':sha(__file__),'checks':checks,'cases':{}}
    common=load('archive/study-launches/2026-11-15-rim-strip-retriangulation-v1/high_dt010_candidate.npz')
    if args.kind=='time':
        arrays={}; reviews={}
        for denominator in (256,512,1024):
            key=str(denominator)
            review,z=path_review(root/f'dt_1_{key}.npz',source['cases'][key],common['vertices'],Fraction(1,denominator),Fraction(1,4))
            review['initial_topology_matches']=all(np.array_equal(z[n],common[n]) for n in ('cell_faces_0','cell_faces_1','interface_faces'))
            review['passed']=bool(review['passed'] and review['initial_topology_matches'])
            out['cases'][key]=review; reviews[key]=review; arrays[key]=z
            print('audit',key,'steps',review['accepted_steps'],'passed',review['passed'],flush=True)
        length=float(np.mean(values(common['vertices'],[common['cell_faces_0'],common['cell_faces_1']],common['interface_faces'])[0])**(1/3))
        clocks=[Fraction(i,16) for i in range(5)]
        rows=[]
        for t in clocks:
            clock_lists={k:[Fraction(s) for s in reviews[k]['clocks']] for k in reviews}
            if not all(t in times for times in clock_lists.values()):
                continue
            indices={k:times.index(t) for k,times in clock_lists.items()}
            pair=[]
            for left,right in (('256','512'),('512','1024')):
                a=arrays[left]['states'][indices[left]]; b=arrays[right]['states'][indices[right]]
                dx=float(np.linalg.norm(a-b,axis=1).max()/length)
                da=abs(reviews[left]['areas'][indices[left]]-reviews[right]['areas'][indices[right]])/reviews['256']['areas'][0]
                pair.append((dx,da))
            rows.append(dict(time=str(t),coarse_medium=pair[0],medium_fine=pair[1],
                pointwise_pass=bool(all(f<=lim and (f<=.8*c or max(c,f)<1e-12)
                                        for c,f,lim in zip(pair[0],pair[1],(.005,.01))))))
        dtsets=[set(Fraction.from_float(float(r['accepted_dt'])) for r in source['cases'][k]['records']) for k in ('256','512','1024')]
        checks['disjoint_dt_sets']=all(not dtsets[i]&dtsets[j] for i,j in ((0,1),(1,2),(0,2)))
        checks['all_common_clocks']=len(rows)==5
        checks['pointwise_refinement']=len(rows)==5 and all(r['pointwise_pass'] for r in rows)
        out['comparisons']=rows
    else:
        refined=load(root/'refined.npz')
        checks['algebraic_planar_refinement']=refinement_check(common,refined)
        cvals=values(common['vertices'],[common['cell_faces_0'],common['cell_faces_1']],common['interface_faces'])
        fvals=values(refined['vertices'],[refined['cell_faces_0'],refined['cell_faces_1']],refined['interface_faces'])
        checks['static_volume']=bool(np.max(np.abs((fvals[0]-cvals[0])/cvals[0]))<=1e-12)
        checks['static_energy']=bool(abs(fvals[2]-cvals[2])/abs(cvals[2])<=1e-12)
        checks['static_quality']=bool(fvals[1]>=.05)
        if sha(root/'refined.npz')!=source['static']['refined_sha256']:
            raise ValueError('refined mesh hash mismatch')
        arrays={}
        if set(source['paths']) != {'coarse','fine'}:
            checks['both_paths_present']=False
            out['audit_integrity_passed']=False
            out['all_checks_passed']=False
            with args.output.open('x') as f:
                json.dump(out,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
            return
        for key,base in [('coarse',common['vertices']),('fine',refined['vertices'])]:
            review,z=path_review(root/(key+'.npz'),source['paths'][key],base,Fraction(1,1024),Fraction(1,128))
            expected=common if key=='coarse' else refined
            review['initial_topology_matches']=all(np.array_equal(z[n],expected[n]) for n in ('cell_faces_0','cell_faces_1','interface_faces'))
            review['passed']=bool(review['passed'] and review['initial_topology_matches'])
            out['cases'][key]=review; arrays[key]=z
            print('audit',key,'steps',review['accepted_steps'],'passed',review['passed'],flush=True)
        c,f=out['cases']['coarse'],out['cases']['fine']
        initial_area=c['areas'][0]
        area_diff=(c['areas'][-1]-f['areas'][-1])/initial_area
        energy_diff=(c['final_energy']-f['final_energy'])/abs(c['initial_energy'])
        checks['contact_agreement']=abs(area_diff)<=.05
        checks['energy_agreement']=abs(energy_diff)<=1e-4
        out['endpoint']=dict(signed_contact_difference_over_initial=area_diff,signed_energy_difference_over_initial=energy_diff)
    out['audit_integrity_passed']=bool(checks['source_pins_before_after_match'] and checks['source_pins_current'] and all(v['passed'] for v in out['cases'].values()))
    out['all_checks_passed']=bool(all(checks.values()) and out['audit_integrity_passed'])
    with args.output.open('x') as f:
        json.dump(out,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'audit_integrity_passed':out['audit_integrity_passed'],'checks':checks}),flush=True)


if __name__=='__main__':
    main()
