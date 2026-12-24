"""Registered same-start fixed-bond doublet time refinement."""
from collections import Counter
from fractions import Fraction
import argparse
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_graded_subdivision import audit, sha
from benchmarks.rim_strip_continuation import plain
from embryo.vertex_doublet import signed_volume_gradient
from embryo.vertex_mechanics_budgeted import VertexDoublet
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH

REPO = Path(__file__).resolve().parents[1]
ARCHIVE = REPO / 'archive/study-launches/2026-11-15-rim-strip-continuation-v1'
TRAJECTORY = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-strip-continuation-v1/high_dt010_remesh.npz')
LEVELS = (256, 512, 1024)
CLOCKS = tuple(Fraction(i, 16) for i in range(5))


def execute(x, cells, interface, targets, denominator, path):
    model = VertexDoublet(x, cells, interface, gamma_medium=1., gamma_contact=2.4, mobility=.05,
                          target_volumes=targets, minimum_triangle_quality=.05,
                          minimum_area_scaled=1e-10, minimum_edge_scaled=1e-8)
    states = [x.copy()]
    reports = [audit(x, cells, interface)]
    records, areas, clocks = [], [model.geometry(x)['interface_area']], [Fraction(0)]
    issue = None if reports[0]['passed'] else 'initial mesh audit failed'
    rejection = []
    while clocks[-1] < CLOCKS[-1] and issue is None:
        if len(records) >= 4096:
            issue = 'accepted step budget exhausted'
            break
        next_clock = next(c for c in CLOCKS if c > clocks[-1])
        request = min(Fraction(1, denominator), next_clock-clocks[-1])
        requested = float(request)
        if Fraction.from_float(requested) > request:
            requested = np.nextafter(requested, 0.)
        try:
            candidate, record = model.step(states[-1], requested)
        except Exception as error:
            issue = type(error).__name__ + ': ' + str(error)
            rejection = plain(getattr(error, 'attempts', []))
            break
        dt = Fraction.from_float(float(record['accepted_dt']))
        if not 0 < dt <= request:
            raise ValueError('invalid accepted clock')
        clock = clocks[-1]+dt
        r = plain(record)
        r.update(clock_numerator=str(clock.numerator), clock_denominator=str(clock.denominator))
        records.append(r); clocks.append(clock); states.append(candidate.copy())
        reports.append(audit(candidate, cells, interface))
        areas.append(model.geometry(candidate)['interface_area'])
        if not reports[-1]['passed']:
            issue = 'accepted mesh audit failed'
        elif not np.isfinite(candidate).all():
            issue = 'nonfinite vertices'
        elif dt < Fraction(1, 100000000):
            issue = 'accepted step below 1e-8'
        if clock in CLOCKS:
            print(f'cap 1/{denominator}: t={float(clock):.6g}, steps={len(records)}', flush=True)
    gates = dict(complete=clocks[-1] == CLOCKS[-1] and issue is None,
                 finite=all(np.isfinite(s).all() for s in states),
                 sampled_mesh=all(a['passed'] for a in reports),
                 quality=all(r['minimum_triangle_quality'] >= .05 for r in records),
                 volume=all(r['maximum_volume_relative_error'] <= 1e-10 for r in records),
                 energy=all(r['energy_change'] <= 1e-11 for r in records),
                 budget=all(abs((r['energy_before']-r['energy_after'])-
                                r['accepted_dt']*r['dissipation_rate']) <=
                            r['energy_accounting_tolerance'] for r in records))
    with path.open('xb') as f:
        np.savez_compressed(f, states=np.asarray(states), cell_faces_0=cells[0],
                            cell_faces_1=cells[1], interface_faces=interface)
    return dict(denominator=denominator, gates={k: bool(v) for k,v in gates.items()}, issue=issue,
                rejected_attempts=rejection, records=records, audits=reports, contact_areas=areas,
                clock_numerators=[str(c.numerator) for c in clocks],
                clock_denominators=[str(c.denominator) for c in clocks],
                dt_counts={str(k):v for k,v in sorted(Counter(r['accepted_dt'] for r in records).items())},
                state_sha256=sha(path))


def compare(paths, state_arrays, length):
    indices = [{Fraction(int(n), int(d)):i for i,(n,d) in enumerate(zip(p['clock_numerators'],p['clock_denominators']))}
               for p in paths]
    common = [t for t in CLOCKS if all(t in ix for ix in indices)]
    area0 = paths[0]['contact_areas'][0]
    diffs = {}
    for a,b,name in ((0,1,'coarse_medium'),(1,2,'medium_fine'),(0,2,'coarse_fine')):
        values=[]
        for t in common:
            ia,ib=indices[a][t],indices[b][t]
            dx=float(np.max(np.linalg.norm(state_arrays[a][ia]-state_arrays[b][ib],axis=1))/length)
            da=abs(paths[a]['contact_areas'][ia]-paths[b]['contact_areas'][ib])/area0
            values.append(dict(time=float(t), vertex_displacement=dx, area_difference=da,
                               areas=[paths[a]['contact_areas'][ia],paths[b]['contact_areas'][ib]]))
        diffs[name] = values
    sets=[set(float(r['accepted_dt']) for r in p['records']) for p in paths]
    overlaps={f'{LEVELS[a]}_{LEVELS[b]}': sorted(sets[a]&sets[b]) for a,b in ((0,1),(1,2),(0,2))}
    reached=len(common)==len(CLOCKS)
    comparisons={}
    for metric,limit in (('vertex_displacement',.005),('area_difference',.01)):
        c=max((v[metric] for v in diffs['coarse_medium']),default=float('inf'))
        f=max((v[metric] for v in diffs['medium_fine']),default=float('inf'))
        pointwise=[dict(time=a['time'], passed=bool(b[metric] <= .8*a[metric] or
                                                   max(a[metric],b[metric]) < 1e-12))
                   for a,b in zip(diffs['coarse_medium'],diffs['medium_fine'])]
        comparisons[metric]=dict(coarse_medium=c,medium_fine=f,limit=limit,
                                 absolute_pass=bool(f<=limit),
                                 refinement_pass=all(v['passed'] for v in pointwise),
                                 pointwise_refinement=pointwise)
    gates=dict(common_clocks=reached, disjoint_accepted_steps=not any(overlaps.values()),
               comparisons=all(v['absolute_pass'] and v['refinement_pass'] for v in comparisons.values()))
    return dict(common_times=[float(c) for c in common],differences=diffs,accepted_dt_overlaps=overlaps,
                metrics=comparisons,gates=gates)


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--output',required=True)
    out=Path(parser.parse_args().output); out.mkdir(parents=True,exist_ok=False)
    old=json.loads((ARCHIVE/'result.json').read_text())
    independent=json.loads((ARCHIVE/'independent_audit.json').read_text())
    case=old['cases']['high_dt010_remesh']
    if not independent['passed'] or independent['result_sha256'] != sha(ARCHIVE/'result.json') or not all(case['gates'].values()) or sha(TRAJECTORY)!=case['states_sha256']:
        raise ValueError('previous continuation qualification failed')
    with np.load(TRAJECTORY,allow_pickle=False) as z:
        x=z['states'][0].copy(); cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]; interface=z['interface_faces'].copy()
    targets=np.array([signed_volume_gradient(x,f)[0] for f in cells]); length=float(np.mean(targets)**(1/3))
    sources=[Path(__file__).resolve(),REPO/'docs/rim_same_start_refinement_protocol.md',
             REPO/'benchmarks/rim_graded_subdivision.py', REPO/'benchmarks/rim_strip_continuation.py',
             REPO/'embryo/vertex_mechanics_budgeted.py',REPO/'embryo/vertex_mechanics_fast.py',
             REPO/'embryo/vertex_doublet.py',REPO/'embryo/curved_contact_mesh_audit.py',
             REPO/'embryo/vertex_intersection.py',BROADPHASE_PATH,
             ARCHIVE/'result.json',ARCHIVE/'independent_audit.json',TRAJECTORY]
    pins={str(p):sha(p) for p in sources}
    report=dict(scope='one same-start fixed-bond doublet; no chemistry or division', pins_before=pins,
                length=length, initial_volumes=targets.tolist(), cases={}, prior_remesh_energy_jump=old['static_instantaneous_energy_jumps']['high_dt010'])
    paths=[]; arrays=[]
    for denominator in LEVELS:
        path=out/f'dt_1_{denominator}.npz'
        result=execute(x,cells,interface,targets,denominator,path)
        paths.append(result); report['cases'][str(denominator)]=result
        with np.load(path,allow_pickle=False) as z:
            if not np.array_equal(z['states'][0],x): raise ValueError('different initial state')
            arrays.append(z['states'].copy())
    report['comparison']=compare(paths,arrays,length)
    report['pins_after']={p:sha(p) for p in pins}; report['pins_unchanged']=report['pins_after']==pins
    report['passed']=bool(report['pins_unchanged'] and all(all(p['gates'].values()) for p in paths) and all(report['comparison']['gates'].values()))
    with (out/'result.json').open('x') as f: json.dump(report,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')
    print('refinement passed:',report['passed'],flush=True)


if __name__=='__main__': main()
