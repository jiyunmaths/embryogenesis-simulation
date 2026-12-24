"""Tight independent donor/receiver integrations for flagged switch brackets."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_ligand_switchback as run
from embryo.reporting import write_json

parent = run.parent
paired = run.paired
KW = dict(rtol=2e-13, atol=2e-15, max_step=2.)
PINS = run.PINS.with_name('refinement_pins.json')


def reconstruct(method, row, pair, times):
    name = f"s{row['spread']}-h{row['history']}"
    p = parent.OUT/name
    rec = json.loads((p/'done.json').read_text())
    _, gains, _, _ = parent.load_spread(row['spread'])
    sources = {}
    maxima = dict(archive=0., bounds=0., budget=0.)
    for branch in paired.SOURCES:
        i = pair[branch]['tissue']
        tissue = rec['tissues'][i]
        clock, saved = paired.read_tissue(p, i, tissue)
        ids = parent.operations(np.array(tissue['ids']), rec['targets'])['G']
        pool = parent.prev.ArrayPool([parent.model.make_cell(gains[j]) for j in ids], gains[ids],
                                     parent.model.params(), parent.model.ligand())
        start = saved['G'][0]
        sol = solve_ivp(pool.rhs, (0., times[-1]), start, method=method, jac=pool.jac,
                        dense_output=True, **KW)
        run.check(sol.success,sol.message)
        src = run.Source(sol.sol, list(ids).index(row['focal']))
        states = sol.sol(clock).T
        residual = pool.n*(states[:,-3]-start[-3])-states[:,-2]+states[:,-1]
        maxima['archive'] = max(maxima['archive'],paired.max_error(states[:,:-2],saved['G'][:,:-2],pool.units))
        maxima['bounds'] = max(maxima['bounds'],paired.physical_excursion(states[:,:-2],np.maximum(pool.units,start[:-2])))
        maxima['budget'] = max(maxima['budget'],float(abs(residual).max()/max(1.,pool.n*start[-3])))
        sources[branch] = src
    run.check(maxima['archive']<=1e-6 and max(maxima['bounds'],maxima['budget'])<=1e-9,
              'tighter source verification')
    return sources,maxima


def driven(method,cell,signal,start,left,right):
    sol=solve_ivp(lambda t,y:cell.rhs(y,signal(t)),(left,right),start,method=method,
                  jac=lambda t,y:cell.jacobian(y,signal(t)),dense_output=True,**KW)
    run.check(sol.success, sol.message)
    return sol.sol


def redo(folder, row, pair, switches):
    cases = {c['switch']:c for c in row['cases']}
    cell = parent.model.make_cell(row['gain'])
    stop = max(cases[t]['stop'] for t in switches)
    times = np.arange(0.,stop+1,5.)
    run.check(max(t for t in switches if t is not None)<stop, 'finite switch times')
    saved = {}
    report = {}
    run.check(paired.digest(run.OUT/row['trace'])==row['sha256'],'input paths')
    for method,other in (('BDF','Radau'),('Radau','BDF')):
        sources,err = reconstruct(method,row,pair,times)
        report[method+'_source']=err
        high,low = sources['remove_all'],sources['native']
        prefix = (driven(other,cell,high.ligand,high.tag(0.),0.,stop)
                  if method=='BDF' else high.tag)
        with np.load(run.OUT/row['trace']) as orig:
            for num,t in enumerate(switches):
                c = cases[t]
                clock = orig[f"t{c['archive_index']}"]
                if t is None:
                    post = None
                    signal = high
                else:
                    post = driven(other,cell,low.ligand,prefix(t),t,clock[-1])
                    signal = low
                states = run.sample_path(prefix,post,np.inf if t is None else t,clock)
                label = str(paired.classify(states[-1]))
                key = f'case{num}'
                item = report.setdefault(key,dict(switch=t))
                bound = paired.physical_excursion(states,np.maximum(high.tag(0.),cell.upper_bounds))
                item[method+'_donor'] = dict(label=label, settled=bool(run.settled(cell,signal,clock,states)),
                                             bounds=bound, previous_error=paired.max_error(
                                                 orig[f"x{c['archive_index']}"],states,cell.upper_bounds))
                saved[key+'_time'] = clock
                saved[key+'_'+method] = states
    for i,t in enumerate(switches):
        key=f'case{i}'
        v=report[key]
        v['refined_path_error']=paired.max_error(saved[key+'_BDF'],saved[key+'_Radau'],cell.upper_bounds)
        v['qualified']=bool(v['refined_path_error']<=1e-6 and all(v[k]['settled'] and v[k]['bounds']<=1e-9
                              and v[k]['label']==cases[t]['endpoint'] for k in ('BDF_donor','Radau_donor')))
    path=folder/row['trace']
    np.savez_compressed(path,**saved)
    return dict(history=row['history'],spread=row['spread'],cell_id=row['cell_id'],checks=report,
                qualified=all(report[f'case{i}']['qualified'] for i in range(len(switches))),
                trace=path.name,sha256=paired.digest(path))


def main():
    for k,v in json.loads(PINS.read_text())['files'].items():
        run.check(paired.digest(paired.ROOT/k)==v,'refinement input '+k)
    rows=json.loads((run.REVIEW/'cells.json').read_text())
    pairs={(p['native']['spread'],p['native']['focal']):p for p in paired.cohort()}
    folder=run.OUT.with_name(run.OUT.name+'-refinement')
    folder.mkdir(exist_ok=False)
    audited=[]
    for r in rows:
        if r['qualified']:
            continue
        run.check(all(c['settled'] and c['bound']<=1e-9 for c in r['cases']),'primary physical checks')
        flagged={v['switch'] for v in r['references'] if not v['agrees'] or v['error']>1e-6 or v['bound']>1e-9}
        run.check(flagged,'no flagged reference')
        both_sides=set(flagged)
        for ends in r['brackets']:
            if flagged.intersection(ends):
                both_sides.update(ends)
        audit=redo(folder,r,pairs[r['spread'],r['focal']],sorted(both_sides,key=lambda k:np.inf if k is None else k))
        audited.append(audit)
    result=dict(original_qualified_cells=sum(r['qualified'] for r in rows),refined_cells=audited,
                cells=len(rows),final_qualified=bool(all(a['qualified'] for a in audited) and
                                                  len(audited)+sum(r['qualified'] for r in rows)==len(rows)),
                registration_sha256=paired.digest(PINS))
    write_json(folder/'refinement.json',result)
    write_json(run.REVIEW/'refinement.json',result)
    run.check(result['final_qualified'],'unresolved refined comparisons')


if __name__=='__main__':
    main()
