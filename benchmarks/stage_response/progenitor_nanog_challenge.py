"""Challenge the earliest successful GATA6 exposure with a transient ERK block."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_ligand_switchback as sw
from embryo.reporting import write_json

paired, parent, check = sw.paired, sw.parent, sw.check
ROOT = paired.ROOT
NAME = '2026-11-23-progenitor-nanog-challenge'
OUT = sw.OUT.with_name('progenitor-nanog-challenge-v1')
REVIEW = ROOT/'archive/study-reviews'/NAME
PINS = ROOT/'archive/study-launches'/NAME/'registration_pins.json'
DURATIONS = (0., .01, .05, .25, .5, 1., 2., 5., 20.)
PRIMARY = 1.


def keyed(rows):
    result = {(r['history'], r['spread'], r['cell_id']): r for r in rows}
    check(len(result) == len(rows), 'duplicate tag')
    return result


def read_start(row, counted, repair):
    cases = {c['switch']: c for c in row['cases']}
    delay = min(t for t, c in cases.items() if t is not None and c['endpoint'] == 'G')
    check(delay == counted['earliest_success'] and row['brackets'][0][1] == delay and
          delay < row['first_marker'], 'earliest successful tested exposure')
    original = sw.OUT/row['trace']
    check(paired.digest(original) == row['sha256'], 'original switchback hash')
    j = cases[delay]['archive_index']
    with np.load(original) as z:
        t, x = z[f't{j}'], z[f'x{j}']
    if repair is not None:
        path = sw.OUT.with_name(sw.OUT.name+'-refinement')/repair['trace']
        check(repair['qualified'] and paired.digest(path) == repair['sha256'], 'qualified refined trace')
        case, = [k for k, c in repair['checks'].items() if k.startswith('case') and c['switch'] == delay]
        with np.load(path) as z:
            check(np.array_equal(t, z[case+'_time']), 'refined clock')
            x = z[case+'_BDF']  # Radau receiver, driven by the refined BDF donor
        provenance = 'refined'
    else:
        check(row['qualified'], 'parent qualification')
        provenance = 'original'
    onset, = np.flatnonzero(t == delay)
    check(str(paired.classify(x[-1])) == 'G', 'archived sham endpoint')
    return delay, t[onset:], x[onset:], provenance


def solve_segment(cell, signal, left, right, start, method):
    sol = solve_ivp(lambda t, y: cell.rhs(y, signal(t)), (left, right), start, method=method,
                    jac=lambda t, y: cell.jacobian(y, signal(t)), dense_output=True,
                    rtol=3e-13, atol=3e-15, max_step=8.)
    check(sol.success, sol.message)
    return sol.sol


def time_grid(start, release, end):
    # Sample even the shortest pulses at onset, midpoint and release.
    pulse = np.linspace(start, release, max(3, int(np.ceil((release-start)/.2))+1))
    regular = np.arange(np.ceil(start/5.)*5., end+1., 5.)
    return np.unique(np.r_[pulse, regular, start, release, end])


def switched_state(blocked, restored, clock, release):
    before = clock <= release
    x = np.empty((len(clock), 4))
    x[before] = blocked(clock[before]).T
    if (~before).any():
        x[~before] = restored(clock[~before]).T
    return x


def solve_tag(row, counted, repair, src, source_check, dst):
    T, old_clock, sham, provenance = read_start(row, counted, repair)
    start = sham[0]
    check(row['gain'] > 0 and str(paired.classify(start)) != 'G', 'start below GATA6-high marker')
    native, inhibited = (parent.model.make_cell(g) for g in (row['gain'], 0.))
    unit = native.upper_bounds
    check(native.parameters['kdg'] == 1., 'primary duration rationale')
    methods = ('BDF', 'Radau')
    blocked = {m: solve_segment(inhibited, src.ligand, T, T+max(DURATIONS), start, m) for m in methods}
    cases, arrays = [], dict(start=start, tag=row['focal'], gain=row['gain'], T=T,
                             durations=np.array(DURATIONS))
    for i,d in enumerate(DURATIONS):
        release = T+d
        # Two independent solvers carry their own four-variable state into washout.
        initial = {m: blocked[m](release) if d else start.copy() for m in methods}
        post = {m: solve_segment(native, src.ligand, release, sw.EXTENDED, initial[m], m) for m in methods}
        for end in (sw.END, sw.EXTENDED):
            clock = time_grid(T, release, end)
            a, b = (switched_state(blocked[m], post[m], clock, release) for m in methods)
            stable = all(sw.settled(native, src, clock, v) for v in (a, b))
            if stable:
                break
        release_idx, = np.flatnonzero(clock == release)
        check(all(np.allclose(v[0], start, rtol=0, atol=1e-12) for v in (a,b)), 'cell state at challenge')
        for x, m in zip((a,b), methods):
            check(np.allclose(x[release_idx], post[m](release), rtol=0, atol=1e-12), 'washout continuity')
        endpoints = [(str(paired.classify(v[release_idx])), str(paired.classify(v[-1]))) for v in (a,b)]
        bound = max(paired.physical_excursion(v, np.maximum(unit, start)) for v in (a,b))
        err = paired.max_error(a,b,unit)
        archive_error = None
        if d == 0.:
            archive_error = max(paired.max_error(post[m](old_clock).T, sham, unit) for m in methods)
        qualifies = (stable and endpoints[0]==endpoints[1] and bound<=1e-9 and err<=1e-6 and
                     (d!=0. or (archive_error<=1e-6 and endpoints[0][1]=='G')))
        arrays[f't{i}'], arrays[f'x{i}'], arrays[f'ligand{i}'] = clock, a, src.ligand(clock)
        cases.append(dict(duration=d, release=release, pulse_end=endpoints[0][0], settled=endpoints[0][1],
                          stop=end, stable=bool(stable), agree=endpoints[0]==endpoints[1],
                          path_error=err, bound=bound, sham_archive_error=archive_error, qualified=bool(qualifies)))
    name = row['trace']
    np.savez_compressed(dst/name, **arrays)
    record = dict(history=row['history'], spread=row['spread'], cell_id=row['cell_id'], focal=row['focal'],
                  gain=row['gain'], start_provenance=provenance, T=T, initial_label=str(paired.classify(start)),
                  source_errors=source_check, cases=cases, qualified=all(c['qualified'] for c in cases),
                  trace=name, sha256=paired.digest(dst/name))
    write_json((dst/name).with_suffix('.json'),record)
    return record


def solve_preparation(task):
    dst, batch = task
    row, _, _, pair, earlier = batch[0]
    s, h = row['spread'], row['history']
    x, gains, levels, labels = parent.load_spread(s)
    folder = parent.OUT/f's{s}-h{h}'
    manifest = json.loads((folder/'done.json').read_text())
    host = np.arange(h*16, h*16+16)
    check(np.array_equal(host[labels[host]=='G'][:2], manifest['targets']['G']), 'same depletion targets')
    for key in ('sham_stable','N','G'):
        check(earlier['calls']['remove_all'][key], 'paired parent qualification')
    with np.load(paired.OUT/earlier['trace']) as z:
        times, expected_F = z['times'], z['native_G_ligand']
    src, errors = sw.source(pair['native'], row, host, x, gains, levels[h], folder, manifest, times, expected_F)
    records = []
    for current, counted, repair, other, old in batch:
        tag = current['focal']
        check(current['spread']==s and current['history']==h and current['cell_id']==tag%16 and tag in host and
              gains[tag]==current['gain']==old['gain'] and labels[tag]=='C' and old['qualified'] and
              old['calls']['remove_all']['both'] and old['calls']['native']['triple'][1]=='C', 'tag match')
        check(other['native']['tissue']==pair['native']['tissue'] and other['native']['focal']==tag,
              'identical original ligand source within preparation')
        check(paired.digest(paired.OUT/old['trace'])==old['sha256'], 'parent replay hash')
        with np.load(paired.OUT/old['trace']) as z:
            check(np.allclose(z['native_G_ligand'], expected_F,rtol=0,atol=1e-10), 'common source')
        records.append(solve_tag(current,counted,repair,src,errors,dst))
    return records


def main(dst, workers):
    for pin in (PINS, sw.PINS, sw.PINS.with_name('refinement_pins.json'), paired.PINS, parent.PINS):
        for k, v in json.loads(pin.read_text())['files'].items():
            check(paired.digest(ROOT/k)==v, 'changed registration input '+k)
    refinement = json.loads((sw.REVIEW/'refinement.json').read_text())
    check(refinement['final_qualified'], 'qualified parent')
    repairs = keyed(refinement['refined_cells'])
    rows = keyed(json.loads((sw.REVIEW/'cells.json').read_text()))
    counts = keyed(json.loads((sw.REVIEW/'recount.json').read_text())['cases'])
    earlier = keyed(json.loads((paired.REVIEW/'cells.json').read_text()))
    pairs = {(p['native']['history'], p['native']['spread'], p['native']['cell_id']):p for p in paired.cohort()}
    check(len(rows)==23 and rows.keys()==counts.keys()==pairs.keys()==earlier.keys(), 'cohort')
    batches = {}
    for k, r in rows.items():
        batches.setdefault(k[:2], []).append((r,counts[k],repairs.get(k),pairs[k],earlier[k]))
    dst.mkdir(parents=True,exist_ok=False)
    records=[]
    with ProcessPoolExecutor(workers) as pool:
        for f in as_completed([pool.submit(solve_preparation,(dst,v)) for v in batches.values()]):
            records.extend(f.result())
            write_json(dst/'progress.json',dict(cells=len(records)))
    records.sort(key=lambda r:(r['history'],r['spread'],r['cell_id']))
    summary = dict(primary_duration=PRIMARY, cells=len(records), histories=len({r['history'] for r in records}),
                   preparations=len(batches), qualified=all(r['qualified'] for r in records),
                   comparisons=len(records)*len(DURATIONS), registration_sha256=paired.digest(PINS),
                   max_path_error=max(c['path_error'] for r in records for c in r['cases']),
                   max_sham_archive_error=max(r['cases'][0]['sham_archive_error'] for r in records),
                   by_duration=[dict(duration=d,release=dict(Counter(r['cases'][i]['pulse_end'] for r in records)),
                                     settled=dict(Counter(r['cases'][i]['settled'] for r in records)))
                                for i,d in enumerate(DURATIONS)])
    write_json(dst/'result.json',summary)
    REVIEW.mkdir(parents=True,exist_ok=True)
    write_json(REVIEW/'cells.json',records)
    write_json(REVIEW/'result.json',summary)
    check(summary['qualified'],'unqualified comparisons, see per-cell checks')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=8)
    args=parser.parse_args()
    main(args.output,args.workers)
