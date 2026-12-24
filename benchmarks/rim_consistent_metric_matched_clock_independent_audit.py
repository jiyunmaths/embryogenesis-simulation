"""Audit one saved consistent-metric trajectory independently, frame by frame."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from benchmarks.rim_consistent_metric_independent_audit import independent_fields, sha
from benchmarks.rim_graded_subdivision import audit, quality


def area(x, faces):
    p = x[faces]
    return float(np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1).sum()/2)


def main():
    p = argparse.ArgumentParser(); p.add_argument('--root', required=True, type=Path)
    p.add_argument('--case', required=True); p.add_argument('--output', required=True, type=Path)
    p.add_argument('--report-snapshot',type=Path)
    a = p.parse_args(); reportfile = a.report_snapshot or a.root/'result.json'
    if not reportfile.exists(): reportfile = a.root/'progress.json'
    raw = reportfile.read_bytes(); src = json.loads(raw); case = src['cases'][a.case]
    path = a.root/(a.case+'.npz')
    with np.load(path, allow_pickle=False) as z: d = {k:z[k] for k in z.files}
    states = d['states']; cells = [d['cell_faces_0'], d['cell_faces_1']]
    iface = d['interface_faces']; target = d['target_volumes']; denominator = int(a.case.split('_dt')[1])
    name = a.case.rsplit('_dt', 1)[0]; old = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')/(name+'_dt1024.npz')
    with np.load(old, allow_pickle=False) as z:
        start_matches = np.array_equal(states[0], z['states'][0]) and all(np.array_equal(d[k], z[k]) for k in
            ('cell_faces_0','cell_faces_1','interface_faces','target_volumes'))
    journal = json.loads((a.root/(a.case+'.journal.json')).read_text())
    checkpoint = journal['checkpoint']; journal_valid = (journal['metadata']['pins'] == src['pins_before'] and
        sha(a.root/checkpoint['file']) == checkpoint['sha256'] and
        (journal['status'] == 'completed') == all(case['gates'].values()))
    pins_valid = all(sha(p) == h for p, h in src['pins_before'].items())
    valid = bool(sha(path) == case['states_sha'] and start_matches and journal_valid and pins_valid
                 and len(states) == len(case['records'])+1)
    clock = Fraction(0); max_field = 0.; max_volume = 0.; min_quality = 1.; min_disk = 1.
    max_budget_excess = 0.; max_record_error = 0.; max_tangency = 0.; max_energy_identity = 0.
    max_increase = 0.; actual_dts = set(); previous = None; first = None
    for i, x in enumerate(states):
        f = independent_fields(x, cells, iface); mesh = audit(x, cells, iface)
        for key in ('gradient','volume_gradients','velocity','constrained_force','multipliers'):
            max_field = max(max_field, float(np.max(np.abs(d[key][i]-f[key]), initial=0)))
        max_field = max(max_field, float(np.max(np.abs(d['metric_velocity'][i]-f['matrix']@f['velocity']), initial=0)))
        max_volume = max(max_volume, float(np.max(np.abs((f['volumes']-target)/target))))
        min_quality = min(min_quality, *(float(np.min(quality(x, c))) for c in cells))
        min_disk = min(min_disk, float(np.min(quality(x, iface))))
        max_tangency = max(max_tangency, float(np.max(np.abs(np.einsum('kij,ij->k', f['volume_gradients'], f['velocity'])))))
        max_energy_identity = max(max_energy_identity, abs(float(np.sum(f['gradient']*f['velocity']))+f['dissipation']))
        valid &= bool(mesh['passed'] and np.isfinite(x).all())
        if first is None: first = f
        if i:
            r = case['records'][i-1]; dt = float(r['accepted_dt']); actual_dts.add(dt)
            clock += Fraction.from_float(dt)
            valid &= bool(0 < dt <= 1/denominator and
                Fraction(int(d['clock_numerators'][i]),int(d['clock_denominators'][i])) == clock and
                Fraction.from_float(float(d['times'][i])) == clock)
            loss = previous['energy']-f['energy']; predicted = dt*previous['dissipation']
            tolerance = .01*max(abs(loss),abs(predicted))+128*np.finfo(float).eps*max(1.,abs(previous['energy']))
            max_budget_excess = max(max_budget_excess, abs(loss-predicted)-tolerance)
            max_increase = max(max_increase, -loss)
            max_record_error = max(max_record_error, abs(previous['energy']-r['energy_before']),
                abs(f['energy']-r['energy_after']), abs(previous['dissipation']-r['dissipation_rate']))
        previous = f
    loss = (first['energy']-previous['energy'])/first['energy']
    change = (area(states[-1],iface)-area(states[0],iface))/area(states[0],iface)
    complete = clock == Fraction(1,128) and case['issue'] is None
    valid &= bool(max_field <= 1e-9 and max_volume <= 1e-10 and min_quality >= .15 and min_disk >= .5 and
                  max_budget_excess <= 1e-11 and max_record_error <= 1e-9 and max_increase <= 1e-11 and
                  max_tangency <= 1e-10 and max_energy_identity <= 1e-10 and
                  abs(loss-case['energy_loss_fraction']) <= 1e-12 and abs(change-case['area_change_fraction']) <= 1e-12)
    result = dict(case=a.case, report_sha256=hashlib.sha256(raw).hexdigest(), auditor_sha256=sha(__file__),
        independent_fields_sha256=sha(Path(__file__).with_name('rim_consistent_metric_independent_audit.py')),
        case_sha256=sha(path), reconstructed=bool(valid), completed=bool(complete), start_matches=bool(start_matches),
        journal_valid=bool(journal_valid), pins_valid=bool(pins_valid), recorded_gates=case['gates'],
        accepted_steps=len(case['records']), elapsed_clock=str(clock), accepted_dt_values=sorted(actual_dts),
        max_field_error=max_field, max_volume_error=max_volume, min_quality=min_quality, min_interface_quality=min_disk,
        max_budget_excess=max_budget_excess, max_record_error=max_record_error, max_tangency=max_tangency,
        max_energy_identity=max_energy_identity, max_energy_increase=max_increase, energy_loss_fraction=loss,
        area_change_fraction=change, intersection_scope='saved frames only')
    with a.output.open('x') as f: json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({k:result[k] for k in ('case','reconstructed','completed','accepted_steps','elapsed_clock','accepted_dt_values')}),flush=True)
    raise SystemExit(0 if valid else 1)


if __name__ == '__main__': main()
