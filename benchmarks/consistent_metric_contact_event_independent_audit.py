"""Independent saved-data audit of prescribed contact/film event trajectories.

This reader does not import the producer. It integrates each event-separated
interval with DOP853 and reconstructs amount maps, signed edge fluxes, shell
orientation, surface areas and signed volumes directly from saved arrays.
"""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check(condition, label):
    if not bool(condition):
        raise AssertionError(label)


def volume(x, f):
    a, b, c = np.moveaxis(x[f], 1, 0)
    return np.sum(np.einsum('ij,ij->i', a, np.cross(b, c))) / 6


def areas(x, f):
    t = x[f]
    return np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1) / 2


def oriented_closed(f):
    edges = Counter()
    for a, b, c in f:
        for u, v in ((a, b), (b, c), (c, a)):
            edges[(int(u), int(v))] += 1
    return all(count == 1 and edges[(v, u)] == 1 for (u, v), count in edges.items())


def main(directory, report):
    directory, report = Path(directory), Path(report)
    result = json.loads((directory / 'result.json').read_text())
    errors = []
    maxima = Counter()
    count = 0

    def ck(ok, name):
        nonlocal count
        count += 1
        if not bool(ok):
            errors.append(name)

    ck(result['pins_before'] == result['pins_after'], 'producer pins changed')
    for p, expected in result['pins_before'].items():
        ck(Path(p).exists() and digest(p) == expected, f'current pinned input {p}')
    ck(result['passed'] and len(result['cases']) == 36, 'producer panel status and case count')
    source_result = json.loads(Path(next(p for p in result['pins_before'] if p.endswith('rim-consistent-metric-matched-clock-v1/result.json'))).read_text())
    source_audit = json.loads(Path(next(p for p in result['pins_before'] if p.endswith('panel-independent-reconciliation.json'))).read_text())
    source_report_path = next(p for p in result['pins_before'] if p.endswith('rim-consistent-metric-matched-clock-v1/result.json'))
    ck(source_result['passed'] and source_audit['independently_passed'] and source_audit['producer_sha256'] == digest(source_report_path), 'upstream qualified panel')

    geometry = {}
    for n in (16, 32, 64):
        label = str(n)
        path = directory / f'geometry_n{n}.npz'
        ck(digest(path) == result['meshes'][label]['geometry_sha'], f'{n} geometry hash')
        with np.load(path, allow_pickle=False) as z:
            x = z['vertices'].copy()
            f = [z[f'cell_faces_{i}'].copy() for i in range(2)]
            face = z['interface_faces'].copy()
            xx = [z[f'open_vertices_{i}'].copy() for i in range(2)]
            ff = [z[f'open_faces_{i}'].copy() for i in range(2)]
            ids = [z[f'ids_{i}'].copy() for i in range(2)]
            target = z['target_volumes'].copy()
        source_path = Path(next(p for p in result['pins_before'] if p.endswith(f'control_n{n}_dt16384.npz')))
        ck(digest(source_path) == source_result['cases'][f'control_n{n}_dt16384']['states_sha'], f'{n} upstream source array hash')
        with np.load(source_path, allow_pickle=False) as source:
            ck(np.array_equal(x, source['states'][0]) and all(np.array_equal(f[i], source[f'cell_faces_{i}']) for i in range(2)) and np.array_equal(face, source['interface_faces']), f'{n} exact source')
        ck(all(oriented_closed(t) for t in f + ff), f'{n} oriented closed shells')
        ck(all(np.all(areas(x, t) > 0) for t in f) and all(np.all(areas(xx[i], ff[i]) > 0) for i in range(2)), f'{n} positive areas')
        ck(np.all(x[face, 2] == 0), f'{n} planar patch')
        ck(np.all(x[ids[0], 2] >= 0) and np.all(x[ids[1], 2] <= 0), f'{n} source half-spaces')
        ck(all(np.array_equal(ids[i][ff[i]], f[i]) for i in range(2)), f'{n} split material face ownership')
        ck(set(ids[0]).intersection(ids[1]) == set(np.unique(face)), f'{n} shared material vertices limited to patch')
        ck(all(np.array_equal(xx[i][:, :2], x[ids[i], :2]) and np.allclose(xx[i][:, 2], x[ids[i], 2]+(.05 if i == 0 else -.05), atol=1e-15, rtol=0) for i in range(2)), f'{n} rigid translations')
        # Opposite separating half-spaces prove no inter-cell intersection and,
        # because both contain the flat patch, the exact closest gap is 0.1.
        sep = float(xx[0][:, 2].min() - xx[1][:, 2].max())
        ck(abs(sep - .1) <= 1e-12, f'{n} separating-plane gap')
        ck(set(map(tuple, np.sort(f[0], axis=1))) & set(map(tuple, np.sort(f[1], axis=1))) == set(map(tuple, np.sort(face, axis=1))), f'{n} exactly shared physical patch')
        def parity(face_row):
            a, b, c = [int(q) for q in face_row]
            return 1 if (a-b)*(b-c)*(a-c) < 0 else -1
        orientation = [{tuple(sorted(map(int, row))): parity(row) for row in mesh_faces} for mesh_faces in f]
        ck(all(orientation[0][tuple(sorted(map(int, row)))] == -orientation[1][tuple(sorted(map(int, row)))] for row in face), f'{n} opposite interface orientation')
        a = float(areas(x, face).sum())
        v = np.array([volume(x, t) for t in f])
        vo = np.array([volume(xx[i], ff[i]) for i in range(2)])
        ck(np.all(v > 0) and np.max(abs(v-vo)/v) <= 1e-12 and np.max(abs(v-target)/target) <= 1e-10, f'{n} volume invariants')
        ck(all(abs(areas(x, f[i]).sum()-areas(xx[i], ff[i]).sum())/areas(x, f[i]).sum() <= 1e-12 for i in range(2)), f'{n} rigid area invariance')
        # Free surface excludes the two copies of the shared physical patch.
        free = sum(areas(x, t).sum() for t in f) - 2*a
        bonded, opened = free+1.2*a, free+2*a
        row = result['meshes'][label]
        ck(abs(opened-bonded-.8*a) <= 1e-11 and abs(row['opening_work']-(opened-bonded)) <= 1e-11 and abs(row['closing_work']-(bonded-opened)) <= 1e-11, f'{n} signed work')
        ck(abs(row['area']-a) <= 1e-12 and 0 < .1*a < 2, f'{n} area and film capacity')
        geometry[n] = (a, v)

    edges = [(0, 1), (0, 3), (1, 3), (3, 2)]
    incidence = np.zeros((4, 4))
    for k, (i, j) in enumerate(edges):
        incidence[i, k], incidence[j, k] = -1., 1.
    endpoints = {}
    for n in (16, 32, 64):
        a, vcell = geometry[n]
        for branch in ('event', 'impermeable', 'fixed', 'uniform'):
            for den in (16, 32, 64):
                key = f'{branch}_n{n}_dt{den}'
                path = directory / f'{key}.npz'
                ck(digest(path) == result['cases'][key]['states_sha'], f'{key} output hash')
                with np.load(path, allow_pickle=False) as z:
                    t, m, cap, flux, maps = [z[k].copy() for k in ('times', 'amounts', 'volumes', 'fluxes', 'map_changes')]
                    phases = z['phases'].copy()
                expected = sorted(set([Fraction(k, den) for k in range(den+1)] + ([] if branch == 'fixed' else [Fraction(43, 100), Fraction(57, 100)])))
                expected = [float(q) for q in expected for _ in range(2 if branch != 'fixed' and q in (Fraction(43,100), Fraction(57,100)) else 1)]
                ck(np.array_equal(t, np.array(expected)), f'{key} requested clock and event split')
                ck(np.isfinite(m).all() and np.isfinite(cap).all() and np.isfinite(flux).all() and np.isfinite(maps).all() and np.min(m) >= -1e-13 and np.min(cap) >= 0, f'{key} nonnegative finite amounts and volume')
                cv = np.array([*vcell, 2., 0.]); initial = np.array([.4,.4,.4]) if branch == 'uniform' else np.array([1.,.2,.3])
                y = np.r_[initial*cv[:3], 0., np.zeros(4)]
                cmaps = np.zeros(4)
                ck(np.max(abs(m[0]-y[:4])) <= 1e-13 and np.array_equal(cap[0], cv), f'{key} starting state')
                maxerr = 0.; concerr = 0.; event_index = 0
                for j in range(1, len(t)):
                    dt = t[j]-t[j-1]
                    if dt == 0:
                        old = y[:4].copy()
                        if abs(t[j]-.43) < 1e-15:
                            ck(phases[j-1] == 0 and phases[j] == 2, f'{key} opening phase labels')
                            transfer = y[2]*(.1*a)/cv[2]
                            y[2] -= transfer; y[3] += transfer
                            cv[2] -= .1*a; cv[3] += .1*a
                        elif abs(t[j]-.57) < 1e-15:
                            ck(phases[j-1] == 1 and phases[j] == 3, f'{key} closing phase labels')
                            y[2] += y[3]; y[3] = 0
                            cv[2] += cv[3]; cv[3] = 0
                        else:
                            ck(False, f'{key} unexpected duplicate time')
                        cmaps += y[:4]-old
                        event = result['cases'][key]['events'][event_index]
                        ck(event['time'] == t[j] and np.max(abs(np.array(event['before'])-m[j-1])) <= 1e-12 and np.max(abs(np.array(event['after'])-m[j])) <= 1e-12 and np.max(abs(np.array(event['volume_before'])-cap[j-1])) <= 1e-12 and np.max(abs(np.array(event['volume_after'])-cap[j])) <= 1e-12, f'{key} saved event record {event_index}')
                        event_index += 1
                    else:
                        midpoint = (t[j]+t[j-1])/2
                        gap = branch != 'fixed' and .43 < midpoint < .57
                        ck(not (t[j-1] < .43 < t[j] or t[j-1] < .57 < t[j]) or branch == 'fixed', f'{key} event crossing {j}')
                        g = np.array([0., .15*a, .15*a, .1*a]) if gap else np.array([.2*a, 0., 0., 0.])
                        if gap and branch == 'impermeable': g[:] = 0
                        def rhs(_, value):
                            rate = np.zeros(4)
                            for k, (u, w) in enumerate(edges):
                                if g[k]: rate[k] = g[k]*(value[u]/cv[u]-value[w]/cv[w])
                            return np.r_[incidence @ rate, rate]
                        sol = solve_ivp(rhs, (0.,dt), y, method='DOP853', rtol=3e-14, atol=1e-14)
                        ck(sol.success, f'{key} reference solve {j}')
                        y = sol.y[:,-1]
                        if gap:
                            ck(flux[j,0] == flux[j-1,0], f'{key} direct transfer during gap {j}')
                            if branch == 'impermeable': ck(np.array_equal(flux[j,1:],flux[j-1,1:]), f'{key} impermeable medium transfer {j}')
                    maxerr = max(maxerr, float(np.max(abs(m[j]-y[:4]))), float(np.max(abs(flux[j]-y[4:]))))
                    active = cv > 0
                    concerr = max(concerr, float(np.max(abs((m[j,active]-y[:4][active])/cv[active]))))
                    ck(np.max(abs(cap[j]-cv)) <= 1e-12 and np.max(abs(maps[j]-cmaps)) <= 1e-12, f'{key} map and capacities {j}')
                totals = np.sum(m,axis=1)
                drift = float(np.max(abs(totals-totals[0]))/totals[0])
                balance = float(np.max(abs(m-m[0]-flux@incidence.T-maps)))
                maxima['total_relative_drift'] = max(maxima['total_relative_drift'], drift)
                maxima['reference_amount_flux_error'] = max(maxima['reference_amount_flux_error'], maxerr)
                maxima['reference_concentration_error'] = max(maxima['reference_concentration_error'], concerr)
                maxima['bookkeeping_amount_error'] = max(maxima['bookkeeping_amount_error'], balance)
                ck(drift <= 1e-12 and balance <= 1e-12 and concerr <= 1e-10 and maxerr <= 1e-10, f'{key} conservation and independent reference')
                ck(event_index == (0 if branch == 'fixed' else 2) and len(result['cases'][key]['events']) == event_index, f'{key} event record count')
                ck(np.max(abs(np.asarray(result['cases'][key]['final_concentrations'])-m[-1,:3]/cap[-1,:3])) <= 1e-12 and all(result['cases'][key]['gates'].values()), f'{key} reported summary and gates')
                if branch == 'uniform':
                    cc = np.divide(m,cap,out=np.zeros_like(m),where=cap>0)
                    ck(np.max(abs(cc[cap>0]-.4)) <= 1e-12, f'{key} uniform control')
                endpoints[key] = (m[-1,:3]/cap[-1,:3]).tolist()
    report.parent.mkdir(parents=True, exist_ok=True)
    audit = {'independently_passed': not errors, 'check_count': count, 'errors': errors, 'maxima': dict(maxima), 'endpoints': endpoints, 'producer_result_sha256': digest(directory/'result.json'), 'audit_code_sha256': digest(__file__), 'scope': 'prescribed geometry and lumped film; no force-driven contact transition'}
    report.write_text(json.dumps(audit,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k: audit[k] for k in ('independently_passed','check_count','errors','maxima')}, indent=2))
    if errors: raise SystemExit(1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory'); parser.add_argument('report')
    args = parser.parse_args()
    main(args.directory, args.report)
