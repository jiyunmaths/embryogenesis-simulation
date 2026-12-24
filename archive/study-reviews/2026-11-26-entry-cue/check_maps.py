"""Audit both readouts against previously saved and newly available implicit-solver states."""
from collections import Counter
import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from benchmarks.stage_response import entry_cue as E, entry_cue_maps as M

ROOT = E.STUDIES.parent / 'benchmarks'
NATIVE = ROOT / 'entry-cue-two-anchor-check-v1'
PRIMARY = ROOT / 'entry-cue-v1'
spec = spec_from_file_location('independent_entry_scorer', REPO / 'archive/study-launches/2026-11-26-entry-cue/design/score_entry_cue.py')
S = module_from_spec(spec)
spec.loader.exec_module(S)
XM, GS = S.levels()


def compare(test, ref):
    # Align by ID independently for each file, including the historical arrays.
    if set(test['ids']) != set(ref['ids']) or test['time'] != ref['time']:
        raise ValueError('Mismatched scoring anchors')
    order = [test['ids'].index(i) for i in ref['ids']]
    y = np.asarray(test['concentrations'])[:, order]
    z = np.asarray(ref['concentrations'])
    same = all(np.array_equal(S.classify(y, XM, GS, lo, hi), S.classify(z, XM, GS, lo, hi))
               for lo, hi in E.THRESHOLDS)
    return dict(max_log=E.R.logerr(y, z), all_threshold_labels_agree=same)


def main():
    results, available = [], []
    old = E.STUDIES/'fresh-regulatory-tiny-input'
    reuse = {r['job']['key']: Path(r['folder']) for r in E.R.read(old/'protocol.json')['reused']}
    labels = {1: 'N', 0: 'I', -1: 'G'}
    independently_scored = {}
    for h in E.HISTORIES:
        for c in E.CLOCKS:
            source = E.source(h, c)
            data = E.R.read(NATIVE/f'native-{h}-{c}.json')
            with np.load(source/'native-geometry.npz') as z:
                v = z['volumes_31'][[0,-1]]
            arch = []
            for method in ('BDF', 'Radau'):
                if h == 1201:
                    arch += [(reuse[f'{c}_zero_{method}_reference'], 0, method),
                             (old/f'{c}_tiny_{method}_reference', 1, method)]
                else:
                    arch.append((source.parent/'references'/f'h{h}_control_{c}_{method}_reference', 0, method))
            for folder, arm_index, method in arch:
                with np.load(folder/'native.npz') as z:
                    ids = z['ids_31'].tolist()
                    times = z['times_31'][[0,-1]]
                    amounts = z['amount_states_31'][[0,-1], :-3]
                scores = {}
                for k, a in enumerate(M.ANCHORS):
                    y = (amounts[k]/E.R.REF.scales(v[k], E.chemistry()['eta'])).reshape(3, 32)
                    scores[a] = compare(data[a][arm_index], dict(ids=ids, time=times[k], concentrations=y))
                results.append(dict(history=h, clock=c, method=method, arm=data['arms'][arm_index], input=str(folder), **scores))
            for idx, (eps, side) in enumerate(data['arms']):
                for a in M.ANCHORS:
                    row = data[a][idx]
                    addresses = dict(zip(data['ids'], data['addresses'], strict=True))
                    for lo, hi in E.THRESHOLDS:
                        p = S.classify(row['concentrations'], XM, GS, lo, hi)
                        independently_scored[h,c,eps,side,a,f'{lo:g}/{hi:g}'] = {
                            addresses[i]: labels[int(x)] for i, x in zip(row['ids'], p, strict=True)}
                for method in ('BDF','Radau'):
                    j = dict(history=h,clock=c,eps=eps,side=side,method=method)
                    folder = PRIMARY/'jobs'/E.key(j)
                    if not (folder/'result.json').exists():
                        continue
                    r = E.R.read(folder/'result.json')
                    if r['samples_sha256'] != M.digest(folder/'samples.json'):
                        raise ValueError('Samples digest differs')
                    a = compare(data['last_cleavage'][idx], r['last_cleavage'])
                    b = compare(data['t24'][idx], E.R.read(folder/'samples.json')[-1])
                    available.append(dict(job=j, last_cleavage=a, t24=b))
    clock_disagreements = []
    with (NATIVE/'native-descendants.csv').open() as stream:
        for row in csv.DictReader(stream):
            h, c, eps = int(row['history']), row['clock'], float(row['eps'])
            a, th, addr = row['anchor'], row['threshold'], row['address']
            for name, e, side in (('plus',eps,1),('minus',eps,-1),('zero',0.,1)):
                value = independently_scored[h,c,e,side,a,th][addr]
                if row[name] != value:
                    raise ValueError('Independent marker scoring or address mismatch')
                if c == 'refined' and independently_scored[h,'fine',e,side,a,th][addr] != value:
                    clock_disagreements.append(dict(history=h,eps=e,side=side,anchor=a,threshold=th,address=addr))
    outliers = []
    for group in (results, available):
        for r in group:
            for a in M.ANCHORS:
                if not r[a]['all_threshold_labels_agree'] or r[a]['max_log'] >= E.LIMITS['solver_log']:
                    outliers.append(dict(source=r.get('input', r.get('job')), anchor=a, **r[a]))
    E.write_json(Path(__file__).with_name('cross-check.json'),dict(
        previously_saved=results, current_reference=available,
        independently_classified_arms=len(independently_scored)//(len(M.ANCHORS)*len(E.THRESHOLDS)),
        clock_disagreements=clock_disagreements, native_reference_discrepancies=outliers))
    print('Historical reference comparisons:', len(results), '; current:', len(available))
    for coll in (results, available):
        if coll:
            print('Largest log difference at either anchor:', max(r[a]['max_log'] for r in coll for a in M.ANCHORS))

if __name__ == '__main__':
    main()
