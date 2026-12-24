"""Test whether intermediate first-cleavage cues leave intact lineages mixed."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import fresh_lineage_isolation as isolation


formation, E, source = isolation.formation, isolation.E, isolation.source
OUT = isolation.OUT.with_name('fresh-intact-intermediate-cue-v1')
PROTOCOL = E.REPO/'docs/fresh_intact_intermediate_cue_protocol.md'
DOSES = (2.e-5, 3.e-5, 4.e-5, formation.STRONG)
ARMS = (*source.ARMS, *(f'{dose:g}_favor{bit}' for dose, bit in product(DOSES, (0, 1))))


class Scoring:
    def __init__(self, wave_start):
        limits = isolation.LineageReadouts()
        self.lo, self.hi, self.gstar = limits.lo, limits.hi, limits.gstar
        self.wave_start = wave_start
        self.first = np.full((2, len(ARMS)), np.nan)
        self.sustained_from = self.first.copy()
        self.first_both = np.full(len(ARMS), np.nan)
        self.sustained_both = self.first_both.copy()
        self.mixed_after_t24 = np.ones(len(ARMS), dtype=bool)
        self.mixed_through_wave = self.mixed_after_t24.copy()
        self.observations = 0

    def classify(self, y, v):
        n, g = y[:2]/v[:, None]
        return np.where((n > self.hi)&(g < self.gstar), 1,
                        np.where((n < self.lo)&(g > self.gstar), -1, 0))

    def record(self, labels, groups, t):
        mixed = np.array([np.any(labels[mask] == 1, axis=0)&np.any(labels[mask] == -1, axis=0)
                          for mask in groups])
        both = mixed.all(axis=0)
        self.first[mixed&np.isnan(self.first)] = t
        self.sustained_from[mixed&np.isnan(self.sustained_from)] = t
        self.sustained_from[~mixed] = np.nan
        self.first_both[both&np.isnan(self.first_both)] = t
        self.sustained_both[both&np.isnan(self.sustained_both)] = t
        self.sustained_both[~both] = np.nan
        if t >= source.STAGE:
            self.mixed_after_t24 &= both
        if t >= self.wave_start-1.e-12:
            self.mixed_through_wave &= both
        self.observations += 1


def contact_mixing(labels, graph):
    n, g = np.count_nonzero(labels == 1), np.count_nonzero(labels == -1)
    w = graph[np.ix_(labels != 0, labels != 0)]
    if n+g < 2 or w.sum() == 0.:
        return None
    unlike = np.not_equal.outer(labels[labels != 0], labels[labels != 0])
    observed = float(w[unlike].sum()/w.sum())
    expected = 2*n*g/((n+g)*(n+g-1))
    return dict(observed=observed, permutation_expected=expected,
                ratio_to_expected=observed/expected if expected else None)


def snapshot(t, labels, addresses, g, groups):
    return dict(time=t, arms={arm: dict(
        labels=dict(zip(addresses, map(int, row), strict=True)),
        lineages={str(b): formation.counts(row[mask]) for b, mask in enumerate(groups)},
        contact_mixing={str(b): contact_mixing(row[mask], g[np.ix_(mask, mask)])
                        for b, mask in enumerate(groups)}) for arm, row in zip(ARMS, labels.T, strict=True)})


def run(case):
    history, dt = case
    folder = source.ROOT/f'h{history}'
    first, cue, events, mechanics = [E.R.read(folder/f) for f in ('observations/000000.json',
                                                 'cue.json', 'events.json', 'mechanical-events.json')]
    c = E.chemistry()
    v = np.asarray(first['volumes'])
    q,u = c['eta']*v,(1-c['theta'])*c['eta']*v
    initial = np.array(first['concentrations'])[0]*np.stack((v,v,c['eta']*v))
    y = initial[..., None].repeat(len(ARMS), axis=-1)
    initial_ligand = y[2].sum(0)
    ledger = np.zeros(len(ARMS))
    max_budget = 0.
    names = {first['ids'][0]: ''}
    scoring = Scoring(events[31]['time'])
    anchors = {}
    with np.load(folder/'native-geometry.npz') as archive:
        for i in range(64):
            geom = E.R.REF.Geometry(archive,i)
            addresses = [names[cell] for cell in geom.ids]
            groups = [np.array([a.startswith(bit) for a in addresses]) for bit in ('0', '1')]
            left = float(geom.t[0])
            va,ga = geom.sample(left)

            def observe(y1, v1, t):
                scoring.record(scoring.classify(y1, v1), groups, t)

            if i:
                observe(y,va,left)
            points = set(geom.t[1:])
            if i==31 and left < source.STAGE <= geom.t[-1]:
                points.add(source.STAGE)
            for right in sorted(points):
                vb,gb = geom.sample(right)
                ledger += formation.advance(y,va,vb,ga,gb,q,u,c,None,right-left,dt,
                                             dose_observer=observe if i else None,start_time=left)
                max_budget = max(max_budget, float(abs(y[2].sum(0)-initial_ligand-ledger).max()))
                left,va,ga = float(right),vb,gb
                if left in (source.STAGE, source.END):
                    labels = scoring.classify(y,va)
                    scoring.record(labels,groups,left)
                    anchors[str(left)] = snapshot(left,labels,addresses,ga,groups)
            if i==63:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geom.ids or e['time']!=left:
                raise ValueError('Recorded cleavage clock or order changed')
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1.e-12,rtol=0.)
            q,u = transfer@q,transfer@u
            np.testing.assert_allclose(q,e['q_after'],atol=1.e-12,rtol=0.)
            np.testing.assert_allclose(u,e['u_after'],atol=1.e-12,rtol=0.)
            names.update(zip(m['children'],m['child_addresses'],strict=True))
            y = np.ascontiguousarray(transfer@y)
            if i==0:
                zero, one = [next(j for j,k in enumerate(e['ids_after']) if names[k]==bit) for bit in ('0','1')]
                if e['ids_after'][zero]!=cue['ids'][0] or cue['time']!=left:
                    raise ValueError('Cue clock or founder addresses changed')
                mean_n = y[0,:,0].mean()
                dose_amounts = np.array([0., *cue['delta_child0'],
                                         *(dose*mean_n*sign for dose,sign in product(DOSES,(1.,-1.)))])
                before = y[0].sum(0)
                y[0,zero] += dose_amounts
                y[0,one] -= dose_amounts
                np.testing.assert_allclose(y[0].sum(0),before,atol=1.e-12,rtol=0.)
    if (left!=source.END or set(anchors)!={'24.0','31.5'} or len(addresses)!=64 or max_budget>=1.e-8
            or not np.isfinite(y).all() or y.min()<=0.):
        raise ValueError('Invalid or incomplete intact replay')

    weak = E.R.read(formation.OUT/f'h{history}-{dt:g}.json')['arms']['native']
    strong = E.R.read(isolation.OUT/f'h{history}-{dt:g}.json')['anchors']
    for arm in source.ARMS:
        if anchors['24.0']['arms'][arm]['labels']!=weak[arm]['labels']:
            raise ValueError(f'Weak or zero t=24 control changed for {arm}')
    for anchor, ref in [('24.0','t24'),('31.5','t31.5')]:
        for b in (0,1):
            arm = f'{formation.STRONG:g}_favor{b}'
            if anchors[anchor]['arms'][arm]['labels']!=strong[ref]['intact'][f'strong{b}']['labels']:
                raise ValueError(f'Strong control changed at {anchor} for {arm}')

    def times(x):
        return [None if np.isnan(t) else float(t) for t in x]

    measures = {arm: dict(first_mixed=times(scoring.first[:,j]),
                          sustained_mixed_from=times(scoring.sustained_from[:,j]),
                          first_both_mixed=times(scoring.first_both)[j],
                          sustained_both_from=times(scoring.sustained_both)[j],
                          full_window=bool(scoring.mixed_after_t24[j]),
                          through_division_wave=bool(scoring.mixed_through_wave[j]))
                for j,arm in enumerate(ARMS)}
    result = dict(history=history,dt=dt,first_division_of_wave=events[31]['time'],anchors=anchors,
                  measures=measures,max_budget_residual=max_budget,observations=scoring.observations,
                  signed_relative_founder0_dose=dict(zip(ARMS,dose_amounts/mean_n,strict=True)))
    E.write_json(OUT/f'h{history}-{dt:g}.json',result)
    print(history,dt,{arm:x['full_window'] for arm,x in measures.items()},flush=True)
    return result


def main():
    OUT.mkdir(exist_ok=True)
    cases = list(product(source.HISTORIES,formation.STEPS))
    inputs = [Path(formation.__file__),Path(isolation.__file__),Path(formation.advance.__code__.co_filename)]
    for h in source.HISTORIES:
        inputs.extend(source.ROOT/f'h{h}'/name for name in ('cue.json','native-geometry.npz','events.json',
                                                  'mechanical-events.json','observations/000000.json'))
    for h,dt in cases:
        inputs.extend(folder/f'h{h}-{dt:g}.json' for folder in (formation.OUT,isolation.OUT))
    E.write_json(OUT/'registration.json',dict(cases=cases,doses=DOSES,arms=ARMS,
        protocol_sha256=E.sha(PROTOCOL),code_sha256=E.sha(Path(__file__)),
        inputs={str(p):E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        values = list(pool.map(run,cases))
    summaries = {}
    for coarse,fine in zip(values[::2],values[1::2],strict=True):
        if coarse['history']!=fine['history']:
            raise ValueError('History order changed between steps')
        checks = {arm:dict(label_disagreements={anchor:sum(
            x!=coarse['anchors'][anchor]['arms'][arm]['labels'][a]
            for a,x in fine['anchors'][anchor]['arms'][arm]['labels'].items()) for anchor in fine['anchors']},
            agrees_on_windows=all(fine['measures'][arm][k]==coarse['measures'][arm][k]
                                  for k in ('full_window','through_division_wave')))
                  for arm in ARMS}
        summaries[str(fine['history'])] = dict(fine,timestep_checks=checks)
    E.write_json(OUT/'comparison.json',dict(histories=summaries))


if __name__=='__main__':
    main()
