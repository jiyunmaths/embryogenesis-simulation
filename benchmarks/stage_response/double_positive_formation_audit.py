"""Independently recount the formation assay from native marker tables and hourly replay."""
import json
from collections import Counter, defaultdict
from itertools import groupby
from statistics import mean

import numpy as np

from benchmarks.stage_response.double_positive_formation import DATA, MOVIES, REVIEW, ROOT
from benchmarks.stage_response.progenitor_circuit_erk_order import sha


def scorer(nanog, gata6, q):
    vals = [(n,g) for n,g in zip(nanog,gata6) if np.isfinite(n) and np.isfinite(g)]
    if len(vals) < 8:
        return None
    high_n, high_g = np.median(vals, axis=0)
    low_n, low_g = np.percentile(vals, q*100, axis=0)
    def read(n, g):
        if not (np.isfinite(n) and np.isfinite(g)):
            return '?'
        if n >= high_n and g >= high_g:
            return 'D'
        if n >= high_n and g <= low_g:
            return 'N'
        if n <= low_n and g >= high_g:
            return 'G'
        return 'O'
    return read


def terminal(series):
    runs = [(s,len(list(group))) for s, group in groupby(series)]
    s, length = runs[-1]
    early = any(state in 'NG' and width>=3 for state,width in runs[:-1])
    if s in 'NG' and length>=3:
        return s, len(series)-length, early
    return 'U', None, early


def check_record(row, string, why):
    assert row['hourly']==string and row['stop']==why and row['hours']==len(string)-1
    s,t,early = terminal(string)
    assert (row['settled'],row['onset_h'],row['earlier_sustained_lost'])==(s,t,early)
    assert row['confirmed_h']==(None if t is None else t+2)
    assert row['onset_bracket_h']==(None if t is None else [t-1,t])


def movie_audit(records):
    cfg = json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())
    raw = MOVIES/'live-reporter-python-reader-v1/extraction-v2'
    manifest = json.loads((raw/'result.json').read_text())['artifacts']
    n_checked = 0
    for u,spec in cfg['recordings'].items():
        if spec['role']!='development':
            continue
        path = raw/'plain'/spec['file']
        assert sha(path)==manifest[str(path)]
        with np.load(path) as z:
            names, n, g = z['Name'], z['Nanog_raw'], z['Gata6_raw']
            frame = [int(s.split('_')[0]) for s in names]
            links = defaultdict(list)
            for u1,u2 in z['edge_index']:
                a,b = sorted((u1,u2), key=frame.__getitem__)
                links[a].append(b)
        counts = Counter(frame)
        excluded = {f for a,b in spec['quality_intervals'] for f in range(a,b+1)}
        for key, saved in records.items():
            if not key.startswith('movie_'):
                continue
            _, stage, low, horizon = key.split('_')
            first = min(f for f,c in counts.items() if c>=int(stage))
            while first % spec['stride']:
                first += 1
            ids = [i for i,f in enumerate(frame) if f==first and f not in excluded]
            read = scorer(n[ids],g[ids],float(low))
            roster = {i for i in ids if read and read(n[i],g[i])=='D'}
            by_id = {r['cell']:r for r in saved if r['unit']==u}
            assert set(by_id)=={names[i] for i in roster}
            for i in roster:
                current, series, why = i, 'D', 'horizon'
                for f in range(first+1, first+4*int(horizon)+1):
                    kids = links[current]
                    if len(kids)!=1:
                        why = 'division' if kids else 'track_end'
                        break
                    current = kids[0]
                    assert frame[current]==f
                    if f in excluded:
                        why = 'flag'
                        break
                    if (f-first)%4==0:
                        reading = read(n[current],g[current])
                        if reading=='?':
                            why='missing'
                            break
                        series += reading
                check_record(by_id[names[i]],series,why)
                n_checked += 1
    return n_checked


def circuit_audit(records):
    n_checked = 0
    with np.load(DATA/'hourly.npz') as z:
        markers = z['markers']
        for key, saved in records.items():
            if not key.startswith('circuit_'):
                continue
            _,age,half,lev,low,h = key.split('_')
            paths = markers[int(lev),list(z['ages']).index(int(age)),list(z['half_lives']).index(float(half))]
            expected = {}
            for idx in range(paths.shape[1]):
                read = scorer(*paths[0,idx].T,float(low))
                for c in range(paths.shape[2]):
                    series = ''.join(read(*v) for v in paths[:int(h)+1,idx,c])
                    if series.startswith('D'):
                        expected[(str(idx),c)] = series
            assert set(expected)=={(r['unit'],r['cell']) for r in saved}
            for r in saved:
                check_record(r,expected[(r['unit'],r['cell'])],'horizon')
            n_checked += len(saved)
    return n_checked


def main():
    records = json.loads((REVIEW/'founders.json').read_text())
    scores = json.loads((REVIEW/'result.json').read_text())
    n_movie = movie_audit(records)
    n_model = circuit_audit(records)
    for k, rows in records.items():
        for s in 'NGU':
            assert scores[k]['settled'][s]==sum(r['settled']==s for r in rows)
            rates = [mean(r['settled']==s for r in rows if r['unit']==u) for u in {r['unit'] for r in rows}]
            assert abs(scores[k]['mean_unit_fraction'][s]-mean(rates))<1e-14
    movie = records['movie_32_0.25_12']
    model = records['circuit_10_2.3_0_0.25_12']
    matched = Counter()
    for r in movie:
        n_emb = sum(m['unit']==r['unit'] for m in movie)
        for m in model:
            n_prep = sum(p['unit']==m['unit'] for p in model)
            label = terminal(m['hourly'][:len(r['hourly'])])[0]
            matched[label] += 1 / (n_emb*n_prep*len({x['unit'] for x in movie})*len({x['unit'] for x in model}))
    assert all(abs(v-scores['opportunity_matched']['fractions'][k])<1e-13 for k,v in matched.items())
    extra = {s:dict(any_sample=sum(s in r['hourly'] for r in movie),
                    ever_three_samples=sum(s*3 in r['hourly'] for r in movie),
                    terminal=scores['movie_32_0.25_12']['settled'][s]) for s in 'NG'}
    coarse = {(r['unit'],r['cell']):r for r in records['circuit_10_2.3_1_0.25_12']}
    assert all((r['settled'],r['onset_h'])==(coarse[r['unit'],r['cell']]['settled'],coarse[r['unit'],r['cell']]['onset_h']) for r in model)
    audit = dict(status='passed', checked_movie_founder_records=n_movie, checked_circuit_records=n_model,
                 primary_movie_excursions=extra, opportunity_weighted_recount=dict(matched),
                 paired_circuit_primary_outcome_or_onset_changes=0,
                 result_sha256=sha(REVIEW/'result.json'), records_sha256=sha(REVIEW/'founders.json'))
    (REVIEW/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    main()
