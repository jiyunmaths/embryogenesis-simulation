"""Reconstruct the fixed pairs by a raw-table join and check their ordering paths."""
import csv
import json
import sqlite3

import numpy as np

from benchmarks.stage_response.progenitor_erk_reversal_persistence import DATA, REVIEW, TIMES


def main():
    con = sqlite3.connect(':memory:')
    con.execute('CREATE TABLE source (emb, cell, age, t INTEGER, tissue, flags, marker, ratio REAL)')
    with (DATA/'Lineage_2hr.csv').open(newline='') as f:
        con.executemany('INSERT INTO source VALUES(?,?,?,?,?,?,?,?)',
                        ((r['Embryo.Id'], r['MtUniqueID'], r['Stage'], int(r['TimeM']), r['TE.ICM'],
                          r['Label'], r['Identity'], float(r['Value'])) for r in csv.DictReader(f)
                         if int(r['TimeM']) in (*TIMES, 115)))
    query = """
        WITH clean AS (
            SELECT * FROM source WHERE tissue='ICM' AND flags NOT LIKE '%Mitosis%'
              AND flags NOT LIKE '%Bad Segmentation%' AND flags NOT LIKE '%Apoptosis%'
        ), eligible AS (
            SELECT a.emb, a.cell, z.marker FROM clean a JOIN clean z USING (emb,cell)
            WHERE a.t=0 AND a.ratio>0 AND a.age IN ('32_64','64_128') AND z.t=115
              AND z.flags NOT LIKE '%DN%' AND z.marker IN ('EPI','PrE')
        ), pairs AS (
            SELECT g.emb, g.cell AS g, n.cell AS n FROM eligible g JOIN eligible n USING (emb)
            WHERE g.marker='PrE' AND n.marker='EPI'
        ), times(t) AS (VALUES (0),(5),(10),(15),(20))
        SELECT p.emb, p.g, p.n, t.t, a.ratio-b.ratio
        FROM pairs p CROSS JOIN times t
        LEFT JOIN clean a ON (a.emb=p.emb AND a.cell=p.g AND a.t=t.t AND a.ratio>0)
        LEFT JOIN clean b ON (b.emb=p.emb AND b.cell=p.n AND b.t=t.t AND b.ratio>0)
        ORDER BY p.emb,p.g,p.n,t.t
    """
    series = {}
    for emb, g, n, t, diff in con.execute(query):
        track = series.setdefault((emb,g,n), {})
        if t in track:
            raise ValueError('Ambiguous raw track')
        track[t] = diff
    saved = json.loads((REVIEW/'pairs.json').read_text())
    assert len(saved) == len(series)
    for pair in saved:
        track = series[pair['embryo'],pair['gata6'],pair['nanog']]
        assert [track[t] for t in TIMES] == pair['g_minus_n']

    # On complete tracks, shuffling each class uniformly maps each starting pair
    # to a uniform endpoint-class pair, giving an exact null expectation per embryo.
    embryos = sorted({key[0] for key in series})
    exact = []
    stable, eligible = [], []
    for emb in embryos:
        tracks = [y for key,y in series.items() if key[0]==emb and all(v is not None for v in y.values())]
        reverse = [y for y in tracks if y[0] < 0]
        if reverse:
            eligible.append(len(reverse))
            stable.append(sum(all(y[t] < 0 for t in TIMES) for y in reverse))
            exact.append(np.mean([all(y[t] < 0 for t in TIMES[1:]) for y in tracks]))
    summary = json.loads((REVIEW/'summary.json').read_text())
    value = float(np.mean(np.array(stable)/eligible))
    assert np.isclose(value, summary['times']['20']['uninterrupted']['mean'])
    assert int(sum(stable)) == summary['paths']['always']
    exact_mean = float(np.mean(exact))
    audit = dict(pairs=len(series), pair_times=len(series)*len(TIMES),
                 complete_initial_reversals=sum(eligible), always_reversed=sum(stable),
                 embryos_with_persistent_pair=sum(n>0 for n in stable), primary=value,
                 exact_within_class_shuffle_mean=exact_mean,
                 empirical_minus_exact=summary['shuffled']['shuffled_mean']-exact_mean)
    (REVIEW/'audit.json').write_text(json.dumps(audit, indent=2)+'\n')
    print(audit)


if __name__ == '__main__':
    main()
