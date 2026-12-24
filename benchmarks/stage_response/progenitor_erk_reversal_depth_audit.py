"""Rebuild cross-class trajectories from the experimental CSV and contrast them in SQL."""
import csv
import json
import sqlite3
from collections import defaultdict

import numpy as np

from benchmarks.stage_response.progenitor_erk_reversal_depth import DATA, REVIEW, ROOT, TIMES, checksum


def main():
    db = sqlite3.connect(':memory:')
    db.execute('CREATE TABLE obs(e,c,t INTEGER,stage,tissue,flags,marker,ratio REAL,x REAL,y REAL,z REAL)')
    with (DATA/'Lineage_2hr.csv').open(newline='') as f:
        db.executemany('INSERT INTO obs VALUES(?,?,?,?,?,?,?,?,?,?,?)',
            ((r['Embryo.Id'],r['MtUniqueID'],int(r['TimeM']),r['Stage'],r['TE.ICM'],r['Label'],r['Identity'],
              float(r['Value']),*(float(r[k]) if r[k] else None for k in 'XYZ'))
             for r in csv.DictReader(f) if int(r['TimeM']) in (*TIMES,115)))
    db.execute("""
        CREATE TEMP TABLE paths AS
        WITH clean AS (SELECT * FROM obs WHERE tissue='ICM' AND flags NOT LIKE '%Mitosis%'
           AND flags NOT LIKE '%Apoptosis%' AND flags NOT LIKE '%Bad Segmentation%'),
        roster AS (SELECT a.e, a.c, b.marker AS fate FROM clean a JOIN clean b USING (e,c)
           WHERE a.t=0 AND a.ratio>0 AND a.stage IN ('32_64','64_128') AND b.t=115
           AND b.flags NOT LIKE '%DN%' AND b.marker IN ('PrE','EPI')),
        scores AS (SELECT o.*,r.fate FROM clean o JOIN roster r USING(e,c) WHERE t<115 AND ratio>0),
        pairs AS (SELECT g.e, g.c gcell, n.c ncell, g.t, g.z-n.z AS dz, g.ratio-n.ratio AS diff
           FROM scores g JOIN scores n USING (e,t) WHERE g.fate='PrE' AND n.fate='EPI')
        SELECT e,gcell,ncell,MAX(CASE WHEN t=0 THEN dz END) dz,
          MAX(CASE WHEN t=0 THEN diff END) initial,MAX(diff)<0 rev, MIN(diff)>0 ordered,
          MAX(ABS(dz)) maxabs,COUNT(dz) nz, COUNT(*) nframes
        FROM pairs GROUP BY e,gcell,ncell
    """)
    summary = json.loads((REVIEW/'summary.json').read_text())
    lookup = {(r['embryo'],r['gata6'],r['nanog']):r for r in json.loads((REVIEW/'pairs.json').read_text())}
    values = db.execute('SELECT e,gcell,ncell,dz,maxabs,nz,rev,nframes FROM paths').fetchall()
    assert len(lookup) == len(values)
    for e,g,n,dz,m,nz,rev,nframes in values:
        row = lookup[e,g,n]
        assert nframes == 5 and rev == row['persistent'] and dz == row['dz']
        assert (m if nz == 5 else None) == row['max_abs_dz']
    groups = {'primary':('rev=1', 'initial<0 AND rev=0'),
              'initial_reversal_vs_initially_ordered':('initial<0','initial>0'),
              'persistent_vs_always_ordered':('rev=1','ordered=1')}
    output = {}
    detail = defaultdict(list)
    for name,(a,b) in groups.items():
        query = f"""SELECT e,AVG(CASE WHEN {a} THEN dz END),AVG(CASE WHEN {b} THEN dz END),
                       COUNT(CASE WHEN {a} THEN dz END),COUNT(CASE WHEN {b} THEN dz END)
                     FROM paths GROUP BY e"""
        for e,ma,mb,na,nb in db.execute(query):
            if ma is not None and mb is not None:
                detail[name].append(dict(embryo=e, group_mean=ma, comparator_mean=mb,
                                         group_pairs=na, comparator_pairs=nb, contrast=ma-mb))
        rows = detail[name]
        x = np.array([r['contrast'] for r in rows])
        boots = np.random.default_rng(2026112306).choice(x,size=(10000,len(x))).mean(axis=1)
        output[name] = dict(embryos=len(rows), contrast=float(x.mean()), interval=np.quantile(boots,[.025,.975]).tolist(),
             group_mean=float(np.mean([r['group_mean'] for r in rows])),
             comparator_mean=float(np.mean([r['comparator_mean'] for r in rows])),
             group_pairs=sum(r['group_pairs'] for r in rows), comparator_pairs=sum(r['comparator_pairs'] for r in rows))
    p = output['primary']
    assert np.isclose(p['contrast'],summary['primary']['mean']) and np.allclose(p['interval'],summary['primary']['interval'])
    assert p['group_pairs'] == summary['pairs_in_primary']['persistent']
    near = db.execute('SELECT COUNT(*) FROM paths WHERE rev=1 AND nz=5 AND maxabs<=5').fetchone()[0]
    assert near == summary['near_throughout']
    result = dict(verified_pair_paths=len(values), near_throughout=near, groups=output, embryos=detail,
                  followup_hash=checksum(ROOT/'docs/progenitor_erk_reversal_depth_followup.md'))
    (REVIEW/'audit_and_followup.json').write_text(json.dumps(result,indent=1)+'\n')
    print(json.dumps(output,indent=1))


if __name__=='__main__':
    main()
