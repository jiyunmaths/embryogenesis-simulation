"""Recount the assay using native tracks, backward lineage segments and SQL counts."""
import csv
import json
import re
import sqlite3
from collections import Counter, defaultdict
from itertools import groupby
from statistics import median

import numpy as np

from benchmarks.stage_response.icm_daughter_formation import AUTHOR, MOVIES, REVIEW, ROOT, sha


def names_and_labels(source, field):
    return re.findall(r"'([^']+)'", re.search(r'Tree\.'+field+r'\s*=\s*\{(.*?)\};',source,re.S)[1])


def run():
    result=json.loads((REVIEW/'result.json').read_text())
    saved=json.loads((REVIEW/'families.json').read_text())
    work=json.loads((REVIEW/'entry_annotation_worklist.json').read_text())
    extract=MOVIES/'live-reporter-python-reader-v1/extraction-v2'
    manifest=json.loads((extract/'result.json').read_text())['artifacts']
    config=json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())
    checked=Counter()
    longest=defaultdict(lambda:defaultdict(list))
    cohort_sets=defaultdict(dict)
    for u,spec in config['recordings'].items():
        if spec['role']!='development' or not result['cohort'][u]['joint_usable']:
            continue
        path=extract/'plain'/spec['file']
        assert sha(path)==manifest[str(path)]
        with np.load(path) as z:
            names=z['Name']
            n,g=z['Nanog_raw'],z['Gata6_raw']
            edges=z['edge_index']
        date=np.array([int(k.split('_')[0]) for k in names])
        parents,children={},defaultdict(list)
        for a,b in edges:
            a,b=sorted((int(a),int(b)),key=date.__getitem__)
            assert date[a]+1==date[b] and b not in parents
            parents[b]=a
            children[a].append(b)
        start=min(i for i,v in Counter(date).items() if v>=32)
        while start%spec['stride']:
            start+=1
        base=np.flatnonzero((date==start)&np.isfinite(n)&np.isfinite(g))
        assert {names[i] for i in base}=={w['node'] for w in work if w['movie']==u}
        section=AUTHOR.read_text().split(f"Tree = load('{path.stem}.mat');")[1].split('Tree = load(')[0]
        leaves=names_and_labels(section,'final_ICM_names')
        if u=='NG-2':
            label=names_and_labels(section,'final_ICM_fates')
            by_name={name:i for i,name in enumerate(names)}
            raw=[]
            for j,x in enumerate((n,g)):
                vals=[[x[by_name[k]] for k,f in zip(leaves,label,strict=True) if f.startswith(c)] for c in ('EPI','PE')]
                raw.append((median(vals[0])+median(vals[1]))/2)
            assert np.allclose(raw,result['thresholds']['raw_cutoffs'],rtol=0,atol=1e-12)
        # Mark the entry ancestor of every leaf. All descendant leaves must qualify.
        subtree=defaultdict(list)
        for k in range(len(names)):
            if children[k] or date[k]<start:
                continue
            i=k
            while i in parents and date[i]>start:
                i=parents[i]
            if date[i]==start:
                subtree[i].append(names[k] in leaves and date[k]==date.max())
        # Build each unbranched same-cell segment backward from its terminal node.
        segments={}
        for k in range(len(names)):
            if len(children[k])==1:
                continue
            seg=[k]
            while seg[-1] in parents and len(children[parents[seg[-1]]])==1:
                seg.append(parents[seg[-1]])
            seg.reverse()
            segments[seg[0]]=seg
            for i in seg:
                if date[i]==start:
                    segments[i]=seg[seg.index(i):]
        raw=np.array(result['thresholds']['raw_cutoffs'])
        for rule,units in saved.items():
            if u not in units:
                continue
            qs=np.percentile(np.stack([n[base],g[base]]),[25,50,75],axis=1)
            if rule=='transported':
                raw=np.array(result['thresholds']['standardized_cutoffs'])*(qs[2]-qs[0])+qs[1]
            elif rule=='raw':
                raw=np.array(result['thresholds']['raw_cutoffs'])
            def state(i):
                x=np.array([n[i],g[i]])
                if not np.all(np.isfinite(x)):
                    return '?'
                if rule=='previous':
                    if np.all(x>=qs[1]):
                        return 'D'
                    if x[0]>=qs[1,0] and x[1]<=qs[0,1]:
                        return 'N'
                    if x[1]>=qs[1,1] and x[0]<=qs[0,0]:
                        return 'G'
                    return 'O'
                return {(True,True):'D',(True,False):'N',(False,True):'G',(False,False):'L'}[tuple(x>=raw)]
            roster={i for i in base if subtree[i] and all(subtree[i]) and state(i)=='D'}
            rows={r['founder']:r for r in units[u]}
            cohort_sets[rule][u]=set(rows)
            assert {names[i] for i in roster}==set(rows)
            for i in roster:
                family=rows[names[i]]
                mother=segments[i]
                assert ''.join(state(k) for k in mother if (date[k]-start)%4==0)==family['mother_hourly']
                sisters={names[c] for c in children[mother[-1]]}
                assert sisters=={r['birth_id'] for r in family['daughters']}
                for child in children[mother[-1]]:
                    seg=segments[child]
                    trace=[k for k in seg if (date[k]-start)%4==0]
                    codes=''.join(state(k) for k in trace)
                    d=next(r for r in family['daughters'] if r['birth_id']==names[child])
                    assert codes==d['hourly'] and '?' not in codes
                    assert d['birth_h']==(date[child]-start)/4 and d['sampling_offset_h']==(date[trace[0]]-date[child])/4
                    for marker in 'NGD':
                        longest[rule][marker].append(max([len(list(grp)) for code,grp in groupby(codes) if code==marker] or [0]))
                    for h in (4,8,12):
                        span=codes[h-4:h+1]
                        if h>=len(codes):
                            outcome='movie_end' if date[seg[-1]]==date.max() else ('division' if children[seg[-1]] else 'track_end')
                        else:
                            outcome=span[0] if len(set(span))==1 else 'changed'
                        assert d['scores'][str(h)]['outcome']==outcome
                        checked[rule]+=1
    with sqlite3.connect(':memory:') as db, (MOVIES/'source/FGF_all_pooled_trans.csv').open(newline='') as f:
        db.execute('CREATE TABLE cells (u,c,n,r,stain,treatment,compartment,profile)')
        cols=('Embryo_ID','Cell_ID','Cellcount','Regime','Markers','Treatment','TE_ICM','Identity.km')
        db.executemany('INSERT INTO cells VALUES (?,?,?,?,?,?,?,?)',(tuple(r[c] for c in cols) for r in csv.DictReader(f)))
        cells=db.execute("""SELECT u,profile,COUNT(DISTINCT c) FROM cells WHERE n IN ('32','33')
                  AND treatment='Littermate' AND stain='C2G6NG' AND compartment='ICM'
                  AND u NOT LIKE '082015%' GROUP BY u,profile""").fetchall()
    assert {(u,p):v for u,p,v in cells}=={(u,p):v for u,d in result['fixed_snapshots'].items() for p,v in d['profiles'].items()}
    groups={rule:{s:dict(any=sum(n>0 for n in v),five_consecutive=sum(n>=5 for n in v),max_readings=max(v)) for s,v in markers.items()}
            for rule,markers in longest.items()}
    overlap={u:len(ids & cohort_sets['previous'][u]) for u,ids in cohort_sets['raw'].items()}
    audit=dict(status='passed',entry_nodes_verified=len(work),checked_daughter_horizons=dict(checked),
               fixed_icm_cells=sum(v for _,_,v in cells),founders_shared_by_raw_and_previous=overlap,
               exploratory_anywhere_within_daughter=groups,source_sha256=sha(REVIEW/'result.json'))
    (REVIEW/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':
    run()
