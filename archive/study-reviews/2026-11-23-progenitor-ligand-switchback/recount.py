"""Recount withdrawal outcomes and brackets from saved tagged cell concentrations."""
from collections import Counter
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_ligand_switchback as exp
from embryo.reporting import write_json


def label(x):
    g, n = x[:, 0]/2.202, x[:, 1]/1.856
    bands = np.full(len(g), 'O')
    bands[(g >= .25) & (n >= .25)] = 'C'
    bands[(n >= .8) & (g <= .1)] = 'N'
    bands[(g >= .8) & (n <= .1)] = 'G'
    return bands


def require(ok, message):
    if not ok:
        raise ValueError(message)


def main():
    folder = Path(__file__).resolve().parent
    rows = json.loads((folder/'cells.json').read_text())
    original = {r['trace']:r for r in json.loads((exp.paired.REVIEW/'cells.json').read_text())}
    cases, all_cases = [], Counter()
    all_brackets = []
    for r in rows:
        archived = exp.OUT/r['trace']
        require(exp.paired.digest(archived)==r['sha256'], 'checksum')
        old = original[r['trace']]
        require(all(r[k]==old[k] for k in ('spread','history','focal','gain','cell_id')), 'tag pairing')
        with np.load(exp.paired.OUT/old['trace']) as data:
            where = list(data['G_ids']).index(r['focal'])
            original_start = data['remove_all_G_receiver'][0,where]
            earlier_window = data['times'][np.flatnonzero(label(data['remove_all_G_receiver'][:,where])=='G')[0]]
            require(earlier_window-5-1e-8<=r['first_marker']<=earlier_window+1e-8,'marker crossing')
        outcomes = {}
        endpoints = []
        with np.load(archived) as paths:
            for c in r['cases']:
                j=c['archive_index']
                t, x=paths[f't{j}'], paths[f'x{j}']
                require(t[0]==0 and np.all(np.diff(t)>0) and t[-1]==c['stop'],'path times')
                require(np.allclose(x[0],original_start,rtol=0.,atol=1e-12),'cell start')
                switch=c['switch']
                if switch is not None:
                    require(switch in t and t[-1]-switch>=600,'follow-up')
                bands=label(x)
                for end in (t[-1]-200,t[-1]):
                    idx=(t>=end-100)&(t<=end)
                    require(np.all(bands[idx]==bands[-1]),'endpoint class stability')
                require(c['endpoint']==bands[-1], 'stored endpoint')
                outcomes[switch]=str(bands[-1])
                endpoints.append(dict(switch=switch, normalized_GATA6=x[-1,0]/2.202,
                                      normalized_NANOG=x[-1,1]/1.856))
                all_cases[bands[-1]]+=1
        finite=sorted(k for k in outcomes if k is not None)
        transitions=[[a,b] for a,b in zip(finite,finite[1:]) if (outcomes[a]=='G')!=(outcomes[b]=='G')]
        require(transitions==r['brackets'] and all(b-a<=exp.RESOLUTION for a,b in transitions),'brackets')
        entry=r['first_marker']
        require(outcomes[entry]==r['at_marker'] and outcomes[None]=='G' and outcomes[0]=='C','controls')
        require([outcomes[t] for t in exp.GRID]==r['fixed_grid'],'grid labels')
        for lo,hi in transitions:
            all_brackets.append(dict(history=r['history'],spread=r['spread'],cell_id=r['cell_id'],
                                     left=lo,right=hi,left_state=outcomes[lo],right_state=outcomes[hi]))
        cases.append(dict(history=r['history'],spread=r['spread'],cell_id=r['cell_id'],first_marker=entry,
                          at_marker=outcomes[entry],brackets=transitions,
                          G_times=[t for t in exp.GRID if outcomes[t]=='G'],
                          fixed_labels=''.join(outcomes[t] for t in exp.GRID),
                          marker_endpoints=endpoints,
                          earliest_success=next((t for t in finite if outcomes[t]=='G'),None)))
    report=dict(cells=len(cases),histories=len({c['history'] for c in cases}),
                trajectories=sum(all_cases.values()),endpoints=dict(all_cases),brackets=all_brackets,cases=cases,
                by_duration=[dict(time=t, cells=[[c['history'],c['spread'],c['cell_id']] for c in cases if t in c['G_times']])
                             for t in exp.GRID])
    write_json(folder/'recount.json',report)


if __name__=='__main__':
    main()
