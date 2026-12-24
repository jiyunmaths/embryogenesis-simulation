"""Check all archived pulse boundaries, marker outcomes and exact ERK decay during the block."""
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.special import wrightomega

from benchmarks.stage_response import progenitor_nanog_challenge as run
from embryo.reporting import write_json


def label(x):
    g,n=x[:,0]/2.202,x[:,1]/1.856
    out=np.full(len(x),'O')
    out[(g>=.25)&(n>=.25)]='C'
    out[(n>=.8)&(g<=.1)]='N'
    out[(g>=.8)&(n<=.1)]='G'
    return out


def main():
    here=Path(__file__).resolve().parent
    records=json.loads((here/'cells.json').read_text())
    earlier={(r['history'],r['spread'],r['cell_id']):r for r in
             json.loads((run.sw.REVIEW/'recount.json').read_text())['cases']}
    counts=[Counter() for _ in run.DURATIONS]
    max_erk_error=0.
    max_settling_rate=0.
    max_settling_span=0.
    cells=[]
    for row in records:
        key=tuple(row[k] for k in ('history','spread','cell_id'))
        parent=earlier.pop(key)
        path=run.OUT/row['trace']
        run.check(run.paired.digest(path)==row['sha256'],'trajectory hash')
        cases=[]
        with np.load(path) as z:
            T=float(z['T'])
            start=z['start']
            run.check(T==parent['earliest_success'] and float(z['gain'])==row['gain'] and
                      int(z['tag'])==row['focal']==key[0]*16+key[2], 'matched focal')
            cell=run.parent.model.make_cell(row['gain'])
            ki,vin=(cell.parameters[k] for k in ('Ki','vin'))
            for j,d in enumerate(run.DURATIONS):
                t,x,f=(z[k+str(j)] for k in ('t','x','ligand'))
                end=T+d
                run.check(t[0]==T and end in t and np.all(np.diff(t)>0) and
                          np.allclose(x[0],start,rtol=0.,atol=1e-12) and t[-1]==row['cases'][j]['stop'],
                          'pulse clock and start')
                in_pulse=t<=end
                # Exact solution of dE/dt = -vin E/(Ki + E).
                E0=start[3]
                exact=ki*wrightomega(np.log(E0/ki)+(E0-vin*(t[in_pulse]-T))/ki)
                erk_error=float(abs(exact-x[in_pulse,3]).max())
                max_erk_error=max(max_erk_error,erk_error)
                run.check(erk_error<=1e-8,'ERK block')
                bands=label(x)
                release_i,=np.flatnonzero(t==end)
                for wend in (t[-1]-200,t[-1]):
                    mask=(t>=wend-100)&(t<=wend)
                    span=np.max(np.ptp(x[mask],axis=0)/cell.upper_bounds)
                    vel=np.max(abs(np.array([cell.rhs(y,F) for y,F in zip(x[mask],f[mask])]))/cell.upper_bounds)
                    run.check(span<=1e-6 and vel<=1e-6 and np.all(bands[mask]==bands[-1]),'settlement')
                    max_settling_rate=max(max_settling_rate,float(vel))
                    max_settling_span=max(max_settling_span,float(span))
                run.check(row['cases'][j]['duration']==d and row['cases'][j]['pulse_end']==bands[release_i] and
                          row['cases'][j]['settled']==bands[-1], 'saved marker labels')
                cases.append(dict(duration=d, release=str(bands[release_i]), settled=str(bands[-1])))
                counts[j][str(bands[-1])]+=1
            cells.append(dict(history=key[0],spread=key[1],cell_id=key[2],T=T,start=label(start[None])[0],
                              cases=cases))
    run.check(not earlier,'missing tags')
    summary=dict(cells=cells, checks=len(cells)*len(run.DURATIONS), max_erk_decay_error=max_erk_error,
                 max_settling_rate=max_settling_rate,max_settling_span=max_settling_span,
                 at_primary={k:[[r['history'],r['spread'],r['cell_id']] for r in cells
                                if r['cases'][run.DURATIONS.index(run.PRIMARY)]['settled']==k] for k in 'GNCO'},
                 by_duration=[dict(duration=d,settled=dict(c)) for d,c in zip(run.DURATIONS,counts)])
    write_json(here/'recount.json',summary)


if __name__=='__main__':
    main()
