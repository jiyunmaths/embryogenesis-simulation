"""Verify the primary switch in complete tissues and recheck cell-level scoring."""
from collections import Counter,defaultdict
import csv
import json

import numpy as np
from scipy.interpolate import CubicSpline

from benchmarks.stage_response import withdrawal_ligand_segments as s
from benchmarks.stage_response.fresh_reverse_pulse_score import OUTCOMES


def complete_tissues(states,cells,signals):
    n=len(cells); cut=s.PRIMARY
    interp=CubicSpline(s.parent.GRID,signals,axis=0,extrapolate=False)
    x=np.broadcast_to(states[:,:,None,:],(n,2,2,65)).copy()
    batch=np.arange(n*4); which=np.repeat(cells,4)
    traces=[]
    for left,right,early in ((0,cut,True),(cut,s.HORIZONS[-1],False)):
        def rhs(t,y):
            flat=y.reshape(-1,65)
            cue=np.broadcast_to(flat[:,-1,None],(len(flat),s.p.CELLS)).copy()
            external=interp(t) if early else interp(t)[:,::-1]
            cue[batch,which]=np.broadcast_to(external[:,None,:],(n,2,2)).ravel()
            return s.p.rhs(flat,(1.,1.),cue).reshape(y.shape)
        y=s.parent.solve(x,rhs,"RK45",s.parent.GRID[left:right+1])
        assert np.array_equal(y[0],x)
        v=y[...,:64].reshape(len(y),n,2,2,16,4)[:,np.arange(n),:,:,cells,:].swapaxes(0,1)
        traces.append((v if early else v[1:]).copy()); x=y[-1]
    return np.concatenate(traces)


def tissue_checks(origin):
    size=235 if origin=="NANOG" else s.parent.low.COUNTS["fine"]
    indices={0,size//2,size-1}
    ids=[]; cells=[]; states=[]; signals=[]; expected=[]; offset=0
    for stem,hist,c,x,lig,*_ in s.parent.chunks(origin,"fine","DOP853"):
        chosen=[i for i in range(len(c)) if i+offset in indices]
        if chosen:
            with np.load(s.OUT/f"{origin}_sharp_{stem}.npz") as z:
                expected.append(z["primary_trace"][:,chosen])
            ids.extend(hist[chosen].tolist());cells.extend(c[chosen].tolist())
            states.append(x[chosen]);signals.append(lig[:,chosen])
        offset+=len(c)
    assert offset==size and len(cells)==3
    live=complete_tissues(np.concatenate(states),np.asarray(cells),np.concatenate(signals,axis=1))
    target=np.concatenate(expected,axis=1)
    def labels(x):
        return s.parent.nf.activity_bands(x[...,0],x[...,1],s.p.BOUNDS)
    error=float(np.max(abs(live-target)/s.p.BOUNDS))
    mismatch=int(np.sum(labels(live)!=labels(target)))
    return dict(passed=error<1e-5 and mismatch==0,histories=ids,targets=cells,max_error=error,
                hourly_class_mismatches=mismatch)


def main():
    s.verify()
    with (s.REVIEW/"targets.csv").open() as f:
        primary={(r["origin"],int(r["history"]),int(r["cell"]),r["recipient"],int(r["split"]),r["swap"]):r
                 for r in csv.DictReader(f) if int(r["horizon"])==1440}
    checked=0; third=Counter()
    for origin in s.parent.PARENTS:
        for file in sorted(s.OUT.glob(f"{origin}_sharp_fine_DOP853_*.npz")):
            with np.load(file) as z:
                tail=z["classes"][-25:]; ends=z["ends"][-1]; rates=z["drift"][-1]
                ids=z["histories"]; targets=z["targets"]
                assert np.array_equal(s.parent.nf.activity_bands(ends[...,0],ends[...,1],s.p.BOUNDS),tail[-1])
                for r,source in enumerate(s.parent.CONTEXT):
                    for index,(a,b,cut) in enumerate(s.SCHEDULES[2:],2):
                        swap="early" if a!=r else "late"
                        for k,(i,c) in enumerate(zip(ids,targets,strict=True)):
                            row=primary[origin,int(i),int(c),source,cut,swap]
                            window=tail[:,k,r,index]
                            if rates[k,r,index]>=1e-6:
                                outcome="drifting"
                            elif (window!=window[-1]).any():
                                outcome="variable"
                            else:
                                outcome=OUTCOMES[window[-1]]
                            assert row["outcome"]==outcome
                            if row["relation"]=="third_state":
                                assert outcome not in (row["own"],row["full_swap"])
                                third[outcome]+=1
                            checked+=1
    assert checked==len(primary)
    s.p.write_json(s.REVIEW/"audit.json",dict(verified_final_rows=checked,third_states=dict(third),
                            complete_tissues={origin:tissue_checks(origin) for origin in s.parent.PARENTS}))


if __name__=="__main__":
    main()
