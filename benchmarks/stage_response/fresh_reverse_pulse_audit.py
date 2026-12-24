"""Audit individual donor classes and the composition of each tissue after the pulse."""
import csv
import json

import numpy as np

from benchmarks.stage_response import fresh_reverse_pulse as s
from embryo import noise_formation as nf

p = s.parent


def derivative_at(y,signal):
    state,pool=p.unpack(y)
    g,n,r,e=state.transpose(2,0,1)
    pg,dg,pn,dn,pr,dr,de = nf.cell_terms(p.P,g,n,r,e,pool[:,None] if signal is None else signal)
    return np.max(np.abs(np.stack((pg-dg,pn-dn,pr-dr,de),axis=-1)/p.BOUNDS),axis=-1)


def main():
    s.verify()
    main_scores = json.loads((s.REVIEW/"assessment.json").read_text())
    with (s.REVIEW/"cells.csv").open() as f:
        sheet = {(r["environment"],r["branch"],int(r["horizon"]),int(r["history"]),int(r["cell"])):r for r in csv.DictReader(f)}
    verified=0
    result,prep_checks={},{}
    for clock in p.LEVELS:
        for env,signal in s.ENVS.items():
            for method in s.METHODS:
                key=f"{clock}_{method}_{env}"
                result[key]={}
                for name in ("low24","high24","high48","high72"):
                    d=int(name.removeprefix("low").removeprefix("high"))
                    origin=int(name=="low24")
                    with np.load(s.OUT/f"{key}_sham.npz") as z:
                        sham=z["classes"]
                        ages=z["ages"]
                        sham_rates=z["drift"]
                    with np.load(s.OUT/f"{key}_{name}.npz") as z:
                        tag,ids=z["origins"],z["ids"]
                        challenge,after=z["pulse"],z["follow"]
                        endpoints, stored_drift = z["ends"],z["drift"]
                        first_opposite = np.where(challenge==1-origin,np.arange(d+1)[:,None,None],d+1).min(0)
                        # Independent classification from exact stored endpoint concentrations.
                        raw = endpoints[...,:-1].reshape(len(s.HORIZONS),len(ids),p.CELLS,4)
                        assert np.array_equal(nf.activity_bands(raw[...,0],raw[...,1],p.BOUNDS),
                                              after[list(s.HORIZONS)])
                    for i,h in enumerate(s.HORIZONS):
                        rates = derivative_at(endpoints[i],signal)
                        assert np.max(np.abs(rates-stored_drift[i]))<1e-13
                        stable = rates<1e-6
                        sham_ok = np.all(sham[:h+d+1]==tag,axis=0)&(sham_rates[list(ages).index(d+h)]<1e-6)
                        switched = (tag==origin)&sham_ok&(first_opposite<=d)
                        ever_back = np.any(after[:h+1]==origin,axis=0)&switched
                        tail=after[h-24:h+1]
                        settled=[(np.sum(tail==b,axis=0)==25)&stable for b in range(4)]
                        back=switched & settled[origin]
                        rec=main_scores["branches"][key][f"{name}_{h}"]
                        assert int(switched.sum())==rec["crossed"] and int(back.any(1).sum())==rec["recovered_preps"]
                        assert sum(rec["outcomes"].values())==rec["crossed"]
                        if method=="DOP853" and clock=="fine":
                            for j,c in zip(*np.nonzero(tag>=0),strict=True):
                                row=sheet[env,name,h,int(ids[j]),int(c)]
                                check=after[h,j,c]
                                assert row["final_hour_band"]==("NANOG","GATA6","double_positive","other")[check]
                                assert np.isclose(float(row["drift"]),rates[j,c],rtol=1e-12,atol=1e-14)
                                verified+=1
                        both=(settled[0].sum(1)>=2)&(settled[1].sum(1)>=2)
                        own_both=((settled[0]&(tag==0)).sum(1)>=2)&((settled[1]&(tag==1)).sum(1)>=2)
                        results=dict(ever_reentered_after_switch=int(ever_back.sum()),settled_origin=int(back.sum()),
                                     settled_two_groups_preps=int(both.sum()),settled_two_original_groups_preps=int(own_both.sum()))
                        if origin==0:
                            # Age of the transient NANOG excursion among confirmed crossers.
                            reentry=np.argmax(after[:h+1]==origin,axis=0)[ever_back]
                            results["first_return_range_hours"]=([int(reentry.min()),int(reentry.max())] if reentry.size else None)
                            for o,label in ((0,"NANOG"),(1,"GATA6")):
                                subset=(tag==o)&sham_ok&(challenge[-5:]==1).all(0)
                                results[label+"_held_GATA6_then_visited_NANOG"]=int((subset&(after[:h+1]==0).any(0)).sum())
                            results["all_cells_double_positive_final_window"]=int((tail==2).all(0).sum())
                            current,pool=p.unpack(endpoints[i])
                            results["max_normalized_distance_to_progenitor"]=float(np.max(abs(current-p.X0)/p.BOUNDS))
                            results["max_ligand_distance_to_progenitor"]=float(np.max(abs(pool-p.F0)))
                        result[key][f"{name}_{h}"]=results
                        prep_checks[clock,method,env,name,h]=np.stack((switched.any(1),back.any(1),both,own_both))
    mismatch=sum(int(np.count_nonzero(array!=prep_checks[clock,"RK45",env,name,h]))
                 for (clock,method,env,name,h),array in prep_checks.items() if method=="DOP853")
    p.write_json(s.REVIEW/"trajectory_audit.json",dict(verified_rows=verified,solver_preparation_flag_mismatches=mismatch,
                                                       comparisons=result))


if __name__=="__main__":
    main()
