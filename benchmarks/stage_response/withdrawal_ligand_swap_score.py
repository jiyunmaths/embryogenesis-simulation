"""Paired donor-following decisions and numerical checks for both ligand exchanges."""
from collections import Counter
import csv
import json

import numpy as np

from benchmarks.stage_response import withdrawal_ligand_swap as s
from benchmarks.stage_response.fresh_reverse_pulse_score import classify,OUTCOMES

p=s.p


def classes(x):
    return s.nf.activity_bands(x[...,0],x[...,1],p.BOUNDS)


def returns(labels,origin):
    matches=labels==origin
    return np.where(matches.any(0),np.argmax(matches,axis=0),-1)


def score(origin,clock,method):
    rows=[]; tag=s.PARENTS[origin][2]
    diagnostics=Counter()
    for file in sorted(s.OUT.glob(f"{origin}_{clock}_{method}_*.npz")):
        with np.load(file) as z:
            ids,c=z["histories"],z["targets"]
            trace,rate=z["trace"],z["drift"]
            reference,rates,raw=z["reference_classes"],z["reference_drift"],z["reference_endpoints"]
            w=z["withdrawal_target"]
            n=len(c)
            assert trace.shape==(len(s.GRID),n,2,2,4)
            assert np.array_equal(trace[0],np.broadcast_to(w[:,:,None,:],trace[0].shape))
            assert np.array_equal(classes(raw),reference[s.H])
            endpoints=z["endpoints"]
            sampled=endpoints[...,:64].reshape(3,n,2,2,16,4)[:,np.arange(n),:,:,c,:].swapaxes(0,1)
            assert np.array_equal(sampled,trace[s.H])
            diagnostics["withdrawal_state_max_difference"]=max(diagnostics["withdrawal_state_max_difference"],
                                                      float(np.max(abs(w[:,0]-w[:,1])/p.BOUNDS)))
            replay=classes(trace)
            if method=="DOP853":
                alt=z["continuous_trace"]; alt_rate=z["continuous_drift"]
                alt_classes=classes(alt)
                diagnostics["donor_ligand_error"]=max(diagnostics["donor_ligand_error"],float(z["regenerated_ligand_error"]))
                diagnostics["donor_endpoint_error"]=max(diagnostics["donor_endpoint_error"],
                                          float(np.max(abs(z["regenerated_target_endpoints"]-raw)/p.BOUNDS)))
                diagnostics["interpolation_path_error"]=max(diagnostics["interpolation_path_error"],
                                                            float(np.max(abs(alt-trace)/p.BOUNDS)))
                diagnostics["interpolation_hourly_class_disagreements"]+=int(np.count_nonzero(alt_classes!=replay))
            for j,h in enumerate(s.H):
                native=classify(reference[h-24:h+1],rates[j])
                native_returns=returns(reference[:h+1],tag)
                output=classify(replay[h-24:h+1],rate[j])
                first=returns(replay[:h+1],tag)
                own=(output[:,0,0]==native[:,0])&(output[:,1,1]==native[:,1])
                eligible=own&(native[:,0]!=native[:,1])&(native<4).all(1)
                if method=="DOP853":
                    continuous=classify(alt_classes[h-24:h+1],alt_rate[j])
                    cfirst=returns(alt_classes[:h+1],tag)
                    diagnostics[f"interpolation_endpoint_disagreements_{h}"]+=int(np.count_nonzero(continuous!=output))
                for r,recipient in enumerate(s.CONTEXT):
                    for d,donor in enumerate(s.CONTEXT):
                        for k in range(n):
                            row=dict(origin=origin,history=int(ids[k]),cell=int(c[k]),horizon=int(h),recipient=recipient,
                                ligand_donor=donor,recipient_native=OUTCOMES[native[k,r]],donor_native=OUTCOMES[native[k,d]],
                                replay=OUTCOMES[output[k,r,d]],both_own_controls_match=int(own[k]),
                                paired_eligible=int(eligible[k]),donor_match=int(output[k,r,d]==native[k,d]),
                                first_origin_return=int(first[k,r,d]),donor_first_return=int(native_returns[k,d]),
                                drift=float(rate[j,k,r,d]),normalized_endpoint_error_vs_donor=float(
                                    np.max(abs(trace[h,k,r,d]-raw[j,k,d])/p.BOUNDS)))
                            if method=="DOP853":
                                row["continuous"]=OUTCOMES[continuous[k,r,d]]
                                row["continuous_first_return"]=int(cfirst[k,r,d])
                            rows.append(row)
    return rows,dict(diagnostics)


def summarize(rows):
    summary={}; preps=[]
    for h in s.H:
        block=[r for r in rows if r["horizon"]==h]
        histories=sorted({r["history"] for r in block})
        data={}
        for src in s.CONTEXT:
            for donor in s.CONTEXT:
                arm=[r for r in block if r["recipient"]==src and r["ligand_donor"]==donor]
                eligible=[r for r in arm if r["paired_eligible"]]
                ok=[r for r in eligible if r["donor_match"]]
                first=[r["first_origin_return"] for r in arm if r["first_origin_return"]>=0]
                data[src+"_receives_"+donor]=dict(targets=len(arm),eligible=len(eligible),
                    raw_donor_class_matches=sum(r["donor_match"] for r in arm),
                    paired_donor_matches=len(ok),outcomes=dict(Counter(r["replay"] for r in arm)),
                    donor_reference=dict(Counter(r["donor_native"] for r in arm)),
                    any_origin_return=len(first),first_origin_return_range=[min(first),max(first)] if first else None,
                    max_endpoint_error_vs_donor=max(r["normalized_endpoint_error_vs_donor"] for r in arm),
                    transient_return_hour_disagreements=sum(r["first_origin_return"]!=r["donor_first_return"] for r in arm))
        flags=[]
        for history in histories:
            both=[r for r in block if r["history"]==history and r["recipient"]!=r["ligand_donor"]]
            assert len(both)==2*len({r["cell"] for r in both})
            ok=all(r["paired_eligible"] and r["donor_match"] for r in both)
            flags.append(ok)
            preps.append(dict(origin=both[0]["origin"],horizon=int(h),history=history,targets=len(both)//2,
                              eligible_swap_rows=sum(r["paired_eligible"] for r in both),
                              successful_swap_rows=sum(r["paired_eligible"]*r["donor_match"] for r in both),
                              all_targets_follow_in_both_swaps=int(ok)))
        data["preparations"]=len(flags)
        data["all_targets_follow_in_both_swaps"]=sum(flags)
        summary[int(h)]=data
    return summary,preps


def compare(first,second):
    def index(rows):
        return {(r["history"],r["cell"],r["recipient"],r["ligand_donor"],r["horizon"]):r for r in rows}
    a,b=index(first),index(second)
    shared=a.keys()&b.keys()
    return {int(h):dict(shared_rows=sum(k[-1]==h for k in shared),
             only_first=sum(k[-1]==h for k in a.keys()-shared),only_second=sum(k[-1]==h for k in b.keys()-shared),
             replay_class_disagreements=sum(a[k]["replay"]!=b[k]["replay"] for k in shared if k[-1]==h),
             eligibility_disagreements=sum(a[k]["paired_eligible"]!=b[k]["paired_eligible"] for k in shared if k[-1]==h),
             return_hour_disagreements=sum(a[k]["first_origin_return"]!=b[k]["first_origin_return"] for k in shared if k[-1]==h))
             for h in s.H}


def write_csv(path,rows):
    with path.open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def main():
    s.verify()
    run=json.loads((s.OUT/"run.json").read_text())
    assert run["pin"]==p.digest(s.PIN) and len(run["hashes"])==40
    assert all(p.digest(s.OUT/f)==expected for f,expected in run["hashes"].items())
    summary={}; checks={}; contrasts={}; primary=[]; by_prep=[]
    for origin in s.PARENTS:
        all_rows={}
        for clock in p.LEVELS:
            for m in s.cohort.METHODS:
                key=f"{origin}_{clock}_{m}"
                r,checks[key]=score(origin,clock,m)
                count=235 if origin=="NANOG" else s.low.COUNTS[clock]
                assert len(r)==count*4*3 and len({(x["history"],x["cell"]) for x in r})==count
                summary[key],preps=summarize(r)
                all_rows[clock,m]=r
                if clock=="fine" and m=="DOP853":
                    primary.extend(r);by_prep.extend(preps)
            contrasts[f"{origin}_{clock}_methods"]=compare(all_rows[clock,"DOP853"],all_rows[clock,"RK45"])
        contrasts[f"{origin}_clocks"]=compare(all_rows["fine","DOP853"],all_rows["coarse","DOP853"])
    ids={o:{r["history"] for r in by_prep if r["horizon"]==s.H[-1] and r["origin"]==o and r["all_targets_follow_in_both_swaps"]} for o in s.PARENTS}
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    write_csv(s.REVIEW/"targets.csv",primary);write_csv(s.REVIEW/"preparations.csv",by_prep)
    p.write_json(s.REVIEW/"assessment.json",dict(results=summary,diagnostics=checks,
        numerical_comparisons=contrasts,preparations_passing_all_four_swaps=len(set.intersection(*ids.values())),
        manifest_sha256=p.digest(s.OUT/"run.json")))


if __name__=="__main__":
    main()
