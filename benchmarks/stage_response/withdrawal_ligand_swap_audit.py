"""Independently check focal receptor input, endpoint drifts, and four-way pairing."""
from collections import defaultdict
import csv
import io
import json

import numpy as np

from benchmarks.stage_response import withdrawal_ligand_swap as s


def audit_clock(origin,clock,method,table):
    checks=defaultdict(float)
    ids_by_prep=defaultdict(set)
    for stem,ids,targets,starts,signals,native,native_drift,native_ends in s.chunks(origin,clock,method):
        with np.load(s.OUT/f"{origin}_{stem}.npz") as z:
            assert np.array_equal(ids,z["histories"]) and np.array_equal(targets,z["targets"])
            trace=z["trace"]; ends=z["endpoints"]; rate=z["drift"]
        n=len(ids)
        for k,c in enumerate(targets):
            ids_by_prep[int(ids[k])].add(int(c))
            for r in range(2):
                for d in range(2):
                    assert np.array_equal(trace[0,k,r,d],starts[k,r,4*c:4*c+4])
                    assert np.array_equal(ends[:,k,r,d,4*c:4*c+4],trace[s.H,k,r,d])
                    x=trace[:,k,r,d]
                    g,nanog=x[:,:2].T/s.p.BOUNDS[:2,None]
                    # Reconstruct hourly labels without invoking the scoring routine.
                    cls=np.full(len(g),3)
                    cls[(g>=.25)&(nanog>=.25)]=2
                    cls[(g>=.8)&(nanog<=.1)]=1
                    cls[(nanog>=.8)&(g<=.1)]=0
                    for j,h in enumerate(s.H):
                        y=ends[j,k,r,d][None,:]
                        cue=np.full((1,s.p.CELLS),y[0,-1])
                        cue[0,c]=signals[h,k,d]
                        dx,_=s.p.unpack(s.p.rhs(y,(1.,1.),cue))
                        drift=np.max(abs(dx[0,c]/s.p.BOUNDS))
                        assert abs(drift-rate[j,k,r,d])<1e-12
                        if table is not None:
                            key=(origin,int(ids[k]),int(c),int(h),s.CONTEXT[r],s.CONTEXT[d])
                            rec=table[key]
                            outcome="drifting" if drift>=1e-6 else "variable" if np.any(cls[h-24:h+1]!=cls[h]) else ("NANOG","GATA6","double_positive","other")[cls[h]]
                            assert rec["replay"]==outcome
                            rr=np.flatnonzero(cls[:h+1]==s.PARENTS[origin][2])
                            assert int(rec["first_origin_return"])==(int(rr[0]) if rr.size else -1)
                    checks["largest_same_donor_receiver_path_difference"]=max(checks["largest_same_donor_receiver_path_difference"],
                                      float(np.max(abs(trace[:,k,0,d]-trace[:,k,1,d])/s.p.BOUNDS)))
                    compared=cls!=native[:,k,d]
                    checks["hourly_donor_band_disagreements"]+=int(compared.sum())
                    checks["hourly_donor_comparisons"]+=len(cls)
                    checks["maximum_final_target_error_vs_donor"]=max(checks["maximum_final_target_error_vs_donor"],
                                      float(np.max(abs(x[-1]-native_ends[-1,k,d])/s.p.BOUNDS)))
    return dict(targets=sum(map(len,ids_by_prep.values())),preparations=len(ids_by_prep),**checks)


def export_scores():
    """Run frozen score functions with JSON-safe integer export and verify existing CSVs."""
    from benchmarks.stage_response import withdrawal_ligand_swap_score as scorer
    manifest=s.OUT/"run.json"
    run=json.loads(manifest.read_text())
    assert run["pin"]==s.p.digest(s.PIN) and len(run["hashes"])==40
    assert all(s.p.digest(s.OUT/f)==v for f,v in run["hashes"].items())
    results={}; diagnostics={}; comparisons={}; cells=[]; histories=[]
    for origin in s.PARENTS:
        arms={}
        for clock in s.p.LEVELS:
            for method in s.cohort.METHODS:
                key=f"{origin}_{clock}_{method}"
                rows,diagnostics[key]=scorer.score(origin,clock,method)
                count=235 if origin=="NANOG" else s.low.COUNTS[clock]
                assert len(rows)==12*count and len({(r["history"],r["cell"]) for r in rows})==count
                results[key],preps=scorer.summarize(rows)
                arms[clock,method]=rows
                if (clock,method)==("fine","DOP853"):
                    cells.extend(rows); histories.extend(preps)
            comparisons[f"{origin}_{clock}_methods"]=scorer.compare(arms[clock,"DOP853"],arms[clock,"RK45"])
        comparisons[f"{origin}_clocks"]=scorer.compare(arms["fine","DOP853"],arms["coarse","DOP853"])
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    for name,rows in (("targets.csv",cells),("preparations.csv",histories)):
        buffer=io.StringIO(newline="")
        writer=csv.DictWriter(buffer,fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
        data=buffer.getvalue().encode()
        dest=s.REVIEW/name
        if dest.exists():
            assert dest.read_bytes()==data
        else:
            dest.write_bytes(data)
    good=[{r["history"] for r in histories if r["origin"]==origin and r["horizon"]==1440
           and r["all_targets_follow_in_both_swaps"]} for origin in s.PARENTS]
    obj=dict(results=results,diagnostics=diagnostics,numerical_comparisons=comparisons,
             preparations_passing_all_four_swaps=len(set.intersection(*good)),manifest_sha256=s.p.digest(manifest))
    def native_int(x):
        if isinstance(x,np.integer):
            return int(x)
        raise TypeError(type(x).__name__)
    data=json.dumps(obj,default=native_int,allow_nan=False,indent=2)+"\n"
    dest=s.REVIEW/"assessment.json"
    if dest.exists() and not data.startswith(dest.read_text()):
        raise ValueError("Existing report differs from the frozen scorer export")
    temp=dest.with_suffix(".tmp")
    temp.write_text(data)
    temp.replace(dest)


def main():
    s.verify()
    export_scores()
    with (s.REVIEW/"targets.csv").open() as f:
        table={(r["origin"],int(r["history"]),int(r["cell"]),int(r["horizon"]),r["recipient"],r["ligand_donor"]):r
               for r in csv.DictReader(f)}
    audits={}
    for origin in s.PARENTS:
        for clock in s.p.LEVELS:
            for m in s.cohort.METHODS:
                primary=clock=="fine" and m=="DOP853"
                audits[f"{origin}_{clock}_{m}"]=audit_clock(origin,clock,m,table if primary else None)
    dest=s.REVIEW/"trajectory_audit.json"
    report=dict(primary_rows=len(table),checks=audits)
    if dest.exists():
        assert json.loads(dest.read_text())==report
    else:
        s.p.write_json(dest,report)


if __name__=="__main__":
    main()
