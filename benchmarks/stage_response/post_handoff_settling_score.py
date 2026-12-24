"""Score the registered settling times and check the independent 16-cell replays."""
import csv
import json

import numpy as np

from benchmarks.stage_response import post_handoff_settling as s
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

VARIABLES = ("GATA6","NANOG","receptor","ERK")


def table(name, fields, rows):
    with (s.REVIEW/name).open("w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(rows)


def summarize(origin, panel):
    files=sorted(s.OUT.glob(f"{origin}_{panel}_*.npz"))
    cut=s.CUT[origin]
    times=np.arange(cut,s.LAST+1)
    tag=s.previous.GOAL[origin]
    target_rows,prep_rows,counts=[],[],[]
    records={}
    qualified=[]
    max_error,max_rate_error=0.,0.
    mismatched_bands=0
    later_marker_losses=0
    for filename in files:
        with np.load(filename) as z:
            assert np.array_equal(times,z["hours"])
            ids,cells,x,rate=(z[k] for k in ("histories","targets","state","normalized_rate"))
        event,ok=s.event_offsets(x,rate,tag)
        band=s.parent.nf.activity_bands(x[...,0],x[...,1],s.p.BOUNDS)
        # Independent rolling evaluation using the original endpoint classifier.
        windows=np.lib.stride_tricks.sliding_window_view(band,s.WINDOW,axis=0)
        scores=classify(np.moveaxis(windows,-1,0),np.max(abs(rate[s.WINDOW-1:]),axis=-1))
        assert np.array_equal(ok[s.WINDOW-1:],(scores==tag).all(axis=-1))
        for j,(i,c) in enumerate(zip(ids,cells,strict=True)):
            cell=(int(i),int(c))
            assert cell not in records
            entry,first,settled=(int(event[k][j]) for k in ("entry","first","settled"))
            # Direct last failure scan, including the possibility of censoring.
            bad=np.flatnonzero(~ok[:,j])
            assert settled==(int(bad[-1])+1 if ok[-1,j] else -1)
            info=dict(entry=entry,first=first,settled=settled)
            if first>=0 and settled!=first:
                later_marker_losses+=int(np.any(band[first:,j]!=tag))
            if settled>0:
                prev=np.max(abs(rate[settled-1,j]),axis=0)
                after=np.max(abs(rate[settled,j]),axis=0)
                info.update(previous_rate_max=float(prev.max()),settled_rate_max=float(after.max()),
                            prior_above_limit=[v for v,val in zip(VARIABLES,prev,strict=True) if val>=1e-6])
            records[cell]=info
            target_rows.append((origin,panel,*cell,entry,first,settled))
        qualified.append(ok)
        if panel=="fine_tissue":
            with np.load(filename.with_name(filename.name.replace("_fine_tissue_","_fine_focal_"))) as ref:
                assert np.array_equal(ids,ref["histories"]) and np.array_equal(cells,ref["targets"])
                compare=ref["state"]
                max_error=max(max_error,float(np.max(abs(x-compare)/s.p.BOUNDS)))
                max_rate_error=max(max_rate_error,float(np.max(abs(rate-ref["normalized_rate"]))))
                ref_bands=s.parent.nf.activity_bands(compare[...,0],compare[...,1],s.p.BOUNDS)
                mismatched_bands+=int(np.sum(band!=ref_bands))
    keys=list(records)
    ids=np.array([i for i,_ in keys])
    groups=np.unique(ids)
    assert len(groups)==40 and len(keys)==(235 if origin=="NANOG" else 141 if panel=="coarse_focal" else 142)
    by_target=np.concatenate(qualified,axis=1)
    by_prep=np.stack([by_target[:,ids==i].all(axis=1) for i in groups],axis=1)
    for i in groups:
        rows=[r for (h,_),r in records.items() if h==i]
        if any(r["settled"]<0 for r in rows):
            prep_rows.append((origin,panel,int(i),len(rows),-1))
        else:
            prep_rows.append((origin,panel,int(i),len(rows),max(r["settled"] for r in rows)))
    for h,nt,np_ok in zip(times,by_target.sum(axis=1),by_prep.sum(axis=1),strict=True):
        counts.append((origin,panel,int(h),int(h-cut),int(nt),int(np_ok)))
    result=dict(targets=len(keys),preparations=len(groups),
                censored=sum(r["settled"]<0 for r in records.values()),
                temporary_qualifications=sum(r["first"]>=0 and r["first"]!=r["settled"] for r in records.values()),
                temporary_qualifications_with_later_marker_loss=later_marker_losses,
                stayed_in_marker_band_from_handoff=sum(r["entry"]==0 for r in records.values()))
    if panel=="fine_tissue":
        result.update(full_trace_max_state_error=max_error,full_trace_max_normalized_rate_error=max_rate_error,
                      full_trace_band_mismatches=mismatched_bands)
    for key in ("entry","first","settled"):
        values=[r[key] for r in records.values()]
        result[key+"_range_after_handoff"]=[min(values),max(values)] if min(values)>=0 else None
    if result["censored"]==0:
        last=result["settled_range_after_handoff"][-1]
        result.update(last_after_withdrawal=last+cut,
                      last_targets=[dict(preparation=i,cell=c,**r) for (i,c),r in records.items() if r["settled"]==last],
                      previous_hour_passing_targets=int(by_target[last-1].sum()),
                      previous_hour_passing_preparations=int(by_prep[last-1].sum()),
                      all_passing_through_end=bool(by_prep[last:].all()))
    return result,records,target_rows,prep_rows,counts


def main():
    s.verify()
    manifest=s.previous.read(s.OUT/"run.json")
    assert manifest["registration"]==s.p.digest(s.PIN)
    for name in manifest["hashes"]:
        s.checked_source(s.OUT/name,manifest["hashes"])
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    targets,preparations,hourly=[],[],[]
    results={}
    for origin in s.CUT:
        results[origin]={}
        for panel in s.PANELS:
            stats,records,t,p,h=summarize(origin,panel)
            targets.extend(t)
            preparations.extend(p)
            hourly.extend(h)
            if panel=="fine_focal":
                primary=records
            else:
                keys=primary.keys() & records.keys()
                stats["common_targets"]=len(keys)
                stats["timing_comparison_to_fine_focal"]={}
                for field in ("entry","first","settled"):
                    deltas=[records[k][field]-primary[k][field] for k in keys
                            if min(records[k][field],primary[k][field])>=0]
                    stats["timing_comparison_to_fine_focal"][field]=dict(
                        comparable=len(deltas),different=sum(d!=0 for d in deltas),
                        difference_range=[min(deltas),max(deltas)] if deltas else None)
            results[origin][panel]=stats
    table("targets.csv",("origin","panel","preparation","cell","durable_marker_entry_since_handoff",
          "first_confirmation_since_handoff","durable_settlement_since_handoff"),targets)
    table("preparations.csv",("origin","panel","preparation","targets","last_settlement_since_handoff"),preparations)
    table("counts.csv",("origin","panel","hour_since_withdrawal","hour_since_handoff",
          "qualified_targets","qualified_preparations"),hourly)
    # The report may be regenerated from the immutable run manifest.
    path=s.REVIEW/"assessment.json"
    path.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
