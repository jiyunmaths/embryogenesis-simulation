"""Recount durable recovery before and after each prescribed ligand handoff."""
import csv

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from benchmarks.stage_response import ligand_climb_plateau as C
from benchmarks.stage_response import ligand_dip_rise_score as G

S, R, L, W, Q, P, F = C.S, C.R, C.L, C.W, G.Q, G.P, G.F
PRIMARY = G.PRIMARY
PAIRS = (("flat","climb"),("step_now","climb_plateau"),("step_at_rise","climb_plateau"),
         ("step_at_arrival","climb_plateau"),("climb","climb_plateau"),("climb_plateau","natural"))


def durable_windows(classes, tags, original=False):
    # The first eligible start is the +73 hourly reading. The last start is +312.
    masks = [classes[1:] == i for i in (0,1)]
    if original:
        masks = [mask & (tags == i) for i,mask in enumerate(masks)]
    return Q.group([sliding_window_view(m,25,axis=0).all(axis=-1) for m in masks])


def relative_windows(windows, sample_steps, handoff):
    starts = sample_steps[1:-24,None]
    ends = sample_steps[25:,None]
    assert starts.shape[0] == ends.shape[0] == windows.shape[0]
    pre = ends <= handoff
    post = starts >= handoff
    first = windows.argmax(axis=0)
    h = np.arange(windows.shape[1])
    ever = windows.any(axis=0)
    return dict(post=(windows & post).any(axis=0), pre=(windows & pre).any(axis=0),
                first_pre=ever & pre[first,h], first_post=ever & post[first,h],
                first_straddles=ever & ~(pre[first,h] | post[first,h]))


def score_arm(arm,lv,prefix,initial):
    steps = (R.TICKS-R.TICKS[0])*(2-lv)
    source = np.load(R.OUT/f"driver_{R.LEVELS[lv]}.npy",mmap_mode="r")
    with np.load(C.data_path(arm,lv)) as f:
        for key,expected in [("hours",L.HOURS),("cells",W.CELLS),("histories",W.HISTORIES)]:
            np.testing.assert_array_equal(f[key],expected)
        states=f["states"]
        np.testing.assert_array_equal(states[0],initial)
        new=P.classify(states)
        # Construct the expected hourly stimulus from the registered source.
        baseline=source[0]
        hlevel=np.median(source[steps[L.HOURS>=288]],axis=0)
        rise=G.D.split_indices(source)[1]
        cutoff=C.CUTOFFS.get(arm,.90)
        is_high=(source[steps] >= baseline+cutoff*(hlevel-baseline))
        confirming=np.logical_and.reduce([is_high[offset:len(is_high)-8+offset] for offset in range(9)])
        assert confirming.any(axis=0).all()
        reach=steps[confirming.argmax(axis=0)]
        grid=steps[:,None]
        handoff=reach
        if arm in ("flat","natural"):
            expected=G.D.stimulus(source[steps],"flat" if arm=="flat" else "rise")
        elif arm.startswith("step_"):
            handoff={"step_now":np.zeros_like(rise),"step_at_rise":rise,"step_at_arrival":reach}[arm]
            expected=np.where(grid>=handoff,hlevel,baseline)
        else:
            expected=np.where(grid>=reach,hlevel if arm=="climb_plateau" else baseline,
                              np.maximum(source[steps],baseline))
        np.testing.assert_array_equal(f["ligand"],expected)
        if arm in C.NEW:
            for key,expected_value in [("high",hlevel),("reach",reach),("rise",rise),("handoff",handoff)]:
                np.testing.assert_array_equal(f[key],expected_value)
    tags=prefix[0]
    all_classes=np.concatenate((prefix,new),axis=0)
    assert not Q.group([new[0]==i for i in (0,1)]).any()
    metrics=Q.history_metrics(all_classes,tags)
    Q.independent_history_check(all_classes,tags,metrics)
    events=Q.summarize(metrics)
    flags={}
    for kind in ("any","original"):
        windows=durable_windows(new,tags,kind=="original")
        first=Q.first_hour(windows,L.HOURS[1:-24])
        np.testing.assert_array_equal(first,metrics[f"{kind}_first_durable_start"])
        flags[kind]=relative_windows(windows,steps,handoff)
        assert np.array_equal(sum(flags[kind][k].astype(int) for k in ("first_pre","first_post","first_straddles")),
                              (first>=0).astype(int))
    landmarks={}
    for hour in L.LANDMARKS:
        endpoint=all_classes[hour]
        dest=np.stack([np.bincount(endpoint[tags==i],minlength=4) for i in range(4)])
        landmarks[hour]=dict(mixed=int(Q.group([endpoint==i for i in (0,1)]).sum()),
                             original=int(Q.group([(endpoint==i)&(tags==i) for i in (0,1)]).sum()),
                             counts=dest.sum(axis=0).tolist(),destinations=dest.tolist())
    if arm in C.REFERENCES:
        ref=S.read(G.D.OUT/"assessment.json")["arms"][f"{C.REFERENCES[arm]}_{R.LEVELS[lv]}"]
        assert events==ref["events"]
    for kind, items in flags.items():
        for field, flag in items.items():
            metrics[f"{kind}_{field}"]=flag
            events[f"{kind}_{field}"]=int(flag.sum())
    handoff_time=np.interp(handoff,steps,L.HOURS)
    return dict(events=events,landmarks=landmarks,handoff=F.range_median(handoff_time),
                plateau=F.range_median(hlevel)),metrics,new[-1],handoff_time


def compare(a,b):
    result={}
    for key in (PRIMARY,G.ORIGINAL):
        left,right=a[key],b[key]
        r=F.paired(right>=0,left>=0)
        both=(left>=0)&(right>=0)
        delta=right[both]-left[both]
        r.update(joint=int(both.sum()),onset_difference=F.range_median(delta))
        if len(delta):
            boot=np.random.default_rng(20261206).integers(len(delta),size=(10000,len(delta)))
            r["median_onset_interval"]=np.quantile(np.median(delta[boot],axis=1),[.025,.975]).tolist()
        result[key]=r
    return result


def run():
    C.verify()
    run_record=S.read(C.OUT/"runs.json")
    assert run_record["pin"]==S.sha(C.PIN)
    with np.load(W.OUT/"four.npz") as f:
        prefixes=P.classify(f["states"][:,L.AGE,1,:-1])
    with np.load(R.PARENT) as f:
        initial=f["states"][:,1,0]
    values,metrics,ends,paired,refinements={},{},{},{},{}
    history_rows=[]
    for lv,level in enumerate(R.LEVELS):
        for arm in C.ARMS:
            key=f"{arm}_{level}"
            if arm not in C.REFERENCES:
                assert S.sha(C.data_path(arm,lv))==run_record["cases"][key]["sha256"]
            values[key],m,ends[key],handoff=score_arm(arm,lv,prefixes[lv],initial[lv])
            metrics[key]=m
            if lv==0:
                for h in W.HISTORIES:
                    row=dict(arm=arm,history=int(h),handoff_hour=float(handoff[h]))
                    row.update({k:int(m[k][h]) for k in (*F.EVENTS,"any_pre","any_post","any_first_pre",
                               "any_first_post","any_first_straddles","original_pre","original_post")})
                    history_rows.append(row)
        paired[level]={f"{b}_minus_{a}":compare(metrics[f"{a}_{level}"],metrics[f"{b}_{level}"]) for a,b in PAIRS}
    flags={}
    for arm in C.ARMS:
        a,b=(metrics[f"{arm}_{level}"] for level in R.LEVELS)
        flips={}
        for k in F.EVENTS:
            flips[k]=int((F.occurred(k,a[k])!=F.occurred(k,b[k])).sum())
        for k in ("any_post","original_post"):
            flips[k]=int((a[k]!=b[k]).sum())
        timing={}
        for k in (PRIMARY,G.ORIGINAL,"any_first"):
            both=(a[k]>=0)&(b[k]>=0)
            timing[k]=F.range_median(np.abs(a[k][both]-b[k][both]))
        ndiff=int((ends[f"{arm}_fine"]!=ends[f"{arm}_coarse"]).sum())
        refinements[arm]=dict(flips=flips,endpoint_cell_disagreements=ndiff,absolute_onset_differences=timing)
        issues=[k for k,v in flips.items() if v>2]
        if ndiff>0.03*48*16:
            issues.append("endpoint_cell_disagreements")
        if issues:
            flags[arm]=issues
    out=C.OUT/"histories.csv"
    with out.open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=history_rows[0])
        writer.writeheader()
        writer.writerows(history_rows)
    S.write(C.OUT/"assessment.json",dict(arms=values,contrasts=paired,refinements=refinements,flags=flags,
                                          runs=run_record,table_sha256=S.sha(out)))
    print("Independent window checks completed. Refinement flags:",flags,flush=True)


if __name__=="__main__":
    run()
