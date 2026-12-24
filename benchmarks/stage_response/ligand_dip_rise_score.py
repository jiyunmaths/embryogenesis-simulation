"""Score stable same-cell episodes and paired dip/rise contrasts across histories."""
import csv
from itertools import combinations

import numpy as np

from benchmarks.stage_response import ligand_dip_rise as D
from benchmarks.stage_response import four_change_recovery_ligand_score as F

R, L, W, S = D.R, D.L, D.W, D.S
Q, P = F.Q, F.P
PRIMARY = "any_first_durable_start"
ORIGINAL = "original_first_durable_start"


def summarize_arm(arm, lv, prefix, initial):
    level = R.LEVELS[lv]
    path = D.OUT/f"{arm}_{level}.npz"
    with np.load(path) as f:
        for key, expected in [("histories", W.HISTORIES), ("cells", W.CELLS), ("hours", L.HOURS)]:
            np.testing.assert_array_equal(f[key],expected)
        states = f["states"]
        np.testing.assert_array_equal(states[0], initial)
        new = P.classify(states)
        ligand = f["ligand"]
        trough, split = f["trough_step"], f["crossing_step"]
    steps = (R.TICKS-R.TICKS[0])*(2-lv)
    source = np.load(R.OUT/f"driver_{level}.npy", mmap_mode="r")
    expected = np.broadcast_to(source[0],ligand.shape).copy()
    before = steps[:,None] < split
    take = {"flat":np.zeros_like(before),"dip":before,"rise":~before,"sequence":np.ones_like(before)}[arm]
    expected[take] = source[steps][take]
    np.testing.assert_array_equal(ligand,expected)
    series = np.concatenate((prefix,new),axis=0)
    tags = series[0]
    assert not Q.group([new[0]==i for i in (0,1)]).any()
    metrics = Q.history_metrics(series,tags)
    Q.independent_history_check(series,tags,metrics)
    events = Q.summarize(metrics)
    landmarks = {}
    for hour in L.LANDMARKS:
        endpoint = series[hour]
        dest = np.array([np.bincount(endpoint[tags==i],minlength=4) for i in range(4)])
        landmarks[hour]=dict(any=int(Q.group([endpoint==i for i in (0,1)]).sum()),
                             original=int(Q.group([(endpoint==i)&(tags==i) for i in (0,1)]).sum()),
                             destinations=dest.tolist(),cells=dest.sum(axis=0).tolist())
    if arm in ("flat","sequence"):
        parent = "fixed72" if arm=="flat" else "replay"
        entry = S.read(R.OUT/"assessment.json")["conditions"][f"{parent}_{level}"]
        assert events==entry["events"]
    dt = (W.H.FINE,W.COARSE)[lv]
    split_hours=(R.TICKS[0]*W.COARSE - W.START[40]*W.COARSE + split*dt)*W.CLOCK
    trough_hours=split_hours-(split-trough)*dt*W.CLOCK
    return dict(events=events,landmarks=landmarks,
                trough_hours=F.range_median(trough_hours),split_hours=F.range_median(split_hours)), metrics, new[-1], split_hours


def paired_contrasts(metrics):
    results = {}
    for first,second in combinations(D.ARMS,2):
        a,b = metrics[first],metrics[second]
        contrasts={}
        for key in (PRIMARY,ORIGINAL):
            pair=F.paired(b[key]>=0,a[key]>=0)
            common=(a[key]>=0)&(b[key]>=0)
            delays=b[key][common]-a[key][common]
            pair.update(joint_responders=int(common.sum()), paired_onset_delta=F.range_median(delays))
            if len(delays):
                boot=np.random.default_rng(20261205).integers(len(delays),size=(10000,len(delays)))
                pair["median_onset_delta_interval"]=np.quantile(np.median(delays[boot],axis=1),[.025,.975]).tolist()
            contrasts[key]=pair
        results[f"{second}_minus_{first}"]=contrasts
    difference={}
    for key in (PRIMARY,ORIGINAL):
        flat,dip,rise,sequence=[(metrics[a][key]>=0).astype(int) for a in D.ARMS]
        effect=sequence-rise-dip+flat
        difference[key]=dict(estimate=float(effect.mean()),
                             interval=np.quantile(effect[P.BOOT].mean(axis=1),[.025,.975]).tolist())
    return dict(pairs=results,interaction=difference)


def run():
    D.verify()
    runs=S.read(D.OUT/"runs.json")
    assert runs["pin"]==S.sha(D.PIN)
    with np.load(W.OUT/"four.npz") as parent:
        old=P.classify(parent["states"][:,L.AGE,1,:-1])
    with np.load(R.PARENT) as parent:
        starts=parent["states"][:,1,0]
    values,metrics,ends,contrasts={}, {}, {}, {}
    history_rows=[]
    for lv,level in enumerate(R.LEVELS):
        metrics[level]={}
        for arm in D.ARMS:
            name=f"{arm}_{level}"
            assert runs["cases"][name]["sha256"]==S.sha(D.OUT/f"{name}.npz")
            values[name],m,ends[name],split=summarize_arm(arm,lv,old[lv],starts[lv])
            metrics[level][arm]=m
            if lv==0:
                for h in W.HISTORIES:
                    history_rows.append(dict(condition=arm,history=int(h),split_hour=float(split[h]),
                                             **{k:int(m[k][h]) for k in F.EVENTS}))
        contrasts[level]=paired_contrasts(metrics[level])
    refinements,flags={},[]
    for arm in D.ARMS:
        a,b=(metrics[level][arm] for level in R.LEVELS)
        flips={k:int((F.occurred(k,a[k])!=F.occurred(k,b[k])).sum()) for k in F.EVENTS}
        timing={}
        for k in ("any_first","original_first",PRIMARY,ORIGINAL):
            common=(a[k]>=0)&(b[k]>=0)
            timing[k]=F.range_median(np.abs(a[k][common]-b[k][common]))
        endpoint_difference=int((ends[f"{arm}_fine"]!=ends[f"{arm}_coarse"]).sum())
        if max(flips.values())>2 or endpoint_difference/(48*16)>.03:
            flags.append(arm)
        refinements[arm]=dict(flips=flips,absolute_onset_differences=timing,endpoint_class_disagreements=endpoint_difference)
    table=D.OUT/"histories.csv"
    with table.open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=history_rows[0])
        writer.writeheader()
        writer.writerows(history_rows)
    S.write(D.OUT/"assessment.json",dict(arms=values,contrasts=contrasts,refinements=refinements,flags=flags,
                                          runs=runs,history_table_sha256=S.sha(table)))
    print("Completed independent sliding-window checks. Refinement flags:",flags,flush=True)


if __name__=="__main__":
    run()
