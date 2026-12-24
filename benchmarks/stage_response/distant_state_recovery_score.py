"""Report predeclared accuracy, class recovery and numerical sensitivity by preparation."""
import csv
import gzip

import numpy as np

from benchmarks.stage_response import distant_state_recovery as s
from benchmarks.stage_response import distant_state_persistence as hourly

NAMES = ("NANOG","GATA6","double_positive","other","drifting","variable")
LEVELS = ("below","cutoff","above")
BANDS = ((0.,.01),(.01,.1),(.1,.5),(.5,np.inf))


def load(path):
    with np.load(path) as z:
        return {k:z[k] for k in z.files}


def count(values):
    return {label:int((values==k).sum()) for k,label in enumerate(NAMES) if (values==k).any()}


def metrics(pred, obs, history):
    match = pred==obs
    recalls = [float(match[obs==k].mean()) if (obs==k).any() else None for k in (0,2)]
    rates = [float(match[history==h].mean()) for h in np.unique(history)]
    return dict(correct=int(match.sum()),accuracy=float(match.mean()) if len(obs) else None,
                nanog_recall=recalls[0],dp_recall=recalls[1],
                balanced_accuracy=float(np.mean(recalls)) if None not in recalls else None,
                equal_history_accuracy=float(np.mean(rates)) if rates else None,
                histories_with_error=sum(r<1 for r in rates),
                observed_NANOG_predicted_NANOG=int(((obs==0)&(pred==0)).sum()),
                observed_DP_predicted_DP=int(((obs==2)&(pred==2)).sum()),
                observed_DP_predicted_NANOG=int(((obs==2)&(pred==0)).sum()),
                observed_NANOG_predicted_DP=int(((obs==0)&(pred==2)).sum()))


def summary(d,y,q):
    truth=y[q]
    h=d["history"][q]
    res=dict(cases=len(h),histories=len(np.unique(h)),observed=count(truth),
             distance_min_med_max=np.quantile(d["d4"][q],[0,.5,1]).tolist() if len(h) else [])
    for name in ("joint","cutoff"):
        res[name]=metrics(d[name][q],truth,h)
    res["always_NANOG_correct"]=int((truth==0).sum())
    res["always_DP_correct"]=int((truth==2).sum())
    return res


def distance_check(d):
    # Independently find the nearest intracellular training state without a tree.
    with np.load(s.parent.OUT/"training.npz") as z:
        train = np.unique(z["x"][:,:4],axis=0)
    scale=np.ptp(train,axis=0)
    distances=[]
    for x in np.array_split(d["x"],10):
        squared=np.square((x[:,None,:]-train)/scale).sum(axis=2)
        distances.extend(np.sqrt(squared.min(axis=1)))
    np.testing.assert_allclose(distances,d["d4"],rtol=1e-10,atol=1e-13)
    np.testing.assert_array_equal(d["joint"],s.parent.predict(np.column_stack((d["x"],d["ligand"])),15,True))
    np.testing.assert_array_equal(d["primary"],(d["route"]!=0)&(d["level"]==1)&(d["ready"]==2)&(d["d4"]>=s.FAR))


def paired(ref,r,alternate,a):
    def keys(d):
        return list(zip(d["history"],d["cell"],d["level"],d["arm"],strict=True))
    other={key:i for i,key in enumerate(keys(alternate))}
    k=keys(ref)
    ix=np.array([i for i,key in enumerate(k) if key in other])
    jx=np.array([other[k[i]] for i in ix])
    assert len(other)==len(a) and len(set(k))==len(r)
    q=ref["primary"][ix]
    disagree=r[ix]!=a[jx]
    return dict(common=len(ix),fine_missing=len(r)-len(ix),alternative_missing=len(a)-len(jx),
                ready_changes=int((ref["ready"][ix]!=alternate["ready"][jx]).sum()),
                primary_membership_changes=int((q!=alternate["primary"][jx]).sum()),
                primary_outcomes_changed=int((q&disagree).sum()),
                outcome_changes=int(disagree.sum()),
                primary_prediction_changes=int((q&(ref["joint"][ix]!=alternate["joint"][jx])).sum()),
                max_prepared_state_difference=float(np.max(abs(ref["x"][ix]-alternate["x"][jx])/s.p.BOUNDS)),
                primary_rescored=summary(alternate,a,np.isin(np.arange(len(a)),jx[q])))


def table(path,rows):
    with path.open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def score():
    s.parent.check(s.PIN)
    s.parent.check(s.FORECAST)
    s.parent.check(s.OUT/"run.json")
    s.parent.check(hourly.PIN)
    s.parent.check(s.OUT/"hourly.json")
    assert s.read(s.OUT/"run.json")["forecast"]==s.p.digest(s.FORECAST)
    assert s.read(s.OUT/"hourly.json")["rule"]==s.p.digest(hourly.PIN)
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    panels={k:load(s.OUT/f"forecast_{k}.npz") for k in s.PANELS}
    obs={k:load(s.OUT/f"outcomes_{k}.npz") for k in s.PANELS}
    for k,d in panels.items():
        distance_check(d)
    d=panels["fine"]
    y=obs["fine"]["marker"]
    far=(d["d4"]>=s.FAR)
    use=(d["route"]!=0)&(d["ready"]==2)
    q=d["primary"]
    center=d["level"]==1
    with np.load(s.prior.design_path("fine")) as z, np.load(s.parent.OUT/"training.npz") as tr:
        old_max=float(s.distances(z["feature"],tr["x"])[0].max())
        tr_min,tr_max=tr["x"][:,:4].min(0),tr["x"][:,:4].max(0)
    out=dict(primary=summary(d,y,q),controlled_histories=len(np.unique(d["history"])),
             previous_max_state_distance=old_max,
             primary_outside_training_coordinate_ranges=int(np.any((d["x"][q]<tr_min)|(d["x"][q]>tr_max),axis=1).sum()),
             eligible_all_clamps=int((d["ready"]==2).sum()),center_attempted=int((center&(d["route"]!=0)).sum()),
             center_preparation_status=count(d["ready"][center&(d["route"]!=0)]),
             by_level={},center_distance={},center_route={},center_amplitude={},
             quiet_controls=s.read(s.OUT/"run.json")["controls"])
    for i,level in enumerate(LEVELS):
        sub=d["level"]==i
        out["by_level"][level]=dict(ligand=float(np.unique(d["ligand"][sub]).item()),
                                    distant=summary(d,y,sub&use&far),sham=summary(d,y,sub&(d["route"]==0)&(d["ready"]==2)))
    for lo,hi in BANDS:
        out["center_distance"][f"{lo:g} to {hi:g}"]=summary(d,y,use&center&(d["d4"]>=lo)&(d["d4"]<hi))
    for i,name in enumerate(s.ROUTES[1:],1):
        out["center_route"][name]=summary(d,y,q&(d["route"]==i))
    for delta in (-.08,-.03,.03,.08):
        out["center_amplitude"][str(delta)]=summary(d,y,q&(d["delta"]==delta))
    out["audits"]={k:paired(d,y,panels[k],obs[k]["marker"]) for k in ("fine_rk45","coarse")}
    hourly_data=load(s.OUT/"hourly_fine.npz")
    exit_hour=np.full(len(y),-2)
    np.testing.assert_array_equal(hourly_data["index"],np.flatnonzero(d["ready"]==2))
    exit_hour[hourly_data["index"]]=hourly_data["first_exit"]
    out["hourly"]=dict(checked=len(hourly_data["index"]),primary_DP=int((q&(y==2)).sum()),
             primary_DP_always_in_band=int((q&(y==2)&(exit_hour==-1)).sum()),
             primary_other_with_exit=int((q&(y!=2)&(exit_hour>=0)).sum()),
             max_endpoint_error=float(hourly_data["endpoint_error"]))
    case_rows=[]
    for i in range(len(y)):
        row=dict(history=int(d["history"][i]),cell=int(d["cell"][i]),clamp=LEVELS[d["level"][i]],
                 ligand=float(d["ligand"][i]),conditioning=s.ROUTES[d["route"][i]],fractional_change=float(d["delta"][i]),
                 qualified_state=NAMES[d["ready"][i]],distance4=float(d["d4"][i]),distance5=float(d["d5"][i]),
                 primary=bool(q[i]),full_forecast=NAMES[d["joint"][i]],cutoff_forecast=NAMES[d["cutoff"][i]],
                 observed=NAMES[y[i]],first_hour_outside_DP=int(exit_hour[i]))
        row.update(zip(s.parent.LABELS,map(float,d["x"][i]),strict=True))
        case_rows.append(row)
    with gzip.open(s.REVIEW/"assignments.csv.gz","xt",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(case_rows[0]))
        w.writeheader()
        w.writerows(case_rows)
    errors=[r for r in case_rows if r["primary"] and r["full_forecast"]!=r["observed"]]
    if errors:
        table(s.REVIEW/"primary_errors.csv",errors)
    history_rows=[]
    for h in np.unique(d["history"]):
        sub=q&(d["history"]==h)
        row=dict(history=int(h),cell=int(np.unique(d["cell"][sub]).item()),challenges=int(sub.sum()))
        row.update({k:v for k,v in metrics(d["joint"][sub],y[sub],d["history"][sub]).items()
                    if k in ("correct","observed_NANOG_predicted_NANOG","observed_DP_predicted_DP",
                             "observed_DP_predicted_NANOG","observed_NANOG_predicted_DP")})
        history_rows.append(row)
    table(s.REVIEW/"histories.csv",history_rows)
    s.p.write_json(s.REVIEW/"assessment.json",out)


if __name__=="__main__":
    score()
