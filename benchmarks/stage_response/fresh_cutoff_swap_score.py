"""Score both precomputed forecasts on the fresh reciprocal swaps."""
import csv
import gzip

import numpy as np

from benchmarks.stage_response import fresh_cutoff_swap as s

LABELS = ("NANOG", "GATA6", "double_positive", "other", "drifting", "variable")


def load_design(level):
    with np.load(s.design_path(level)) as z:
        return {name:z[name] for name in z.files}


def counts(y):
    return {name:int(np.count_nonzero(y==k)) for k,name in enumerate(LABELS)}


def rates(guess, truth, pair_ids):
    correct = guess == truth
    directed = np.unique(pair_ids,axis=0)
    per_pair = [float(correct[np.all(pair_ids==pair,axis=1)].mean()) for pair in directed]
    return dict(correct=int(correct.sum()), total=len(truth),
                equal_pair_accuracy=float(np.mean(per_pair)) if per_pair else None,
                perfect_directed_pairs=sum(value==1. for value in per_pair))


def describe(design, y, keep):
    joint = design["joint"][keep]
    cutoff = design["cutoff"][keep]
    truth = y[keep]
    pairs = np.column_stack((design["state_history"][keep],design["donor_history"][keep]))
    return dict(rows=len(truth),outcomes=counts(truth),joint=rates(joint,truth,pairs),
                cutoff=rates(cutoff,truth,pairs),histories=np.unique(pairs).tolist(),
                directed_pairs=len(np.unique(pairs,axis=0)),
                unordered_pairs=len(np.unique(np.sort(pairs,axis=1),axis=0)))


def breakdown(design, y, inside):
    j,c = design["joint"],design["cutoff"]
    conflict = inside & (j!=c)
    groups = {"all":inside,"agree":inside&(j==c),"disagree":conflict,
              "joint_NANOG":conflict&(j==0),"joint_double_positive":conflict&(j==2)}
    result = {name:describe(design,y,keep) for name,keep in groups.items()}
    result["leave_history_out"] = {}
    for history in result["disagree"]["histories"]:
        keep = conflict & (design["state_history"]!=history) & (design["donor_history"]!=history)
        row = describe(design,y,keep)
        result["leave_history_out"][str(history)] = [row["rows"],row["joint"]["equal_pair_accuracy"]]
    ds = design["training_distance"][conflict]
    result["training_distance_min_median_max"] = np.quantile(ds,[0,.5,1]).tolist() if len(ds) else []
    return result


def scopes(design):
    swap = ~design["native"]
    return {"primary":swap&design["near"],"expanded":swap}


def validate_design(d):
    state = list(zip(d["state_history"].tolist(),d["state_cell"].tolist(),strict=True))
    donor = list(zip(d["donor_history"].tolist(),d["donor_cell"].tolist(),strict=True))
    native = {a:(d["feature"][i,:4],d["feature"][i,4]) for i,(a,b) in enumerate(zip(state,donor,strict=True)) if a==b}
    keys = set(zip(state,donor,strict=True))
    assert keys=={(a,b) for b,a in keys} and len(keys)==len(state)
    for i,(a,b) in enumerate(zip(state,donor,strict=True)):
        assert np.array_equal(d["feature"][i,:4],native[a][0])
        assert d["feature"][i,4]==native[b][1]
        assert d["native"][i]==(a==b) and (a==b or a[0]!=b[0])
    np.testing.assert_array_equal(d["joint"],s.parent.predict(d["feature"],15,True))
    np.testing.assert_array_equal(d["cutoff"],np.where(d["feature"][:,4]<=s.read(s.PIN)["cutoff"],0,2))


def save_csv(filename,fields,rows):
    with (s.REVIEW/filename).open("x",newline="") as file:
        writer = csv.DictWriter(file,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def score():
    s.parent.check(s.PIN)
    manifest = s.read(s.OUT/"run.json")
    assert manifest["registration"]==s.p.digest(s.PIN)
    for name,digest in manifest["hashes"].items():
        assert s.p.digest(s.OUT/name)==digest
    s.REVIEW.mkdir(exist_ok=True,parents=True)
    fine, coarse = load_design("fine"),load_design("coarse")
    validate_design(fine)
    validate_design(coarse)
    marker,endpoint,native_error = {},{},{}
    for panel in s.PANELS:
        with np.load(s.OUT/f"{panel}.npz") as z:
            marker[panel] = z["marker"]
            endpoint[panel] = z["endpoint"]
            native_error[panel] = float(z["native_error"])
            assert np.isin(marker[panel],range(len(LABELS))).all()
    summary = {"native_max_normalized_error":native_error,
               "panels":{},"clock":{},"solver":{},
               "registration_hash":s.p.digest(s.PIN)}
    for panel,design in (("fine",fine),("coarse",coarse)):
        summary["panels"][panel]={name:breakdown(design,marker[panel],keep) for name,keep in scopes(design).items()}
        summary["panels"][panel]["native_controls"]=describe(design,marker[panel],design["native"])
    ix = coarse["fine_row"]
    for field in ("state_history","state_cell","donor_history","donor_cell","near","native"):
        np.testing.assert_array_equal(coarse[field],fine[field][ix])
    for name,keep in scopes(fine).items():
        qual = keep[ix]
        orig_conflict = qual & (fine["joint"][ix]!=fine["cutoff"][ix])
        changed = marker["fine"][ix]!=marker["coarse"]
        new_disagreement = coarse["joint"]!=coarse["cutoff"]
        summary["clock"][name] = dict(paired_rows=int(qual.sum()),lost_rows=int(keep.sum()-qual.sum()),
            endpoint_changes=int((changed&qual).sum()),fine_disagreements=int(orig_conflict.sum()),
            changes_among_fine_disagreements=int((changed&orig_conflict).sum()),
            disagreements_on_both=int((orig_conflict&new_disagreement).sum()),
            coarse_rescored_full_correct_on_fine_disagreements=int((orig_conflict&(coarse["joint"]==marker["coarse"])).sum()),
            joint_forecast_changes=int((qual&(fine["joint"][ix]!=coarse["joint"])).sum()),
            cutoff_forecast_changes=int((qual&(fine["cutoff"][ix]!=coarse["cutoff"])).sum()))
        solver_delta = abs(endpoint["fine"]-endpoint["fine_rk45"])/s.p.BOUNDS
        summary["solver"][name]=dict(class_mismatches=int(np.sum((marker["fine"]!=marker["fine_rk45"])&keep)),
                                    max_normalized_endpoint_difference=float(np.max(solver_delta[keep])))
    threshold = s.read(s.PIN)
    gap,cutoff=threshold["gap"],threshold["cutoff"]
    coarse_distance=np.maximum(abs(coarse["feature"][:,4]-cutoff), abs(coarse["native_ligand"]-cutoff))
    for name,radius in (("primary",gap),("expanded",2*gap)):
        selected = scopes(fine)[name][ix]
        summary["clock"][name]["paired_rows_outside_coarse_window"]=int((selected & (coarse_distance>radius)).sum())

    y=marker["fine"]
    inverse=np.full(len(y),-1)
    inverse[ix]=np.arange(len(ix))
    conflicts=fine["joint"]!=fine["cutoff"]
    fields=["scope","state_history","state_cell","state_GATA6","state_NANOG","state_receptor","state_ERK",
            "native_ligand","ligand_history","ligand_cell","assigned_ligand","joint_forecast",
            "cutoff_forecast","observed","coarse_observed","coarse_joint","coarse_cutoff"]
    primary_rows=[]
    with gzip.open(s.REVIEW/"swaps.csv.gz","xt",newline="") as file:
        writer=csv.writer(file)
        writer.writerow(fields)
        for i in np.flatnonzero(~fine["native"]):
            k=inverse[i]
            audited=[LABELS[v[k]] for v in (marker["coarse"],coarse["joint"],coarse["cutoff"])] if k>=0 else [""]*3
            row=["primary" if fine["near"][i] else "expanded_only",fine["state_history"][i],fine["state_cell"][i],
                 *fine["feature"][i,:4],fine["native_ligand"][i],fine["donor_history"][i],fine["donor_cell"][i],
                 fine["feature"][i,4],LABELS[fine["joint"][i]],LABELS[fine["cutoff"][i]],LABELS[y[i]],*audited]
            writer.writerow(row)
            if fine["near"][i] and conflicts[i]:
                primary_rows.append(dict(zip(fields,row,strict=True)))
    save_csv("primary_disagreements.csv",fields,primary_rows)
    rows=[]
    for name,scope in scopes(fine).items():
        pair_keys=np.column_stack((fine["state_history"],fine["donor_history"]))
        for h,d in np.unique(pair_keys[scope],axis=0):
            keep=scope&(fine["state_history"]==h)&(fine["donor_history"]==d)
            contested=keep&conflicts
            rows.append(dict(scope=name,state_history=h,ligand_history=d,assignments=int(keep.sum()),
                       disagreements=int(contested.sum()),recoveries_in_disagreements=int((contested&(y==0)).sum()),
                       joint_correct_in_disagreements=int((contested&(y==fine["joint"])).sum()),
                       cutoff_correct_in_disagreements=int((contested&(y==fine["cutoff"])).sum())))
    save_csv("history_pairs.csv",list(rows[0]),rows)
    s.p.write_json(s.REVIEW/"assessment.json",summary)


if __name__ == "__main__":
    score()
