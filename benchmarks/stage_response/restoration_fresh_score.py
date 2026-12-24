"""Score the archived component interventions and independent validation by preparation."""
import csv
from collections import Counter

import numpy as np

from benchmarks.stage_response import restoration_fresh_validation as fresh

s=fresh.study
p=s.p
read=s.cross.read
NAMES=["NANOG","GATA6","double_positive","other","drifting","variable"]
ARMS=["restore_quiet","restore_noise","sham_quiet","sham_noise"]
TISSUE=["pulse_quiet","pulse_noise","sham_quiet","sham_noise"]
MODELS=["cell_and_ligand","cell_only","ligand_only","all_double_positive"]


def counts(c):
    return {name:int(np.sum(c==i)) for i,name in enumerate(NAMES) if np.any(c==i)}


def csv_write(name, rows):
    with (s.REVIEW/name).open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fraction(x):
    return float(np.mean(x)) if len(x) else None


def forecast_score(value,guess,h):
    hs=np.unique(h)
    return dict(correct=int((value==guess).sum()),total=len(h),accuracy=fraction(value==guess),
                mean_history_accuracy=fraction([np.mean(value[h==k]==guess[h==k]) for k in hs]),
                histories_all_correct=sum(bool(np.all(value[h==k]==guess[h==k])) for k in hs),
                correct_by_actual={NAMES[i]:[int(np.sum((value==i)&(guess==i))),int(np.sum(value==i))]
                                   for i in np.unique(value)})


def score():
    s.check(fresh.PIN)
    s.check(s.FORECAST)
    manifest=read(s.OUT/"run.json")
    assert manifest["registration"]==p.digest(fresh.PIN)
    for name,key in manifest["hashes"].items():
        assert p.digest(s.OUT/name)==key
    s.REVIEW.mkdir(exist_ok=True,parents=True)
    summary={"audits":manifest["audits"]}
    with np.load(s.OUT/"components_fine.npz") as z:
        y,pairs=z["classes"],z["pairs"]
    errors,best=s.component_score(y)
    assert read(s.FORECAST)["selected"]==best[0]
    for panel in ("rk45","coarse"):
        with np.load(s.OUT/f"components_{panel}.npz") as z:
            assert np.array_equal(z["classes"],y) and np.array_equal(z["pairs"],pairs)
    rows=[]
    for m in range(16):
        changed=(y[:,m]!=y[:,0]).sum(1)+(y[:,15-m]!=y[:,15]).sum(1)
        missed=(y[:,m]!=y[:,15]).sum(1)+(y[:,15-m]!=y[:,0]).sum(1)
        rows.append(dict(mask=m,components="+".join(np.array(s.LABELS)[s.MASKS[m]]) or "none",
                    full_donor_mismatches=int(missed.sum()),baseline_changes=int(changed.sum()),
                    pairs_with_change=int(len(set(pairs[changed>0,0])))))
    csv_write("components.csv",rows)
    summary["components"]=dict(primary_pairs=4,matched_targets=len(y),interventions=int(y.size),
                   best=best,single_changes=[rows[m] for m in [1,2,4,8]],
                   best_three_misses=min(errors[i] for i in range(16) if i.bit_count()==3))
    with np.load(s.OUT/"formation.npz") as z:
        ids,origin=z["histories"],z["origin"]
        assert np.array_equal(ids,fresh.IDS)
        formed=((origin==0).sum(-1)>=2)&((origin==1).sum(-1)>=2)
    summary["formation"]=dict(planned=len(ids),fine=int(formed[:,0].sum()),coarse=int(formed[:,1].sum()),
                fine_only=ids[formed[:,0]&~formed[:,1]].tolist(),
                coarse_only=ids[formed[:,1]&~formed[:,0]].tolist())
    target_rows,history_rows=[],[]
    focal_keys=[]
    summary["focal"]={}
    for lv in (0,1):
        with np.load(s.OUT/f"focal_{lv}.npz") as z:
            h,c,classes,qual,fc=[z[k] for k in ("history","cell","classes","ready","forecast")]
            forecasts=[*fc,np.full(len(c),2)]
            keys=list(zip(h,c,strict=True))
            assert len(set(keys))==len(keys)
            expected={(hid,k) for i,hid in enumerate(ids) if formed[i,lv]
                      for k in np.flatnonzero(origin[i,lv]==0)}
            assert set(keys)==expected
            focal_keys.append({key:([int(i) for i in classes[:,j]],int(qual[j])) for j,key in enumerate(keys)})
            incl=qual==2
            sg=dict(targets=len(c),histories=int(len(set(h))),status_before=counts(qual),
                    switch_at_pulse=int(z["pulse_switched"].sum()),included_histories=int(len(set(h[incl]))),
                    excluded_histories=sorted(map(int,set(h[~incl]))),forecast={},
                    peak_projection_fraction=float(z["clips"].sum(0).max()/(100*fresh.noisy.STEPS/(lv+1)*len(c)*5)))
            for j,k in enumerate(MODELS):
                sg["forecast"][k]=forecast_score(classes[0,incl],forecasts[j][incl],h[incl])
            for j,k in enumerate(ARMS):
                sg[k]=dict(all_targets=counts(classes[j]),eligible_targets=counts(classes[j,incl]),
                    histories_with_any_nanog=len(set(h[incl&(classes[j]==0)])),
                    histories_all_nanog=sum(bool(np.all(classes[j,incl&(h==hid)]==0)) for hid in set(h[incl])))
            if lv==0:
                for i,(hid,cell) in enumerate(keys):
                    row=dict(history=int(hid),cell=int(cell),ligand=float(z["ligand"][i]),
                             status_before=NAMES[qual[i]],pulse_switched=bool(z["pulse_switched"][i]))
                    row.update({k:NAMES[classes[j,i]] for j,k in enumerate(ARMS)})
                    row.update({k:NAMES[forecasts[j][i]] for j,k in enumerate(MODELS)})
                    target_rows.append(row)
                for hid in sorted(set(h)):
                    q=incl&(h==hid)
                    row=dict(history=int(hid),targets=int((h==hid).sum()),eligible=int(q.sum()))
                    for j,k in enumerate(ARMS):
                        for idx,name in enumerate(NAMES):
                            row[k+"_"+name]=int(np.sum(classes[j,q]==idx))
                    history_rows.append(row)
            summary["focal"][["fine","coarse"][lv]]=sg
    a,b=focal_keys
    overlap=a.keys()&b.keys()
    joint=[k for k in overlap if a[k][1]==b[k][1]==2]
    summary["focal_clock"]=dict(common_origins=len(overlap),common_eligible=len(joint),
             distinct_common_histories=len({h for h,_ in joint}),fine_only_tags=len(a.keys()-b.keys()),
             coarse_only_tags=len(b.keys()-a.keys()),disagree={k:sum(a[key][0][j]!=b[key][0][j] for key in joint)
                                                        for j,k in enumerate(ARMS)})
    csv_write("targets.csv",target_rows)
    csv_write("histories.csv",history_rows)
    rows=[]
    with np.load(s.OUT/"tissue.npz") as z:
        h,o,cls=z["history"],z["origin"],z["classes"]
        assert np.array_equal(h,ids[formed[:,0]]) and np.array_equal(o,origin[formed[:,0],0])
        summary["whole_tissue"]={}
        for j,k in enumerate(TISSUE):
            arms=[]
            for lv in (0,1):
                c=cls[:,j,lv]
                both=((c==0).sum(1)>=2)&((c==1).sum(1)>=2)
                arms.append(dict(both_histories=int(both.sum()),total=len(h),all_cells=counts(c),
                           origins={NAMES[i]:counts(c[o==i]) for i in (0,1)},
                           mean_history_origin_recovery={NAMES[i]:float(np.mean([np.mean(row[tag==i]==i)
                                    for row,tag in zip(c,o,strict=True)])) for i in (0,1)}))
                if lv==0:
                    for n,hid in enumerate(h):
                        row=dict(history=int(hid),arm=k,both_groups=bool(both[n]))
                        for idx,name in enumerate(NAMES):
                            row[name]=int((c[n]==idx).sum())
                        for i in (0,1):
                            row[NAMES[i]+"_origin"]=int((o[n]==i).sum())
                            row[NAMES[i]+"_origin_recovered"]=int(np.sum((o[n]==i)&(c[n]==i)))
                        rows.append(row)
            summary["whole_tissue"][k]=dict(fine=arms[0],coarse=arms[1],
                         cell_mismatches=int((cls[:,j,0]!=cls[:,j,1]).sum()),
                         history_group_mismatches=sum(bool(((cv[0]==0).sum()>=2 and (cv[0]==1).sum()>=2))
                                                    !=bool(((cv[1]==0).sum()>=2 and (cv[1]==1).sum()>=2))
                                                    for cv in cls[:,j]))
        summary["whole_tissue"]["max_budget_error"]=float(z["budget"].max())
    csv_write("tissues.csv",rows)
    p.write_json(s.REVIEW/"assessment.json",summary)


if __name__=="__main__":
    score()
