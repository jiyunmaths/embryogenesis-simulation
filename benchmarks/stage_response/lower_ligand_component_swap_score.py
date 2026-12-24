"""Score transfer of donor outcomes, recipient sensitivity and frozen forecasts."""
import csv
import gzip
import numpy as np

from benchmarks.stage_response import lower_ligand_component_swap as s

NAMES=("NANOG","GATA6","double_positive","other","drifting","variable")


def records(panel):
    with np.load(s.path(panel)) as z:
        d={k:z[k] for k in z.files}
    with np.load(s.OUT/f"{panel}.npz") as z:
        result={k:z[k] for k in z.files}
    rc,don,arm=d["recipient"],d["donor"],d["arm"]
    unique_pairs=len(np.unique(d["pair"][arm<4]))
    assert unique_pairs==171 and np.all(d["ligand"]==d["ligand"][0])
    y=result["marker"]
    np.testing.assert_array_equal(s.previous.classify(result["bands"][-25:],result["drift"]),y)
    # Validate component identity, both members of each reciprocal pairing, and full-state routing.
    for k in range(6):
        m=arm==k
        for i in range(4):
            expected=don if k in (i,4) else rc
            np.testing.assert_array_equal(d["x"][m,i],d["native_x"][expected[m],i])
        if k<5:
            lo=m&(d["origin"][rc]==2)
            hi=m&(d["origin"][rc]==0)
            np.testing.assert_array_equal(d["pair"][lo],d["pair"][hi])
            np.testing.assert_array_equal(rc[lo],don[hi])
            np.testing.assert_array_equal(rc[hi],don[lo])
            assert len(set(zip(rc[lo],don[lo],strict=True)))==unique_pairs
    return d,result


def write_table(path,rows):
    with path.open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def frequency(labels):
    return {name:int((labels==i).sum()) for i,name in enumerate(NAMES) if (labels==i).any()}


def analyze(d,result):
    arm,rc,don,origin,forecast=[d[k] for k in ("arm","recipient","donor","origin","forecast")]
    y=result["marker"]
    correct=(y==forecast)
    single=arm<4
    always=(result["bands"]==2).all(axis=0)
    out=dict(assignment_count=len(y),fixed_ligand=float(d["ligand"][0]),outcomes=frequency(y[single]),
             forecasts=frequency(forecast[single]),correct=int((single&correct).sum()),
             dp_continuous=int((single&(y==2)&always).sum()),control_error=float(result["control_error"]),
             components={})
    rows=[]
    for k,name in enumerate(s.COMPONENTS[:4]):
        group={}
        flags=[]
        for original,direction in [(2,"gain_NANOG"),(0,"lose_NANOG")]:
            rows_mask=(arm==k)&(origin[rc]==original)
            target=origin[don[rows_mask]]
            transferred=y[rows_mask]==target
            flags.append(transferred[np.argsort(d["pair"][rows_mask])])
            counts=[]
            for i in np.unique(rc[rows_mask]):
                m=rows_mask&(rc==i)
                n=int((m&(y==origin[don])).sum())
                counts.append(n)
                rows.append(dict(component=name,direction=direction,recipient_history=int(d["histories"][i]),
                                 recipient_cell=int(d["cells"][i]),partner_count=int(m.sum()),donor_endpoint=n,
                                 correctly_forecast=int((m&correct).sum())))
            group[direction]=dict(total=int(rows_mask.sum()),donor_endpoint=int(transferred.sum()),
                outcomes=frequency(y[rows_mask]),forecasts=frequency(forecast[rows_mask]),
                predicted_correct=int(correct[rows_mask].sum()),eligible_recipients=len(counts),
                responding_recipients=sum(n>0 for n in counts),
                every_donor=sum(n==int(rows_mask.sum())//len(counts) for n in counts),
                min_median_max=np.quantile(counts,[0,.5,1]).tolist())
        a,b=flags
        group["pairs"]=dict(both=int((a&b).sum()),gain_only=int((a&~b).sum()),
                            loss_only=int((b&~a).sum()),neither=int((~a&~b).sum()))
        out["components"][name]=group
    out["native_ranges"]={}
    for val,name in ((0,"recovered"),(2,"false_positive")):
        x=d["native_x"][origin==val]
        out["native_ranges"][name]=dict(zip(s.parent.LABELS,np.column_stack((x.min(0),x.max(0))).tolist(),strict=True))
    for subset,m in (("native_false_positive",(arm==5)&(origin[rc]==2)),("single",single)):
        ds=d["distance"][m]
        out[subset+"_class_distance"]=dict(NANOG=np.quantile(ds[:,0],[0,.5,1]).tolist(),
                double_positive=np.quantile(ds[:,1],[0,.5,1]).tolist(),
                dp_minus_nanog_margin=np.quantile(ds[:,1]-ds[:,0],[0,.5,1]).tolist())
    return out,rows


def score():
    s.parent.check(s.PIN)
    s.parent.check(s.OUT/"run.json")
    assert s.read(s.OUT/"run.json")["registration"]==s.p.digest(s.PIN)
    panels={k:records(k) for k in s.PANELS}
    d,result=panels["fine"]
    summary,rows=analyze(d,result)
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    write_table(s.REVIEW/"recipients.csv",rows)
    src=[dict(history=int(h),cell=int(c),source_outcome=NAMES[y],**dict(zip(s.parent.LABELS,x.tolist(),strict=True)))
         for h,c,y,x in zip(d["histories"],d["cells"],d["origin"],d["native_x"],strict=True)]
    write_table(s.REVIEW/"source_cells.csv",src)
    summary["audits"]={}
    for panel in ("fine_rk45","coarse"):
        alt,r=panels[panel]
        for k in ("histories","cells","recipient","donor","origin","pair","arm"):
            np.testing.assert_array_equal(d[k],alt[k])
        m=d["arm"]<4
        mismatch=m&(r["marker"]!=result["marker"])
        summary["audits"][panel]=dict(endpoint_changes=int(mismatch.sum()),
                     changed_by_component={name:int((mismatch&(d["arm"]==k)).sum())
                                           for k,name in enumerate(s.parent.LABELS)},
                     forecast_changes=int((m&(d["forecast"]!=alt["forecast"])).sum()),
                     changed_hourly_band_rows=int(np.count_nonzero(np.any(r["bands"]!=result["bands"],axis=0)&m)),
                     max_normalized_endpoint_difference=float(np.max(abs(r["endpoint"]-result["endpoint"])/s.p.BOUNDS)),
                     control_error=float(r["control_error"]),components=analyze(alt,r)[0]["components"])
    with gzip.open(s.REVIEW/"swaps.csv.gz","xt",newline="") as f:
        w=csv.writer(f)
        w.writerow(["pair","component","recipient_history","recipient_cell","donor_history","donor_cell",
                    "recipient_native","donor_native","frozen_forecast","observed","always_double_positive",
                    "coarse_forecast","coarse_observed","distance_to_NANOG","distance_to_double_positive",
                    *s.parent.LABELS])
        always=(result["bands"]==2).all(axis=0)
        for i in np.flatnonzero(d["arm"]<4):
            a,b=d["recipient"][i],d["donor"][i]
            w.writerow([d["pair"][i],s.COMPONENTS[d["arm"][i]],d["histories"][a],d["cells"][a],
                        d["histories"][b],d["cells"][b],NAMES[d["origin"][a]],NAMES[d["origin"][b]],
                        NAMES[d["forecast"][i]],NAMES[result["marker"][i]],bool(always[i]),
                        NAMES[panels["coarse"][0]["forecast"][i]],NAMES[panels["coarse"][1]["marker"][i]],
                        *d["distance"][i],*d["x"][i]])
    s.p.write_json(s.REVIEW/"assessment.json",summary)


if __name__=="__main__":
    score()
