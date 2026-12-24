"""Score within-pair gains in persistent double positivity and distinct recipient counts."""
import csv
import numpy as np

from benchmarks.stage_response import lower_ligand_double_swap as assay
from benchmarks.stage_response.lower_ligand_component_swap_score import frequency


def load_npz(path):
    with np.load(path) as z:
        return {k:z[k] for k in z.files}


def count_changes(old,new):
    return dict(newly=int((~old&new).sum()),retained=int((old&new).sum()),
                lost=int((old&~new).sum()),neither=int((~old&~new).sum()))


def write_table(name,rows):
    with (assay.REVIEW/name).open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def analyze(panel):
    d=load_npz(assay.design(panel))
    r=load_npz(assay.OUT/f"{panel}.npz")
    marker=assay.circuit.classify(r["bands"][-25:],r["drift"])
    np.testing.assert_array_equal(marker,r["marker"])
    persistent=(marker==2)&(r["bands"]==2).all(axis=0)
    donor=d["donor_history"]
    recipient=d["recipient_history"]
    histories=np.unique(recipient)
    per_cell=np.column_stack([persistent[:,recipient==h].sum(axis=1) for h in histories])
    with np.load(assay.single.OUT/f"{panel}.npz") as old:
        controls=old["marker"][d["single_rows"]]
    np.testing.assert_array_equal(controls[0],marker[0])
    if not (controls[1:]==0).all():
        raise ValueError("Single-transfer comparators changed")
    results=dict(controls_single_NANOG_blocked=int((controls[1]==2).sum()),
                 controls_single_receptor_blocked=int((controls[2]==2).sum()),
                 control_error=float(r["control_error"]),arms={},early_response={})
    for i,name in enumerate(assay.ARMS):
        entry=dict(outcomes=frequency(marker[i]),continuous_dp=int(persistent[i].sum()),
                   ended_dp_after_exit=int(((marker[i]==2)&~persistent[i]).sum()),
                   recipients_ever=int((per_cell[i]>0).sum()),recipients_always=int((per_cell[i]==19).sum()),
                   recipients_with_more_partners=int((per_cell[i]>per_cell[0]).sum()),
                   newly_responsive_histories=histories[(per_cell[0]==0)&(per_cell[i]>0)].tolist(),
                   paired=count_changes(persistent[0],persistent[i]),
                   forecast=frequency(d["forecast"][i]),correct=int((d["forecast"][i]==marker[i]).sum()))
        results["arms"][name]=entry
        if i:
            deltas={}
            for key in ("initial_rate","hour_one"):
                difference=r[key][i]-r[key][0]
                deltas[key]={label:np.quantile(difference[:,j],[0,.5,1]).tolist()
                             for j,label in enumerate(assay.single.parent.LABELS)}
            results["early_response"][name]=deltas
    still_open=~persistent[0]
    results["new_blocks_in_GATA6_unblocked"]=dict(
        denominator=int(still_open.sum()),both=int((still_open&persistent[1]&persistent[2]).sum()),
        NANOG_only=int((still_open&persistent[1]&~persistent[2]).sum()),
        receptor_only=int((still_open&~persistent[1]&persistent[2]).sum()),
        neither=int((still_open&~persistent[1]&~persistent[2]).sum()))
    return d,r,persistent,per_cell,results


def score():
    assay.single.parent.check(assay.PIN)
    assay.single.parent.check(assay.OUT/"run.json")
    assert assay.single.read(assay.OUT/"run.json")["registration"]==assay.p.digest(assay.PIN)
    panels={panel:analyze(panel) for panel in assay.PANELS}
    d,r,block,per_cell,_=panels["fine"]
    summary={"panels":{key:value[-1] for key,value in panels.items()},"audit":{}}
    for panel in ("coarse","fine_rk45"):
        alt,other,other_block,_,_=panels[panel]
        for key in ("pair","recipient_history","recipient_cell","donor_history","donor_cell"):
            np.testing.assert_array_equal(d[key],alt[key])
        summary["audit"][panel]={name:dict(
              changed_endpoint=int((other["marker"][i]!=r["marker"][i]).sum()),
              changed_persistence=int((other_block[i]!=block[i]).sum()),
              changed_hourly_bands=int(np.any(other["bands"][:,i]!=r["bands"][:,i],axis=0).sum()),
              changed_forecast=int((alt["forecast"][i]!=d["forecast"][i]).sum()))
              for i,name in enumerate(assay.ARMS)}
    assay.REVIEW.mkdir(parents=True,exist_ok=True)
    rows=[]
    for j,h in enumerate(np.unique(d["recipient_history"])):
        take=d["recipient_history"]==h
        assert take.sum()==19 and len(np.unique(d["donor_history"][take]))==19
        row=dict(recipient_history=int(h),cell=int(np.unique(d["recipient_cell"][take]).item()))
        row.update({name:int(per_cell[i,j]) for i,name in enumerate(assay.ARMS)})
        rows.append(row)
    write_table("recipients.csv",rows)
    rows=[]
    for j,k in enumerate(d["pair"]):
        row=dict(pair=int(k),recipient_history=int(d["recipient_history"][j]),recipient_cell=int(d["recipient_cell"][j]),
                 donor_history=int(d["donor_history"][j]),donor_cell=int(d["donor_cell"][j]))
        for i,arm in enumerate(assay.ARMS):
            row[arm+"_observed"]=next(iter(frequency(r["marker"][i,j:j+1])))
            row[arm+"_persistent_DP"]=int(block[i,j])
            row[arm+"_forecast"]=next(iter(frequency(d["forecast"][i,j:j+1])))
            row[arm+"_coarse_persistent_DP"]=int(panels["coarse"][2][i,j])
        rows.append(row)
    write_table("pairs.csv",rows)
    assay.p.write_json(assay.REVIEW/"assessment.json",summary)


if __name__=="__main__":
    score()
