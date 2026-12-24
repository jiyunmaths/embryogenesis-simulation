"""Evaluate the reciprocal cross by matched preparation, with cell-level controls."""
from collections import Counter
import csv

import numpy as np

from benchmarks.stage_response import restoration_state_ligand_cross as s
from benchmarks.stage_response.handoff_ligand_clamp_score import LABELS


def table(path,rows):
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def timing(values):
    valid=[v for v in values if v>=0]
    return dict(range=[min(valid),max(valid)] if valid else None,median=float(np.median(valid)) if valid else None,
                censored=len(values)-len(valid))


def panel_data(panel,design):
    ids,cells,ligand,_,native,checkpoint,groups=s.load_source(panel)
    mapping={(int(h),int(c)):j for j,(h,c) in enumerate(zip(ids,cells,strict=True))}
    switched=set(design["switchers"])
    expected={}
    for a in switched:
        left,right=s.indices(groups,a,design["retainers"])
        for j,k in zip(left,right,strict=True):
            expected[(int(ids[j]),int(cells[j]),int(ids[k]),int(cells[k]))]=True
            expected[(int(ids[k]),int(cells[k]),int(ids[j]),int(cells[j]))]=True
    for h,c in mapping:
        expected[h,c,h,c]=True
    records={}
    largest_diff,hourly_disagreements=0.,0
    for path in sorted(s.OUT.glob(f"{panel}_*.npz")):
        with np.load(path) as z:
            endpoints,rate,bands=z["endpoint"],z["end_rate"],z["bands"]
            assert np.array_equal(s.restoration.labels(endpoints),bands[-1])
            assert np.array_equal(z["endpoint_window"],bands[-s.restoration.WINDOW:])
            terminal=s.restoration.classify(bands[-s.restoration.WINDOW:],np.max(abs(rate),axis=-1))
            consensus=np.where(terminal[:,0]==terminal[:,1],terminal[:,0],6)
            assert np.array_equal(consensus,z["final"])
            assert np.array_equal((bands==2).all(axis=(0,2)),z["continuous_dp"])
            states=list(zip(z["state_history"].tolist(),z["state_cell"].tolist(),strict=True))
            donors=list(zip(z["ligand_history"].tolist(),z["ligand_cell"].tolist(),strict=True))
            i=[mapping[k] for k in states]
            j=[mapping[k] for k in donors]
            assert np.array_equal(z["checkpoint"],checkpoint[i]) and np.array_equal(z["ligand"],ligand[j])
            np.testing.assert_allclose(s.model.target_rhs(endpoints,ligand[j,None])/s.p.BOUNDS,rate,rtol=1e-11,atol=1e-13)
            settled,dur,continuous=z["settled_final"],z["dp"],z["continuous_dp"]
            if panel=="rk45":
                with np.load(s.OUT/path.name.replace("rk45_","fine_",1)) as ref:
                    for name in ("state_history","state_cell","ligand_history","ligand_cell"):
                        assert np.array_equal(z[name],ref[name])
                    largest_diff=max(largest_diff,float(np.max(abs(endpoints-ref["endpoint"])/s.p.BOUNDS)))
                    hourly_disagreements+=int(np.sum(bands!=ref["bands"]))
            for k,((h,c),(dh,dc)) in enumerate(zip(states,donors,strict=True)):
                key=h,c,dh,dc
                assert key not in records
                arm=("S" if h in switched else "R")+("S" if dh in switched else "R")
                if h==dh:
                    assert c==dc and consensus[k]==(0 if h in switched else 2)
                records[key]=dict(panel=panel,state_history=h,state_cell=c,ligand_history=dh,ligand_cell=dc,
                                  arm=arm,ligand=float(ligand[j[k]]),final=LABELS[consensus[k]],
                                  continuous_dp=bool(continuous[k]),dp_h=int(dur[k]),settled_h=int(settled[k]))
    assert expected.keys()==records.keys()
    return records,dict(max_endpoint_error=largest_diff,disagreeing_hourly_bands=hourly_disagreements)


def counts(rows):
    return dict(n=len(rows),states=len({(r["state_history"],r["state_cell"]) for r in rows}),
                histories=len({r["state_history"] for r in rows}),endpoint=dict(Counter(r["final"] for r in rows)),
                continuous_dp=sum(r["continuous_dp"] for r in rows),settled_hours=timing([r["settled_h"] for r in rows]),
                ligand_range=[min(r["ligand"] for r in rows),max(r["ligand"] for r in rows)])


def classify_pair(sr,rs):
    outcomes=({r["final"] for r in sr},{r["final"] for r in rs})
    if outcomes==({"double_positive"},{"NANOG"}):
        return "ligand"
    if outcomes==({"NANOG"},{"double_positive"}):
        return "state"
    if outcomes==({"double_positive"},{"double_positive"}):
        return "both_switching_inputs_required"
    if outcomes==({"NANOG"},{"NANOG"}):
        return "either_switching_input_sufficient"
    return "mixed_or_other"


def summarize(records,design):
    primary={int(k):v for k,v in design["primary"].items()}
    selected=set(primary.items())
    selected_states=set(primary)|set(primary.values())
    arms={label:[] for label in ("SS","SR","RS","RR")}
    primary_arms={label:[] for label in arms}
    pair_arms={}
    for r in records.values():
        h,dh,arm=r["state_history"],r["ligand_history"],r["arm"]
        arms[arm].append(r)
        if h==dh:
            if h in selected_states:
                primary_arms[arm].append(r)
        else:
            pair=(h,dh) if arm=="SR" else (dh,h)
            pair_arms.setdefault(pair,{"SR":[],"RS":[]})[arm].append(r)
            if pair in selected:
                primary_arms[arm].append(r)
    assert set(pair_arms)=={(h,j) for h in design["switchers"] for j in design["retainers"]}
    assert all(len(rows)==27 for rows in primary_arms.values())
    pairs=[]
    for (h,j),cross in sorted(pair_arms.items()):
        a,b=cross["SR"],cross["RS"]
        assert len(a)==len(b)
        pairs.append(dict(panel=a[0]["panel"],switching_history=h,retaining_history=j,primary=(h,j) in selected,
                          classification=classify_pair(a,b),target_pairings=len(a),
                          switching_state_retaining_ligand_N=sum(r["final"]=="NANOG" for r in a),
                          switching_state_retaining_ligand_DP=sum(r["final"]=="double_positive" for r in a),
                          retaining_state_switching_ligand_N=sum(r["final"]=="NANOG" for r in b),
                          retaining_state_switching_ligand_DP=sum(r["final"]=="double_positive" for r in b)))
    return dict(primary={k:counts(rows) for k,rows in primary_arms.items()},
                sensitivity={k:counts(rows) for k,rows in arms.items()},
                primary_types=dict(Counter(r["classification"] for r in pairs if r["primary"])),
                all_pair_types=dict(Counter(r["classification"] for r in pairs))),pairs


def main():
    s.verify()
    design=s.read(s.PIN)
    manifest=s.read(s.OUT/"run.json")
    assert manifest["registration"]==s.p.digest(s.PIN)
    for filename in manifest["hashes"]:
        s.restoration.feedback.clamp.base.checked_source(s.OUT/filename,manifest["hashes"])
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    results,targets,pairs={},[],[]
    for panel in s.PANELS:
        records,audit=panel_data(panel,design)
        summary,rows=summarize(records,design)
        if panel=="fine":
            reference=records
        else:
            assert records.keys()==reference.keys()
            delta=[r["settled_h"]-reference[k]["settled_h"] for k,r in records.items()
                   if min(r["settled_h"],reference[k]["settled_h"])>=0]
            summary["against_primary"]=dict(endpoint_mismatches=sum(r["final"]!=reference[k]["final"] for k,r in records.items()),
                       continuous_dp_mismatches=sum(r["continuous_dp"]!=reference[k]["continuous_dp"] for k,r in records.items()),
                       settling_hour_mismatches=sum(r["settled_h"]!=reference[k]["settled_h"] for k,r in records.items()),
                       settling_delta=[min(delta),max(delta)] if delta else None)
        if panel=="rk45":
            summary["trace_audit"]=audit
        results[panel]=summary
        pairs.extend(rows)
        targets.extend(records.values())
    table(s.REVIEW/"targets.csv",targets)
    table(s.REVIEW/"preparation_pairs.csv",pairs)
    s.p.write_json(s.REVIEW/"assessment.json",results)


if __name__=="__main__":
    main()
