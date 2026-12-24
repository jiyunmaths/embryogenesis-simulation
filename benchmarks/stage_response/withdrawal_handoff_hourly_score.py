"""Count settled targets and unanimous preparations at each registered handoff."""
import csv

import numpy as np

from benchmarks.stage_response import withdrawal_handoff_hourly as s
from benchmarks.stage_response.fresh_reverse_pulse_score import OUTCOMES, classify


def bounds(success):
    hits = np.flatnonzero(success)
    after = np.flatnonzero(np.logical_and.accumulate(success[::-1])[::-1])
    return (int(s.HOURS[hits[0]]) if len(hits) else None,
            int(s.HOURS[after[0]]) if len(after) else None)


def load_panel(origin, style, clock, method):
    files = sorted(s.OUT.glob(f"{origin}_{style}_{clock}_{method}_*.npz"))
    if not files:
        raise ValueError("Missing simulation panel")
    scores, histories, cells = [], [], []
    for path in files:
        with np.load(path) as z:
            tails, drift = z["tails"], z["drift"]
            ends = z["ends"]
            assert np.array_equal(s.parent.nf.activity_bands(ends[...,0],ends[...,1],s.p.BOUNDS), tails[:,-1])
            scores.append(np.stack([classify(t,d) for t,d in zip(tails,drift,strict=True)]))
            histories.extend(z["histories"].tolist())
            cells.extend(z["targets"].tolist())
    ids = list(zip(histories,cells,strict=True))
    assert len(ids)==len(set(ids)) and len(set(histories))==40
    return np.asarray(histories), np.asarray(cells), np.concatenate(scores,axis=1)[...,:len(s.HOURS)]


def write_table(name, columns, rows):
    with (s.REVIEW/name).open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(rows)


def main():
    s.verify()
    manifest = s.read(s.OUT/"run.json")
    assert manifest["registration"]==s.p.digest(s.PIN)
    for name, digest in manifest["hashes"].items():
        if s.p.digest(s.OUT/name)!=digest:
            raise ValueError("Changed simulation file "+name)
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    summary, grids, preps, targets = {}, [], [], []
    for origin, desired in s.GOAL.items():
        panels, reference = {}, {}
        for clock,method,style in s.PANELS:
            histories,cells,scores = load_panel(origin,style,clock,method)
            key = f"{clock}_{method}_{style}"
            panel = {}
            for k,horizon in enumerate(s.HORIZONS):
                passed = (scores[k]==desired).all(axis=1)
                prep_ids = np.unique(histories)
                by_prep = np.stack([passed[histories==i].all(axis=0) for i in prep_ids])
                unanimous = by_prep.all(axis=0)
                first, persistent = bounds(unanimous)
                prior = None
                if first is not None and first>s.HOURS[0]:
                    col = first-1-s.HOURS[0]
                    prior = dict(hour=first-1, passed=int(passed[:,col].sum()),
                                 all_preparations=int(by_prep[:,col].sum()),
                                 failing_histories=prep_ids[~by_prep[:,col]].tolist())
                panel[str(horizon)] = dict(first=first,persistent=persistent,previous=prior,
                    targets=len(cells),histories=len(prep_ids),
                    targets_losing_success=int(np.any(passed[:,:-1]&~passed[:,1:],axis=1).sum()),
                    recipient_disagreements=int(np.sum(scores[k,:,0]!=scores[k,:,1])))
                for j,h in enumerate(s.HOURS):
                    counts = np.bincount(scores[k,:,0,j],minlength=len(OUTCOMES))
                    grids.append((origin,clock,method,style,horizon,h,*counts,
                                  int(passed[:,j].sum()),int(by_prep[:,j].sum())))
                if k==len(s.HORIZONS)-1:
                    for i, row in zip(prep_ids,by_prep,strict=True):
                        preps.append((origin,clock,method,style,i,int((histories==i).sum()),*bounds(row)))
                    for i,c,row in zip(histories,cells,passed,strict=True):
                        targets.append((origin,clock,method,style,i,c,*bounds(row)))
            ids = list(zip(histories.tolist(),cells.tolist(),strict=True))
            if not reference:
                reference = {ident:scores[:,j] for j,ident in enumerate(ids)}
            common = [j for j,ident in enumerate(ids) if ident in reference]
            a = np.stack([reference[ids[j]] for j in common],axis=1)
            b = scores[:,common]
            panel["comparison_to_primary"] = dict(common=len(common),only_primary=len(reference)-len(common),
                    only_this_panel=len(ids)-len(common),all_class_disagreements_by_horizon=[
                        int(np.sum(x!=y)) for x,y in zip(a,b,strict=True)],
                    histories_differing_final=sorted({ids[common[j]][0] for j in np.flatnonzero(
                        np.any(a[-1]!=b[-1],axis=(1,2)))}))
            panels[key] = panel
        summary[origin] = panels
    write_table("hourly_counts.csv",("origin","clock","solver","splice","endpoint_hour","handoff_hour",
                *OUTCOMES,"targets_passing_both_recipients","unanimous_preparations"),grids)
    write_table("preparation_thresholds.csv",("origin","clock","solver","splice","preparation",
                "targets","first_all_hour","all_later_hour"),preps)
    write_table("target_thresholds.csv",("origin","clock","solver","splice","preparation","cell",
                "first_hour","all_later_hour"),targets)
    s.p.write_json(s.REVIEW/"assessment.json",summary)


if __name__ == "__main__":
    main()
