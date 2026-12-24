"""Score each singly targeted cell against its sham and whole-tissue counterpart."""
from collections import Counter
import csv
import json

import numpy as np

from benchmarks.stage_response import single_nanog_pulse as study
from benchmarks.stage_response.fresh_reverse_pulse_score import classify,OUTCOMES

p,cohort=study.p,study.cohort


def first(mask):
    return np.where(mask.any(0),np.argmax(mask,axis=0),-1)


def controls(clock,method):
    with np.load(study.control_path(clock,method,"sham")) as z:
        ids=z["ids"]
        untreated=z["classes"]
        drift=z["drift"]
        ages=z["ages"]
        pool_at_release=z["ligand"][48]
    with np.load(study.control_path(clock,method,"high48")) as z:
        assert np.array_equal(ids,z["ids"])
        whole_follow,whole_drift,whole_pulse=z["follow"],z["drift"],z["pulse"]
        whole_pool=z["withdrawal"][:,-1]
    refs={}
    for j,h in enumerate(cohort.HORIZONS):
        age=48+h
        d=drift[np.flatnonzero(ages==age).item()]
        refs[h]=dict(eligible=(untreated[:age+1]==0).all(0)&(d<1e-6),
                     sham=classify(untreated[age-24:age+1],d),
                     whole=classify(whole_follow[h-24:h+1],whole_drift[j]),
                     whole_revisit=(whole_follow[:h+1]==0).any(0))
    return ids,pool_at_release,whole_pool,whole_pulse,refs


def score_clock(clock,method):
    ids,sham_pool,whole_pool,whole_pulse,refs=controls(clock,method)
    src_ids,initial,origins=cohort.source(clock)
    assert np.array_equal(src_ids,ids)
    expected={(int(ids[k]),int(c)) for k,c in zip(*np.nonzero(origins==0),strict=True)}
    seen=set()
    rows=[]
    for path in sorted(study.OUT.glob(f"{clock}_{method}_*.npz")):
        with np.load(path) as z:
            histories=z["histories"]
            ix=np.searchsorted(ids,histories)
            targets=z["targets"]
            positions=np.arange(len(ix))
            mask=np.arange(p.CELLS)[None,:]!=targets[:,None]
            pulse=z["pulse"]; follow=z["follow"]; ends=z["ends"]; stored_drift=z["drift"]
            assert np.array_equal(ids[ix],histories) and np.array_equal(initial[ix],z["initial"])
            assert np.array_equal(cohort.labels(z["withdrawal"]),pulse[-1]) and np.array_equal(pulse[-1],follow[0])
            assert np.array_equal(cohort.labels(ends),follow[list(cohort.HORIZONS)])
            # Recompute normalized drift on complete neighboring populations from saved endpoints.
            recomputed=cohort.drifts(ends,None)
            assert np.max(abs(stored_drift-recomputed))<1e-12
            gn=z["focal_GN"]/p.BOUNDS[:2]
            assert np.array_equal((gn[...,0]>=.8)&(gn[...,1]<=.1),follow[:,positions,targets]==1)
            assert np.array_equal((gn[...,1]>=.8)&(gn[...,0]<=.1),follow[:,positions,targets]==0)
            focal=pulse[:,positions,targets]
            assert np.array_equal(focal,whole_pulse[:,ix,targets])
            reached=first(focal==1); held=(focal[-5:]==1).all(0)
            pool=z["pulse_ligand"][-1]
            for k,c in enumerate(targets):
                pair=(int(histories[k]),int(c))
                if pair in seen or pair not in expected:
                    raise ValueError(f"Invalid target mapping {pair}")
                seen.add(pair)
            for j,h in enumerate(cohort.HORIZONS):
                classes=classify(follow[h-24:h+1],stored_drift[j])
                eligible=refs[h]["eligible"][ix,targets]
                sham=refs[h]["sham"][ix]
                changed=(sham!=classes)&mask
                returned=first(follow[:h+1,positions,targets]==0)
                for k,c in enumerate(targets):
                    rows.append(dict(history=int(histories[k]),cell=int(c),horizon=h,
                         sham_eligible=int(eligible[k]),first_G_hour=int(reached[k]),held_G_last_five=int(held[k]),
                         first_N_after_withdrawal=int(returned[k]),endpoint=OUTCOMES[classes[k,c]],
                         final_band=OUTCOMES[follow[h,k,c]],drift=float(stored_drift[j,k,c]),
                         sham_endpoint=OUTCOMES[sham[k,c]],whole_endpoint=OUTCOMES[refs[h]["whole"][ix[k],c]],
                         whole_revisited_N=int(refs[h]["whole_revisit"][ix[k],c]),
                         neighbors_differing_from_sham=int(changed[k].sum()),
                         two_settled_groups=int(min((classes[k]==0).sum(),(classes[k]==1).sum())>=2),
                         local_pool=float(pool[k]),sham_pool=float(sham_pool[ix[k]]),whole_pool=float(whole_pool[ix[k]])))
    assert seen==expected and len(rows)==235*len(cohort.HORIZONS)
    return rows


def summarize(rows):
    summary={}; histories=[]
    for h in cohort.HORIZONS:
        cells=[r for r in rows if r["horizon"]==h]
        qualified=[r for r in cells if r["sham_eligible"] and r["first_G_hour"]>=0]
        returned=[r for r in qualified if r["endpoint"]=="NANOG"]
        revisit=[r for r in qualified if r["first_N_after_withdrawal"]>=0]
        history_rows=[]
        for hist in sorted({r["history"] for r in cells}):
            tags=[r for r in cells if r["history"]==hist]
            active=[r for r in qualified if r["history"]==hist]
            rec=sum(r["endpoint"]=="NANOG" for r in active)
            history_rows.append(dict(history=hist,horizon=h,targets=len(tags),eligible=sum(r["sham_eligible"] for r in tags),
                                     crossed=len(active),recovered=rec,recovery_fraction=rec/len(active) if active else None,
                                     settled_GATA6=sum(r["endpoint"]=="GATA6" for r in active),
                                     settled_double_positive=sum(r["endpoint"]=="double_positive" for r in active),
                                     copies_with_both_groups=sum(r["two_settled_groups"] for r in tags)))
        first_g=[r["first_G_hour"] for r in qualified]
        first_n=[r["first_N_after_withdrawal"] for r in revisit]
        supported=[r for r in history_rows if r["crossed"]]
        summary[h]=dict(targets=len(cells),sham_eligible=sum(r["sham_eligible"] for r in cells),
            preparations=len(history_rows),switched=len(qualified),switched_preparations=len(supported),
            held_last_five=sum(r["held_G_last_five"] for r in qualified),first_G_range=[min(first_g),max(first_g)] if first_g else None,
            revisited_N=len(revisit),first_N_range=[min(first_n),max(first_n)] if first_n else None,
            endpoints=dict(Counter(r["endpoint"] for r in qualified)),recovered=len(returned),
            preps_with_any_return=sum(r["recovered"]>0 for r in history_rows),
            preps_all_targets_return=sum(r["recovered"]==r["targets"] for r in history_rows),
            mean_history_recovery=float(np.mean([r["recovery_fraction"] for r in supported])) if supported else None,
            whole_endpoints=dict(Counter(r["whole_endpoint"] for r in qualified)),
            whole_revisited_N=sum(r["whole_revisited_N"] for r in qualified),
            neighbor_differences=dict(Counter(r["neighbors_differing_from_sham"] for r in cells)),
            copies_with_two_groups=sum(r["two_settled_groups"] for r in cells),
            withdrawal_pool_ranges={k:[min(r[k] for r in cells),max(r[k] for r in cells)] for k in ("local_pool","whole_pool","sham_pool")})
        histories.extend(history_rows)
    return summary,histories


def write_csv(path,rows):
    with path.open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)


def compare(first_rows,second_rows):
    fields=("sham_eligible","first_G_hour","held_G_last_five","first_N_after_withdrawal",
            "endpoint","whole_endpoint","two_settled_groups","neighbors_differing_from_sham")
    def index(rows):
        return {(r["history"],r["cell"],r["horizon"]):r for r in rows}
    a,b=index(first_rows),index(second_rows)
    keys=a.keys() & b.keys()
    return dict(shared=len(keys),first_only=len(a)-len(keys),second_only=len(b)-len(keys),
                discrepancies={k:sum(a[i][k]!=b[i][k] for i in keys) for k in fields})


def main():
    study.verify()
    manifest=json.loads((study.OUT/"run.json").read_text())
    assert manifest["pin"]==p.digest(study.PIN)
    assert len(manifest["hashes"])==24 and all(p.digest(study.OUT/f)==v for f,v in manifest["hashes"].items())
    study.REVIEW.mkdir(parents=True,exist_ok=True)
    rows={}; results={}; checks={}
    for clock in p.LEVELS:
        for method in cohort.METHODS:
            key=f"{clock}_{method}"
            rows[key]=score_clock(clock,method)
            results[key],histories=summarize(rows[key])
            if key=="fine_DOP853":
                write_csv(study.REVIEW/"targets.csv",rows[key])
                write_csv(study.REVIEW/"preparations.csv",histories)
        checks[clock+"_solvers"]=compare(rows[clock+"_DOP853"],rows[clock+"_RK45"])
    checks["formation_clocks"]=compare(rows["fine_DOP853"],rows["coarse_DOP853"])
    p.write_json(study.REVIEW/"assessment.json",dict(results=results,pairs=checks,routing=manifest["routing"],
                                                       manifest_sha256=p.digest(study.OUT/"run.json")))


if __name__=="__main__":
    main()
