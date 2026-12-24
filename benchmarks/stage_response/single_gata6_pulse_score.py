"""Apply matched strict-band, settling and sham tests to individual low-pulse copies."""
from collections import Counter,defaultdict
import csv
import json

import numpy as np

from benchmarks.stage_response import single_gata6_pulse as s
from benchmarks.stage_response.fresh_reverse_pulse_score import classify,OUTCOMES
from benchmarks.stage_response.single_nanog_pulse_score import first,write_csv

p,cohort=s.p,s.cohort


def reference(clock,method):
    with np.load(s.paired.control_path(clock,method,"sham")) as sham:
        ids=sham["ids"]; ages=sham["ages"]; untreated=sham["classes"]
        sham_drift=sham["drift"]; sham_pool=sham["ligand"][s.HOURS]
    with np.load(s.paired.control_path(clock,method,"low24")) as whole:
        assert np.array_equal(ids,whole["ids"])
        whole_pool=whole["withdrawal"][:,-1]; pulse=whole["pulse"]
        follow=whole["follow"]; drift=whole["drift"]
    at={}
    for j,h in enumerate(cohort.HORIZONS):
        age=s.HOURS+h
        d=sham_drift[np.flatnonzero(ages==age).item()]
        at[h]=(classify(untreated[age-24:age+1],d),((untreated[:age+1]==1).all(0)&(d<1e-6)),
               classify(follow[h-24:h+1],drift[j]),first(follow[:h+1]==1))
    return ids,sham_pool,whole_pool,pulse,at


def score(clock,method):
    ids,sham_pool,whole_pool,whole_pulse,refs=reference(clock,method)
    original,initial,tag=cohort.source(clock)
    assert np.array_equal(ids,original)
    expected={(ids[i],c) for i,c in zip(*np.nonzero(tag==1),strict=True)}
    rows=[]; neighbors=defaultdict(Counter)
    for path in sorted(s.OUT.glob(f"{clock}_{method}_*.npz")):
        with np.load(path) as data:
            hist=data["histories"]; i=np.searchsorted(ids,hist); c=data["targets"]; k=np.arange(len(c))
            pulse=data["pulse"]; after=data["follow"]; ends=data["ends"]; drift=data["drift"]
            pool=data["withdrawal"][:,-1]
            assert np.array_equal(ids[i],hist) and np.array_equal(data["initial"],initial[i])
            assert np.array_equal(pulse[-1],after[0]) and np.array_equal(cohort.labels(data["withdrawal"]),after[0])
            assert np.array_equal(cohort.labels(ends),after[list(cohort.HORIZONS)])
            assert np.max(abs(cohort.drifts(ends,None)-drift))<1e-12
            gn=data["focal_GN"]/p.BOUNDS[:2]
            g,n=gn[...,0],gn[...,1]
            assert np.array_equal((n>=.8)&(g<=.1),after[:,k,c]==0)
            assert np.array_equal((g>=.8)&(n<=.1),after[:,k,c]==1)
            assert np.array_equal(pulse[:,k,c],whole_pulse[:,i,c])
            assert np.array_equal(data["pulse_ligand"][-1],pool)
        reached=first(pulse[:,k,c]==0)
        held=(pulse[-5:,k,c]==0).all(0)
        for j,h in enumerate(cohort.HORIZONS):
            sham,eligible,whole,whole_back=refs[h]
            outcome=classify(after[h-24:h+1],drift[j])
            revisited=first(after[:h+1,k,c]==1)
            for b,t in enumerate(c):
                other=np.arange(p.CELLS)!=t
                before=sham[i[b],other]; now=outcome[b,other]
                neighbors[h].update((OUTCOMES[a],OUTCOMES[z]) for a,z in zip(before,now,strict=True))
                rows.append(dict(history=int(hist[b]),cell=int(t),horizon=h,
                     sham_eligible=int(eligible[i[b],t]),first_N_hour=int(reached[b]),held_last_five=int(held[b]),
                     first_G_after_withdrawal=int(revisited[b]),endpoint=OUTCOMES[outcome[b,t]],
                     final_hour_band=OUTCOMES[after[h,b,t]],drift=float(drift[j,b,t]),
                     sham=OUTCOMES[sham[i[b],t]],whole=OUTCOMES[whole[i[b],t]],
                     first_G_whole=int(whole_back[i[b],t]),changed_neighbors=int(np.sum(now!=before)),
                     two_groups=int(min((outcome[b]==0).sum(),(outcome[b]==1).sum())>=2),
                     actual_ligand=float(pool[b]),sham_ligand=float(sham_pool[i[b]]),whole_ligand=float(whole_pool[i[b]])))
    for h in cohort.HORIZONS:
        selected=[r for r in rows if r["horizon"]==h]
        assert len(selected)==len(expected) and {(r["history"],r["cell"]) for r in selected}==expected
    return rows,neighbors


def summarize(rows,neighbors):
    metrics={}; by_history=[]
    for h in cohort.HORIZONS:
        current=[r for r in rows if r["horizon"]==h]
        qualified=[r for r in current if r["sham_eligible"] and r["first_N_hour"]>=0]
        hist=[]
        for idx in sorted({r["history"] for r in current}):
            members=[r for r in current if r["history"]==idx]
            active=[r for r in qualified if r["history"]==idx]
            recovered=sum(r["endpoint"]=="GATA6" for r in active)
            hist.append(dict(history=idx,horizon=h,targets=len(members),switched=len(active),recovered=recovered,
                recovery_fraction=recovered/len(active) if active else None,
                copies_with_two_groups=sum(r["two_groups"] for r in members),
                copies_with_neighbor_change=sum(r["changed_neighbors"]>0 for r in members)))
        back=[r["first_G_after_withdrawal"] for r in qualified if r["first_G_after_withdrawal"]>=0]
        metrics[h]=dict(targets=len(current),histories=len(hist),eligible=sum(r["sham_eligible"] for r in current),
            switched=len(qualified),switched_per_hour=dict(Counter(r["first_N_hour"] for r in qualified)),
            switched_histories=sum(r["switched"]>0 for r in hist),held5=sum(r["held_last_five"] for r in qualified),
            revisited_G=len(back),first_G_range=[min(back),max(back)] if back else None,
            outcomes=dict(Counter(r["endpoint"] for r in qualified)),final_bands=dict(Counter(r["final_hour_band"] for r in qualified)),
            sham_outcomes=dict(Counter(r["sham"] for r in current)),whole_outcomes=dict(Counter(r["whole"] for r in qualified)),
            whole_revisited_G=sum(r["first_G_whole"]>=0 for r in qualified),
            any_recovery=sum(r["recovered"]>0 for r in hist),all_recover=sum(r["recovered"]==r["targets"] for r in hist),
            equal_history_recovery=(float(np.mean([r["recovery_fraction"] for r in hist if r["switched"]])) if qualified else None),
            two_groups=sum(r["two_groups"] for r in current),histories_all_two_groups=sum(r["copies_with_two_groups"]==r["targets"] for r in hist),
            neighbors_changed_per_copy=dict(Counter(r["changed_neighbors"] for r in current)),
            neighbor_endpoints={a+" -> "+b:v for (a,b),v in neighbors[h].items()},
            histories_with_neighbor_change=sum(r["copies_with_neighbor_change"]>0 for r in hist),
            ligand_min_max={n:[min(r[n] for r in current),max(r[n] for r in current)]
                            for n in ("actual_ligand","sham_ligand","whole_ligand")})
        by_history.extend(hist)
    return metrics,by_history


def discrepancies(a,b):
    def index(rows):
        return {(r["history"],r["cell"],r["horizon"]):r for r in rows}
    a,b=index(a),index(b)
    shared=a.keys()&b.keys()
    fields=("sham_eligible","first_N_hour","held_last_five","first_G_after_withdrawal","endpoint","whole","two_groups","changed_neighbors")
    return dict(shared=len(shared),first_only=sorted(a.keys()-shared),second_only=sorted(b.keys()-shared),
                disagreements={k:sum(a[i][k]!=b[i][k] for i in shared) for k in fields})


def main():
    s.verify()
    manifest=json.loads((s.OUT/"run.json").read_text())
    assert manifest["registration"]==p.digest(s.PIN)
    assert len(manifest["hashes"])==16 and all(p.digest(s.OUT/k)==v for k,v in manifest["hashes"].items())
    results={}; checks={}; all_rows={}
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    for clock in p.LEVELS:
        for m in cohort.METHODS:
            key=f"{clock}_{m}"
            rows,neighbors=score(clock,m)
            results[key],hist=summarize(rows,neighbors)
            all_rows[key]=rows
            if key=="fine_DOP853":
                write_csv(s.REVIEW/"targets.csv",rows)
                write_csv(s.REVIEW/"preparations.csv",hist)
                with (s.paired.REVIEW/"preparations.csv").open() as f:
                    nanog={int(r["history"]):int(r["recovered"]) for r in csv.DictReader(f)
                           if int(r["horizon"])==max(cohort.HORIZONS)}
                gata={r["history"]:r["recovered"] for r in hist if r["horizon"]==max(cohort.HORIZONS)}
                assert set(gata)==set(nanog) and len(gata)==40
                reciprocal=sum(nanog[k]>0 and gata[k]>0 for k in gata)
        checks[clock+"_solvers"]=discrepancies(all_rows[f"{clock}_DOP853"],all_rows[f"{clock}_RK45"])
    checks["formation_timesteps"]=discrepancies(all_rows["fine_DOP853"],all_rows["coarse_DOP853"])
    p.write_json(s.REVIEW/"assessment.json",dict(results=results,checks=checks,routing=manifest["checks"],
          preparations_recovering_both_directions=reciprocal,manifest_sha256=p.digest(s.OUT/"run.json")))


if __name__=="__main__":
    main()
