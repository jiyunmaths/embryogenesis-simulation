"""Combine the registered pulse readout and flagged matched settling extensions."""
import csv
from collections import Counter
import numpy as np
from benchmarks.stage_response import marker_loss_memory as E


def rows(name):
    with (E.REVIEW/name).open() as f:
        return list(csv.DictReader(f))


def run():
    extended=rows("settling_extension.csv")
    tags=rows("challenge_cells.csv")
    original=E.S.read(E.REVIEW/"assessment.json")
    assert all(int(r["agreement"]) and float(r["max_drift"])<=1e-6 and
               float(r["sham_drift"])<=1e-6 and int(r["after"])<4 for r in extended)
    lookup={(r["mode"],r["arm"],r["hours"],r["history"],r["cell"]):r for r in extended}
    new=[]
    for q in original["challenge"]["arms"]:
        group=[r for r in tags if r["gain"]==q["gain"] and r["pulse"]==q["pulse"] and int(r["hours"])==q["hours"]]
        counts=Counter()
        origins=q["origin"]
        histories={label:set() for label in (*E.D.P.CLASSES,"variable")}
        for r in group:
            k=(r["gain"],r["pulse"],r["hours"],r["history"],r["cell"])
            update=lookup.get(k)
            if not int(r["effective"]):
                continue
            label=r["final480"]
            if update:
                assert int(update["qualified"]) and E.D.P.CLASSES[int(update["sham"])]==origins
                label=E.D.P.CLASSES[int(update["after"])]
            else:
                assert float(r["drift"])<=1e-6
            counts[label]+=1
            histories[label].add(r["history"])
        assert counts.total()==q["effective"]
        opposite=E.D.P.CLASSES[1-E.D.P.CLASSES.index(origins)]
        new.append(dict(gain=q["gain"],pulse=q["pulse"],hours=q["hours"],origin=origins,
                        initial=q["initial"],sham_stable=q["sham_stable"],effective=q["effective"],
                        opposite_during=q["opposite_during"],returned=counts[origins],switched=counts[opposite],
                        other=q["effective"]-counts[origins]-counts[opposite],
                        return_histories=len(histories[origins]),switch_histories=len(histories[opposite])))
    E.D.csv_write(E.REVIEW/"settled_challenge.csv",new)
    with np.load(E.OUT/"settling_extension.npz") as f:
        errs={}
        for name in f.files:
            if name.endswith("DOP853"):
                other=name.removesuffix("DOP853")+"RK45"
                errs[name]=float(np.max(abs(f[name]-f[other])/E.NORM))
    E.S.write(E.REVIEW/"settling_audit.json",dict(max_normalized_path_discrepancies=errs,
              extension_hash=E.S.sha(E.OUT/"settling_extension.npz"),
              tables={f:E.S.sha(E.REVIEW/f) for f in ("settled_challenge.csv","settling_extension.csv")}))
    print("Verified final challenge classes and sham controls after the settling extension.")


if __name__=="__main__":
    run()
