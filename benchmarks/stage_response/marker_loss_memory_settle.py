"""Follow cells still drifting at the registered 480-hour pulse readout."""
import argparse
import csv
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import marker_loss_memory as E
from benchmarks.stage_response.marker_loss_memory_score import late_band

PIN=E.PIN.with_name("settling_extension.json")


def register():
    E.verify()
    paths=sorted(E.OUT.glob("challenge_*.npz"))
    assert len(paths)==24 and not any("partial" in p.name for p in paths)
    files=[*paths,E.PIN,Path(__file__)]
    E.S.write(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),source={str(p):E.S.sha(p) for p in files},
        reason="The registered native-gain low-ligand arms have residual drift at +480 h. Preserve the original "
        "readout. Extend the union of cells flagged by either solver (drift >1e-6 or changing class in last "
        "25 hourly reads), with matched shams. Continue at 0.09375 in 480-hour blocks until both solvers "
        "and shams satisfy drift, final-window and class agreement gates, up to five extra blocks."))


def run():
    for p,h in E.S.read(PIN)["source"].items():
        assert E.S.sha(Path(p))==h
    rows=[]; traces={}
    eligible=E.B.parent(0)[3]
    for mode in ("native","unit"):
        for arm,length in E.ARMS[1:]:
            band=1 if arm=="low" else 0
            methods=[]; masks=[]; qualified=None
            for method in E.METHODS:
                prefix=E.OUT/f"challenge_{mode}_{method}_"
                with np.load(str(prefix)+f"{arm}{length}.npz") as f:
                    path=f["follow"]
                    drift=f["drift"]
                    ends=late_band(E.D.P.classify(path[-25:]))
                    masks.append((drift>1e-6)|(ends==4))
                    start=path[-1]
                    pre=E.D.P.classify(f["pre"])
                    pulse=E.D.P.classify(f["pulse"])
                with np.load(str(prefix)+"sham0.npz") as f:
                    sham=f["follow"][:length+E.END+1]
                eff=eligible[...,band]&(pre==band).all(axis=0)&(E.D.P.classify(sham)==band).all(axis=0)&(pulse!=band).any(axis=0)
                if qualified is None:
                    qualified=eff
                else:
                    np.testing.assert_array_equal(qualified,eff)
                methods.append([start,sham[-1],ends])
            flagged=masks[0]|masks[1]
            if not flagged.any():
                continue
            gains=E.B.M.parent(0)[3][flagged] if mode=="native" else np.ones(flagged.sum())
            paired=np.tile(gains,2)
            current=[np.concatenate([x[flagged],sh[flagged]]) for x,sh,_ in methods]
            all_traces=[[] for _ in methods]
            for block in range(1,6):
                classes=[]; drifts=[]
                for i,method in enumerate(E.METHODS):
                    x,d=E.segment(current[i],paired,E.LIGAND,480,method)
                    current[i]=x[-1]
                    all_traces[i].append(x if block==1 else x[1:])
                    classes.append(late_band(E.D.P.classify(x[-25:])))
                    drifts.append(d)
                if max(d.max() for d in drifts)<=1e-6 and (classes[0]<4).all() and np.array_equal(*classes):
                    break
            for i,m in enumerate(E.METHODS):
                traces[f"{mode}_{arm}{length}_{m}"]=np.concatenate(all_traces[i],axis=0)
            ids=np.argwhere(flagged)
            for j,(h,c) in enumerate(ids):
                rows.append(dict(mode=mode,arm=arm,hours=length,history=int(h),cell=int(c),qualified=int(qualified[h,c]),
                                 before=int(methods[0][2][h,c]),after=int(classes[0][j]),sham=int(classes[0][len(ids)+j]),
                                 recovery_h=480*(block+1),max_drift=float(max(d[j] for d in drifts)),
                                 sham_drift=float(max(d[len(ids)+j] for d in drifts)),
                                 agreement=int(classes[0][j]==classes[1][j] and classes[0][j+len(ids)]==classes[1][j+len(ids)])))
    with (E.OUT/"settling_extension.npz").open("xb") as f:
        np.savez_compressed(f,**traces)
    E.D.csv_write(E.REVIEW/"settling_extension.csv",rows)
    print(f"Extended {len(rows)} flagged cell-arm pairs, including {sum(r['qualified'] for r in rows)} eligible displaced cells.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
