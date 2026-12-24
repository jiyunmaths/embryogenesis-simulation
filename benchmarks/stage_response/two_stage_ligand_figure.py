"""Show the dose trade-off and the timing of same-cell marker loss."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import two_stage_ligand as B


def survival(states):
    labels=B.D.P.classify(states)
    counts=[np.logical_and.accumulate(labels==i,axis=0).sum(axis=2)>=2 for i in (0,1)]
    return (counts[0]&counts[1]).sum(axis=1)


def run():
    result=B.S.read(B.REVIEW/"assessment.json")
    manifest=B.S.read(B.OUT/"runs.json")
    chosen=manifest["chosen"]
    with (B.REVIEW/"doses.csv").open() as f:
        rows=[r for r in csv.DictReader(f) if r["level"]=="fine"]
    doses=np.array([float(r["second"]) for r in rows])
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.7,4.3),layout="constrained")
    for field,color,style in (("NANOG","#307276","--"),("GATA6","#b26429",":"),("both","#50375f","-")):
        ax.plot(doses,[int(r[field]) for r in rows],style,color=color,lw=2,label=field if field!="both" else "Both groups")
    ax.axvline(B.FIRST/B.SCALE,color=".55",ls=":",lw=1)
    ax.plot(result["selected"],result["summaries"]["fine"]["all"]["best"],"o",color="#50375f",ms=5)
    ax.set(xlabel="Ligand from hour 48 onward (model units)",ylabel="Preparations out of 48",
           title="Same original cells retained to hour 96")
    ref=B.parent(0)[0]
    with np.load(B.OUT/f"{B.key(chosen,0)}.npz") as f:
        step=np.concatenate((ref[:48],f["states"]))
    with np.load(Path(manifest["controls"][0]["path"])) as f:
        constant=f["states"]
    for x,label,color,style in ((ref,"Constant 0.07075","#307276","--"),
                (constant,f"Constant {chosen/B.SCALE:g}","#b26429",":"),
                (step,f"0.07075 then {chosen/B.SCALE:g}","#50375f","-")):
        bx.step(np.arange(97),survival(x),where="post",color=color,lw=2,ls=style,label=label)
    bx.axvline(48,color=".55",ls=":",lw=1)
    bx.set(xlabel="Hours since the first ligand step",xticks=[0,24,48,72,96],
           title="How long both original groups persisted")
    for panel in (ax,bx):
        panel.set(ylim=(-1,51),yticks=[0,12,24,36,48])
        panel.grid(axis="y",alpha=.15)
        panel.spines[["right","top"]].set_visible(False)
        panel.legend(loc="best",frameon=False)
    fig.savefig(B.T.L.ROOT/"docs/figures/two_stage_ligand.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    run()
