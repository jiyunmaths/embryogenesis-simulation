"""Compare cumulative marker retention across ligand doses and time."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import ligand_maintenance_time as A


def run():
    with (A.REVIEW/"doses.csv").open() as f:
        rows=[r for r in csv.DictReader(f) if r["step"]=="fine" and r["axis"]=="absolute"]
    fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(14,4.1),layout="constrained")
    colors=("#316c72","#996229","#63355d")
    for hr,color in zip(A.AGES,colors):
        group=[r for r in rows if int(r["hours"])==hr]
        x=[float(r["dose"]) for r in group]
        ax.plot(x,[int(r["both"]) for r in group],lw=2,marker=".",ms=3,color=color,label=f"{hr} hours")
    ax.axvline(.0625,ls=":",color=".4",lw=1.3)
    ax.set(title="Both original groups retained",xlabel="Constant ligand (model units)",
           ylabel="Preparations out of 48",ylim=(-1,50),yticks=[0,12,24,36,48])
    ax.legend(frameon=False,loc="best")
    with np.load(A.OUT/(A.M.name("absolute",6250,0)+".npz")) as f:
        x=A.D.P.classify(f["states"])
    kept=[np.logical_and.accumulate(x==band,axis=0).sum(axis=2)>=2 for band in (0,1)]
    for path,label,color,style in ((kept[0],"NANOG group","#316c72","--"),
                                  (kept[1],"GATA6 group","#996229",":"),
                                  (kept[0]&kept[1],"Both groups","#63355d","-")):
        bx.step(np.arange(len(path)),path.sum(axis=1),where="post",label=label,ls=style,
                lw=2 if label!="Both groups" else 1.6,color=color)
    for hr in A.AGES:
        v=int((kept[0][hr]&kept[1][hr]).sum())
        bx.plot(hr,v,"o",color=colors[-1],ms=5)
        bx.annotate(str(v),(hr,v),xytext=(-1,-12 if v>=42 else 7),
                    textcoords="offset points",ha="center",fontsize=9,color=colors[-1])
    bx.set(title="Following the same cells at 0.06250",xlabel="Hours since the ligand step",
           ylabel="Preparations out of 48",xticks=[0,24,48,72,96],ylim=(-1,51),yticks=[0,12,24,36,48])
    bx.legend(frameon=False,loc="best")
    with (A.REVIEW/"upper_doses.csv").open() as f:
        upper=[r for r in csv.DictReader(f) if r["step"]=="fine"]
    final=[r for r in rows+upper if r["hours"]=="96"]
    final.sort(key=lambda r: float(r["dose"]))
    for field,color,style in (("GATA6",colors[1],"-"),("NANOG",colors[0],"--")):
        cx.plot([float(r["dose"]) for r in final],[int(r[field]) for r in final],style,
                color=color,lw=2,marker=".",ms=3,label=f"{field} group")
    cx.set(title="Which group limits 96-hour retention?",xlabel="Constant ligand (model units)",
           ylim=(-1,51),yticks=[0,12,24,36,48],xticks=[.06,.10,.14,.18,.20])
    cx.legend(frameon=False,loc="best")
    for panel in (ax,bx,cx):
        panel.spines[["top","right"]].set_visible(False)
        panel.grid(axis="y",alpha=.17)
    fig.savefig(A.T.L.ROOT/"docs/figures/ligand_maintenance_time.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    run()
