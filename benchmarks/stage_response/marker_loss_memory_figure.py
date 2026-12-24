"""Plot the four threshold crossings, repeatability under new noise, and pulse outcomes."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import marker_loss_memory as E


def read(name):
    with (E.REVIEW/name).open() as f:
        return list(csv.DictReader(f))


def run():
    ass=E.S.read(E.REVIEW/"assessment.json")
    traces=read("cell_trajectories.csv")
    triggers=[r for r in read("triggers.csv") if r["arm"]=="staged" and r["level"]=="fine"]
    fig,(a,b,c)=plt.subplots(1,3,figsize=(14,4.6),layout="constrained",
                             gridspec_kw={"width_ratios":[1.05,1,1.18]})
    for r,color in zip(triggers,("#256a6a","#aa592c","#734f85","#407299")):
        t=int(r["start"])
        rows=[v for v in traces if v["level"]=="fine" and v["arm"]=="staged" and
              v["history"]==r["history"] and v["cell"]==r["cell"] and abs(int(v["hour"])-t)<=4]
        field="n" if r["origin"]=="NANOG" else "g"
        a.plot([int(v["hour"])-t for v in rows],[float(v[field]) for v in rows],".-",lw=1.5,color=color,
               label=f'{r["history"]}/{r["cell"]}  {r["origin"]}')
    a.axhline(.8,ls=":",color=".25")
    a.set(title="The four group-loss events",xlabel="Hours from the triggering exit",
          ylabel="Own marker / reference maximum",xticks=[-4,-2,0,2,4])
    a.legend(title="History / cell",frameon=False,fontsize=8)
    probs=np.array(ass["noise"]["levels"]["fine"]["history_failures"])
    idx=np.isin(E.W.HISTORIES,E.CASES)
    for mask,label,marker,color in [(~idx,"44 previous passes",".","#8b989b"),(idx,"4 previous failures","o","#63395d")]:
        b.scatter(E.W.HISTORIES[mask],probs[mask],s=28 if label.startswith("4 ") else 17,
                  marker=marker,color=color,label=label)
    b.set(title="Failure with fresh future noise",xlabel="Preparation ID",ylabel="Failed replays out of 24",ylim=(-1,25),
          yticks=[0,6,12,18,24])
    b.legend(frameon=False,fontsize=8)
    arms=[{k:(int(v) if k not in ("gain","pulse","origin") else v) for k,v in row.items()}
          for row in read("settled_challenge.csv") if row["gain"]=="native"]
    names=[f'{r["origin"]} · {r["hours"]} h'+(" boosted" if r["pulse"]=="boost" else "") for r in arms]
    vals=np.array([[r["sham_stable"]-r["effective"],r["returned"],r["switched"],
                    r["effective"]-r["returned"]-r["switched"]] for r in arms])
    offset=np.zeros(len(arms))
    for j,(label,color) in enumerate([("Stayed in band","#d9dedf"),("Returned","#347676"),
                                      ("Opposite state","#ae603e"),("Other","#7d6794")]):
        height=vals[:,j]/np.array([r["sham_stable"] for r in arms])*100
        if np.any(height):
            c.barh(np.arange(len(arms)),height,left=offset,label=label,color=color)
        offset+=height
    c.set(title="Response to an opposing pulse",xlabel="Percent of sham-stable cells",
          yticks=np.arange(len(arms)),yticklabels=names,xlim=(0,100))
    c.invert_yaxis()
    c.legend(loc="upper center",bbox_to_anchor=(.5,-.15),ncol=2,frameon=False,fontsize=8)
    for panel in (a,b,c):
        panel.spines[["right","top"]].set_visible(False)
    fig.savefig(E.T.L.ROOT/"docs/figures/marker_loss_memory.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    run()
