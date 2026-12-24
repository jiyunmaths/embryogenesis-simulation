"""Plot the number of paired preparations retaining the same cells from ligand removal."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import ligand_plateau_duration as T
from benchmarks.stage_response.ligand_plateau_duration_score import P


def run():
    assessment = T.S.read(T.REVIEW / "assessment.json")
    counts = assessment["counts"]
    days = np.arange(T.FOLLOW + 1)
    fig, (a,b) = plt.subplots(1, 2, figsize=(11,4.6), layout="constrained",
                              gridspec_kw={"width_ratios":[1,1.26]})
    for arm, color, marker, name in (("held","#287a73","s","Ligand stays high"),
                                     ("withdrawn","#962f54","o","Ligand returns to baseline")):
        y = [counts[f"{d}_{arm}_fine"]["immediate"] for d in T.HOLDS]
        a.plot(T.HOLDS, y, marker=marker, color=color, label=name, lw=2)
    a.set(xlabel="Time on high plateau before withdrawal (h)", ylabel="Preparations out of 48",
          title="Same cells retain both groups for the first 24 h", ylim=(-1,50), xlim=(-3,124),
          xticks=[0,12,24,48,72,120], yticks=[0,12,24,36,48])
    a.grid(axis="y",alpha=.2)
    a.legend(frameon=False,loc="best")
    paths = []
    for d in T.HOLDS:
        with np.load(T.OUT / f"hold{d}_fine.npz") as f:
            classes = P.classify(f["states"])
        kept = [(np.logical_and.accumulate(classes == i,axis=0).sum(axis=2)>=2) for i in (0,1)]
        survival = (kept[0]&kept[1]).sum(axis=1)
        assert survival[24] == counts[f"{d}_withdrawn_fine"]["immediate"]
        assert survival[-1] == counts[f"{d}_withdrawn_fine"]["continuous"]
        paths.append(survival)
    im = b.imshow(paths,aspect="auto",origin="lower",cmap="viridis",vmin=0,vmax=48,
                  extent=[-.5,days[-1]+.5,-.5,len(T.HOLDS)-.5],interpolation="nearest")
    b.set(xlabel="Hours since return to baseline",ylabel="Time on high plateau (h)",
          title="How long the original groups remain in band",yticks=np.arange(len(T.HOLDS)),
          yticklabels=T.HOLDS,xticks=[0,24,48,72,96])
    b.axvline(24,color="white",ls=":",lw=1.5)
    cb = fig.colorbar(im,ax=b,shrink=.8,ticks=[0,12,24,36,48])
    cb.set_label("Preparations out of 48")
    for ax in (a,b):
        ax.spines[["top","right"]].set_visible(False)
        ax.title.set_fontsize(11)
    fig.savefig(T.L.ROOT / "docs/figures/ligand_plateau_duration.png",dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    run()
