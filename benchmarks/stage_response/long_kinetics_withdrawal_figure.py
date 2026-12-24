"""Show the cells and preparations contributing to the long withdrawal result."""
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from benchmarks.stage_response import long_kinetics_withdrawal as L
from benchmarks.stage_response.long_kinetics_withdrawal_score import group

W, S = L.W, L.S


def main():
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 6), sharex=True)
    hours = np.arange(337)
    audit = S.read(L.OUT / "assessment.json")["cases"]
    for row, label in enumerate(("three","four")):
        with np.load(W.OUT / f"{label}.npz") as previous, np.load(L.OUT / f"{label}.npz") as extended:
            prefix = S.classify(previous["states"][0, L.AGE, :, :-1])
            suffix = S.classify(extended["states"][0])
        series = np.concatenate((prefix,suffix),axis=1)
        tags = series[0,0]
        left,right = axes[row]
        for tag,color,name in [(0,"#176782","NANOG"),(1,"#b05230","GATA6")]:
            eligible = tags == tag
            fractions = (series[1][:,eligible] == tag).mean(axis=1)
            left.plot(hours, fractions, color=color, label=name, lw=1.7)
            kept = audit[label]["levels"]["fine"]["landmarks"]["336"]["tags"][name]["restored"]["kept"]
            assert np.isclose(fractions[-1], kept/eligible.sum())
        for branch,original,color,style,text in [(1,False,"#b35d26","-","Any, restored"),
                                                    (1,True,"#176782","-","Tagged, restored"),
                                                    (0,True,"#62646d","--","Tagged, maintained")]:
            masks = [series[branch] == i for i in (0,1)]
            if original:
                masks = [m & (tags == i) for i,m in enumerate(masks)]
            counts = group(masks).sum(axis=1)
            recorded = audit[label]["levels"]["fine"]["landmarks"]["336"]["groups"][W.BRANCHES[branch]]
            assert counts[-1] == recorded["original_tags" if original else "mixed"]
            right.plot(hours,counts,color=color,ls=style,label=text,lw=1.6)
        left.set(ylim=(-.035,1.04), yticks=[0,.25,.5,.75,1], yticklabels=["0%","25%","50%","75%","100%"],
                 ylabel=label.capitalize()+" changes")
        right.set(ylim=(-2,50), yticks=[0,12,24,36,48])
        for ax in (left,right):
            ax.axvline(72,color="#7b7b7b",ls=":",lw=1)
            ax.set(xticks=[0,72,168,240,336],xlim=(0,336))
            ax.grid(axis="y",alpha=.22)
            ax.spines[["top","right"]].set_visible(False)
    axes[0,0].set_title("Tagged cells in band after restoration",pad=37)
    axes[0,1].set_title("Preparations with both marker groups",pad=37)
    for ax in axes[0]:
        ax.legend(loc="lower center",bbox_to_anchor=(.5,1.005),ncol=len(ax.lines)-1,frameon=False,
                  fontsize=8.3,handlelength=1.5,columnspacing=.9)
    fig.supxlabel("Simulated hours after withdrawal at 40 hours",fontsize=11,y=.028)
    fig.subplots_adjust(left=.085,right=.985,bottom=.135,top=.84,wspace=.22,hspace=.20)
    fig.savefig(L.ROOT/"docs/figures/long_kinetics_withdrawal.png",dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
