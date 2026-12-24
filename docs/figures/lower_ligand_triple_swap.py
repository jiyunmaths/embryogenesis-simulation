"""Plot hourly double-positive counts for the prespecified residual pairings."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

raw=Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lower-ligand-triple-swap-v1/fine.npz")
with np.load(raw) as data:
    dp=(data["bands"]==2).sum(axis=2)
assert np.array_equal(dp[:,2],dp[:,3]) and (dp[180:]==dp[-1]).all()
fig,ax=plt.subplots(figsize=(7.8,3.8),layout="constrained")
for i,label,color in [(0,"GATA6 + NANOG","#9b542c"),(1,"GATA6 + receptor","#487aa5"),
                      (2,"GATA6 + NANOG + receptor (either starting ERK)","#257163")]:
    ax.step(np.arange(181),dp[:181,i],where="post",label=label,color=color,linewidth=2.4)
ax.axvspan(170,180,color="#ebeeee",zorder=-2)
ax.set(xlim=(0,180),ylim=(-2,60),yticks=[0,14,28,42,56],xlabel="Hours after restoring the circuit",
       ylabel="Pairs in the double-positive band")
ax.set_title("Only the triple and full transfers kept all 56 pairs double-positive",loc="left",fontsize=12)
ax.spines[["top","right"]].set_visible(False)
ax.grid(axis="y",alpha=.2)
ax.legend(loc="lower left",frameon=False,fontsize=9)
ax.text(1.,-.26,"Counts remained unchanged from hour 180 through hour 1111.",ha="right",
        va="center",transform=ax.transAxes,fontsize=9,color="#414647")
fig.savefig(Path(__file__).with_suffix(".png"),dpi=170,bbox_inches="tight")
