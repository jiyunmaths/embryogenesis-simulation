"""Plot dimensional curvature pressure and true tracer transfer across a dry site."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent


def main():
    data=json.loads((HERE/"results.json").read_text())
    fig,axes=plt.subplots(1,3,figsize=(11.6,3.6))
    l=axes[0]
    radii=np.linspace(2.65,12.7,150)
    l.fill_between(radii,400/radii,1600/radii,color="#73a6a2",alpha=.23,label="0.2–0.8 mN/m")
    l.plot(radii,1000/radii,color="#176969",lw=1.8,label="0.5 mN/m")
    for row in data["curvature"]:
        r=row["curvature_radius_um"][2]
        l.scatter(r,1000/r,s=23,color="#a34e32",zorder=3)
        l.annotate(f't={row["t"]:g}',(r,1000/r),xytext=(5,7),textcoords="offset points",fontsize=8)
    l.set_title("Laplace pressure")
    l.set_xlabel("Cap curvature radius (µm)")
    l.set_ylabel("Pressure above cell reference (Pa)")
    l.legend(frameon=False,fontsize=8)
    cols=("#176969","#a34e32")
    styles=(("supported",None),("relaxing",1.))
    for ax,route in zip(axes[1:],data["paths"],strict=True):
        t=route["t"]
        for color,(mode,load) in zip(cols,styles,strict=True):
            rows=[a for a in data["junction_tests"] if a["t"]==t and a["mode"]==mode and a.get("load_pa")==load]
            ax.plot([r["gap_nm"] for r in rows],[r["tagged_to_receiver_pl"] for r in rows],
                    color=color,lw=1.7,marker="o",ms=4,label="Supported" if load is None else "1 Pa closing load")
        ax.axhline(route["target_redistribution_pl"],color="#727984",ls=":",lw=1.2,label="Single-route target")
        ax.set_title(f"Saved route at t={t:g}")
        ax.set_xlabel("Starting gap (nm)")
        ax.set_xticks([20,50,100])
        ax.set_yscale("log")
        ax.set_ylim(9e-6,3)
        ax.set_ylabel("Donor water delivered (pL)")
    axes[1].legend(frameon=False,loc="lower right",fontsize=8)
    for ax in axes:
        ax.grid(axis="y",alpha=.19)
        ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(HERE/"pressure_and_dry_junction.png",dpi=180,bbox_inches="tight")


if __name__=="__main__":
    main()
