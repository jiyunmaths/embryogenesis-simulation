"""Plot matched uptake differences and the effect of interface permeability."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

from run import HERE

with (HERE/"scores.csv").open() as f:
    rows=[r for r in csv.DictReader(f) if r["h_um"]=="1.5" and r["cavity_threshold"]=="1.8"
          and r["cortex_threshold"]=="2.0" and r["da"]=="0.3" and r["outer_P"]=="transparent"]

fig,axes=plt.subplots(1,3,figsize=(12,4.1),layout="constrained",width_ratios=[1,1,1.35])
panels=[]
for species,perm in [("oxygen","transparent"),("glucose","1.0")]:
    with np.load(HERE/f"{species}-{perm}-maps.npz") as maps:
        fluid=maps["fluid"]
        cut=int(np.argmax(fluid.sum(axis=(1,2))))
        d=100*(maps["cavity"]-maps["solid"])
        d[fluid]=np.nan
        panels.append((d[cut],maps["envelope"][cut],fluid[cut],float(maps["spacing_um"])))
mx=max(.02,max(float(np.nanmax(abs(a))) for a,*_ in panels))
cmap=plt.get_cmap("RdBu").copy()
cmap.set_bad("#e9edf1")
for ax, (values,envelope,fluid,h), title in zip(axes[:2],panels,
        ("Oxygen, transparent interface","Glucose, low interface transfer")):
    ext=(0,values.shape[1]*h,0,values.shape[0]*h)
    im=ax.imshow(values,origin="lower",extent=ext,cmap=cmap,norm=TwoSlopeNorm(vcenter=0,vmin=-mx,vmax=mx))
    ax.contour(envelope,[.5],origin="lower",extent=ext,colors="#465158",linewidths=.9)
    ax.contour(fluid,[.5],origin="lower",extent=ext,colors="#172a36",linewidths=1.2,linestyles="--")
    ax.set(xlabel="Image-plane distance (µm)", title=title)
axes[0].set_ylabel("Image-plane distance (µm)")
cb=fig.colorbar(im,ax=list(axes[:2]),orientation="horizontal",shrink=.8,pad=.05)
cb.set_label("Change with cavity (percentage points of bath concentration)")
ax=axes[2]
for ratio,color in [(1.5,"#55748f"),(3.,"#cc6844"),(10.,"#387b69")]:
    g=[r for r in rows if r["species"]=="glucose" and float(r["ratio"])==ratio and r["P"]!="transparent"]
    ax.plot([float(r["P"]) for r in g],[float(r["total_pp_near_mean"]) for r in g],
            "o-",ms=3.8,color=color,label=f"Fluid diffusivity {ratio:g}× tissue")
ax.set(xscale="log",xlabel="Lumen–tissue permeability (P R / Dₜ)",ylabel="Near-cavity change (percentage points)",
       title="Glucose delivery depends on exchange")
ax.axhline(0,color="#454b4d",lw=.8)
ax.legend(frameon=False,fontsize=8)
fig.savefig(HERE/"delivery.png",dpi=155)
