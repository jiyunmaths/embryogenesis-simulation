"""Show the aperture and the measured retention under native confinement."""
import json

import matplotlib.pyplot as plt
import numpy as np

from run import HERE, case_file


def main():
    colors = dict(fixed="#777780",press="#2a756e",stiff="#936331",pulse="#6654a2")
    text = dict(fixed="Fixed walls",press="Pressure-driven",stiff="Stiffer wall",pulse="Imposed pulse")
    fig, axes = plt.subplots(3,2,sharex=True,sharey="row",figsize=(9,7),layout="constrained")
    for col,h in enumerate((1314,1315)):
        paths = {arm:json.loads(case_file((h,"native",arm,.0025,512)).read_text())["checkpoints"] for arm in colors}
        fixed = np.array([s["receiver_water"] for s in paths["fixed"]])
        for arm,data in paths.items():
            t = [s["t"] for s in data]
            axes[0,col].plot(t,[s["area"]*1e4 for s in data],color=colors[arm],label=text[arm],lw=1.6)
            axes[1,col].plot(t,[s["receiver_tag"]*1e3 for s in data],color=colors[arm],lw=1.6)
            delta = (np.array([s["receiver_water"] for s in data])-fixed[:len(data)])*1e3
            axes[2,col].plot(t,delta,color=colors[arm],lw=1.6)
        axes[0,col].set_title(f"History {h}")
        axes[2,col].set_xlabel("Model time")
        for ax in axes[:,col]:
            ax.spines[["top","right"]].set_visible(False)
    axes[0,0].set_ylabel("Neck area (10⁻⁴ R²)")
    axes[1,0].set_ylabel("Tagged water retained\n(10⁻⁵ dry embryo volumes)")
    axes[2,0].set_ylabel("Receiver gain vs fixed walls\n(10⁻⁵ dry embryo volumes)")
    axes[0,1].legend(frameon=False,fontsize=8,loc="upper right")
    fig.savefig(HERE/"pressure_opening.png",dpi=160)


if __name__=="__main__":
    main()
