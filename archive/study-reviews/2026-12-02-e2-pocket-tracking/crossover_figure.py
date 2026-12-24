"""Show the same two spatial pockets in consistent colours across the rank crossing."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import tifffile

from track import BASE, EMBRYO, HERE, STAGE5, preprocess_plane, ranked_components


def main():
    out = BASE/"blastocyst-e2-pocket-tracking-v1"
    primary = json.loads((out/"results.json").read_text())
    series = primary["tracking"]["1.8"]["tissue"]
    (cross,) = series["rank_swaps"]
    spacing = np.array(primary["spacing_zyx_um"])
    y = primary["sections"]["y"]
    fig, axes = plt.subplots(1,3,figsize=(8,2.55),layout="constrained")
    colors = {"A":"#27e1bf", "B":"#ffb146"}
    ranks = {"A":1,"B":2}
    for i,ax in enumerate(axes,cross):
        r = primary["frames"][i]
        if i>cross:
            pairs = series["edges"][i-1]["pairs"]
            unique = {p["i"]:p["j"] for p in pairs if p["unique"]}
            ranks = {k:unique[rank] for k,rank in ranks.items()}
        path = STAGE5/"evaluation_raw/november_lightsheet"/EMBRYO/(r["burst"]+"__t0001_Channel_1.tif")
        with tifffile.TiffFile(path) as f:
            signal = np.stack([preprocess_plane(p.asarray()).astype("float32") for p in f.pages])
        lab = ranked_components(signal,1.8,spacing.prod())[:,y,:]
        ax.imshow(signal[:,y,:],cmap="gray",vmin=0,vmax=24,aspect=spacing[0]/spacing[2])
        for label,rank in ranks.items():
            layer = lab==rank
            assert layer.any()
            ax.contour(layer,[.5],colors=[colors[label]],linewidths=1.3)
        ax.plot([5,5+10/spacing[2]],[36,36],color="white",lw=2)
        ax.set_axis_off()
        ax.set_title(r["clock"][:5],fontsize=11)
    fig.legend([Line2D([],[],color=c,lw=3) for c in colors.values()],["Pocket A","Pocket B"],
               frameon=False,ncol=2,loc="outside lower center")
    fig.savefig(HERE/"crossover.png",dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
