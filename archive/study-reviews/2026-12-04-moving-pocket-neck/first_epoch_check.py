"""Exercise the coupled hydraulic wrapper on the recorded pre-motion epoch."""
import json

import numpy as np

from run import PRIOR, Coupling, REG, refs


def verify(seed,arm):
    local,model,geo,neck = refs()
    local.screen.params(model,geo,45,.8)
    row = next(s for s in local.screen.snapshots(geo,seed) if s["t"]==18.)
    g = row["g"]
    t = row["t"]
    with np.load(local.SCREEN/f"checkpoint_{seed}.npz") as source:
        k = int(np.flatnonzero(source["epochs"][:,0]==t)[0])
        normals = source[f"{k:03d}:outer_normals"]
    offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
    coupler = Coupling(seed,arm,.5,local,model,geo,neck)
    coupler.hydraulics(g,row["fluid"].copy(),row["stress"].copy(),row["supply"],row["load"],
                       row["rho"],row["seal"],.5,.025,model.ARMS["full"])
    label = "fixed" if arm=="fixed" else "press"
    source = json.loads((PRIOR/"branches"/f"{seed}-native-{label}-0.005-256.json").read_text())
    net = next(s["net"] for s in source["checkpoints"] if s["t"]==18.5)
    np.testing.assert_allclose(net,coupler.net,atol=2e-10,rtol=0.)
    print(seed,arm,"first epoch transfer",coupler.net,flush=True)


if __name__=="__main__":
    for h in REG:
        for arm in ("fixed","mobile"):
            verify(h,arm)
