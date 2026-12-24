"""Post hoc check (Claude review, 30 Nov) for the blastocyst test plan, stage 4: does the 1307 t = 27
zero-cue feedback-on tissue have inner cells and an enclosed interior? Read-only.
Union occupancy u = clip(sum phi, 0, 1); occupied = u > 0.5. Exterior = empty voxels connected to the box
boundary. Enclosed voids = empty voxels not connected. A cell is outer if any voxel with phi_i > 0.5
is face-adjacent to the exterior."""
import sys, numpy as np
from scipy import ndimage as nd
z = np.load(sys.argv[1], allow_pickle=True); phi = z["phi"]
u = np.clip(phi.sum(0), 0, 1); occ = u > 0.5
lab, n = nd.label(~occ)
edge = set(np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(), lab[:, -1].ravel(), lab[:, :, 0].ravel(), lab[:, :, -1].ravel()]))) - {0}
ext = np.isin(lab, list(edge)); void = (~occ) & ~ext
shell = nd.binary_dilation(ext) & ~ext
outer = [bool(((phi[i] > 0.5) & shell).any()) for i in range(len(phi))]
filled = occ | void
print("cells", len(phi), "outer", sum(outer), "inner", len(phi) - sum(outer))
print("occupied voxels", int(occ.sum()), "enclosed void voxels", int(void.sum()), "void components", int(nd.label(void)[1]))
print("occupied / filled envelope = %.3f" % (occ.sum() / filled.sum()))

# Added: compare with the tension-belt exposure proxy (assignments.json), matched by address.
if len(sys.argv) > 2:
    import json
    a = json.load(open(sys.argv[2])); addr = json.loads(str(z["addresses"]))
    expo = dict(zip(a["addresses"], a["exposure"]))
    e = np.array([expo[addr[str(i)]] for i in z["ids"]], float)
    o = np.array(outer)
    print("exposure/max: inner median %.3f (range %.3f-%.3f); outer median %.3f (range %.3f-%.3f)" % (
        np.median(e[~o]) / e.max(), e[~o].min() / e.max(), e[~o].max() / e.max(), np.median(e[o]) / e.max(), e[o].min() / e.max(), e[o].max() / e.max()))
    top32 = np.argsort(-e)[:32]
    print("inner cells among the 32 most exposed (belt-eligible):", int((~o[top32]).sum()))
