"""Secondary comparison chosen after the fresh outcomes were available."""
import numpy as np

from benchmarks.stage_response import restoration_components as study


def compare():
    with np.load(study.cross.OUT/"fine_native.npz") as archive:
        ligand, label = archive["ligand"], archive["final"]
        upper = float(ligand[label==0].max())
        lower = float(ligand[label==2].min())
    assert upper < lower
    threshold = (upper+lower)/2
    summary = dict(timing="post hoc baseline; threshold estimated from original native cases only",
                   native_highest_switch=upper,native_lowest_retainer=lower,threshold=threshold)
    for lv,name in enumerate(("fine","coarse")):
        with np.load(study.OUT/f"focal_{lv}.npz") as z:
            include = z["ready"]==2
            truth = z["classes"][0,include]
            prediction = np.where(z["ligand"][include]<=threshold,0,2)
            summary[name]=dict(correct=int((truth==prediction).sum()),targets=len(truth),
                               switching_correct=int(((truth==prediction)&(truth==0)).sum()))
    with np.load(study.OUT/"components_fine.npz") as z:
        pairs=z["pairs"]
        corners=z["classes"][:,[0,15],:]
    with np.load(study.cross.OUT/"fine_native.npz") as z:
        lookup=dict(zip(zip(z["state_history"],z["state_cell"],strict=True),z["ligand"],strict=True))
    levels=np.array([[lookup[r,t],lookup[h,c]] for h,c,r,t in pairs])
    prediction=np.where(levels<=threshold,0,2)
    summary["four_primary_pairs"]=dict(reciprocal_cross_errors=int((corners[:,0,1]!=prediction[:,1]).sum()
                                           +(corners[:,1,0]!=prediction[:,0]).sum()),reciprocal_crosses=2*len(pairs))
    study.p.write_json(study.REVIEW/"posthoc_native_threshold.json",summary)


if __name__=="__main__":
    compare()
