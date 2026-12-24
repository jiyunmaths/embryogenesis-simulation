"""Post hoc decomposition of the frozen classifier's distances on the 19 false positives."""
import csv
import numpy as np
from scipy.spatial import cKDTree

from benchmarks.stage_response import lower_ligand_component_swap as s


def audit():
    s.parent.check(s.PIN)
    with np.load(s.path("fine")) as d, np.load(s.parent.OUT/"training.npz") as t:
        keep = (d["arm"]==5)&(d["origin"][d["recipient"]]==2)
        x = np.column_stack((d["x"][keep],d["ligand"][keep]))
        train,labels = t["x"],t["y"]
        scale = np.ptp(train,axis=0)
        hist,cell = (d[k][d["recipient"][keep]] for k in ("histories","cells"))
        distances = d["distance"][keep]
    squared = []
    nearest = []
    for label in (0,2):
        candidates=train[labels==label]
        _,idx=cKDTree(candidates/scale).query(x/scale)
        nearest.append(candidates[idx])
        squared.append(np.square((x-candidates[idx])/scale))
    contribution=squared[1]-squared[0]
    margin=distances[:,1]**2-distances[:,0]**2
    np.testing.assert_allclose(contribution.sum(axis=1),margin,atol=1e-13)
    tol=1e-12
    assert (margin>tol).all()
    same_state=(np.max(abs((nearest[1][:,:4]-nearest[0][:,:4])/scale[:4]),axis=1)<tol)
    same_ligand=(abs((nearest[1][:,4]-nearest[0][:,4])/scale[4])<tol)
    names=(*s.parent.LABELS,"ligand")
    rows=[]
    for i in range(len(hist)):
        rows.append(dict(history=int(hist[i]),cell=int(cell[i]),distance_to_NANOG=float(distances[i,0]),
                         distance_to_double_positive=float(distances[i,1]),squared_margin=float(margin[i]),
                         same_neighbor_state=bool(same_state[i]),same_neighbor_ligand=bool(same_ligand[i]),
                         **dict(zip(names,map(float,contribution[i]),strict=True))))
    with (s.REVIEW/"native_neighbor_margins.csv").open("x",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    s.p.write_json(s.REVIEW/"neighbor_audit.json",dict(
        status="descriptive inspection after reciprocal swaps",
        definition="Squared distance to nearest double-positive example minus squared distance to nearest NANOG example",
        same_neighbor_state=int(same_state.sum()),same_neighbor_ligand=int(same_ligand.sum()),
        both=int((same_state&same_ligand).sum()),sign_tolerance=tol,
        favours_NANOG=dict(zip(names,(contribution>tol).sum(axis=0).tolist(),strict=True)),
        favours_DP=dict(zip(names,(contribution<-tol).sum(axis=0).tolist(),strict=True)),
        mean_contribution=dict(zip(names,contribution.mean(axis=0).tolist(),strict=True))))


if __name__=="__main__":
    audit()
