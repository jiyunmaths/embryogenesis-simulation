"""Independently rescore the primary contrast and test the angular observation rule."""
import json
import statistics

import numpy as np

from forecast import HERE, digest
from score import controls,cone_means,adjusted,angles

results=json.loads((HERE/"scores.json").read_text())
manifest=json.loads((HERE/"forecast.json").read_text())
assert results["forecast_sha256"]==digest(HERE/"forecast.json")
assert manifest["field_sha256"]==digest(HERE/"predicted_fields.npz")
assert results["score_sha256"]==digest(HERE/"score.py")
budgets=[v["max_budget_error"] for e in manifest["entries"] for v in e["solvers"].values()]
assert max(budgets)<8e-7

# Give every synthetic direction the same depth distribution and a planted angular deficit.
dirs=controls(256)
true_direction=dirs[11]
xyz=np.repeat(dirs,4,axis=0)
depth=np.tile([6.,10.,14.,18.],len(dirs))
signal=1.-.01*depth-.1*np.exp(-angles(true_direction,xyz)**2/200.)
raw,n=cone_means(xyz,np.column_stack((signal,adjusted(signal,depth))),dirs)
angle=angles(true_direction,dirs[np.argmin(raw,axis=0)])
assert np.max(angle)<12
r=np.deg2rad(36.7)
rot=np.array([[1,0,0],[0,np.cos(r),-np.sin(r)],[0,np.sin(r),np.cos(r)]])
other,n2=cone_means(xyz@rot,np.column_stack((signal,adjusted(signal,depth))),dirs@rot)
np.testing.assert_array_equal(n,n2)
np.testing.assert_allclose(raw,other,atol=1e-14,rtol=0)
base,_=cone_means(xyz,adjusted(1.-.01*depth,depth)[:,None],dirs)
assert np.max(abs(base))<1e-14

# Reconstruct the primary score independently, then vary bin width as a labeled
# post-score sensitivity. Use the same ranges and observed direction.
e=next(q for q in manifest["entries"] if q["label"]=="t2.5_h1.5_c2.0")
d=np.array(next(r["axis"] for r in results["survey"] if r["k"]=="1.8"))
with np.load(HERE/"predicted_fields.npz") as f:
    l=e["label"]
    xy=f[l+"_xyz"]
    rad=np.sqrt(np.sum(xy**2,axis=1))
    dep=f[l+"_depth"]
    R=e["acquisition"]["R"]
    mask=(dep>=4)&(rad/R>=.65)&(rad/R<=.85)
    points=xy[mask]/rad[mask,None]
    dep=dep[mask]
    values=f[l+"_moderate"][mask]

def evaluate(x):
    sector=lambda v: x[np.sum(points*v,axis=1)>=np.cos(np.pi/10)]
    found=statistics.mean(sector(d))
    candidates=[statistics.mean(sector(v)) for v in dirs if len(sector(v))>=20]
    return found,sum(c<found-1e-12 for c in candidates),len(candidates)

primary=next(q for q in results["comparisons"] if q["entry"]==e["label"] and q["scenario"]=="moderate" and q["cavity_threshold"]==1.8)
res=[]
for width in (.5,1.,2.,4.):
    groups=np.floor(dep/width).astype(int)
    expected={i:statistics.mean(values[groups==i]) for i in np.unique(groups)}
    data=values-np.array([expected[i] for i in groups])
    mean,less,total=evaluate(data)
    if width==2:
        assert abs(mean-primary["adjusted"]["observed_value"])<1e-12
        assert less==primary["adjusted"]["better"] and total==primary["adjusted"]["eligible"]
    res.append(dict(bin_um=width,mean=mean,more_depleted=int(less),n=total))
raw_mean,less,total=evaluate(values)
assert abs(raw_mean-primary["raw"]["observed_value"])<1e-12 and less==primary["raw"]["better"]
check=dict(passed=True,synthetic_recovery_angles_deg=angle.tolist(),joint_rotation_equal=True,max_budget_error=max(budgets),
           independently_rescored_primary=True,post_score_depth_bin_sensitivity=res,verified_scores_sha256=digest(HERE/"scores.json"))
(HERE/"verification.json").write_text(json.dumps(check,indent=2)+"\n")
