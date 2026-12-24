"""Sub-slice placement of a detector acquiring full 2 µm-spaced optical sections."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from benchmarks import blastocyst_clipping_control as test


HERE = Path(__file__).resolve().parent
PROTOCOL = HERE/"axial_phase_protocol.md"
LOCK = "ae00859ce9833c970a35e0c5da5800dbbebc5b530a1b69ac8541dc6c3098917c"


def grid(spacing,z_um):
    dx,dy,_ = spacing
    ax,ay,az = test.AREA_AXES
    x = dx*(np.arange(256)-128.)[None,None,:]/ax
    y = dy*(np.arange(256)-128.)[None,:,None]/ay
    z = z_um[:,None,None]/az
    r2 = x*x+y*y+z*z
    tissue = np.where(r2<=.95**2,110,np.where(r2<=1.,114,100)).astype(np.uint16)
    return x,z,r2,tissue


def frames_for_setting(params):
    embryo, profile, cosine = params
    spacing=profile["spacing"]
    dx,dy,dz=spacing
    candidates=np.arange(-40.,.25,.25)
    blank=test.preprocess_phantom(grid(spacing,candidates)[3])
    areas=[test.face_area(plane,dx*dy) for plane in blank]
    rows=[]
    for i,(b,target) in enumerate(zip(profile["bursts"],profile["areas"])):
        fraction=i/(len(profile["areas"])-1)
        rad=np.cbrt(3*np.interp(fraction,[0,1],profile["volumes"])/(4*np.pi))/test.R_EQ
        lower=candidates[test.best_cut(areas,target)]
        full_origin=-40.+(lower+40.)%dz
        for policy,z0 in [("phase_reference",full_origin),("phase_shared_cut",lower)]:
            x,z,r2,tissue=grid(spacing,z0+np.arange(41)*dz)
            proj=x*np.sqrt(1-cosine**2)+z*cosine
            tangential=np.maximum(0.,r2-proj*proj)/(rad/np.sqrt(.55))**2
            for arm,dist in [("stationary",.65),("moving",.65-.35*fraction)]:
                lumen=((proj-dist)/(.55*rad))**2+tangential<=1.
                if np.any(lumen & (tissue==100)):
                    raise ValueError("Lumen exceeds tissue")
                stack=test.preprocess_phantom(np.where(lumen,100,tissue).astype(np.uint16),
                                              verify=(cosine==0 and i==0))
                area=test.face_area(stack[0],dx*dy)
                reference=policy=="phase_reference"
                rows.append(dict(embryo=embryo,burst=b,policy=policy,arm=arm,cosine=float(cosine),
                                 first_z=float(z0),achieved_area=area,target_area=None if reference else target,
                                 matched=bool(reference or abs(area-target)<=max(350.,.1*target)),
                                 **test.observe(stack,spacing)))
    return rows


def main(out,workers):
    profiles,targets,_=test.inputs(test.DATA)
    primary=json.loads((out.parent/"summary.json").read_text())
    if (test.digest(PROTOCOL)!=LOCK or primary["profiles"]!=profiles
            or test.digest(Path(test.__file__))!=primary["hashes"]["code"]):
        raise ValueError("Sensitivity protocol or primary code/inputs changed")
    out.mkdir(parents=True,exist_ok=True)
    if (out/"summary.json").exists():
        raise FileExistsError(out/"summary.json")
    (out/"protocol.md").write_bytes(PROTOCOL.read_bytes())
    jobs=[(e,p,c) for e,p in profiles.items() for c in test.COSINES]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        frames=[row for batch in pool.map(frames_for_setting,jobs) for row in batch]
    runs=[]
    for c in test.COSINES:
        for arm in ("stationary","moving"):
            for policy in ("phase_reference","phase_shared_cut"):
                groups={e:[r for r in frames if (r["cosine"],r["embryo"],r["policy"],r["arm"])==(c,e,policy,arm)]
                        for e in profiles}
                for e,score in test.score_sets(groups,targets).items():
                    runs.append(dict(embryo=e,cosine=float(c),arm=arm,policy=policy,
                                     matched=all(r["matched"] for r in groups[e]),**score))
    test.save(out/"frames.json",frames)
    test.save(out/"summary.json",dict(runs=runs,protocol_sha256=LOCK,code_sha256=test.digest(Path(__file__)),
                                      primary_sha256=test.digest(out.parent/"summary.json")))
    print(f"Verified {len(runs)} phase-specific trajectory scores",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=test.DATA/"blastocyst-clipping-control-v1/axial_phase")
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    main(args.out,args.workers)
