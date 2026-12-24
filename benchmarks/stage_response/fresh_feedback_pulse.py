"""Fresh paired feedback-attenuation cohorts and opposing-pulse assays."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
from numba import njit
from scipy.integrate import solve_ivp

from embryo import noise_formation as nf
from benchmarks.stage_response.candidate1_subsets import ORDER, hill4

ROOT = Path(__file__).resolve().parents[2]
STUDY = "2026-11-25-fresh-feedback-pulse"
OUT = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-feedback-pulse-v1")
PIN = ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = ROOT / "archive/study-reviews" / STUDY
SOURCE = ROOT / "docs/fresh_identity_protocol.json"
CFG = json.loads(SOURCE.read_text())
P, L = CFG["parameters"], CFG["ligand_parameters"]
VALUES = tuple((P | L)[k] for k in ORDER)
X0 = np.array(CFG["initial_cell"])
F0 = CFG["formation"]["initial_ligand"]
BOUNDS = np.r_[nf.bounds(P), (P["vsfr1"] + P["vsfr2"]) / P["kdfr"], 1.]
ARMS = {"intact": (1., 1.), "self75": (.75, 1.), "self50": (.5, 1.), "secretion50": (1., .5)}
CLOCK = 2.3 / np.log(2)
SEED, COUNT, CELLS, FINE = 2026112503, 48, 16, .000625
ANCHOR = tuple(nf.hill(x, k, 4) for x, k in ((X0[0], P["Kag2"]), (X0[1], P["Kan"]), (X0[1], L["Kaf"])))
LEVELS = ("fine", "coarse")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write("\n")


def register():
    files = [SOURCE, Path(__file__), Path(__file__).with_name("fresh_feedback_pulse_score.py"),
             ROOT / "docs/fresh_feedback_pulse_protocol.md", Path(nf.__file__),
             Path(__file__).with_name("candidate1_subsets.py")]
    write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), arms=ARMS,
                         seed=SEED, preparations=COUNT, out=str(OUT),
                         hashes={str(f.relative_to(ROOT)): digest(f) for f in files}))


def verify():
    for f, expected in json.loads(PIN.read_text())["hashes"].items():
        if digest(ROOT / f) != expected:
            raise ValueError(f"Registered input changed: {f}")


@njit(nogil=True)
def advance(x, ligand, z, noisy, dt, pars, anchor, strengths, steps):
    (vg1, vg2, vn1, vn2, vr1, vr2, va, vin, kg, kn, kr, ke, kgg, kng, ken,
     knn, kgn, kgr, knr, kd, ka, ki, vf, kf, kdf, basal) = pars
    a, b = strengths
    ag, an, af = anchor
    ke3, ken3 = ke**3, ken**3
    kgg4, kng4, knn4, kgn4, kf4 = kgg**4, kng**4, knn**4, kgn**4, kf**4
    produced = lost = 0.
    clips = 0
    for step in range(steps):
        source = 0.
        for c in range(len(x)):
            g, n, r, e = x[c]
            e3 = e**3
            pg = (vg1*e3/(ke3+e3)+vg2*(a*hill4(g,kgg4)+(1-a)*ag))*(1-hill4(n,kng4))
            pn = (vn1*(1-e3/(ken3+e3))+vn2*(a*hill4(n,knn4)+(1-a)*an))*(1-hill4(g,kgn4))
            pr = vr2*g/(kgr+g)+vr1*(1-n/(knr+n))
            dg, dn, dr = kg*g, kn*n, kr*r
            de = va*r*ligand/(ligand+kd)*(1-e)/(ka+1-e)-vin*e/(ki+e)
            source += basal+vf*(b*hill4(n,kf4)+(1-b)*af)
            g, n, r, e = g+dt*(pg-dg), n+dt*(pn-dn), r+dt*(pr-dr), e+dt*de
            if noisy:
                g += np.sqrt(dt*(pg+dg)/100.)*z[step,c,0]
                n += np.sqrt(dt*(pn+dn)/100.)*z[step,c,1]
                r += np.sqrt(dt*(pr+dr)/100.)*z[step,c,2]
            clips += int(g<0)+int(n<0)+int(r<0)+int(e<0)+int(e>1)
            x[c,0], x[c,1], x[c,2], x[c,3] = max(0.,g), max(0.,n), max(0.,r), min(1.,max(0.,e))
        added = dt*source/len(x)
        removed = dt*kdf*ligand
        ligand += added-removed
        produced += added
        lost += removed
    return ligand, produced, lost, clips


def formation(history):
    rng = np.random.default_rng([SEED, history if history >= 0 else COUNT])
    stride = round(1/FINE)
    x = np.broadcast_to(X0, (len(ARMS), 2, CELLS, 4)).copy()
    pool = np.full(x.shape[:2], F0)
    totals = np.zeros((*pool.shape, 3))
    states = np.empty((201, *x.shape))
    ligands = np.empty((201, *pool.shape))
    states[0], ligands[0] = x, pool
    empty = np.empty((0, CELLS, 3))
    for t in range(1,201):
        noisy = t <= 100 and history >= 0
        if noisy:
            fine = rng.standard_normal((stride, CELLS, 3))
            coarse = (fine[::2]+fine[1::2])/np.sqrt(2)
        else:
            fine = coarse = empty
        for i, strengths in enumerate(ARMS.values()):
            for lv, z in enumerate((fine, coarse)):
                val, src, loss, clips = advance(x[i,lv], pool[i,lv], z, noisy, FINE*(lv+1),
                                                VALUES, ANCHOR, strengths, stride//(lv+1))
                pool[i,lv] = val
                totals[i,lv] += [src,loss,clips]
        states[t], ligands[t] = x, pool
    error = np.max(abs(pool-F0-totals[...,0]+totals[...,1]))
    if error > 1e-9 or not np.isfinite(states).all() or np.min(ligands)<0:
        raise ValueError(f"Formation state/budget failure: {history}, {error}")
    if history < 0 and (np.ptp(states,axis=-2).max() or np.max(abs(states-X0))>1e-8):
        raise ValueError("Noise-free root moved or cells diverged")
    path = OUT / ("noise_off.npz" if history < 0 else f"formation_{history:02d}.npz")
    save(path, states=states, ligand=ligands, totals=totals, budget_error=error)


def save(path, **arrays):
    tmp = path.with_suffix(".part")
    with tmp.open("xb") as f:
        np.savez_compressed(f, **arrays)
    tmp.rename(path)


def pack(x, ligand):
    return np.column_stack((x.reshape(len(x), -1),ligand))


def unpack(y):
    return y[:,:-1].reshape(len(y),CELLS,4), y[:,-1]


def rhs(y, strengths, cue):
    x, pool = unpack(y)
    g, n, r, e = x.transpose(2,0,1)
    signal = pool[:,None] if cue is None else cue
    pg,dg,pn,dn,pr,dr,de = nf.cell_terms(P,g,n,r,e,signal)
    a,b = strengths
    pg += (1-a)*P["vsg2"]*(ANCHOR[0]-nf.hill(g,P["Kag2"],4))*(1-nf.hill(n,P["Kig"],4))
    pn += (1-a)*P["vsn2"]*(ANCHOR[1]-nf.hill(n,P["Kan"],4))*(1-nf.hill(g,P["Kin2"],4))
    q = b*nf.ligand_production(L,n)+(1-b)*(L["basal"]+L["vsf"]*ANCHOR[2])
    return pack(np.stack((pg-dg,pn-dn,pr-dr,de),axis=-1),q.mean(1)-L["kdf"]*pool)


def integrate(start, strengths, cue, times, method):
    def rates(t, flat):
        return rhs(flat.reshape(start.shape), strengths, cue).ravel()
    sol = solve_ivp(rates,(0.,times[-1]),start.ravel(),method=method,t_eval=times,
                    rtol=2e-9,atol=1e-11,max_step=.4)
    samples = sol.y.T.reshape(len(sol.t),*start.shape)
    if not sol.success or len(sol.t)!=len(times) or not np.isfinite(samples).all() or samples.min() < -1e-8:
        raise ValueError(f"Failed deterministic path: {sol.message}")
    x,_ = unpack(samples.reshape(-1,start.shape[-1]))
    if x[...,3].max()>1+1e-8:
        raise ValueError("ERK exceeded its activity bound")
    drift,_ = unpack(rhs(samples[-1], strengths, cue))
    return samples, np.max(abs(drift/BOUNDS),axis=-1)


def controls():
    # Independently check the compiled deterministic update, both at the root and away.
    rng = np.random.default_rng(404)
    x = X0*rng.uniform(.4,1.4,(CELLS,4))
    empty = np.empty((0,CELLS,3))
    doc = {}
    for arm,strengths in ARMS.items():
        ref = pack(x[None],[.11])
        moved = x.copy()
        f,*_ = advance(moved,.11,empty,False,FINE,VALUES,ANCHOR,strengths,1)
        err = float(np.max(abs(pack(moved[None],[f])-ref-FINE*rhs(ref,strengths,None))))
        root = pack(np.broadcast_to(X0,(1,CELLS,4)),[F0])
        residual = float(np.max(abs(rhs(root,strengths,None))))
        assert err < 1e-12 and residual < 1e-10
        results = []
        for origin,cue in ((0,0.),(1,.2)):
            probe = np.broadcast_to(X0,(1,CELLS,4)).copy()
            probe[...,0] = BOUNDS[0]*(.95 if origin==1 else .01)
            probe[...,1] = BOUNDS[1]*(.95 if origin==0 else .01)
            end,_ = integrate(pack(probe,[F0]),strengths,cue,np.array([0.,200.]),"DOP853")
            state,_ = unpack(end[-1])
            results.append((state[0,0,:2]/BOUNDS[:2]).tolist())
        doc[arm] = dict(step_error=err,root_residual=residual,instructed_GN=results)
    return doc


def tags(states, hi=.8, lo=.1):
    g,n = (states[...,:2]/BOUNDS[:2]).transpose(3,0,1,2)
    return np.stack(((n>=hi)&(g<=lo),(g>=hi)&(n<=lo)),axis=-1)


def windows(labels):
    """Input time × history × cell × marker; preserve the same cell for the entire window."""
    return np.lib.stride_tricks.sliding_window_view(labels,11,axis=0).all(axis=-1)


def challenge(arm,lv,ids,x,pools):
    strengths = ARMS[arm]
    start = pack(x,pools)
    audits = []
    for env,restore in (("native",None),("common",.09375)):
        for branch,cue in (("sham",restore),("low",0.),("high",.2)):
            pulse,_ = integrate(start,strengths,cue,np.arange(25)/CLOCK,"DOP853")
            follow,drift = integrate(pulse[-1],strengths,restore,np.arange(481)/CLOCK,"DOP853")
            save(OUT/f"{arm}_{lv}_{env}_{branch}.npz",ids=ids,pulse=pulse,follow=follow,drift=drift)
            if lv=="fine":
                pc,_ = integrate(start[:1],strengths,cue,np.arange(25)/CLOCK,"RK45")
                fc,dc = integrate(pc[-1],strengths,restore,np.arange(481)/CLOCK,"RK45")
                norm = np.r_[np.tile(BOUNDS,CELLS),1.]
                err = max(np.max(abs(y-z[:,:1])/norm) for y,z in ((pc,pulse),(fc,follow)))
                mismatch = 0
                for y,z in ((pc,pulse),(fc,follow)):
                    a = y[:,:,:-1].reshape(len(y),1,CELLS,4)
                    b = z[:,:1,:-1].reshape(len(z),1,CELLS,4)
                    mismatch += np.count_nonzero(tags(a)!=tags(b))
                assert err<1e-5 and mismatch==0 and np.array_equal(dc<1e-6,drift[:1]<1e-6)
                audits.append(dict(environment=env,branch=branch,id=int(ids[0]),error=float(err),mismatch=int(mismatch)))
    return audits


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token = OUT/"registration.sha256"
    if token.exists():
        if token.read_text().strip()!=digest(PIN):
            raise ValueError("Different registration in output folder")
    else:
        token.write_text(digest(PIN)+"\n")
    checks = controls()
    for hist in [-1,*range(COUNT)]:
        # Compile ahead of the thread pool.
        if hist==-1 and not (OUT/"noise_off.npz").exists():
            formation(hist)
    histories = [h for h in range(COUNT) if not (OUT/f"formation_{h:02d}.npz").exists()]
    with ThreadPoolExecutor(max_workers=5) as workers:
        list(workers.map(formation,histories))
    print("Formation complete on both clocks",flush=True)
    endpoints = []
    for h in range(COUNT):
        with np.load(OUT/f"formation_{h:02d}.npz") as data:
            endpoints.append((data["states"][-11:],data["ligand"][-1]))
    audits = {}
    for ai,arm in enumerate(ARMS):
        for li,lv in enumerate(LEVELS):
            tail = np.stack([x[:,ai,li] for x,_ in endpoints],axis=1)
            qualified = (tags(tail).all(0).sum(1)>=2).all(1)
            ids = np.flatnonzero(qualified)
            print(arm,lv,len(ids),"formed",flush=True)
            if len(ids):
                audits[f"{arm}_{lv}"] = challenge(arm,lv,ids,tail[-1,ids],np.array([endpoints[i][1][ai,li] for i in ids]))
    write_json(OUT/"run.json",dict(pin=digest(PIN),controls=checks,solver_audits=audits,
                                  files={f.name:digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    args = parser.parse_args()
    {"register":register,"run":run}[args.action]()
