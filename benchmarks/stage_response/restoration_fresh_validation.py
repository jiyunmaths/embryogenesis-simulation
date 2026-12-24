"""Prospective restoration and whole-tissue challenges on an independent cohort."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from numba import njit

from benchmarks.stage_response import restoration_components as study
from benchmarks.stage_response import noisy_pulse as noisy
from benchmarks.stage_response import single_nanog_pulse as single
from benchmarks.stage_response.candidate1_subsets import hill4
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

p, model, restoration = study.p, study.model, study.restoration
feedback = restoration.feedback
SEED = 2026112517
IDS = np.arange(1001, 1049)
PIN = study.LAUNCH/"fresh_registration.json"
OUT = study.OUT


def register():
    study.check(study.FORECAST)
    files = [Path(__file__), study.FORECAST, Path(p.__file__), Path(noisy.__file__),
             Path(single.__file__), Path(feedback.__file__), Path(model.nf.__file__)]
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), seed=SEED,
                           histories=IDS.tolist(), hashes={str(f):p.digest(f) for f in files}))


def formation(h):
    rng = np.random.default_rng([SEED, int(h), 0])
    x = np.broadcast_to(p.X0, (2, p.CELLS, 4)).copy()
    pool = np.full(2, p.F0)
    budget = np.zeros(2)
    empty = np.empty((0, p.CELLS, 3))
    tail = []
    for t in range(1, 201):
        add_noise = t <= 100
        z = rng.standard_normal((noisy.STEPS, p.CELLS, 3)) if add_noise else empty
        for lv in (0, 1):
            normals = (z[::2]+z[1::2])/np.sqrt(2) if lv and add_noise else z
            pool[lv], src, loss, _ = p.advance(x[lv], pool[lv], normals, add_noise,
                        p.FINE*(lv+1), p.VALUES, p.ANCHOR, (1.,1.), noisy.STEPS//(lv+1))
            budget[lv] += src-loss
        if t >= 190:
            tail.append(x.copy())
    if np.max(abs(pool-p.F0-budget)) >= 1e-9 or not np.isfinite(tail).all():
        raise ValueError(f"Formation check failed in {h}")
    bands = restoration.labels(np.array(tail))
    origins = np.where((bands==bands[0]).all(0) & (bands[0]<2), bands[0], -1)
    return x, pool, origins


def checkpoint(start, origin):
    """Live donors supply the two signals. The scored recipient is the whole-pulse target."""
    h, cell = np.nonzero(origin==0)
    whole = p.integrate(start, (1.,1.), .2, np.arange(49)/p.CLOCK, "DOP853")[0]
    pulse_band = restoration.labels(whole[-5:,:,:-1].reshape(5,-1,p.CELLS,4))[:,h,cell]
    at160 = p.integrate(whole[-1], (1.,1.), None, np.array([0.,160.])/p.CLOCK, "DOP853")[0][-1]
    x160 = p.unpack(at160)[0][h,cell]
    donor = []
    for begin in range(0,len(h),32):
        sl = slice(begin,begin+32)
        mask = cell[sl,None]==np.arange(p.CELLS)
        single_end = single.pulse(start[h[sl]],mask,"DOP853")[-1]
        donor_end = p.integrate(single_end,(1.,1.),None,np.array([0.,160.])/p.CLOCK,"DOP853")[0][-1]
        donor.extend(donor_end[:,-1])
    f = np.array(donor)
    anchor = feedback.activation(x160[:,0])
    rhs = lambda t, x: feedback.rates(x,f,.25,anchor)
    times = np.r_[0, np.arange(145,170)]/p.CLOCK
    prefix = model.solve(x160,rhs,"DOP853",times)
    drift = abs(rhs(0,prefix[-1])/p.BOUNDS).max(axis=1)
    ready = classify(restoration.labels(prefix[1:]),drift)
    return dict(h=h,cell=cell,ligand=f,x160=x160,anchor=anchor,x=prefix[-1],ready=ready,
                pulse_switched=(pulse_band==1).all(0))


@njit(nogil=True)
def noisy_fixed(x, f, anchor, gain, z, dt, pars):
    # Fixed perceived ligand, target-specific production match, inherited chemical noise law.
    (vg1,vg2,vn1,vn2,vr1,vr2,va,vin,kg,kn,kr,ke,kgg,kng,ken,
     knn,kgn,kgr,knr,kd,ka,ki,_,_,_,_) = pars
    clips = 0
    for step in range(z.shape[0]):
        for c in range(len(x)):
            g,n,r,e = x[c]
            pg = (vg1*e**3/(ke**3+e**3)+vg2*(gain*hill4(g,kgg**4)+(1-gain)*anchor[c]))*(1-hill4(n,kng**4))
            pn = (vn1*(1-e**3/(ken**3+e**3))+vn2*hill4(n,knn**4))*(1-hill4(g,kgn**4))
            pr = vr2*g/(kgr+g)+vr1*(1-n/(knr+n))
            de = va*r*f[c]/(f[c]+kd)*(1-e)/(ka+1-e)-vin*e/(ki+e)
            g += dt*(pg-kg*g)+np.sqrt(dt*(pg+kg*g)/100.)*z[step,c,0]
            n += dt*(pn-kn*n)+np.sqrt(dt*(pn+kn*n)/100.)*z[step,c,1]
            r += dt*(pr-kr*r)+np.sqrt(dt*(pr+kr*r)/100.)*z[step,c,2]
            e += dt*de
            clips += int(g<0)+int(n<0)+int(r<0)+int(e<0)+int(e>1)
            x[c,0],x[c,1],x[c,2],x[c,3] = max(0.,g),max(0.,n),max(0.,r),min(1.,max(0.,e))
    return clips


def kernel_audit():
    rng=np.random.default_rng(319)
    x=np.tile(p.X0,(16,1))*rng.uniform(.6,1.3,(16,4))
    f=np.linspace(.05,.13,16)
    anchor=feedback.activation(.7*x[:,0])
    z=rng.normal(size=(1,16,3))
    error=0.
    for gain in (1.,.25):
        g,n,r,e=x.T
        pg,dg,pn,dn,pr,dr,_=model.nf.cell_terms(p.P,g,n,r,e,f)
        pg+=(1-gain)*p.P["vsg2"]*(anchor-feedback.activation(g))*feedback.permissive(n)
        want=x+p.FINE*feedback.independent_rates(x,f,gain,anchor)
        want[:,:3]+=np.sqrt(p.FINE*np.column_stack((pg+dg,pn+dn,pr+dr))/100)*z[0]
        actual=x.copy()
        noisy_fixed(actual,f,anchor,gain,z,p.FINE,p.VALUES)
        np.testing.assert_allclose(actual,want,rtol=1e-13,atol=1e-13)
        error=max(error,float(np.max(abs(actual-want))))
    return error


def noise_segment(args):
    hid, lv, cells, x, f, anchor = args
    rng = np.random.default_rng([SEED,int(hid),1])
    state = np.stack((x,x))
    clips = np.zeros(2,dtype=np.int64)
    for _ in range(100):
        # Generate all 16 streams so eligibility and cell order cannot shift the noise of another cell.
        z = rng.standard_normal((noisy.STEPS,p.CELLS,3))[:,cells].copy()
        if lv:
            z = (z[::2]+z[1::2])/np.sqrt(2)
        for j, gain in enumerate((1.,.25)):
            clips[j] += noisy_fixed(state[j],f,anchor,gain,z,p.FINE*(lv+1),p.VALUES)
    return state,clips


def intact_tissue(args):
    hid,x,pool,origin = args
    classes, errors, rates = [], [], []
    for pulse in (True,False):
        for noise in (False,True):
            cue = np.full(p.CELLS,.2 if pulse else noisy.LIVE)
            result=noisy.simulate(x,pool,cue,48,100 if noise else None,(SEED,int(hid),2))
            both_levels,drifts=[],[]
            for lv,(end,lig) in enumerate(result["end"]):
                cell_rates,_=p.unpack(p.rhs(p.pack(end[None],np.array([lig])),(1.,1.),None))
                drift=abs(cell_rates[0]/p.BOUNDS).max(axis=1)
                both_levels.append(classify(result["cls"][lv,-25:],drift))
                drifts.append(drift)
            classes.append(both_levels)
            rates.append(drifts)
            errors.append(max(result["budget"]))
    if max(errors) >= 1e-9:
        raise ValueError(f"Whole-tissue ligand budget failed in {hid}")
    return classes,rates,errors


def audit_archive():
    ids,start,origins=single.cohort.source("fine")
    chosen=np.isin(ids,[25,19])
    a=checkpoint(start[chosen],origins[chosen])
    history=ids[chosen][a["h"]]
    old_ids,old_cells,old_f,_,_,old_x,_=study.cross.load_source("fine")
    lookup={(h,c):i for i,(h,c) in enumerate(zip(old_ids,old_cells,strict=True))}
    ix=[lookup[h,c] for h,c in zip(history,a["cell"],strict=True)]
    # Original focal traces interpolated hourly donors; directly integrated whole donors here.
    errors=dict(ligand=float(np.max(abs(a["ligand"]-old_f[ix]))),
                state=float(np.max(abs(a["x"]-old_x[ix,1])/p.BOUNDS)))
    c,_,_=study.final_window(a["x"],lambda q:model.target_rhs(q,a["ligand"]))
    np.testing.assert_array_equal(c,np.where(history==25,0,2))
    if max(errors.values())>1e-5 or not np.all(a["ready"]==2):
        raise ValueError(f"Archived reconstruction failed {errors}")
    return errors


def run():
    study.check(PIN)
    study.check(study.FORECAST)
    audit=dict(archive=audit_archive(),kernel=kernel_audit())
    forecast=study.cross.read(study.FORECAST)
    print("Archived reconstruction and paired-noise kernel passed",audit,flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        forms=list(pool.map(formation,IDS))
        states,pools,origins=map(np.stack,zip(*forms,strict=True))
        p.save(OUT/"formation.npz",histories=IDS,state=states,ligand=pools,origin=origins)
        eligible=((origins==0).sum(-1)>=2)&((origins==1).sum(-1)>=2)
        print("Formation eligible, fine/coarse",eligible.sum(0).tolist(),flush=True)
        for lv in (0,1):
            select=eligible[:,lv]
            ids=IDS[select]
            initial=p.pack(states[select,lv],pools[select,lv])
            a=checkpoint(initial,origins[select,lv])
            histories=ids[a["h"]]
            x,f,anchor=a["x"],a["ligand"],a["anchor"]
            feature=np.column_stack((x,f))
            predictions=np.stack([study.predict(feature,m,lig) for m,lig in
                           ((forecast["selected"],True),(forecast["selected"],False),(0,True))])
            groups=[histories==h for h in ids]
            jobs=[(h,lv,a["cell"][g],x[g],f[g],anchor[g]) for h,g in zip(ids,groups,strict=True)]
            pieces=list(pool.map(noise_segment,jobs))
            noisy_start=np.concatenate([v[0] for v in pieces],axis=1)
            classes,ends,rates=[],[],[]
            for j,gain in enumerate((1.,.25)):
                rhs=lambda q:feedback.rates(q,f,gain,anchor)
                for with_noise in (False,True):
                    initial_state=noisy_start[j] if with_noise else x
                    y,endpoint,drift=study.final_window(initial_state,rhs,elapsed=100*p.CLOCK if with_noise else 0)
                    classes.append(y)
                    ends.append(endpoint)
                    rates.append(drift)
            p.save(OUT/f"focal_{lv}.npz",**a,history=histories,forecast=predictions,
                   classes=classes,endpoint=ends,drift=rates,noise_end=noisy_start,
                   clips=np.stack([v[1] for v in pieces]))
            print("Focal assay complete on level",lv,flush=True)
        select=eligible[:,0]
        jobs=zip(IDS[select],states[select,0],pools[select,0],origins[select,0],strict=True)
        tissue=list(pool.map(intact_tissue,jobs))
        cls,rate,budget=map(np.array,zip(*tissue,strict=True))
        p.save(OUT/"tissue.npz",history=IDS[select],origin=origins[select,0],classes=cls,drift=rate,budget=budget)
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),forecast=p.digest(study.FORECAST),
                    audits=audit,hashes={f.name:p.digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
