"""Forecast from pre-depletion marker concentrations and score against full receptor dynamics."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_fresh_forecast as parent
from benchmarks.stage_response.progenitor_fold_forecast import BASE, ROOT, digest, predict, save
from embryo.noise_formation import cell_terms, ligand_production

NAME = 'progenitor-snapshot-forecast-v1'
STUDY = '2026-11-23-progenitor-snapshot-forecast'
LAUNCH = ROOT/'archive/study-launches'/STUDY
REVIEW = ROOT/'archive/study-reviews'/STUDY
IDS = range(36, 72)
T = parent.CLOCK[::5]
METHODS = ('constant', 'fixed', 'dynamic')


def receptor(g, n, p):
    return (p['vsfr2']*g/(g+p['Kafr']) + p['vsfr1']*p['Kifr']/(n+p['Kifr']))/p['kdfr']


def steady_erk(r, ligand, gains, p):
    activation = gains*p['va']*r*ligand/(ligand+p['Kd'])
    a = p['vin']-activation
    b = activation*(1-p['Ki'])-p['vin']*(1+p['Ka'])
    c = activation*p['Ki']
    return 2*c/(np.sqrt(b*b-4*a*c)-b)


def infer_gains(markers, ligand, p):
    if ligand <= 0:
        raise ValueError('Positive initial ligand required to identify ERK gain')
    g, n = markers.T
    r = receptor(g,n,p)
    if np.any(r <= 0):
        raise ValueError('Positive receptor abundance required')
    bg, bn = (p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']

    def residual(e):
        pg,dg,pn,dn,*_ = cell_terms(p,g,n,r,e,ligand)
        return (pg-dg)/bg-(pn-dn)/bn

    lo, hi = np.zeros(len(g)), np.ones(len(g))
    boundary = (residual(lo)>=0) | (residual(hi)<=0)
    for _ in range(60):
        mid = (lo+hi)/2
        below = residual(mid) < 0
        lo,hi = np.where(below,mid,lo), np.where(below,hi,mid)
    e = np.clip((lo+hi)/2, 1e-10, 1-1e-10)
    gain = (p['vin']*e/(p['Ki']+e)*(p['Ka']+1-e)/(1-e)
            *(ligand+p['Kd'])/(p['va']*r*ligand))
    return gain, boundary


def reduced_rhs(t, y, gains, p, l):
    g,n = y[:-1].reshape(-1,2).T
    ligand = y[-1]
    r = receptor(g,n,p)
    e = steady_erk(r,ligand,gains,p)
    pg,dg,pn,dn,*_ = cell_terms(p,g,n,r,e,ligand)
    out = np.empty_like(y)
    out[:-1:2], out[1:-1:2] = pg-dg, pn-dn
    out[-1] = ligand_production(l,n).mean()-l['kdf']*ligand
    return out


def changing(markers, f0, gain, p, l, method):
    sol = solve_ivp(reduced_rhs,(T[0],T[-1]),np.r_[markers.ravel(),f0],args=(gain,p,l),
                    method=method,t_eval=T,rtol=1e-10,atol=1e-12,max_step=15.)
    if not sol.success or not np.isfinite(sol.y).all() or sol.y.min() < -1e-9:
        raise ValueError('Reduced solver failed')
    return sol.y.T


def fixed_source(n, f0, l):
    final = ligand_production(l,n).mean()/l['kdf']
    return final+(f0-final)*np.exp(-l['kdf']*T)


def snapshot_predictions(markers, f0, roster, gains, p, l):
    curves = {}
    calls = []
    for op, keep in parent.operations(roster).items():
        reduced = changing(markers[keep],f0,gains[keep],p,l,'LSODA')
        waves = dict(constant=np.full_like(T,f0), fixed=fixed_source(markers[keep,1],f0,l),
                     dynamic=reduced[:,-1])
        for name,wave in waves.items():
            curves[f'{op}_{name}'] = wave
        curves[f'{op}_reduced'] = reduced
        curves[f'{op}_keep'] = keep
        direct = parent.classify(reduced[-1,:-1].reshape(-1,2))
        for j,i in enumerate(keep):
            if roster[i]=='C':
                guesses = {name:predict(T,wave,gains[i],16.)['duration'] for name,wave in waves.items()}
                calls.append(dict(op=op,cell=int(i),direct=str(direct[j]),**guesses))
    return curves,calls


def forecast(history, out):
    folder = out/f'h{history}'
    folder.mkdir()
    initial,start,true_gain = parent.prepare(history)
    full = parent.pool_for(true_gain)
    adapted = parent.integrate(full,start,np.arange(0.,601.,5.),'LSODA')[-1]
    markers = adapted[:-3].reshape(-1,4)[:,:2].copy()
    f0 = float(adapted[-3])
    gain,boundary = infer_gains(markers,f0,parent.model.params())
    roster = parent.classify(markers)
    curves,calls = snapshot_predictions(markers,f0,roster,gain,parent.model.params(),parent.model.ligand())
    # Keep scoring-only inputs physically separate from the forecast product.
    np.savez_compressed(folder/'truth_start.npz',initial=initial,start=start,gain=true_gain,adapted=adapted)
    f = folder/'forecast.npz'
    np.savez_compressed(f,markers=markers,f0=f0,inferred=gain,boundary=boundary,
                        roster=roster,t=T,**curves)
    return dict(history=history,amplitude=(0.,.25,.75)[history%3],roster=roster.tolist(),
                ops=list(parent.operations(roster)),calls=calls,sha256=digest(f))


def verify_seal(out):
    seal = json.loads((out/'seal.json').read_text())
    if digest(out/'forecasts.json')!=seal['predictions'] or digest(LAUNCH/'registration_pins.json')!=seal['registration']:
        raise ValueError('Changed forecast or registration')
    rows = json.loads((out/'forecasts.json').read_text())
    if [r['history'] for r in rows]!=list(IDS):
        raise ValueError('Forecast history roster mismatch')
    for r in rows:
        if digest(out/f'h{r["history"]}'/'forecast.npz')!=r['sha256']:
            raise ValueError('Changed waveform')
    return rows


def reference(history, out):
    folder = out/f'h{history}'
    with np.load(folder/'truth_start.npz') as a:
        start,gain,adapted = (a[k] for k in ('start','gain','adapted'))
    full = parent.pool_for(gain)
    times = np.arange(0.,601.,5.)
    pre_ls = parent.integrate(full,start,times,'LSODA')
    pre_rad = parent.integrate(full,start,times,'Radau')
    replays = np.array_equal(pre_ls[-1],adapted)
    error = float(np.max(abs(pre_ls[:,:-2]-pre_rad[:,:-2])/full.units))
    common = parent.quality(full,pre_rad,start)
    common_ls = parent.quality(full,pre_ls,start)
    roster = parent.classify(adapted[:-3].reshape(-1,4))
    rad_roster = parent.classify(pre_rad[-1,:-3].reshape(-1,4))
    results = []
    with np.load(folder/'forecast.npz') as f:
        for op,keep in parent.operations(roster).items():
            pool,y = parent.arm_start(adapted,gain,keep)
            _,yr = parent.arm_start(pre_rad[-1],gain,keep)
            ls = parent.integrate(pool,y,T,'LSODA')
            rad = parent.integrate(pool,yr,T,'Radau')
            path_error = float(np.max(abs(rad[:,:-2]-ls[:,:-2])/pool.units))
            final_labels = parent.classify(rad[-1,:-3].reshape(-1,4))
            same_end = np.array_equal(final_labels,parent.classify(ls[-1,:-3].reshape(-1,4)))
            bounds = [common,common_ls,parent.quality(pool,ls,y),parent.quality(pool,rad,yr)]
            budget,slack = (max(x[k] for x in bounds) for k in ('budget','slack'))
            stable = all(parent.valid_window(pool,x[a:b]) for x in (ls,rad) for a,b in ((460,481),(500,521)))
            roster_ok = (np.array_equal(keep,f[f'{op}_keep']) and np.array_equal(roster,f['roster'])
                         and np.array_equal(roster,rad_roster))
            reduced_error, reduced_agree = None, True
            if history in (36,37,38):
                audit = changing(f['markers'][keep],float(f['f0']),f['inferred'][keep],
                                 parent.model.params(),parent.model.ligand(),'Radau')
                sealed = f[f'{op}_reduced']
                units = np.r_[np.tile(parent.model.bounds(),len(keep)),pool.units[-1]]
                reduced_error = float(np.max(abs(audit-sealed)/units))
                reduced_agree = (np.array_equal(parent.classify(audit[-1,:-1].reshape(-1,2)),
                                                parent.classify(sealed[-1,:-1].reshape(-1,2)))
                                 and all(predict(T,audit[:,-1],g,16.)['duration']==predict(T,sealed[:,-1],g,16.)['duration']
                                         for g in f['inferred'][keep][roster[keep]=='C']))
            good = bool(replays and roster_ok and same_end and stable and max(error,path_error,reduced_error or 0.)<=1e-6
                        and max(budget,slack)<=1e-9 and reduced_agree)
            np.savez_compressed(folder/f'{op}-reference.npz',radau=rad,lsoda=ls,keep=keep)
            results.append(dict(history=history,op=op,ok=good,adaptation_error=error,
                path_error=path_error,budget=budget,slack=slack,settled=stable,roster=bool(roster_ok),
                agreement=bool(same_end),replays=bool(replays),reduced_error=reduced_error,reduced_agree=bool(reduced_agree)))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('forecast','reference'))
    parser.add_argument('--out',type=Path,default=BASE/NAME)
    parser.add_argument('--workers',type=int,default=6)
    args = parser.parse_args()
    pins = json.loads((LAUNCH/'registration_pins.json').read_text())['files']
    if any(digest(ROOT/k)!=v for k,v in pins.items()):
        raise ValueError('Registration mismatch')
    if args.stage=='forecast':
        args.out.mkdir(exist_ok=False)
        task = forecast
    else:
        verify_seal(args.out)
        if (args.out/'checks.json').exists():
            raise FileExistsError('Reference already scored')
        task = reference
    with ProcessPoolExecutor(max_workers=args.workers) as exe:
        records = list(exe.map(partial(task,out=args.out),IDS))
    if task is forecast:
        save(args.out/'forecasts.json',records)
        save(args.out/'seal.json',dict(predictions=digest(args.out/'forecasts.json'),
                                      registration=digest(LAUNCH/'registration_pins.json')))
    else:
        save(args.out/'checks.json',[r for block in records for r in block])
    print(args.stage,'complete',len(records),'histories')


if __name__=='__main__':
    main()
