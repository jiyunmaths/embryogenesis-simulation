"""Use one synthetic ERK activity observation to infer pre-depletion sensitivity."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from benchmarks.stage_response import progenitor_known_gain as prior
from benchmarks.stage_response.progenitor_fold_forecast import BASE, ROOT, digest, save

noise = prior.noise
snapshot = noise.parent
STUDY = '2026-11-23-progenitor-erk-reading'
LAUNCH = ROOT/'archive/study-launches'/STUDY
REVIEW = ROOT/'archive/study-reviews'/STUDY
OUTPUT = BASE/'progenitor-erk-reading-v1'
T = noise.T
PARENT_CONDITION = noise.CONDITIONS.index(('joint', .02))
LEVELS = (0., .005, .01, .02, .03, .05, .1, .2)
CONDITIONS = [('matched', cv) for cv in LEVELS] + [('shuffled', .02)]


def verify_parents():
    prior.check_inputs()
    manifest_path = prior.LAUNCH/'seal.json'
    if digest(manifest_path) != digest(prior.OUTPUT/'seal.json'):
        raise ValueError('Conflicting known-gain seals')
    manifest = json.loads(manifest_path.read_text())
    if [r['history'] for r in manifest['files']] != list(noise.IDS):
        raise ValueError('Known-gain history roster mismatch')
    for r in manifest['files']:
        if digest(prior.OUTPUT/f'h{r["history"]}.npz') != r['sha256'] or not all(a['ok'] for a in r['checks']):
            raise ValueError('Unqualified known-gain comparator')


def observe(activity, cv, history, draw):
    z = np.random.default_rng([2026112324, history, draw]).standard_normal(len(activity))
    variance = np.log1p(cv*cv)
    return activity*np.exp(np.sqrt(variance)*z - .5*variance)


def permute_within_class(labels, history, draw):
    rng = np.random.default_rng([2026112325, history, draw])
    source_index = np.arange(len(labels))
    for label in np.unique(labels):
        indices = rng.permutation(np.flatnonzero(labels == label))
        source_index[indices] = np.roll(indices, 1)
    return source_index


def gain_from_reading(markers, ligand, reading, p):
    r = snapshot.receptor(*markers.T, p)
    if ligand <= 0 or np.any(r <= 0) or not np.isfinite(reading).all():
        raise ValueError('Invalid receptor, ligand or ERK observation')
    e = np.clip(reading, 1e-10, 1.-1e-10)
    gain = p['vin']*e/(p['Ki']+e)*(p['Ka']+1-e)/(1-e)*(ligand+p['Kd'])/(p['va']*r*ligand)
    return gain, e != reading


def forecast(history):
    clean_file, _, activity_file = noise.source_files(history)
    with np.load(activity_file) as a:
        # The forecast can observe ERK activity. The assigned gain is a scoring input.
        intact = a['adapted'][:-3].reshape(-1,4)
        latent = intact[:,3].copy()
    with np.load(clean_file) as a:
        if not np.array_equal(intact[:,:2], a['markers']) or not np.all((latent>0) & (latent<1)):
            raise ValueError('ERK observation is not from the intact marker snapshot')
        keep, roster = a['N_keep'], a['roster']
    tags = np.flatnonzero(roster=='C')
    tag_ix = np.flatnonzero(roster[keep]=='C')
    with np.load(noise.OUTPUT/f'h{history}.npz') as a:
        if not np.array_equal(keep,a['keep']) or not np.array_equal(tags,a['tags']) or not np.array_equal(keep[tag_ix],tags):
            raise ValueError('Mismatched cell identities')
        m = a[f'markers{PARENT_CONDITION}'][:,keep]
        f = a[f'wave{PARENT_CONDITION}'][:,0]
    nd, nc = len(f), len(keep)
    if nd != noise.DRAWS:
        raise ValueError('Incorrect draw count')
    p, l = snapshot.parent.model.params(), snapshot.parent.model.ligand()
    pp,ll = np.array([p[k] for k in noise.P_NAMES]),np.array([l[k] for k in noise.L_NAMES])
    arrays = dict(t=T,keep=keep,tags=tags,markers=m,ligand=f)
    checks=[]
    for i,(assignment,cv) in enumerate(CONDITIONS):
        waves = np.empty((nd,len(T)))
        raw, gains = np.empty((nd,nc)),np.empty((nd,nc))
        perm = np.empty((nd,nc),int)
        clipped = np.empty((nd,nc),bool)
        duration = np.empty((nd,len(tags)),np.uint8)
        direct = np.empty_like(duration)
        for j in range(nd):
            raw[j] = observe(latent,cv,history,j)[keep]
            labels = snapshot.parent.classify(m[j])
            perm[j] = permute_within_class(labels,history,j) if assignment=='shuffled' else np.arange(nc)
            gains[j],clipped[j] = gain_from_reading(m[j],f[j],raw[j,perm[j]],p)
            path = noise.integrate(m[j],f[j],gains[j],pp,ll)
            waves[j] = path[:,-1]
            duration[j],direct[j] = noise.calls(path,gains[j],tag_ix)
            if history in (36,57) and j==0:
                checks.append(dict(condition=i, **noise.check_solver(path,m[j],f[j],gains[j],tag_ix,p,l,pp,ll)))
        for key,value in [('raw',raw),('perm',perm),('gains',gains),('clipped',clipped),('wave',waves),
                          ('duration',duration),('direct',direct)]:
            arrays[f'{key}{i}']=value
    out = OUTPUT/f'h{history}.npz'
    with out.with_suffix('.part').open('xb') as fh:
        np.savez_compressed(fh,**arrays)
    out.with_suffix('.part').replace(out)
    return dict(history=history,sha256=digest(out),checks=checks)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8)
    args=parser.parse_args()
    pins=LAUNCH/'registration_pins.json'
    if any(digest(ROOT/k)!=v for k,v in json.loads(pins.read_text())['files'].items()):
        raise ValueError('Registration mismatch')
    verify_parents()
    OUTPUT.mkdir(exist_ok=False)
    with ProcessPoolExecutor(max_workers=args.workers) as exe:
        files=list(exe.map(forecast,noise.IDS))
    save(OUTPUT/'seal.json',dict(files=files,registration=digest(pins)))
    print('Sealed',len(files),'histories')


if __name__=='__main__':
    main()
