"""Compare inferred and assigned ERK gains on the same archived noisy observations."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_snapshot_noise as noise
from benchmarks.stage_response.progenitor_fold_forecast import BASE, ROOT, digest, predict, save

STUDY = '2026-11-23-progenitor-known-gain'
LAUNCH = ROOT/'archive/study-launches'/STUDY
REVIEW = ROOT/'archive/study-reviews'/STUDY
OUTPUT = BASE/'progenitor-known-gain-v1'
T = noise.T


def check_inputs():
    if digest(noise.LAUNCH/'seal.json') != digest(noise.OUTPUT/'seal.json'):
        raise ValueError('Conflicting parent forecast manifests')
    manifest = json.loads((noise.LAUNCH/'seal.json').read_text())
    if [r['history'] for r in manifest['files']] != list(noise.IDS):
        raise ValueError('Parent history roster changed')
    for r in manifest['files']:
        if digest(noise.OUTPUT/f'h{r["history"]}.npz') != r['sha256'] or any(not a['ok'] for a in r['checks']):
            raise ValueError('Unverified noisy snapshot')
    for path, sha in json.loads((noise.LAUNCH/'sources.json').read_text()).items():
        if digest(Path(path)) != sha:
            raise ValueError(f'Changed source {path}')


def decode(wave, tag_gains):
    return noise.codes([predict(T, wave, g, 16.)['duration'] for g in tag_gains])


def forecast(history):
    clean_file, _, start_file = noise.source_files(history)
    with np.load(clean_file) as f, np.load(start_file) as a:
        clean_markers, clean_f, roster = f['markers'], float(f['f0']), f['roster']
        keep, exact = f['N_keep'], a['gain']
    tags = np.flatnonzero(roster == 'C')
    tag_ix = np.flatnonzero(roster[keep] == 'C')
    if not np.array_equal(keep[tag_ix],tags):
        raise ValueError('Invalid tag mapping')
    p, l = noise.parent.parent.model.params(), noise.parent.parent.model.ligand()
    pp, ll = np.array([p[k] for k in noise.P_NAMES]), np.array([l[k] for k in noise.L_NAMES])
    arrays = dict(t=T, keep=keep, tags=tags)
    audits = []
    with np.load(noise.OUTPUT/f'h{history}.npz') as old:
        if not all(np.array_equal(old[k],arrays[k]) for k in ('t','keep','tags')):
            raise ValueError('Parent identifiers or clock changed')
        for i,(source, cv) in enumerate(noise.CONDITIONS):
            markers, inferred, old_wave = (old[f'{k}{i}'] for k in ('markers','gain','wave'))
            waves = np.empty_like(old_wave)
            shape = (len(waves),len(tags))
            full, readout_only, dynamics_only, direct = [np.empty(shape,np.uint8) for _ in range(4)]
            for draw, m in enumerate(markers):
                start = old_wave[draw,0]
                expected_m, expected_f = noise.observe(clean_markers,clean_f,cv,source,history,draw)
                if start != expected_f or not np.array_equal(m,expected_m):
                    raise ValueError('Paired measurements differ')
                path = noise.integrate(m[keep],start,exact[keep],pp,ll)
                waves[draw] = path[:,-1]
                full[draw],direct[draw] = noise.calls(path,exact[keep],tag_ix)
                readout_only[draw] = decode(old_wave[draw],exact[tags])
                dynamics_only[draw] = decode(waves[draw],inferred[draw,tags])
                if history in (36,57) and draw == 0:
                    audit = noise.check_solver(path,m[keep],start,exact[keep],tag_ix,p,l,pp,ll)
                    audits.append(dict(condition=i,**audit))
            for key,value in [('wave',waves),('both',full),('readout',readout_only),
                              ('dynamics',dynamics_only),('direct',direct)]:
                arrays[f'{key}{i}'] = value
    out = OUTPUT/f'h{history}.npz'
    with out.with_suffix('.part').open('xb') as fh:
        np.savez_compressed(fh,**arrays)
    out.with_suffix('.part').replace(out)
    return dict(history=history, sha256=digest(out), checks=audits)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--workers',type=int,default=8)
    options=cli.parse_args()
    pins = LAUNCH/'registration_pins.json'
    if any(digest(ROOT/k)!=v for k,v in json.loads(pins.read_text())['files'].items()):
        raise ValueError('Registration mismatch')
    check_inputs()
    OUTPUT.mkdir(exist_ok=False)
    with ProcessPoolExecutor(max_workers=options.workers) as pool:
        records=list(pool.map(forecast,noise.IDS))
    save(OUTPUT/'seal.json',dict(registration=digest(pins),files=records))
    print('Sealed',len(records),'paired histories',flush=True)


if __name__=='__main__':
    main()
