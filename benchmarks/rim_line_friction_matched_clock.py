"""Registered matched-time finite mesh comparison; preserves all previous runs."""
from pathlib import Path
import argparse, json, traceback
import numpy as np
from benchmarks.rim_line_friction_moving import one, clean, sha, effect_pair
from benchmarks.rim_graded_subdivision import quality

ROOT = Path(__file__).resolve().parents[1]
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OLD = BASE/'rim-line-friction-moving-v2'
NESTED = BASE/'rim-line-friction-nested-finer-time-v1'
CLOCK = BASE/'rim-line-friction-nested-clock-v1'
OLD_AUDIT = ROOT/'archive/study-reviews/2026-11-15-rim-line-friction/rim-line-friction-moving-final-independent-20261115.json'
NESTED_AUDIT = ROOT/'archive/study-reviews/2026-11-15-rim-nested-geometry/rim-nested-finer-time-independent-20261115.json'
PROTOCOL = ROOT/'docs/rim_line_friction_matched_clock_protocol.md'
DENS=(2048,4096)

def calculate(cases):
    names=('n16','nested','n32')
    effects={n:{str(d):cases[f'shape_{n}_dt{d}']['area_change_fraction']-cases[f'control_{n}_dt{d}']['area_change_fraction'] for d in DENS} for n in names}
    time={}
    for n in names:
        branches={}
        for s in ('control','shape'):
            a,b=(cases[f'{s}_{n}_dt{d}'] for d in DENS)
            ad=abs(a['area_change_fraction']-b['area_change_fraction']);ed=abs(a['energy_loss_fraction']-b['energy_loss_fraction'])
            clocks=[sorted({r['accepted_dt'] for r in z['records']}) for z in (a,b)]
            branches[s]=dict(area=ad,energy=ed,clocks=clocks,passed=bool(ad<=1e-5 and ed<=1e-6 and clocks==[[1/2048],[1/4096]]))
        p=effect_pair(effects[n]['2048'],effects[n]['4096'])
        time[n]=dict(effect=p,branches=branches,passed=bool(p['passed'] and all(z['passed'] for z in branches.values())))
    decomp={}
    for d in DENS:
        a,b,c=(effects[n][str(d)] for n in names);total=c-a
        parts=[b-a,c-b]
        decomp[str(d)]=dict(total=total,parts=parts,part_fractions=[abs(x)/abs(total) if abs(total)>1e-6 else None for x in parts],classifications=[('above' if abs(x)>=.25*abs(total) else 'below') if abs(total)>1e-6 else 'unresolved' for x in parts],sum_error=(parts[0]+parts[1])-total)
    x,y=(decomp[str(d)] for d in DENS);threshold=.25*min(abs(x['total']),abs(y['total']))
    stable=[]
    for i in (0,1):
        same_class=x['classifications'][i]==y['classifications'][i] and x['classifications'][i]!='unresolved'
        sign_ok=(x['parts'][i]*y['parts'][i]>0) if x['classifications'][i]=='above' and y['classifications'][i]=='above' else True
        stable.append(dict(delta=abs(x['parts'][i]-y['parts'][i]),threshold=threshold,same_class=same_class,sign_ok=sign_ok,passed=bool(same_class and sign_ok and abs(x['parts'][i]-y['parts'][i])<=threshold)))
    spatial={}
    for d in DENS:
        p=effect_pair(effects['n16'][str(d)],effects['n32'][str(d)])
        branches={}
        for s in ('control','shape'):
            a,b=(cases[f'{s}_{n}_dt{d}'] for n in ('n16','n32'))
            ad=abs(a['area_change_fraction']-b['area_change_fraction']);ed=abs(a['energy_loss_fraction']-b['energy_loss_fraction'])
            branches[s]=dict(area=ad,energy=ed,passed=bool(ad<=2e-4 and ed<=1e-5))
        spatial[str(d)]=dict(effect=p,branches=branches,passed=bool(all(z['passed'] for z in time.values()) and p['passed'] and all(z['passed'] for z in branches.values())))
    return dict(effects=effects,time=time,decomposition=decomp,components_stability=stable,decomposition_qualified=bool(all(z['passed'] for z in time.values()) and all(abs(z['total'])>1e-6 for z in decomp.values()) and all(z['passed'] for z in stable)),spatial_screen=spatial)

def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    previous=json.loads((OLD/'result.json').read_text());old_audit=json.loads(OLD_AUDIT.read_text())
    nested=json.loads((NESTED/'result.json').read_text());nested_audit=json.loads(NESTED_AUDIT.read_text())
    if old_audit['producer_sha256']!=sha(OLD/'result.json') or not all(old_audit['checks'].values()):raise ValueError('prior mesh audit failed')
    if not nested['passed'] or not nested_audit['passed'] or nested_audit['producer_sha256']!=sha(NESTED/'result.json') or not all(nested_audit['checks'].values()):raise ValueError('prior nested audit failed')
    paths=[Path(__file__).resolve(),PROTOCOL,OLD/'result.json',OLD_AUDIT,NESTED/'result.json',NESTED_AUDIT]
    paths += [ROOT/p for p in nested_audit['report_hashes']]
    for p,h in old_audit['reports'].items():
        if sha(ROOT/p)!=h:raise ValueError('prior mesh frame report changed '+p)
        paths.append(ROOT/p)
    for prior in (previous,nested):
        for p,h in prior['pins_before'].items():
            if sha(p)!=h:raise ValueError('prior input changed '+p)
            paths.append(Path(p))
    for p,h in nested_audit['report_hashes'].items():
        if sha(ROOT/p)!=h:raise ValueError('prior frame report changed '+p)
    for s in ('control','shape'):
        for n in (16,32):paths.append(OLD/f'{s}_n{n}_dt1024.npz')
        paths.extend([CLOCK/f'{s}_nested_dt2048.npz',NESTED/f'{s}_nested_dt4096.npz'])
    pins={str(p):sha(p) for p in paths}
    cases={};result=dict(scope='fixed-bond, fixed-force, fixed line-friction manufactured doublet; no chemistry or division',pins_before=pins,cases=cases,errors={})
    for s in ('control','shape'):
        for d in DENS:
            key=f'{s}_nested_dt{d}';case=nested['cases'][key];folder=CLOCK if d==2048 else NESTED
            if case['states_sha']!=sha(folder/(key+'.npz')) or not all(case['gates'].values()):raise ValueError('bad nested source '+key)
            cases[key]=case
    for n in (16,32):
      for s in ('control','shape'):
        reference=OLD/f'{s}_n{n}_dt1024.npz';oldkey=f'{s}_n{n}_dt1024'
        if previous['cases'][oldkey]['states_sha']!=sha(reference):raise ValueError('bad reference '+oldkey)
        for d in DENS:
            key=f'{s}_n{n}_dt{d}'
            try:
                case=one(s,n,d,out,pins)
                with np.load(out/(key+'.npz'),allow_pickle=False) as z, np.load(reference,allow_pickle=False) as ref:
                    matched=all(np.array_equal(z[k][0],ref[k][0]) if k=='states' else np.array_equal(z[k],ref[k]) for k in ('states','cell_faces_0','cell_faces_1','interface_faces','target_volumes'))
                    q=min(float(np.min(quality(v,z['interface_faces']))) for v in z['states'])
                case['matched_initial']=matched;case['min_interface_quality_all_frames']=q
                case['gates']['matched_initial']=matched;case['gates']['disk_quality_all_frames']=q>=.5
                case['gates']['clock_all']=all(r['accepted_dt']==1/d for r in case['records'])
                cases[key]=case
            except Exception as exc:result['errors'][key]=dict(type=type(exc).__name__,message=str(exc),traceback=traceback.format_exc())
            (out/'progress.json').write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n')
            print(key,'error' if key in result['errors'] else cases[key]['gates'],flush=True)
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=pins==result['pins_after']
    result['complete']=bool(result['pins_unchanged'] and not result['errors'] and len(cases)==12 and all(all(c['gates'].values()) for c in cases.values()))
    result['comparison']=calculate(cases) if result['complete'] else {}
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);run(parser.parse_args().output)
