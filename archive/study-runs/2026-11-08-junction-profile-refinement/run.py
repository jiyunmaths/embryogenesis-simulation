"""Registered frozen-profile refinement; no adaptive grid or parameter search."""
import argparse
import importlib.util
from pathlib import Path
import sys
import time
import traceback
import numpy as np
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
from embryo import junction_profile_refinement as model
from embryo import moving_ternary_stable as moving
from embryo import junction_local_challenge as local

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module
prior=load('local_panel',REPO/'archive/study-runs/2026-11-08-junction-local-challenge/run.py')
read,write,sha,verify,now=prior.read,prior.write,prior.sha,prior.verify,prior.now
CONFIG=REPO/'docs/junction_profile_refinement_config.json'


def sources(c):
    parent=read(Path(c['parent'])/'protocol.json');verify(parent['pins'])
    data={};anchors={}
    for name in c['sources']:
        u,fixed,index,dx=prior.source(parent['config'],name)
        x,y=moving.coordinates(dx);origin=[float(x[index]),float(y[index])]
        original=prior.diagnose(u,index,dx,parent['config'])
        if original!=parent['qualification']['diagnostics'][name]:raise ValueError('Anchor changed')
        center,_=model.profile(np.array([0.]),c['delta'],u,origin,dx)
        data[name]=(u,origin,dx)
        anchors[name]=dict(original=original,origin=origin,reconstructed_center=center[:,0,0].tolist(),
                           center_fraction_difference=float(np.max(abs(center[:,0,0]-u[:,index[0],index[1]]))))
    return data,anchors


def pins(c):
    parent=Path(c['parent']);p=read(parent/'protocol.json');result=p['pins'].copy();verify(result)
    paths=[parent/n for n in ['protocol.json','review.json','status.json']]
    paths += [Path(__file__).resolve(),CONFIG,REPO/'docs/junction_profile_refinement.md',REPO/'embryo/junction_profile_refinement.py',REPO/'tests/test_junction_profile_refinement.py']
    result.update({str(p):sha(p) for p in paths});return result


def evaluate(name,dx,c,data):
    a,(x,y)=model.coordinates(dx,c['side'])
    if name=='planar':u,grad=model.profile(a,c['delta'])
    else:
        source,origin,spacing=data[name];u,grad=model.profile(a,c['delta'],source,origin,spacing)
    return u,grad,x,y


def decide(rows,refs,c):
    lim=c['limits'];decisions=[]
    agree=lambda a,b:model.agreement(a,b,lim['absolute'],lim['relative'])
    for name in c['profiles']:
        for radius in c['radii']:
            r=[x for x in rows if x['profile']==name and x['radius']==radius]
            r.sort(key=lambda x:x['dx'],reverse=True)
            q=[x for x in refs if x['profile']==name and x['radius']==radius]
            q.sort(key=lambda x:x['dx'],reverse=True)
            if len(r)!=4 or len(q)!=2:raise ValueError('Incomplete fixed panel')
            a,b=r[-2]['discrete'],r[-1]['discrete'];qa,qb=q[0]['continuous'],q[1]['continuous']
            gates=dict(reconstruction=all(x['numerical_passed'] for x in r),
                continuous_quadrature=agree(qa['mean_slope'],qb['mean_slope']),
                discrete_refinement=agree(a['mean_slope'],b['mean_slope']),
                discrete_vs_continuous=agree(b['mean_slope'],qb['mean_slope']),
                growth_refinement=bool(a['growth_resolved'] and b['growth_resolved'] and agree(a['mean_growth'],b['mean_growth'])),
                bump_integral=model.agreement(b['bump_integral'],qb['bump_integral'],1e-12,lim['relative']))
            if name=='planar':
                gates['analytic_energy']=all(agree(x['continuous']['mean_slope'],x['analytic']['mean_slope']) for x in q)
                # Discrete growth should converge to the separate closed-form reference.
                gates['analytic_growth']=agree(b['mean_growth'],q[-1]['analytic']['mean_growth']) if b['growth_resolved'] else False
            signs=[model.sign(x,lim['sign_floor']) for x in [a['mean_slope'],b['mean_slope'],qa['mean_slope'],qb['mean_slope']]]
            numerical=all(gates.values());consistent=len(set(signs))==1 and signs[0]!='unresolved'
            decisions.append(dict(profile=name,radius=radius,gates=gates,numerical_passed=numerical,
                signs=signs,resolved_sign=signs[0] if numerical and consistent else 'unresolved',
                finite_support_negative_supported=bool(numerical and all(s=='negative' for s in signs)),
                finest_mean_slope=b['mean_slope'],continuous_mean_slope=qb['mean_slope'],
                finest_mean_growth=b['mean_growth'],finest_slope_error=abs(b['mean_slope']-qb['mean_slope'])))
    return decisions


def analyze(c,root=None):
    data,anchors=sources(c);rows=[];refs=[];lim=c['limits']
    for name in c['profiles']:
        for dx in c['spacings']:
            u,grad,x,y=evaluate(name,dx,c,data)
            if root is not None:
                np.savez_compressed(root/'fields'/f'{name}_dx{dx:g}.npz',u=u,grad=grad)
            for radius in c['radii']:
                psi,gpsi=model.bump(x,y,radius);d=model.discrete(u,psi,moving.tensions(),c['delta'],dx)
                row=dict(profile=name,dx=dx,radius=radius,discrete=d,
                    numerical_passed=bool(d['energy_reconstruction_error']<=lim['energy_reconstruction'] and
                        d['force_reconstruction_error']<=lim['force_reconstruction'] and
                        d['simplex_error']<=lim['simplex'] and d['minimum_fraction']>=0 and np.isfinite(d['mean_slope'])))
                rows.append(row)
            if root is not None:write(root/'status.json',dict(state='running',frozen_cases=len(rows),total=24,updated_utc=now()))
        for dx in [c['reference_spacing'],c['quadrature_spacing']]:
            u,grad,x,y=evaluate(name,dx,c,data)
            for radius in c['radii']:
                psi,gpsi=model.bump(x,y,radius)
                value=model.continuous(u,grad,psi,gpsi,moving.tensions(),c['delta'],dx)
                row=dict(profile=name,dx=dx,radius=radius,continuous=value)
                if name=='planar':
                    scale=3*float(moving.tensions()[np.triu_indices(4,1)].mean())/c['delta']
                    row['analytic']=dict(mean_slope=float(np.sum(psi*scale*u[0]*u[2])/psi.sum()),
                                         mean_growth=float(np.sum(psi*(-scale)*(u[0]**2+u[2]**2))/psi.sum()))
                refs.append(row)
    decisions=decide(rows,refs,c)
    return dict(complete=True,anchors=anchors,cases=rows,continuous_references=refs,decisions=decisions,
                numerical_passed=all(x['numerical_passed'] for x in decisions),
                negative_directions=sum(x['finite_support_negative_supported'] for x in decisions),
                developmental_integration_allowed=False,new_developmental_histories=0)


def run():
    c=read(CONFIG);source_pins=pins(c);root=Path(c['root']);root.mkdir(parents=True,exist_ok=False);(root/'fields').mkdir()
    write(root/'protocol.json',dict(config=c,pins=source_pins,created_utc=now()))
    start=time.monotonic()
    try:
        report=analyze(c,root);verify(source_pins);write(root/'report.json',report)
        artifacts={str(p.relative_to(root)):sha(p) for p in root.rglob('*.npz')}
        artifacts.update({n:sha(root/n) for n in ['protocol.json','report.json']});write(root/'artifacts.json',artifacts)
        status=dict(state='complete',frozen_cases=24,continuous_references=12,seconds=time.monotonic()-start,
                    numerical_passed=report['numerical_passed'],negative_directions=report['negative_directions'],updated_utc=now())
        write(root/'status.json',status);print(__import__('json').dumps(dict(status=status,decisions=report['decisions']),indent=2))
    except Exception:
        write(root/'failure.json',dict(error=traceback.format_exc(),updated_utc=now()));write(root/'status.json',dict(state='failed',seconds=time.monotonic()-start,updated_utc=now()));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['run','verify']);args=parser.parse_args()
    if args.action=='run':run()
    else:
        c=read(CONFIG);root=Path(c['root']);verify(read(root/'protocol.json')['pins'])
        for name,h in read(root/'artifacts.json').items():
            if sha(root/name)!=h:raise ValueError('Changed artifact: '+name)
        assert analyze(c)==read(root/'report.json')
        print('Exact reproduction; all pins and artifacts verified.')
