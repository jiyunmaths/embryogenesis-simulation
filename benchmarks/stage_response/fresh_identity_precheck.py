"""Source-only checks for the fixed fresh-cohort/common-garden experiment.

Uses saved roots, algebraic rates and finite differences only. No new formation
or lineage trajectories, root searches, tuning or empirical data are used.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from embryo.tristable import TristableCircuit
from embryo.noise_formation import ligand_production


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def precheck(cfg):
    checks=[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),
                           passed=bool(np.isfinite(value) and value<=limit)))
    for ref,spec in cfg['references'].items():
        root=Path(spec['root'])
        for name,digest in spec['hashes'].items():
            check('pin/'+ref+'/'+name,sha(root/name)!=digest)
    state_map=Path(cfg['references']['state_map']['root'])
    state_result=json.loads((state_map/'result.json').read_text())
    state_audit=json.loads((state_map/'independent_audit.json').read_text())
    check('qualified_state_map',not(state_result['complete'] and state_result['numerical_pass'] and state_audit['passed']))
    memory=Path(cfg['references']['intrinsic_memory']['root'])
    memory_result=json.loads((memory/'result.json').read_text())
    memory_audit=json.loads((memory/'independent_audit.json').read_text())
    check('qualified_intrinsic_memory',not(memory_result['complete'] and memory_result['numerical_pass'] and memory_audit['qualified']))
    old=Path(cfg['references']['progenitor']['root'])
    old_cfg=json.loads((old/'registration.json').read_text())
    check('unchanged_intracellular_coefficients',cfg['parameters']!=old_cfg['parameters'])
    check('unchanged_ligand_coefficients',cfg['ligand_parameters']!=old_cfg['ligand_parameters'])
    check('unchanged_progenitor',cfg['initial_cell']!=old_cfg['initial_cell'])
    check('unchanged_initial_signal',cfg['common_signal']!=old_cfg['initial_ligand'])
    prior_seeds={int(b[k]) for b in old_cfg['batches'] for k in b if k.endswith('seed')}
    seeds=[int(b[k]) for b in cfg['formation']['batches'] for k in ['noise_seed','bridge_seed']]
    check('distinct_new_seeds',len(set(seeds))!=8 or bool(set(seeds)&prior_seeds))
    check('all_preparations_exactly_once',sorted(i for b in cfg['formation']['batches'] for i in b['ids'])!=list(range(24)))
    cell=TristableCircuit(cfg['parameters'],cfg['common_signal']);B=cell.upper_bounds
    root_records={}
    for profile in ['G','N']:
        filename=f'cases/c0-00-{profile}-common-native-Radau.npz'
        with np.load(memory/filename,allow_pickle=False) as data:
            check('reference_common_root/'+profile,not bool(data['root_qualified']))
            root_records['common/'+profile]=np.asarray(data['root_state'][:4]).copy()
    root_records['common/C']=np.asarray(cfg['initial_cell'],float)
    catalog=json.loads((state_map/'single_cell.json').read_text())
    for context in ['low','high']:
        signal=cfg['garden']['garden_signals'][context]
        matches=[row for row in catalog if abs(row['signal']-signal)<1e-12]
        check('single_saved_signal/'+context,len(matches)!=1)
        if len(matches)!=1:continue
        for profile,code in [('G',1),('N',0)]:
            roots=[q for q in matches[0]['roots'] if q['band']==code and q['stability']=='stable']
            check('single_saved_branch/'+context+'/'+profile,len(roots)!=1)
            if len(roots)==1:root_records[context+'/'+profile]=np.asarray(roots[0]['state'],float)
    certificates={}
    for name,x in root_records.items():
        context,profile=name.split('/');S=cfg['garden']['garden_signals'][context]
        rhs=cell.rhs(x,S);J=cell.jacobian(x,S)
        eps=1e-6;basis=np.eye(4)*B*eps
        fd=np.column_stack([(cell.rhs(x+v,S)-cell.rhs(x-v,S))/(2*B[j]*eps) for j,v in enumerate(basis)])
        eigen=np.linalg.eigvals(J);res=float(abs(rhs/B).max())
        check('root_residual/'+name,res,cfg['garden_limits']['root_residual'])
        check('root_stability/'+name,float(eigen.real.max()),cfg['garden_limits']['root_stability'])
        check('root_physical/'+name,max(0.,float((-x/B).max()),float((x/B-1).max())),1e-12)
        check('analytic_jacobian/'+name,float(abs((J-fd)*B[None,:]/B[:,None]).max()),cfg['garden_limits']['independent_jacobian'])
        g,n=x[:2]/B[:2]
        if profile=='G':check('strict_band/'+name,not(g>=.8 and n<=.1))
        if profile=='N':check('strict_band/'+name,not(n>=.8 and g<=.1))
        certificates[name]=dict(state=x.tolist(),rhs=rhs.tolist(),jacobian=J.tolist(),
            eigenvalues=np.c_[eigen.real,eigen.imag].tolist(),max_real=float(eigen.real.max()),
            residual=res,normalized_GN=(x[:2]/B[:2]).tolist())
    check('seven_predeclared_root_certificates',len(certificates)!=7)
    x=np.asarray(cfg['initial_cell']);F=cfg['common_signal'];l=cfg['ligand_parameters']
    check('uniform_endogenous_ligand_balance',abs(float(ligand_production(l,x[1])-l['kdf']*F))/F,1e-12)
    check('no_initial_strict_profile',bool((x[0]/B[0]>=.8 and x[1]/B[1]<=.1) or (x[1]/B[1]>=.8 and x[0]/B[0]<=.1)))
    expected={}
    for profile,context in [('G','low'),('N','high')]:
        delta=(root_records[context+'/'+profile][:2]-root_records['common/'+profile][:2])/B[:2]
        expected[profile+'/'+context]=dict(delta_GN=delta.tolist(),max_abs=float(abs(delta).max()))
        check('equilibrium_expected_cue_above_floor/'+profile+'/'+context,
              cfg['garden_limits']['response_floor']-float(abs(delta).max()))
    return dict(version='fresh-identity-source-precheck-v1',passed=all(c['passed'] for c in checks),
        checks=checks,root_certificates=certificates,expected_adverse_root_displacements=expected,
        source_hashes={name:spec['hashes'] for name,spec in cfg['references'].items()},
        new_trajectory_integrations=0,new_root_searches=0,
        interpretation='Saved root certificates support both profiles in the two common gardens. Actual naive instruction, finite perturbation retention and cohort formation remain forecasts, not precheck outcomes. Absolute closed-cell autonomy remains structurally excluded at unchanged kinetics.')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--protocol',default='docs/fresh_identity_protocol.json')
    parser.add_argument('--output',default='docs/fresh_identity_precheck.json');args=parser.parse_args()
    cfg=json.loads(Path(args.protocol).read_text());out=precheck(cfg)
    out['protocol_sha256']=sha(Path(args.protocol))
    out['generator_sha256']=sha(Path(__file__))
    Path(args.output).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=out['passed'],checks=len(out['checks']),
        failures=[c['name'] for c in out['checks'] if not c['passed']],new_trajectory_integrations=0)))
    if not out['passed']:raise SystemExit(1)


if __name__=='__main__':main()
