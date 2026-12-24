"""Source-only provenance, fixed-design and conservative-graph checks."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

REPO=Path(__file__).resolve().parents[2]
PROTOCOL='docs/growing_identity_challenge_protocol.json'
PRECHECK='docs/growing_identity_challenge_precheck.json'


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def precheck(protocol=REPO/PROTOCOL,output=REPO/PRECHECK):
    from benchmarks.stage_response.growing_identity_challenge import source_names
    from embryo.growing_identity_challenge import validate as validate_suffix
    from embryo.growing_identity_prefix import validate as validate_prefix
    from embryo.growing_local_transport import ring_geometry,cfl_number
    started=time.perf_counter();cfg=json.loads(Path(protocol).read_text());checks=[]
    def check(name,okay,detail=None):
        checks.append(dict(name=name,value=float(not bool(okay)),limit=0.,passed=bool(okay),detail=detail))
    inventories={};previous_sources={}
    cohort=cfg['cohort'];independent=cohort['kind']=='independent'
    required={'fresh','feedback_recovery'}|({'growing_challenge'} if independent else set())
    check('exact_parents',set(cfg['references'])==required)
    check('cohort_kind',cohort['kind'] in ['reused_maternal','independent'])
    check('cohort_units',cohort['new_independent_preparations']==(24 if independent else 0))
    relative=Path(protocol).resolve().relative_to(REPO)
    check('registered_paths',str(relative)==cfg['registration_paths']['protocol']
          and str(Path(output).resolve().relative_to(REPO))==cfg['registration_paths']['precheck'])
    for label,spec in cfg['references'].items():
        root=Path(spec['root']);pins=dict(spec['hashes'])
        if 'manifest.json' not in pins:raise ValueError('Final immutable parent manifest pin required: '+label)
        manifest=json.loads((root/'manifest.json').read_text())['files']
        for name,value in manifest.items():
            pin=value['sha256'] if isinstance(value,dict) else value
            if name in pins and pins[name]!=pin:raise ValueError('Conflicting parent pin: '+label+'/'+name)
            pins[name]=pin
        failures=[]
        for name,pin in pins.items():
            relative=Path(name)
            if relative.is_absolute() or '..' in relative.parts:raise ValueError('Unsafe parent path')
            if not (root/relative).is_file() or sha(root/relative)!=pin:failures.append(name)
        check('parent_inventory/'+label,not failures,failures)
        result=json.loads((root/'result.json').read_text());audit=json.loads((root/'independent_audit.json').read_text())
        verification=json.loads((root/'verification.json').read_text())
        check('parent_qualified/'+label,result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed'])
        inventories[label]=dict(manifest_entries=len(manifest),unique_files=len(pins),manifest_sha256=sha(root/'manifest.json'))
        sources=json.loads((root/'sources.json').read_text())
        changed=[name for name,pin in sources.items() if sha(REPO/name)!=pin]
        check('parent_live_sources/'+label,not changed,changed);previous_sources[label]=len(sources)
    fresh=json.loads((Path(cfg['references']['fresh']['root'])/'registration.json').read_text())
    for name in ['parameters','ligand_parameters','initial_cell','common_signal']:
        check('unchanged/'+name,cfg[name]==fresh[name])
    check('unprimed_ligand',cfg['initial_ligand']==fresh['common_signal'])
    for name in ['cells','populations','fine_step','coarse_factor','omega','noise_stop','sample_interval','readout_window','conditions']:
        check('formation/'+name,cfg[name]==fresh['formation'][name])
    seed_fields=['noise_seed','bridge_seed','branch_seed','branch_bridge_seed']
    for bi,(actual,parent) in enumerate(zip(cfg['batches'],fresh['formation']['batches'])):
        check('preparation_ids/'+str(bi),actual['ids']==parent['ids'])
        if not independent:check('maternal_stream/'+str(bi),{name:actual[name] for name in parent}==parent)
        check('registered_streams/'+str(bi),all(actual[key]==cohort['seed_bases'][key]+bi for key in seed_fields))
    seeds=[batch[key] for batch in cfg['batches'] for key in seed_fields]
    check('unique_stream_seeds',len(seeds)==len(set(seeds))==16)
    if independent:
        parent=json.loads((Path(cfg['references']['growing_challenge']['root'])/'registration.json').read_text())
        old_seeds=[batch[key] for batch in parent['batches'] for key in seed_fields]
        check('independent_streams',not set(seeds).intersection(old_seeds))
        for name in ['parameters','ligand_parameters','initial_cell','common_signal','omega','fine_step','coarse_factor','division_times','pulse_start','pulse_end','pulse_factor','duration','diffusivity']:
            check('replication/'+name,cfg[name]==parent[name])
    check('four_batches',len(cfg['batches'])==4)
    check('eight_arms',cfg['contexts']==['shared','local'] and cfg['counts']==['undivided','growing'] and cfg['cues']==['sham','pulse'])
    check('768_paths',cfg['maximum_case_paths']==2*2*2*24*2*2==768)
    check('2304_segments',cfg['maximum_segments']==3*cfg['maximum_case_paths']==2304)
    check('fixed_resources',cfg['resources']==dict(workers=4,threads_per_worker=1,address_space_per_worker_gib=8))
    check('prefix_targets',cfg['prefix_readout_times']==[90.,100.])
    check('checkerboard_references',cfg['numerical_references']['count']==8 and cfg['numerical_references']['methods']==['BDF','Radau'])
    validate_prefix(cfg);validate_suffix(cfg);check('kernel_validators',True)
    V=np.ones(cfg['cells']);geometries=[]
    for generation in range(3):
        geometry=ring_geometry(V,cfg['diffusivity']);L=np.asarray(geometry['laplacian']);K=-V[:,None]*L
        symmetric=(K+K.T)/2
        facts=dict(generation=generation,cells=len(V),total_capacity=float(V.sum()),
            symmetry=float(abs(K-K.T).max()),nullspace=float(abs(L@np.ones(len(V))).max()),
            mass_conservation=float(abs(V@L).max()),minimum_stiffness_eigenvalue=float(np.linalg.eigvalsh(symmetric).min()),
            forward_euler_cfl=float(cfl_number(V,geometry['edge_conductances'],2*cfg['fine_step'],cfg['ligand_parameters']['kdf'])))
        check('geometry/'+str(generation),abs(V.sum()-16)<1e-12 and facts['symmetry']<1e-12 and facts['nullspace']<1e-12
              and facts['mass_conservation']<1e-12 and facts['minimum_stiffness_eigenvalue']>-1e-12 and facts['forward_euler_cfl']<=1.,facts)
        geometries.append(facts);V=np.repeat(V,2)*np.tile(cfg['division_fractions'],len(V))
    paths=cfg['registration_paths']
    hashes={name:sha(REPO/name) for name in source_names(include_receipt=False,**paths)}
    result=dict(version='growing-identity-challenge-precheck-v1',passed=all(c['passed'] for c in checks),checks=checks,
        protocol_sha256=sha(protocol),scientific_source_hashes=hashes,reference_pins={k:v['hashes'] for k,v in cfg['references'].items()},
        parent_inventories=inventories,prior_frozen_source_counts=previous_sources,geometries=geometries,
        new_integrations=0,new_root_searches=0,elapsed_seconds=time.perf_counter()-started,
        scope='Source-only provenance and declared-design checks. No new noisy prefix, target table, cue response or adaptive continuation is produced. Prefixes start tiled unprimed initial_cell/initial_ligand; formed parent endpoints are not restarted.')
    out=Path(output);temporary=out.with_suffix(out.suffix+'.tmp');temporary.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');temporary.replace(out)
    if not result['passed']:raise ValueError('Source-only precheck failed')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',default=str(REPO/PROTOCOL));parser.add_argument('--output',default=str(REPO/PRECHECK))
    args=parser.parse_args();r=precheck(args.protocol,args.output)
    print(json.dumps(dict(passed=r['passed'],checks=len(r['checks']),parent_inventories=r['parent_inventories'],seconds=r['elapsed_seconds'])))
