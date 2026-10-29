"""Register and reproduce accepted GPU paths with denser compact observations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import argparse,ast,gc,json,time,shutil,traceback
from datetime import datetime,timezone
import numpy as np
import torch
from embryo.geometry_recording import RecordedInheritanceGpu,compact_geometry
from embryo.inheritance_gpu import InheritanceGpu
from embryo.inheritance_assays import event_check
from embryo.qualify_development_gpu import exact
from embryo.frozen_assays import digest,write

def read(path):return json.loads(Path(path).read_text())
def verify(p):
    for group in ('source_sha256','input_sha256'):
        for f,h in p[group].items():
            if digest(f)!=h:raise ValueError('Changed pinned source/input: '+f)

def prepare(config):
    c=read(config);root=Path(c['root']);old=Path(c['geometry_root']);parent=Path(c['parent'])
    if root.exists():raise FileExistsError(root)
    prior=read(old/'protocol.json')
    # A later CPU dispatcher extension is outside the GPU numerical path.
    # Permit this one historical-file change only after proving the two helpers
    # actually imported by this collector have identical syntax trees.
    dispatcher=Path('embryo/frozen_assays.py').resolve()
    archived=Path('archive/study-source-snapshots/2026-10-28-inheritance-pilot/embryo/frozen_assays.py').resolve()
    assert digest(archived)==prior['source_sha256'][str(dispatcher)]
    helper_checks={}
    for name in ('digest','write'):
        nodes=[next(n for n in ast.parse(f.read_text()).body if isinstance(n,ast.FunctionDef) and n.name==name) for f in (archived,dispatcher)]
        helper_checks[name]=ast.dump(nodes[0])==ast.dump(nodes[1]);assert helper_checks[name]
    verified=dict(prior,source_sha256=dict(prior['source_sha256']))
    verified['source_sha256'][str(dispatcher)]=digest(dispatcher)
    verify(verified)
    assessment=read('docs/inheritance_pilot_assessment.json');assert assessment['accepted_bounded_inheritance_pilot']
    assert digest(assessment['saved_data_audit'])==assessment['audit_sha256']
    oldhash=read(assessment['saved_data_audit'])['file_sha256']
    sources={};inputs=[old/'protocol.json',parent/'protocol.json',parent/'summary.json',Path(assessment['saved_data_audit']),
        Path('docs/inheritance_pilot_assessment.json'),Path('docs/extracellular_geometry_replay_assessment.json')]
    for clock in c['clocks']:
        folder=old/f'h1101_zero_noise_{clock}'
        files={name:str(folder/name) for name in ('initial.npz','split.npz','history.json','events.json','short-result.json')}
        for name,f in files.items():
            assert digest(f)==oldhash[f],f
            inputs.append(Path(f))
        sources[clock]=files
    files=[Path(__file__),Path('embryo/geometry_recording.py'),Path('embryo/event_compartment_replay.py'),
        Path('embryo/compartment_replay.py'),Path('tests/test_event_compartment_replay.py'),Path(config),Path(c['design'])]
    hashes=dict(verified['source_sha256']);hashes.update({str(f.resolve()):digest(f) for f in files})
    inputs.append(archived)
    p=dict(created_utc=datetime.now(timezone.utc).isoformat(),config=c,sources=sources,
        source_sha256=hashes,input_sha256={str(f.resolve()):digest(f) for f in inputs},physical_limits=prior['physical_limits'],
        original_event_count=prior['source_event_count'],mother_ids=prior['mother_ids'],independent_histories=[1101],new_histories=0,
        historical_helper_check=dict(path=str(dispatcher),archive=str(archived),unchanged_functions=helper_checks,
            reason='Later frozen CPU dispatcher extension; no changed GPU numerical source'))
    root.mkdir(parents=True)
    for f in files:
        dest=root/'source_snapshot'/f.resolve().relative_to(Path.cwd());dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
    write(root/'geometry-protocol.json',p);write(root/'status.json',dict(state='geometry_prepared',clocks=c['clocks']))
    print('Registered dense geometry reproduction',flush=True)

def checkpoint_equal(sim,path):
    with np.load(path) as z:
        for key in ('phi','phase_carry','rounding','activator','inhibitor','polarity','target','chemical_correction'):
            np.testing.assert_array_equal(getattr(sim,key).detach().cpu().numpy(),z[key],err_msg=key)
        np.testing.assert_array_equal(sim.ids,z['ids'])
        for key in ('parents','due'):np.testing.assert_array_equal(getattr(sim.host,key),z[key])
        meta=json.loads(str(z['metadata']))
        assert sim.time==meta['time'] and sim.step_number==meta['step_number'] and sim.host.next_id==meta['next_id']
        for key in ('lineage','divisions'):
            assert json.loads(json.dumps(getattr(sim.host,key)))==meta[key],key
        for key in ('rng','fate_rng','signal_rng'):
            assert getattr(sim.host,key).bit_generator.state==meta[key],key
        assert sim.event_audits==json.loads(str(z['event_audits']))

def collect(root,clock,p):
    c=p['config'];source=p['sources'][clock];folder=root/clock
    if folder.exists():raise FileExistsError(folder)
    folder.mkdir();began=time.monotonic()
    sim=RecordedInheritanceGpu.restore(source['initial.npz']);plain=InheritanceGpu.restore(source['initial.npz'])
    for step in range(9):
        if step:sim.step();plain.step()
        compact_geometry(sim);exact(sim,plain)
    write(folder/'observer-prefix.json',dict(passed=True,steps=8,seconds=time.monotonic()-began))
    del sim,plain;gc.collect();torch.cuda.empty_cache()
    sim=RecordedInheritanceGpu.restore(source['initial.npz']);origin=sim.time;first_step=sim.step_number
    steps=round(c['duration']/sim.config.dt);every=round(c['record_interval']/sim.config.dt)
    assert abs(steps*sim.config.dt-c['duration'])<1e-10 and abs(every*sim.config.dt-c['record_interval'])<1e-10
    oldrows=[r for r in read(source['history.json']) if r['time']<=origin+c['duration']+1e-9]
    oldevents=read(source['events.json']);rows=[];matched=0;event_count=0;last_status=0.;run_start=time.monotonic()
    maxima=dict(max_volume_error=0.,min_radius=1e100,max_clipping=0.,dilution_amount_error=0.)
    for k in range(steps+1):
        if k:sim.step()
        quality=sim.audit()
        if quality['dilution_amount_error']>p['physical_limits']['dilution_amount_error_max']:
            raise FloatingPointError('Dilution quality failed')
        for key in maxima:maxima[key]=min(maxima[key],quality[key]) if key=='min_radius' else max(maxima[key],quality[key])
        newevents=sim.event_audits[p['original_event_count']:]
        while event_count<len(newevents):
            event=newevents[event_count];event_check(event,p)
            assert event==oldevents[event_count], 'Observer changed a division event'
            event_count+=1
        if k%every==0:
            row=compact_geometry(sim);rows.append(row)
            if matched<len(oldrows) and abs(row['time']-oldrows[matched]['time'])<1e-9:
                for name in ('time','ids','volumes','centers','delta','chemistry','polarity'):
                    assert row[name]==oldrows[matched][name], 'Observer changed '+name
                matched+=1
        seconds=time.monotonic()-run_start
        if seconds-last_status>=30 or k==steps:
            status=dict(state='recording_geometry',clock=clock,elapsed=k*sim.config.dt,duration=c['duration'],
                steps=k,total_steps=steps,seconds=seconds,observations=len(rows),events=event_count,
                matched_old_observations=matched,quality=maxima,updated_utc=datetime.now(timezone.utc).isoformat())
            write(root/'status.json',status);write(folder/'progress.json',status)
            write(folder/'history.json',rows);write(folder/'event-graphs.json',sim.recorded_divisions)
            write(folder/'events.json',newevents);last_status=seconds
            print(clock,round(k*sim.config.dt,4),'/',c['duration'],'events',event_count,'matched',matched,flush=True)
    assert matched==len(oldrows)==41 and event_count==16 and len(rows)==161
    checkpoint_equal(sim,source['split.npz'])
    result=dict(passed=True,seconds=time.monotonic()-began,observer_prefix_passed=True,full_endpoint_bitwise_equal=True,
        matched_old_observations=matched,events=event_count,observations=len(rows),quality=maxima,
        files={name:dict(path=str(folder/name),sha256=digest(folder/name)) for name in ('history.json','events.json','event-graphs.json')})
    write(folder/'result.json',result)
    del sim;gc.collect();torch.cuda.empty_cache();return result

def run(root):
    root=Path(root);p=read(root/'geometry-protocol.json');verify(p);torch.set_num_threads(1)
    assert read(root/'status.json')['state']=='geometry_prepared'
    began=time.monotonic();results={}
    try:
        for clock in p['config']['clocks']:results[clock]=collect(root,clock,p)
        verify(p);result=dict(passed=True,results=results,seconds=time.monotonic()-began,protocol_sha256=digest(root/'geometry-protocol.json'))
        write(root/'geometry-summary.json',result);write(root/'status.json',dict(state='geometry_complete_pending_chemical_replay',seconds=result['seconds']))
        print('Geometry reproduced exactly; ready for chemical replay',flush=True)
    except BaseException as error:
        write(root/'failure.json',dict(error=repr(error),traceback=traceback.format_exc()))
        write(root/'status.json',dict(state='stopped',error=repr(error)));raise

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--config',default='docs/extracellular_geometry_refinement_config.json');parser.add_argument('--root')
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.config)
    else:run(args.root or read(args.config)['root'])
