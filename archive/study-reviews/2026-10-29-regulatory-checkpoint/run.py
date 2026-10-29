"""Exact restart and accepted-path replay qualification, without new science."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import argparse,gc,importlib.util,json,time,traceback
from dataclasses import asdict
import numpy as np
import torch
from embryo.regulatory_checkpoint import CheckpointRegulatoryGpu,pack_regulation,pack_native,digest,provenance

REPO=Path(__file__).resolve().parents[3]
CONFIG=REPO/'docs/regulatory_checkpoint_config.json'
spec=importlib.util.spec_from_file_location('accepted_regulatory_run',Path(__file__).parents[1]/'2026-10-29-regulatory-mechanics/run.py')
BASE=importlib.util.module_from_spec(spec);spec.loader.exec_module(BASE)
read,write,now=BASE.read,BASE.write,BASE.now


def check_arrays(a,b):
    assert set(a)==set(b),'array keys'
    for k in a:
        x,y=np.asarray(a[k]),np.asarray(b[k])
        assert x.shape==y.shape and x.dtype==y.dtype and x.tobytes()==y.tobytes(),k


def exact(a,b,history=True):
    for key in ('phi','phase_carry','target','polarity','activator','inhibitor','chemical_correction',
                'geometry','rounding','quality','h','shell','shell2','occupied','excluded'):
        x,y=getattr(a,key),getattr(b,key)
        assert x.shape==y.shape and x.dtype==y.dtype and torch.equal(x.contiguous().view(torch.uint8),y.contiguous().view(torch.uint8)),key
    check_arrays({k:getattr(a.host,k) for k in ('parents','due','fate')},{k:getattr(b.host,k) for k in ('parents','due','fate')})
    np.testing.assert_array_equal(a.ids,b.ids)
    assert a.time==b.time and a.step_number==b.step_number and asdict(a.config)==asdict(b.config)
    for key in ('next_id','initial_volume','lineage','divisions','graph_events'):
        assert getattr(a.host,key)==getattr(b.host,key),key
    for key in ('rng','signal_rng','fate_rng'):
        assert getattr(a.host,key).bit_generator.state==getattr(b.host,key).bit_generator.state,key
    for key in ('feedback_spec','original_spatial','event_audits','recorded_divisions','backend_origin','pilot',
                'clipped_fraction','volume_projection_max','dilution_amount_error'):
        assert getattr(a,key)==getattr(b,key),key
    assert float(getattr(a,'_dilution_error',0.))==float(getattr(b,'_dilution_error',0.))
    check_arrays(pack_regulation(a.regulatory),pack_regulation(b.regulatory))
    if history:check_arrays(pack_native(a.native_epochs),pack_native(b.native_epochs))


def prepare():
    c=read(CONFIG);root=Path(c['root']);assert not root.exists()
    parent=Path(c['parent']);p=read(parent/'protocol.json');review=read(REPO/'docs/regulatory_mechanics_review.json')
    assert review['passed'] and read(parent/'status.json')['passed']
    jobs=[next(j for j in p['jobs'] if j['key']==key) for key in c['jobs']]
    pins={}
    needed=[parent/'protocol.json',parent/'assessment.json',REPO/'docs/regulatory_mechanics_review.json',
            REPO/'docs/regulatory_checkpoint.md',CONFIG,Path(__file__),REPO/'embryo/regulatory_checkpoint.py',
            REPO/'tests/test_regulatory_checkpoint.py',REPO/'tests/test_checkpoint_io.py',
            Path(BASE.__file__),Path(BASE.REF.__file__)]
    for job in jobs:
        needed += [Path(p['original']['sources'][job['clock']]['initial.npz']),Path(p['original']['formation'])]
        folder=parent/job['key'];needed.append(folder/'result.json')
        needed += [folder/n for n in ('history.json','events.json','mechanical-events.json','native-geometry.npz','endpoint-fields.npz')]
    for f in set(needed):
        h=digest(f)
        expected=review['consumed_hashes'].get(str(f.resolve()))
        if expected is not None:assert h==expected,str(f)
        pins[str(f.resolve())]=h
    # All Python/CUDA files actually imported by the coordinator are small; pin
    # them without rehashing unrelated historical phase archives.
    for module in list(sys.modules.values()):
        file=getattr(module,'__file__',None)
        if file and str(Path(file).resolve()).startswith(str(REPO/'embryo')):pins[str(Path(file).resolve())]=digest(file)
    for f in (REPO/'embryo').glob('*.cu'):pins[str(f.resolve())]=digest(f)
    root.mkdir();(root/'sources').mkdir()
    for f in (CONFIG,REPO/'docs/regulatory_checkpoint.md',Path(__file__),REPO/'embryo/regulatory_checkpoint.py',REPO/'tests/test_regulatory_checkpoint.py'):
        (root/'sources'/f.name).write_bytes(f.read_bytes())
    out=dict(config=c,parent_protocol=p,jobs=jobs,pinned_sha256=pins,backend_provenance=provenance(),created_utc=now())
    write(root/'protocol.json',out);write(root/'status.json',dict(state='prepared',paths=len(jobs),created_utc=now()))
    print(json.dumps(dict(state='prepared',paths=len(jobs),pins=len(pins))),flush=True)


def verify(p):
    for f,h in p['pinned_sha256'].items():assert digest(f)==h,f
    assert provenance()==p['backend_provenance']


def live(root,p,job):
    c=p['config'];old=p['parent_protocol'];folder=root/job['key'];folder.mkdir()
    a=CheckpointRegulatoryGpu.from_inheritance(old['original']['sources'][job['clock']]['initial.npz'])
    a.attach_regulation(BASE.initial(old,job['indices']),old['chemistry']);a.attach_feedback(job['feedback'])
    parent=Path(c['parent'])/job['key'];previous=read(parent/'history.json');old_events=read(parent/'events.json')
    old_mechanical=read(parent/'mechanical-events.json');origin=old['config']['origin']
    n=round(c['duration']/a.config.dt);every=round(c['interval']/a.config.dt)
    checkpoints={round(t/a.config.dt):t for t in c['snapshots']};b=None;until=-1;started=time.monotonic();last=0.
    history=[];roundtrips=[];offset=len(a.event_audits)
    try:
        for step in range(n+1):
            if step:a.step()
            a.audit()
            assert a.dilution_amount_error<=old['physical_limits']['dilution_amount_error_max']
            if b is not None:
                b.step();b.audit();exact(a,b,history=step==until)
                if step==until:
                    roundtrips[-1]['continuation_passed']=True
                    del b;b=None;gc.collect();torch.cuda.empty_cache()
            if step%every==0:
                row=BASE.observe(a,old,job);assert row==previous[len(history)],'accepted observation mismatch'
                history.append(row)
            if step in checkpoints:
                assert b is None
                file=folder/f"state-{checkpoints[step]:g}.npz";before=time.monotonic()
                a.checkpoint(file);b=CheckpointRegulatoryGpu.restore(file);exact(a,b)
                record=dict(elapsed=checkpoints[step],cells=len(a.ids),active_divisions=len(a.host.divisions),
                    roundtrip_passed=True,continuation_passed=step==n,continuation_steps=0 if step==n else c['continuation_steps'],
                    file=str(file),sha256=digest(file),seconds=time.monotonic()-before)
                roundtrips.append(record);write(folder/'roundtrips.json',roundtrips)
                if step==n:del b;b=None
                else:until=step+c['continuation_steps'];assert until<=n
            seconds=time.monotonic()-started
            if seconds-last>=30 or step==n:
                status=dict(state='replay_running',job=job['key'],elapsed=step*a.config.dt,duration=c['duration'],
                    seconds=seconds,checkpoints=len(roundtrips),divisions=len(a.event_audits)-offset,updated_utc=now())
                write(root/'status.json',status);write(folder/'progress.json',status);write(folder/'history.json',history)
                write(folder/'roundtrips.json',roundtrips);last=seconds
                print(job['key'],round(step*a.config.dt,5),'/',c['duration'],'checkpoints',len(roundtrips),flush=True)
        assert a.regulatory.events==old_events and a.event_audits[offset:]==old_mechanical
        BASE.save_native(folder,a,origin)
        with np.load(folder/'native-geometry.npz') as x,np.load(parent/'native-geometry.npz') as y:check_arrays(dict(x),dict(y))
        with np.load(parent/'endpoint-fields.npz') as z:
            check_arrays({k:getattr(a,k).cpu().numpy() for k in ('phi','phase_carry')},{k:z[k] for k in ('phi','phase_carry')})
        write(folder/'events.json',a.regulatory.events);write(folder/'mechanical-events.json',a.event_audits[offset:])
        result=dict(job=job,passed=all(r['roundtrip_passed'] and r['continuation_passed'] for r in roundtrips),
            roundtrips=roundtrips,accepted_observations_exact=True,native_geometry_exact=True,events_exact=True,
            endpoint_fields_exact=True,seconds=time.monotonic()-started,
            files={k:digest(folder/k) for k in ('history.json','events.json','mechanical-events.json','native-geometry.npz','roundtrips.json')})
        write(folder/'result.json',result);return result
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),time=a.time,updated_utc=now()))
        write(folder/'history.json',history);write(folder/'roundtrips.json',roundtrips);raise
    finally:
        del a,b;gc.collect();torch.cuda.empty_cache()


def assess(root,p,results):
    # Re-read saved arrays instead of trusting completion flags alone.
    for result in results:
        job=result['job'];folder=root/job['key'];parent=Path(p['config']['parent'])/job['key']
        assert result['passed']
        for f,h in result['files'].items():assert digest(folder/f)==h
        for file in ('history.json','events.json','mechanical-events.json'):assert read(folder/file)==read(parent/file)
        with np.load(folder/'native-geometry.npz') as a,np.load(parent/'native-geometry.npz') as b:check_arrays(dict(a),dict(b))
        for record in result['roundtrips']:assert digest(record['file'])==record['sha256']
    out=dict(passed=True,complete=len(results)==len(p['jobs']),results=results,independent_histories=[1101],new_histories=0,
        checkpoint_schema='regulatory-feedback-checkpoint-v1',updated_utc=now(),protocol_sha256=digest(root/'protocol.json'))
    write(root/'assessment.json',out);write(REPO/'docs/regulatory_checkpoint_assessment.json',out)
    lines=['# Regulatory checkpoint qualification','',f"Completed {len(results)}/{len(p['jobs'])} replays; completed checks pass.",
        'Exact state restoration and continuation are numerical checks, not additional developmental histories.','',
        '| Accepted source path | Checkpoints | Accepted observations/native geometry/events/endpoint |',
        '| --- | ---: | --- |']
    for r in results:lines.append(f"| {r['job']['key']} | {len(r['roundtrips'])} | Exact |")
    lines+=['','All nonfinal checkpoints require sixteen steps of exact resumed/uninterrupted agreement.',
        'The endpoint checkpoint is restored and compared at the registered endpoint without extending the scientific window.',
        'No daughter-response assay has been launched. [Design](regulatory_checkpoint.md).','']
    (REPO/'docs/regulatory_checkpoint_assessment.md').write_text('\n'.join(lines))
    return out


def pipeline(root,p):
    verify(p);torch.set_num_threads(1);start=time.monotonic();results=[]
    try:
        for job in p['jobs']:
            result=live(root,p,job);results.append(result);assert result['passed'];assess(root,p,results)
        verify(p);write(root/'status.json',dict(state='complete_reviewed',passed=True,seconds=time.monotonic()-start,updated_utc=now()))
    except Exception:
        write(root/'failure.json',dict(error=traceback.format_exc(),updated_utc=now()))
        write(root/'status.json',dict(state='failed',updated_utc=now()));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['prepare','run']);args=parser.parse_args()
    if args.stage=='prepare':prepare()
    else:
        root=Path(read(CONFIG)['root']);pipeline(root,read(root/'protocol.json'))
