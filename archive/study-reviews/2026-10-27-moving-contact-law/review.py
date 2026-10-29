"""Independent saved-data review of the completed moving transport comparison.

No embryo imports. Reconstructs geometry/transport from saved float32 fields,
checks ancestry/provenance, all recorded spectra, outcomes and timestep pairs.
CPU/GPU prefix and bitwise replay are checked as records, not rerun mechanics.
"""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.ndimage import label

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-contact-law-reporting-recovery')
HERE = Path(__file__).parent
HASHES = {}


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    path = Path(path).resolve()
    if str(path) not in HASHES:
        h = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b''):
                h.update(chunk)
        HASHES[str(path)] = h.hexdigest()
    return HASHES[str(path)]


def pinned(mapping):
    for name, expected in mapping.items():
        assert digest(name) == expected, 'Changed evidence: '+name


def outcomes(times, states, cfg):
    contrast = np.std(np.log(states[:, 0]), axis=1)
    count = round(cfg['sustained_window']/cfg['sample_interval'])+1
    late = times >= cfg['duration']-cfg['sustained_window']-1e-9
    records = []
    for threshold in cfg['thresholds']:
        starts = [i for i in range(len(times)-count+1)
                  if np.all(contrast[i:i+count] > threshold)]
        records.append(dict(threshold=threshold, first_sustained_onset=float(times[starts[0]]) if starts else None,
                            sustained=bool(starts), late_persistent=bool(np.all(contrast[late] > threshold))))
    return dict(thresholds=records, final_contrast=float(contrast[-1]),
                late_min_contrast=float(contrast[late].min()),
                contrast_at_60=float(contrast[np.argmin(abs(times-60))]))


def uniform_spectrum(volumes, delta):
    v = np.asarray(volumes); d = np.asarray(delta); n = len(v)
    g = v[:, None]*d; np.fill_diagonal(g, 0.)
    assert np.min(g) >= 0
    np.testing.assert_allclose(g, g.T, atol=1e-12, rtol=1e-12)
    residual = max(float(abs(v@d).max()), float(abs(d.sum(1)).max()))
    assert residual <= 1e-10
    symmetric = -np.sqrt(v)[:, None]*d/np.sqrt(v)[None, :]
    lam = np.linalg.eigvalsh(symmetric)
    growth = np.array([np.linalg.eigvals([[1-.02*x, -1], [4, -2-.55*x]]).real.max() for x in lam])
    jac = np.block([[np.eye(n)+.02*d, -np.eye(n)], [4*np.eye(n), -2*np.eye(n)+.55*d]])
    assert abs(np.linalg.eigvals(jac).real.max()-growth.max()) < 1e-10
    return lam, growth, residual


def raw_geometry(phi, config, law, reference):
    """NumPy overlap/centroid construction independent of Torch/CUDA code."""
    dx = 2*config['extent']/config['grid']; axis = (np.arange(config['grid'])+.5)*dx-config['extent']
    h = phi*phi*(3-2*phi)
    totals = h.sum((1,2,3), dtype=np.float64); v = totals*dx**3
    centers = np.column_stack([(h.sum((2,3), dtype=np.float64)*axis).sum(1),
                               (h.sum((1,3), dtype=np.float64)*axis).sum(1),
                               (h.sum((1,2), dtype=np.float64)*axis).sum(1)])/totals[:,None]
    shell = (phi*(1-phi)).reshape(len(phi),-1)
    w = (shell@shell.T).astype(float)*dx**3; np.fill_diagonal(w,0)
    w = .5*(w+w.T); w[w < config['graph_contact_cutoff']*w.max()] = 0
    area = 6*np.sqrt(2)*w/config['interface_width']
    if law == 'membrane':
        g = area/reference
    else:
        distance = np.linalg.norm(centers[:,None]-centers[None,:],axis=2)
        g = area/np.where(w > 0,distance,1.)
    delta = (g-np.diag(g.sum(1)))/v[:,None]
    occupied = h.sum(0)
    boundary = min(1., max(occupied[0].max(),occupied[-1].max(),occupied[:,0].max(),
                          occupied[:,-1].max(),occupied[:,:,0].max(),occupied[:,:,-1].max()))
    components = [int(label(x >= .5)[1]) for x in phi]
    return v, centers, delta, float(boundary), components


def check_checkpoint(path, job, p, h, source, source_meta):
    c = p['config']; limits = p['prefix_limits']; elapsed = h['elapsed']
    with np.load(path, allow_pickle=False) as z:
        assert str(z['numerical_backend']) == 'optimized-mature-contact-transport-v1'
        assert json.loads(str(z['transport_spec'])) == dict(law=job['law'],reference_length=c['reference_length'])
        assert json.loads(str(z['backend_provenance'])) == p['backend_provenance']
        assert json.loads(str(z['transport_adapter_provenance'])) == p['adapter_provenance']
        assert json.loads(str(z['backend_origin']))['source_sha256'] == p['source_checkpoint_sha256']
        m = json.loads(str(z['metadata'])); cfg = m['config']
        assert m['step_number'] == round((c['origin']+elapsed)/job['dt'])
        assert m['time'] == h['time'] == m['step_number']*job['dt']
        assert cfg == dict(p['source_config'], dt=job['dt'],
            steps=round((c['origin']+c['duration'])/job['dt']),save_every=round(c['sample_interval']/job['dt']))
        for key in ['lineage','next_id','initial_volume','rng','fate_rng','signal_rng','divisions','graph_events']:
            assert m[key] == source_meta[key], key
        for key in ['target','fate','ids','parents','due','event_audits','attribute_mode',
                    'attribute_schema','chemical_method','development_schema','precision_arm']:
            np.testing.assert_array_equal(z[key],source[key],err_msg=key)
        u = np.stack((z['activator'],z['inhibitor']))
        np.testing.assert_array_equal(u,h['chemistry'])
        np.testing.assert_array_equal(z['polarity'],h['polarity'])
        assert np.isfinite(z['chemical_correction']).all()
        carry=z['phase_carry'];phi=z['phi']
        assert carry.dtype == np.float64 and phi.dtype == np.float32 and carry.shape == phi.shape
        assert np.isfinite(carry).all() and np.isfinite(phi).all() and np.min(phi)>=0 and np.max(phi)<=1
        if elapsed == 0:
            for key in ['phi','phase_carry','polarity','rounding']:
                np.testing.assert_array_equal(z[key],source[key],err_msg=key)
            np.testing.assert_array_equal(u,job['initial'])
            np.testing.assert_array_equal(z['chemical_correction'],source['chemical_correction'] if job['start']=='inherited' else np.zeros((2,16)))
        v, centers, delta, boundary, components = raw_geometry(phi,cfg,job['law'],c['reference_length'])
        gv=np.asarray(h['volumes']);gd=np.asarray(h['delta'])
        errors=dict(relative_volume=float(abs(v/gv-1).max()),
            centers_abs=float(abs(centers-h['centers']).max()),
            relative_transport=float(np.linalg.norm(delta-gd)/np.linalg.norm(gd)))
        assert errors['relative_volume'] <= limits['relative_volume_max']
        assert errors['relative_transport'] <= limits['relative_transport_max']
        # Centroids are independently reconstructed in the same coordinate system.
        assert errors['centers_abs'] < 1e-10
        assert boundary < p['physical_limits']['boundary_max'] and components == [1]*16
        assert float(abs(v/z['target']-1).max()) < p['physical_limits']['volume_error_max']
        assert float(((3*v/(4*np.pi))**(1/3)/(2*cfg['extent']/cfg['grid'])).min()) >= p['physical_limits']['radius_min']
    return dict(file=str(path),elapsed=elapsed,errors=errors,boundary=boundary,components=components)


def run():
    began=time.monotonic();p=read(ROOT/'protocol.json');c=p['config'];s=read(ROOT/'summary.json')
    assert read(ROOT/'status.json')['state'] in ['completed_pending_review','completed_reviewed']
    assert s['passed'] and len(s['paths']) == 8 and len(s['timestep_pairs']) == 4
    assert s['protocol_sha256'] == digest(ROOT/'protocol.json')
    pinned(p['source_sha256']);pinned(p['input_sha256'])
    parent=Path(p['recovery']['parent']);pp=read(parent/'protocol.json')
    assert digest(parent/'protocol.json') == p['recovery']['parent_protocol_sha256']
    assert p['jobs'] == pp['jobs'] and p['backend_provenance'] == pp['backend_provenance']
    assert dict(c,root=pp['config']['root']) == pp['config']
    for key in ['physical_limits','prefix_limits','homologous_limits','adapter_provenance']:
        assert p[key] == pp[key]
    startup=read('archive/study-reviews/2026-10-26-moving-contact-law/startup_review.json')
    assert startup['passed'];pinned(startup['evidence_sha256'])
    with np.load(p['source'],allow_pickle=False) as z:
        source={name:z[name] for name in z.files if name != 'metadata'};source_meta=json.loads(str(z['metadata']))
    frozen_root=Path(c['frozen_root']);frozen_review=read(c['frozen_review'])
    assert frozen_review['accepted'] and digest(frozen_root/'summary.json') == frozen_review['summary_sha256']
    fs=read(frozen_root/'summary.json');fresults={x['key']:x for x in fs['results']}
    histories={};rows=[];checkpoints=[];max_res=max_spec=max_sd_error=0.
    for job,result in zip(p['jobs'],s['paths']):
        folder=ROOT/job['key'];r=read(folder/'result.json');assert r == result and r['job'] == job and r['passed']
        assert r['protocol_sha256'] == digest(ROOT/'protocol.json');pinned(r['evidence_sha256'])
        prefix=read(folder/'prefix.json');assert prefix['passed'] and prefix['protocol_sha256'] == digest(parent/'protocol.json')
        assert all(v<=p['prefix_limits'][k] for k,v in prefix['errors'].items())
        assert prefix['exact_restart_steps'] == r['exact_midrun_restart_steps'] == c['prefix_steps']
        assert prefix['polarity_graph_unchanged'] and prefix['contact_mask_unchanged']
        a=r['audit'];l=p['physical_limits']
        assert a['max_volume_error']<l['volume_error_max'] and a['min_radius']>=l['radius_min']
        assert a['max_clipping']==0 and a['dilution_amount_error']<=l['dilution_amount_error_max'] and a['volume_projection_max']==0
        h=read(folder/'history.json');histories[job['key']]=h;t=np.array([x['elapsed'] for x in h])
        np.testing.assert_allclose(t,np.arange(321)*.75,atol=1e-10,rtol=0)
        np.testing.assert_allclose([x['time'] for x in h],c['origin']+t,atol=1e-10,rtol=0)
        states=np.array([x['chemistry'] for x in h]);assert np.isfinite(states).all() and np.all(states>0)
        contrast=np.std(np.log(states[:,0]),axis=1)
        max_sd_error=max(max_sd_error,float(abs(contrast-[x['log_activator_sd'] for x in h]).max()))
        assert max_sd_error<1e-12
        computed=outcomes(t,states,c);assert computed==r['outcomes']
        for x in h:
            assert x['ids']==source['ids'].tolist() and x['parents']==source['parents'].tolist()
            assert x['nondividing_components']==[1]*16 and not x['dividing_ids'] and x['boundary_occupancy']<l['boundary_max']
            lam,growth,res=uniform_spectrum(x['volumes'],x['delta']);max_res=max(max_res,res)
            recorded=x['uniform_spectrum']
            error=max(float(abs(lam-recorded['eigenvalues']).max()),float(abs(growth-recorded['mode_growth']).max()),abs(float(growth.max())-recorded['max_growth']))
            max_spec=max(max_spec,error);assert error<1e-10
            assert int(np.sum((growth>1e-10)&(lam>1e-10)))==recorded['growing_modes']
            d=np.array(x['delta']);v=np.array(x['volumes']);g=v[:,None]*d;np.fill_diagonal(g,0)
            assert abs(g.sum()/2-x['conductance_sum'])<1e-12
        for name,elapsed in [('prepared.npz',0.),('restart.npz',c['restart_elapsed']),('final.npz',c['duration'])]:
            checkpoints.append(check_checkpoint(folder/name,job,p,h[round(elapsed/c['sample_interval'])],source,source_meta))
        frozen_result=frozen_root/job['frozen_key']/'result.json'
        fr=read(frozen_result)
        # The accepted summary contains a hashed index, not complete result objects.
        assert digest(frozen_result)==fresults[job['frozen_key']]['result_sha256']
        assert fr['key']==job['frozen_key']
        assert digest(frozen_root/job['frozen_key']/'paths.npz')==fr['paths_sha256']
        zero=np.flatnonzero([x['uniform_spectrum']['growing_modes']==0 for x in h])
        relative=np.log(states[:,0])-np.log(states[:,0]).mean(1)[:,None]
        resolved=np.where(abs(relative)>.1,np.sign(relative),0)
        row=dict(job=job['key'],law=job['law'],start=job['start'],clock=job['level'],outcomes=computed,
            initial_contrast=float(contrast[0]),max_contrast=float(contrast.max()),max_contrast_at=float(t[contrast.argmax()]),minimum_contrast=float(contrast.min()),
            initial_growth=h[0]['uniform_spectrum']['max_growth'],final_growth=h[-1]['uniform_spectrum']['max_growth'],
            first_zero_mode_elapsed=float(t[zero[0]]) if len(zero) else None,
            zero_modes_through_end=bool(all(x['uniform_spectrum']['growing_modes']==0 for x in h[zero[0]:])) if len(zero) else False,
            conductance_change_percent=100*(h[-1]['conductance_sum']/h[0]['conductance_sum']-1),
            initial_axis=h[0]['axis_ratio'],final_axis=h[-1]['axis_ratio'],axis_change_percent=100*(h[-1]['axis_ratio']/h[0]['axis_ratio']-1),
            resolved_opposite_role_ids=[int(i) for i,a,b in zip(source['ids'],resolved[0],resolved[-1]) if a*b<0],
            frozen_outcomes=fr['outcomes']['Radau'])
        rows.append(row)
        print(json.dumps(dict(checked=job['key'],final_contrast=computed['final_contrast'],checkpoint_count=len(checkpoints))),flush=True)
    pairs=[]
    for i in range(0,8,2):
        jobs=p['jobs'][i:i+2];a,b=[histories[j['key']] for j in jobs]
        errors=dict(chemical_log_max=0.,polarity_abs_max=0.,relative_volume_max=0.,relative_transport_max=0.,unmatched_observations_max=0)
        for x,y in zip(a,b):
            assert x['time']==y['time'] and x['ids']==y['ids'] and x['parents']==y['parents']
            for k,val in dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()),
                polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),
                relative_transport_max=float(np.linalg.norm(np.array(x['delta'])-y['delta'])/np.linalg.norm(y['delta']))).items():errors[k]=max(errors[k],val)
        record=read(ROOT/(jobs[0]['law']+'_'+jobs[0]['start']+'-pair.json'))
        assert record['passed'] and record==s['timestep_pairs'][i//2]
        for k,val in errors.items():
            assert abs(val-record['errors'][k])<1e-12 and val<=p['homologous_limits'][k]
        with np.load(ROOT/jobs[0]['key']/'final.npz') as x,np.load(ROOT/jobs[1]['key']/'final.npz') as y:
            phi_error=float(abs(x['phi']-y['phi']).max())
            effective=float(abs(x['phi'].astype(float)+x['phase_carry']-y['phi'].astype(float)-y['phase_carry']).max())
        assert phi_error==record['phase_error'] and effective==record['effective_phase_error']
        assert max(phi_error,effective)<=c['final_phase_limit']
        for x,y in zip(rows[i]['outcomes']['thresholds'],rows[i+1]['outcomes']['thresholds']):
            assert all(x[k]==y[k] for k in ['threshold','sustained','late_persistent'])
            assert (x['first_sustained_onset'] is None)==(y['first_sustained_onset'] is None)
            if x['first_sustained_onset'] is not None:assert abs(x['first_sustained_onset']-y['first_sustained_onset'])<=c['onset_time_limit']
        pairs.append(dict(jobs=record['jobs'],errors=errors,phase_error=phi_error,effective_phase_error=effective,passed=True))
    result=dict(accepted=True,reviewed_utc=datetime.now(timezone.utc).isoformat(),root=str(ROOT),
        protocol_sha256=digest(ROOT/'protocol.json'),summary_sha256=digest(ROOT/'summary.json'),review_source_sha256=digest(__file__),
        independent_histories=1,selected_history=1103,new_histories=0,paths=rows,pairs=pairs,checkpoints=checkpoints,
        max_conservation_residual=max_res,max_spectrum_error=max_spec,max_contrast_reconstruction_error=max_sd_error,
        exact_source_preparations_checked=True,recorded_cpu_gpu_prefixes=8,recorded_midrun_replays=8,
        independent_full_mechanics_rerun=False,independent_restart_rerun=False,
        frozen_references_reused_after_hash_check=True,original_reporting_failure_preserved=True,
        scope='One selected mature polarity-only history, two laws, two chemical starts and two same-start timesteps, 240 elapsed units; saved-data numerical and finite-window outcome acceptance.',
        seconds=time.monotonic()-began,evidence_sha256=dict(HASHES))
    (HERE/'review.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(accepted=True,seconds=result['seconds'],paths=len(rows),pairs=len(pairs),checkpoints=len(checkpoints))),flush=True)


if __name__=='__main__':
    run()
