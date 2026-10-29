"""Independent completed-study review; no simulation-module imports."""
from pathlib import Path
import datetime
from zoneinfo import ZoneInfo
from scipy.ndimage import label
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-mechanics-reporting-recovery')
OUT = Path(__file__).resolve().parent
hashes = {}
digest_cache = {}

def digest(path):
    resolved = str(Path(path).resolve())
    if resolved not in digest_cache:
        value = hashlib.sha256()
        with Path(path).open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b''):
                value.update(chunk)
        digest_cache[resolved] = value.hexdigest()
    hashes[str(path)] = digest_cache[resolved]
    return digest_cache[resolved]

def read(path):
    raw = path.read_bytes()
    hashes[str(path)] = hashlib.sha256(raw).hexdigest()
    return json.loads(raw)

def score(w, x):
    z = np.asarray(x)-np.mean(x)
    return float(len(z)*np.einsum('i,ij,j->',z,w,z)/(w.sum()*np.dot(z,z)))

def angle(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return float(np.degrees(np.arccos(np.clip(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)),0,1))))

def contacts(rows, cutoff=None):
    key=lambda r: np.array(r['support'] if cutoff is None else r['cutoff_topology'][str(cutoff)]['support'],bool)
    first=key(rows[0]); a=np.array([key(r) for r in rows]); gained=set(); lost=set()
    for i in range(1,len(rows)-5):
        g=np.triu(a[i:i+6].all(axis=0)&~first,1)
        l=np.triu((~a[i:i+6]).all(axis=0)&first,1)
        gained.update(tuple(map(int,x)) for x in np.argwhere(g))
        lost.update(tuple(map(int,x)) for x in np.argwhere(l))
    ids=rows[0]['ids']
    return dict(gained_indices=sorted(gained),lost_indices=sorted(lost),
        gained_cell_ids=[[ids[i],ids[j]] for i,j in sorted(gained)],lost_cell_ids=[[ids[i],ids[j]] for i,j in sorted(lost)])

sources={}
field_checks=[]
phase_errors={}
previous_phase=None

def checkpoint(job,row):
    source=job['source']
    if source not in sources:
        with np.load(source,allow_pickle=False) as z:
            sources[source]=({k:z[k] for k in ['target','fate','ids','parents','due','event_audits',
                'attribute_schema','chemical_method','development_schema','precision_arm']},json.loads(str(z['metadata'])))
    original,meta=sources[source]
    path=ROOT/job['key']/'final.npz'
    with np.load(path,allow_pickle=False) as z:
        m=json.loads(str(z['metadata']));c=m['config']
        expected=dict(meta['config'],dt=job['dt'],steps=round(318/job['dt']),save_every=round(.3/job['dt']),
            fate_tension=job['contrasts'][0],fate_adhesion=job['contrasts'][1],polarity_tension=job['contrasts'][2],
            feedback=any(job['contrasts']))
        assert c==expected and m['time']==row['time']==318 and m['step_number']==round(318/job['dt'])
        for key in ['lineage','next_id','initial_volume','rng','fate_rng','signal_rng','divisions','graph_events']:
            assert m[key]==meta[key],key
        for key,value in original.items():np.testing.assert_array_equal(z[key],value)
        assert str(z['attribute_mode'])==('direct' if any(job['contrasts']) else 'no_feedback')
        assert str(z['numerical_backend'])=='optimized-mature-general-adhesion-v1'
        assert json.loads(str(z['backend_provenance']))==p['backend_provenance']
        assert json.loads(str(z['backend_origin']))['source_sha256']==job['source_sha256']
        np.testing.assert_array_equal(np.stack([z['activator'],z['inhibitor']]),row['chemistry'])
        np.testing.assert_array_equal(z['polarity'],row['polarity'])
        assert np.isfinite(z['chemical_correction']).all()
        phi=z['phi'];carry=z['phase_carry']
        assert phi.shape==(16,120,120,120) and phi.dtype==np.float32 and carry.dtype==np.float64
        assert np.isfinite(phi).all() and np.isfinite(carry).all() and phi.min()>=0 and phi.max()<=1
        represented=phi.astype(float)+carry
        del carry
        components=[int(label(cell>=.5)[1]) for cell in phi]
        assert components==row['nondividing_components']==[1]*16
        dx=2*c['extent']/c['grid'];axis=(np.arange(c['grid'])+.5)*dx-c['extent']
        h=phi*phi*(3-2*phi); totals=h.sum((1,2,3),dtype=np.float64);v=totals*dx**3
        centers=np.column_stack([(h.sum((2,3),dtype=np.float64)*axis).sum(1),
            (h.sum((1,3),dtype=np.float64)*axis).sum(1),(h.sum((1,2),dtype=np.float64)*axis).sum(1)])/totals[:,None]
        union=np.minimum(h.sum(0),1).astype(float)
        mass=union.sum();center=np.array([(union.sum(tuple(j for j in range(3) if j!=i))*axis).sum()/mass for i in range(3)])
        cov=np.empty((3,3))
        for i in range(3):
            for j in range(3):
                ai=axis.reshape(tuple(c['grid'] if k==i else 1 for k in range(3)))
                aj=axis.reshape(tuple(c['grid'] if k==j else 1 for k in range(3)))
                cov[i,j]=(union*ai*aj).sum()/mass-center[i]*center[j]
        ev=np.linalg.eigvalsh(cov);ratio=np.sqrt(ev[-1]/ev[0])
        shell=(phi*(1-phi)).reshape(len(phi),-1)
        w=(shell@shell.T).astype(float)*dx**3;np.fill_diagonal(w,0);w=(w+w.T)/2
        w[w<c['graph_contact_cutoff']*w.max()]=0
        g=6*np.sqrt(2)*w/c['interface_width']/np.where(w>0,np.linalg.norm(centers[:,None]-centers[None,:],axis=2),1)
        delta=(g-np.diag(g.sum(1)))/v[:,None]
        measured=dict(relative_volume=float(np.max(abs(v/np.array(row['volumes'])-1))),
            center_abs=float(np.max(abs(centers-np.array(row['centers'])))),
            relative_transport=float(np.linalg.norm(delta-row['delta'])/np.linalg.norm(row['delta'])),
            axis_ratio_relative=float(abs(ratio/row['axis_ratio']-1)))
        # Use the declared prefix volume/transport tolerances and morphology pair limit.
        assert measured['relative_volume']<=p['prefix_limits']['relative_volume_max']
        assert measured['relative_transport']<=p['prefix_limits']['relative_transport_max']
        assert measured['axis_ratio_relative']<=p['config']['metric_limits']['axis_relative_max']
        assert np.array_equal(g>0,np.array(row['support']))
        field_checks.append(dict(job=job['key'],components=components,errors=measured))
        return represented

p=read(ROOT/'protocol.json'); hist={}; reports=[]; results={}; comparisons=[]
for path, expected in {**p['source_sha256'], **p['input_sha256']}.items():
    assert digest(path) == expected, path
parent=Path(p['recovery']['parent'])
assert digest(parent/'protocol.json') == p['recovery']['parent_protocol_sha256']
for path, change in p['recovery']['reporting_changes'].items():
    assert digest(path)==change['after'] and digest(change['original'])==change['before']
summary=read(ROOT/'summary.json'); status=read(ROOT/'status.json')
assert status['state']=='completed_pending_review' and status['paths_complete']==24 and summary['passed']
assert summary['independent_histories']==3 and summary['new_histories']==0
prefixes=read(ROOT/'prefixes.json');short=read(ROOT/'stage-e6.json');long=read(ROOT/'stage-e60.json')
assert prefixes['passed'] and len(prefixes['results'])==24
for r in prefixes['results']:
    assert r['passed'] and r['steps']==8 and r['preparation']['arrays_preserved'] and not r['preparation']['chemistry_reset']
    assert all(v<=p['prefix_limits'][k] for k,v in r['cpu_errors'].items())
    assert max(r['original_gpu_errors'].values())<=1e-5
for stage in [short,long]:
    assert stage['passed'] and len(stage['paths'])==24 and len(stage['pairs'])==12
    assert all(r['passed'] for r in stage['paths']+stage['pairs'])
print('Source, input, recovery provenance and staged gate records pass.',flush=True)
largest=0.; boundary=0.; conservation=0.; chemical_min=float('inf')
for job in p['jobs']:
    key=job['key']; rows=read(ROOT/key/'history.json'); hist[key]=rows
    if (ROOT/key/'result.json').exists():
        result=read(ROOT/key/'result.json'); results[key]=result
        assert result['passed'] and result['history_sha256']==hashes[str(ROOT/key/'history.json')]
        assert result['exact_restart_steps']==8 and result['elapsed']==60
        assert digest(ROOT/key/'final.npz')==result['checkpoint_sha256']
    assert key in results and len(rows)==201 and rows[-1]['elapsed']==60
    sr=read(ROOT/key/'short-result.json')
    assert sr['passed'] and sr['exact_restart_steps']==8 and sr['elapsed']==6
    assert digest(ROOT/key/'short.npz')==sr['checkpoint_sha256']
    prefix_bytes=(json.dumps(rows[:21],indent=2,allow_nan=False)+'\n').encode()
    assert hashlib.sha256(prefix_bytes).hexdigest()==sr['history_sha256']
    for r in [result,sr]:
        q=r['audit']
        assert q['max_volume_error']<.05 and q['min_radius']>=4 and q['max_clipping']==0
        assert q['dilution_amount_error']<=2e-14 and q['volume_projection_max']==0
    assert np.allclose([r['elapsed'] for r in rows],np.arange(len(rows))*.3,rtol=0,atol=1e-10)
    for r in rows:
        assert r['ids']==rows[0]['ids'] and r['parents']==rows[0]['parents']
        assert all(x==1 for x in r['nondividing_components']) and not r['dividing_ids']
        u=np.array(r['chemistry']);v=np.array(r['volumes']);d=np.array(r['delta']);g=v[:,None]*d
        assert np.isfinite(u).all() and np.min(u)>0 and np.min(v)>0
        chemical_min=min(chemical_min,float(np.min(u)))
        np.fill_diagonal(g,0);assert np.allclose(g,g.T,rtol=0,atol=1e-12)
        assert np.array_equal(g>0,np.array(r['support']))
        seen={0};todo=[0]
        while todo:
            for j in np.flatnonzero(g[todo.pop()]>0):
                if int(j) not in seen:seen.add(int(j));todo.append(int(j))
        assert len(seen)==len(v)
        residual=float(max(np.max(abs(v@d)),np.max(abs(d.sum(axis=1)))))
        conservation=max(conservation,residual);boundary=max(boundary,r['boundary_occupancy'])
        assert residual<1e-10 and r['boundary_occupancy']<.01
        assert np.linalg.norm(r['polarity'],axis=1).max()<=1+1e-12
        for name,x in [('retained_scores',job['scores']),('current_scores',np.log(u[0]))]:
            z=np.asarray(x)-np.mean(x)
            calculated=dict(moran=score(g,x),topology_moran=score((g>0).astype(float),x),
                position_moment=float(np.linalg.norm(z@np.array(r['centers']))/np.sqrt(len(z)*(z@z))))
            for k,value in calculated.items():largest=max(largest,abs(value-r[name][k]))
        raw=np.array(r['raw_contacts'])
        for cutoff in [.01,.02,.04]:
            w=(raw>=cutoff*raw.max())&(raw>0)
            saved=r['cutoff_topology'][str(cutoff)]
            assert np.array_equal(w,np.array(saved['support']))
            largest=max(largest,abs(score(w.astype(float),job['scores'])-saved['retained_moran']))
        ev,vec=np.linalg.eigh(r['shape_covariance'])
        largest=max(largest,abs(np.sqrt(ev[-1]/ev[0])-r['axis_ratio']),
                    abs(np.std(np.log(u[0]))-r['log_activator_sd']))
    represented=checkpoint(job,rows[-1])
    if job['level']=='fine':
        previous_phase=represented
    else:
        phase_errors[f"h{job['history']}_{job['branch']}"]=float(np.max(abs(previous_phase-represented)))
        previous_phase=None
    del represented
    print('Verified endpoint',key,flush=True)
    control=hist.get(f"h{job['history']}_passive_{job['level']}")
    assert control is not None
    late=[(a,b) for a,b in zip(rows,control) if a['elapsed']>=48-1e-10]
    assert len(late)==41
    changes=contacts(rows)
    if key in results:
        assert len(changes['gained_indices'])==results[key]['contact_changes']['gain_count']
        assert len(changes['lost_indices'])==results[key]['contact_changes']['loss_count']
    last=rows[-1];g=np.array(last['volumes'])[:,None]*np.array(last['delta']);np.fill_diagonal(g,0)
    rng=np.random.default_rng(90210+job['history']);x=np.array(job['scores'])
    observed=score(g,x);permuted=np.array([score(g,rng.permutation(x)) for _ in range(9999)])
    upper_p=(1+int((permuted>=observed).sum()))/10000
    min_i=min(a['retained_scores']['moran'] for a,b in late)
    min_i_excess=min(a['retained_scores']['moran']-b['retained_scores']['moran'] for a,b in late)
    min_axis_excess=min(a['axis_ratio']-b['axis_ratio'] for a,b in late)
    all_axes=all(a['principal_axis'] is not None for a,b in late)
    rotation=max(angle(late[0][0]['principal_axis'],a['principal_axis']) for a,b in late) if all_axes else None
    ratios=np.array([a['axis_ratio'] for a,b in late]);spread=float(np.ptp(ratios)/np.mean(ratios))
    cut_positive=all(a['cutoff_topology'][str(c)]['retained_moran']>0 for a,b in late for c in [.01,.02,.04])
    sorting=min_i>0 and min_i_excess>=.1 and cut_positive and upper_p<=.05 and bool(changes['gained_indices']) and bool(changes['lost_indices'])
    shape=all_axes and rotation<=15 and ratios.min()>=1.2 and spread<=.05 and min_axis_excess>=.05
    reports.append(dict(job=key,history=job['history'],branch=job['branch'],level=job['level'],
        endpoint_report_present=key in results,final_retained_moran=observed,final_current_moran=last['current_scores']['moran'],
        final_topology_moran=last['retained_scores']['topology_moran'],minimum_late_moran=min_i,
        minimum_late_moran_excess=min_i_excess,permutation_upper_p=upper_p,
        final_axis_ratio=last['axis_ratio'],final_axis_ratio_excess=last['axis_ratio']-control[-1]['axis_ratio'],
        minimum_late_axis_ratio_excess=min_axis_excess,late_axis_rotation=rotation,late_axis_relative_range=spread,
        final_log_activator_sd=last['log_activator_sd'],initial_log_activator_sd=rows[0]['log_activator_sd'],
        final_conductance_fraction=last['conductance_sum']/rows[0]['conductance_sum'],contact_changes=changes,
        cutoff_contact_changes={str(c):contacts(rows,c) for c in [.01,.02,.04]},
        sorting_screen=bool(sorting),shape_screen=bool(shape)))

for i in range(0,len(p['jobs']),2):
    a,b=p['jobs'][i:i+2];file=ROOT/f"h{a['history']}_{a['branch']}-e60-pair.json"
    if not file.exists():continue
    saved=read(file);assert saved['passed']
    calculated=dict(chemical_log_max=0.,polarity_abs_max=0.,relative_volume_max=0.,relative_transport_max=0.)
    assert len(hist[a['key']])==len(hist[b['key']])==201
    for x,y in zip(hist[a['key']],hist[b['key']]):
        assert x['ids']==y['ids'] and x['parents']==y['parents'] and x['elapsed']==y['elapsed']
        d,e=np.array(x['delta']),np.array(y['delta'])
        values=dict(chemical_log_max=float(np.max(abs(np.log(np.array(x['chemistry'])/np.array(y['chemistry']))))),
            polarity_abs_max=float(np.max(abs(np.array(x['polarity'])-np.array(y['polarity'])))),
            relative_volume_max=float(np.max(abs(np.array(x['volumes'])/np.array(y['volumes'])-1))),
            relative_transport_max=float(np.linalg.norm(d-e)/np.linalg.norm(e)))
        for k,v in values.items():calculated[k]=max(calculated[k],v)
    for k,v in calculated.items():
        assert abs(v-saved['errors'][k])<1e-12 and v<=p['homologous_limits'][k]
    key=f"h{a['history']}_{a['branch']}"
    assert abs(phase_errors[key]-saved['effective_phase_error'])<1e-12
    assert phase_errors[key]<=p['config']['phase_limit']
    morphology=dict(moran_max=0.,position_moment_max=0.,axis_relative_max=0.,axis_angle_max=0.,
                    support_mismatch_samples=0,axis_availability_mismatches=0)
    for x,y in zip(hist[a['key']],hist[b['key']]):
        morphology['axis_relative_max']=max(morphology['axis_relative_max'],abs(x['axis_ratio']/y['axis_ratio']-1))
        morphology['axis_angle_max']=max(morphology['axis_angle_max'],angle(x['principal_axis'],y['principal_axis']))
        morphology['support_mismatch_samples']+=int(x['support']!=y['support'])
        morphology['axis_availability_mismatches']+=int((x['principal_axis'] is None)!=(y['principal_axis'] is None))
        for kind in ['retained_scores','current_scores']:
            for metric in ['moran','position_moment']:
                morphology[metric+'_max']=max(morphology[metric+'_max'],abs(x[kind][metric]-y[kind][metric]))
    for k,v in morphology.items():
        assert abs(v-saved['organization_errors'][k])<1e-12
        assert v<=p['config']['metric_limits'][k]
    comparisons.append(saved)
assert largest<1e-10
assert len(results)==24 and len(comparisons)==12 and len(field_checks)==24
for derived in reports:
    if derived['level']!='refined':continue
    saved=next(r for r in summary['science'] if (r['history'],r['branch'])==(derived['history'],derived['branch']))
    for key in ['sorting_screen','shape_screen']:
        assert derived[key]==saved[key]
    mapping=dict(final_retained_moran='final_retained_moran',final_current_moran='final_current_moran',
        minimum_late_moran='minimum_late_retained_moran',minimum_late_moran_excess='minimum_clustering_excess',
        permutation_upper_p='final_permutation_upper_p',minimum_late_axis_ratio_excess='minimum_axis_excess',
        late_axis_rotation='late_rotation_degrees')
    for x,y in mapping.items():assert abs(derived[x]-saved[y])<1e-12,(x,derived['job'])
assert all(not r['sorting_screen'] and not r['shape_screen'] for r in reports)
audit=[r['audit'] for r in results.values()]+[read(ROOT/'h1103_combined_fine/progress.json')['audit']]
quality={k:(min if k=='min_radius' else max)(a[k] for a in audit) for k in audit[0]}
out=dict(captured_local=datetime.datetime.now(ZoneInfo('America/New_York')).isoformat(),scope='Completed bounded mature mechanics comparison: 3 existing histories, 4 conditions, 2 timesteps; no spatial-convergence or identity inference.',
    independent_histories=3,full_endpoint_trajectories=len(reports),full_path_reports=len(results),full_pairs=len(comparisons),
    maximum_recomputed_metric_error=largest,maximum_boundary_occupancy=boundary,maximum_conservation_residual=conservation,
    minimum_chemical=chemical_min,quality=quality,science=reports,pairs=comparisons,
    passed=True,accepted_bounded_mechanics_comparison=True,endpoint_field_checks=field_checks,
    represented_endpoint_pair_errors=phase_errors,completed_utc=status['updated_utc'],consumed_sha256=hashes,
    limits='Existing prefix volume/transport and paired morphology limits used for independent field reconstruction; recorded CPU/GPU prefixes and exact restarts are verified as evidence, not rerun.')
(OUT/'review.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

colors=dict(passive='#68737d',adhesion='#2878b5',polarity='#d87924',combined='#8450a2')
fig,axes=plt.subplots(2,3,figsize=(12,6),sharex=True,sharey='row')
for col,h in enumerate([1101,1102,1103]):
    for branch in colors:
        level='refined'
        rows=hist[f'h{h}_{branch}_{level}'];control=hist[f'h{h}_passive_{level}']
        t=[r['elapsed'] for r in rows];style='--' if level=='fine' else '-'
        axes[0,col].plot(t,[r['retained_scores']['moran'] for r in rows],style,color=colors[branch],label=branch.capitalize(),lw=1.7)
        axes[1,col].plot(t,[a['axis_ratio']-b['axis_ratio'] for a,b in zip(rows,control)],style,color=colors[branch],lw=1.7)
    axes[0,col].set_title(f'History {h}');axes[1,col].set_xlabel('Elapsed model time')
    axes[0,col].axhline(0,color='black',lw=.8,alpha=.5)
    axes[1,col].axhline(.05,color='black',ls=':',lw=1)
    axes[1,col].axhline(0,color='black',lw=.6,alpha=.3)
    for ax in axes[:,col]:
        ax.axvspan(48,60,color='#aaa',alpha=.12)
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.15)
axes[0,0].set_ylabel("Fixed-score Moran's I")
axes[1,0].set_ylabel('Axis-ratio excess over passive')
fig.suptitle('Adhesion changes contact weighting; sorting and an extra tissue axis are not demonstrated',fontsize=13)
handles,labels=axes[0,0].get_legend_handles_labels()
fig.legend(handles,labels,ncol=4,loc='lower center',bbox_to_anchor=(.5,.055),frameon=False)
fig.text(.5,.02,'All curves use the refined timestep. Shading: late window. Dotted line: registered additional-shape threshold.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.1,1,.95))
fig.savefig(OUT/'results.png',dpi=170)
fig.savefig(OUT/'results.pdf')
print('QUALITY',json.dumps({k:v for k,v in out.items() if k not in ['science','pairs','consumed_sha256']}))
for r in reports:
    if r['level']=='refined':
        print('SCIENCE',json.dumps(r))
