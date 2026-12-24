"""Fixed-prolongation moving comparison under the same fine line-friction metric."""
from fractions import Fraction
from pathlib import Path
import argparse, json, time, traceback
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from benchmarks.rim_force_metric_diagnostic import prolongation, constrained
from benchmarks.rim_uniform_refinement import uniform_refine
from benchmarks.rim_line_friction_nested_geometry import get_start, make, H
from benchmarks.rim_line_friction_moving import frames, effect_pair
from benchmarks.rim_graded_subdivision import audit, quality
from benchmarks.rim_n64_clock import frame_area, frame_energy
from benchmarks.rim_moving_balanced_cap import clean, sha
from benchmarks.rim_case_journal import DurableCase, _atomic_write
from embryo.rim_line_friction import LineFrictionDoublet

ROOT=Path(__file__).resolve().parents[1]
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
PREV=BASE/'rim-line-friction-matched-clock-v1'
REVIEW=ROOT/'archive/study-reviews/2026-11-15-rim-matched-clock/matched-clock-independent-reconciliation.json'
PROTOCOL=ROOT/'docs/rim_line_friction_restricted_motion_protocol.md'
DENS=(2048,4096)

class RestrictedDoublet(LineFrictionDoublet):
    """Use the fine metric pulled back to the fixed coarse-coordinate space."""
    def __init__(self,*args,prolongation_matrix,**kwargs):
        self.P=prolongation_matrix.tocsr()
        self.ncoarse=self.P.shape[1]
        super().__init__(*args,**kwargs)
        if self.P.shape[0]!=len(self.initial_vertices): raise ValueError('bad prolongation shape')
        self.coarse(self.initial_vertices)

    def coarse(self,x):
        x=self._vertices(x); q=x[:self.ncoarse].copy()
        if np.max(np.abs(self.P@q-x))>1e-13:raise ValueError('state outside fixed prolongation subspace')
        return q

    def geometry(self,x):
        self.coarse(x)
        metric=self.metric_weights(x)
        B=(self.P.T@diags(metric)@self.P).tocsc()
        solver=splu(B)
        volumes,vg=self.volumes_and_gradients(x)
        cg=np.asarray([self.P.T@v for v in vg])
        sv=np.asarray([solver.solve(v) for v in cg])
        gram=np.einsum('kij,lij->kl',cg,sv)
        return metric,B,solver,volumes,vg,cg,sv,gram

    def velocity(self,x):
        metric,B,solver,vol,vg,cg,sv,gram=self.geometry(x)
        energy,g=self.energy_gradient(x); gq=self.P.T@g
        load=np.einsum('kij,ij->k',cg,solver.solve(gq))
        multipliers=np.linalg.solve(gram,load)
        residual=gq-np.einsum('k,kij->ij',multipliers,cg)
        qv=-self.mobility*solver.solve(residual); vel=self.P@qv
        diss=float(np.sum(metric[:,None]*vel**2)/self.mobility)
        kkt=float(np.max(np.abs(residual+(B@qv)/self.mobility)))
        vr=np.einsum('kij,ij->k',vg,vel)
        return vel,dict(energy=energy,volumes=vol,multipliers=multipliers,dissipation_rate=diss,
            energy_rate=float(np.sum(g*vel)),maximum_volume_rate=float(np.max(np.abs(vr))),
            maximum_speed=float(np.max(np.linalg.norm(vel,axis=1))),
            rms_speed=float(np.sqrt(np.sum(metric[:,None]*vel**2)/metric.sum())),
            projected_force_rms=float(np.sqrt(np.sum(metric[:,None]*vel**2)/metric.sum())/self.mobility),
            minimum_dual_area=float(metric.min()),kkt_residual=kkt,gram_condition=float(np.linalg.cond(gram)))

    def retract_volumes(self,vertices):
        start=self._vertices(vertices);q=self.coarse(start);backtracks=0
        if not self.quality(start)['passed']:raise FloatingPointError('initial quality')
        for iteration in range(self.maximum_newton_iterations+1):
            x=self.P@q
            metric,B,solver,vol,vg,cg,sv,gram=self.geometry(x)
            residual=vol-self.target_volumes
            error=float(np.max(np.abs(residual)/self.target_volumes))
            if error<=self.volume_tolerance:
                delta=x-start
                return x,dict(newton_iterations=iteration,newton_backtracks=backtracks,
                    maximum_volume_relative_error=error,correction_norm=float(np.linalg.norm(delta)),
                    maximum_vertex_correction=float(np.max(np.linalg.norm(delta,axis=1))))
            if iteration==self.maximum_newton_iterations:break
            dq=-np.einsum('k,kij->ij',np.linalg.solve(gram,residual),sv)
            accepted=False
            for trial in range(self.maximum_newton_backtracks+1):
                candidate_q=q+dq/(2**trial); candidate=self.P@candidate_q
                if self.quality(candidate)['passed']:
                    next_vol,_=self.volumes_and_gradients(candidate)
                    next_err=float(np.max(abs(next_vol-self.target_volumes)/self.target_volumes))
                    if next_err<error:
                        q=candidate_q;backtracks+=trial;accepted=True;break
            if not accepted:raise FloatingPointError('restricted Newton quality/backtracking failure')
        raise FloatingPointError('restricted Newton iteration limit')


def model_and_start(shape):
    x,cells,ii,targets=get_start(shape,16)
    y,fc,fi,edges=uniform_refine(x,cells,ii)
    P=prolongation(len(x),len(y),edges)
    m=RestrictedDoublet(y,fc,fi,prolongation_matrix=P,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,mobility=.05,target_volumes=targets,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
    return m,y,fc,fi,targets


def saveframe(m,x):
    metric,B,solver,vol,vg,cg,sv,gram=m.geometry(x)
    E,g=m.energy_gradient(x);v,info=m.velocity(x)
    q=m.coarse(x);qv=v[:m.ncoarse]
    area=super(LineFrictionDoublet,m).metric_weights(x);line=m.line_weights(x)
    return dict(q=q,gradient=g,volume_gradients=vg,velocity=v,area_weights=area,
      line_weights=line,metric_weights=metric,multipliers=info['multipliers'],
      nodal_dissipation=metric*np.sum(v*v,axis=1)/m.mobility,
      restricted_force=-(m.P.T@g-np.einsum('k,kij->ij',info['multipliers'],cg)),
      coarse_metric=B.toarray(),energy=np.array(E),volumes=vol)


def one(shape,den,out,pins):
    name=f'{shape}_restricted_dt{den}'; t0=time.monotonic();m,x,cells,ii,targets=model_and_start(shape)
    with DurableCase(out,name,metadata=dict(shape=shape,dt_den=den,ell=.2,pins=pins)) as journal:
      clock=Fraction(0);states=[x.copy()];clocks=[clock];forces=[saveframe(m,x)];records=[];attempts=[];audits=[];issue=None
      def checkpoint(stage):
        journal.checkpoint(stage,arrays=dict(state=states[-1],time=float(clock),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,**forces[-1]),progress=clean(dict(clock=str(clock),records=records,attempts=attempts,audits=audits,issue=issue,elapsed_seconds=time.monotonic()-t0)))
      checkpoint('initial_unaudited');audits.append(audit(x,cells,ii));checkpoint('audited')
      if not audits[-1]['passed'] or np.min(quality(x,ii))<.5:issue='initial mesh gate failed'
      while not issue and clock<H:
        if len(records)>=256 or time.monotonic()-t0>=300:issue='resource limit';break
        req=min(Fraction(1,den),H-clock);journal.mark('step')
        try:y,r=m.step(states[-1],float(req))
        except Exception as exc:attempts.extend(clean(getattr(exc,'attempts',[])));issue=type(exc).__name__+': '+str(exc);break
        actual=Fraction.from_float(float(r['accepted_dt']))
        if not 0<actual<=req:issue='invalid timestep';break
        clock+=actual;attempts.extend(clean(r.pop('attempts')));records.append(clean(r));states.append(y.copy());clocks.append(clock);forces.append(saveframe(m,y))
        checkpoint('accepted_unaudited');audits.append(audit(y,cells,ii));checkpoint('audited')
        if not audits[-1]['passed'] or np.min(quality(y,ii))<.5:issue='accepted frame mesh gate failed'
      E0=frame_energy(audits[0]);Ef=frame_energy(audits[-1]);A0=frame_area(audits[0]);Af=frame_area(audits[-1]);checks=[]
      for x,f in zip(states,forces):
        q=f['q'];v=f['velocity'];metric=f['metric_weights'];B=f['coarse_metric'];g=f['gradient'];vg=f['volume_gradients'];cg=np.asarray([m.P.T@z for z in vg]);qv=v[:m.ncoarse]
        residual=m.P.T@g-np.einsum('k,kij->ij',f['multipliers'],cg)
        tangent=np.einsum('kij,ij->k',vg,v);diss=f['nodal_dissipation'].sum()
        checks.append(dict(subspace=float(np.max(abs(m.P@q-x))),velocity_subspace=float(np.max(abs(m.P@qv-v))),
          symmetry=float(np.max(abs(B-B.T))),min_eigenvalue=float(np.linalg.eigvalsh(B).min()),
          kkt=float(np.max(abs(residual+B@qv/m.mobility))/max(1.,np.max(abs(m.P.T@g)))),
          tangency=float(np.max(abs(tangent))/max(1.,np.linalg.norm(vg)*np.linalg.norm(v))),
          dissipation_identity=float(abs(np.sum(g*v)+diss)/max(1.,abs(diss))),
          volume=float(np.max(abs(f['volumes']-targets)/targets)),interface_quality=float(np.min(quality(x,ii)))))
      gates=dict(completed=clock==H and not issue,embedded=all(a['passed'] for a in audits),
        quality=all(r['minimum_triangle_quality']>=.15 for r in records),volume=all(c['volume']<=1e-10 for c in checks),
        energy=all(r['energy_change']<=1e-11 for r in records),accounting=all(r['energy_accounting_defect']<=r['energy_accounting_tolerance'] for r in records),
        clock_all=all(r['accepted_dt']==1/den for r in records),interface_quality=all(c['interface_quality']>=.5 for c in checks),
        subspace=all(c['subspace']<=1e-13 and c['velocity_subspace']<=1e-13 for c in checks),
        kkt=all(c['kkt']<=1e-10 and c['tangency']<=1e-10 and c['dissipation_identity']<=1e-10 for c in checks),
        metric=all(c['symmetry']<=1e-12 and c['min_eigenvalue']>0 for c in checks),
        finite=np.isfinite(states).all() and all(all(np.isfinite(z).all() for z in f.values()) for f in forces))
      row=clean(dict(gates=gates,issue=issue,clock=str(clock),initial_energy=E0,final_energy=Ef,initial_area=A0,final_area=Af,
        energy_loss_fraction=(E0-Ef)/E0,area_change_fraction=(Af-A0)/A0,checks=checks,records=records,attempts=attempts,audits=audits,elapsed_seconds=time.monotonic()-t0))
      path=out/(name+'.npz');_atomic_write(path,lambda f:np.savez_compressed(f,states=np.asarray(states),times=np.array([float(c) for c in clocks]),clock_numerators=np.array([str(c.numerator) for c in clocks]),clock_denominators=np.array([str(c.denominator) for c in clocks]),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,prolongation=m.P.toarray(),**{k:np.asarray([v[k] for v in forces]) for k in forces[0]}))
      row['states_sha']=sha(path);journal.finish(gates={k:bool(v) for k,v in gates.items()},progress=dict(result=row));return row


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    prev=json.loads((PREV/'result.json').read_text());review=json.loads(REVIEW.read_text())
    if not review.get('passed') or not all(review['checks'].values()) or review['producer_hash']!=sha(PREV/'result.json') or not prev['complete'] or not all(t['passed'] for t in prev['comparison']['time'].values()):raise ValueError('prior independent audit or time check failed')
    paths=[Path(__file__).resolve(),PROTOCOL,PREV/'result.json',REVIEW,ROOT/'tests/test_rim_line_friction_restricted_motion.py',ROOT/'benchmarks/rim_line_friction_nested_geometry.py',ROOT/'benchmarks/rim_uniform_refinement.py',ROOT/'benchmarks/rim_force_metric_diagnostic.py',ROOT/'benchmarks/rim_graded_subdivision.py',ROOT/'embryo/rim_line_friction.py',ROOT/'embryo/vertex_mechanics_budgeted.py',ROOT/'embryo/vertex_mechanics_fast.py',ROOT/'embryo/vertex_doublet.py']
    for p,h in review['report_hashes'].items():
        path=ROOT/p
        if sha(path)!=h:raise ValueError('prior independent report changed '+p)
        paths.append(path)
    for p,h in prev['pins_before'].items():
        if sha(p)!=h:raise ValueError('prior scientific pin changed '+p)
        paths.append(Path(p))
    for s in ('control','shape'):
      for d in DENS:
        key=f'{s}_n16_dt{d}';path=PREV/(key+'.npz')
        if prev['cases'][key]['states_sha']!=sha(path) or not all(prev['cases'][key]['gates'].values()):raise ValueError('prior coarse path failed')
        paths.append(path)
        key=f'{s}_nested_dt{d}';folder=BASE/('rim-line-friction-nested-clock-v1' if d==2048 else 'rim-line-friction-nested-finer-time-v1');path=folder/(key+'.npz')
        if prev['cases'][key]['states_sha']!=sha(path) or not all(prev['cases'][key]['gates'].values()):raise ValueError('prior nested path failed')
        paths.append(path)
    pins={str(p):sha(p) for p in paths};result=dict(pins_before=pins,cases={},errors={},scope='fixed faceted doublet; no chemistry or division')
    for s in ('control','shape'):
      for d in DENS:
        key=f'{s}_restricted_dt{d}'
        try:
          case=one(s,d,out,pins)
          folder=BASE/('rim-line-friction-nested-clock-v1' if d==2048 else 'rim-line-friction-nested-finer-time-v1')
          with np.load(out/(key+'.npz'),allow_pickle=False) as z, np.load(folder/f'{s}_nested_dt{d}.npz',allow_pickle=False) as ref:
            case['gates']['matched_start']=all(np.array_equal(z[k][0],ref[k][0]) if k=='states' else np.array_equal(z[k],ref[k]) for k in ('states','cell_faces_0','cell_faces_1','interface_faces','target_volumes'))
          result['cases'][key]=case
        except Exception as exc:result['errors'][key]=dict(type=type(exc).__name__,message=str(exc),traceback=traceback.format_exc())
        (out/'progress.json').write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n');print(key,'error' if key in result['errors'] else result['cases'][key]['gates'],flush=True)
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=result['pins_after']==pins
    result['complete']=bool(result['pins_unchanged'] and not result['errors'] and len(result['cases'])==4 and all(all(c['gates'].values()) for c in result['cases'].values()))
    if result['complete']:
      effects={str(d):result['cases'][f'shape_restricted_dt{d}']['area_change_fraction']-result['cases'][f'control_restricted_dt{d}']['area_change_fraction'] for d in DENS}
      branches={s:dict(area=abs(result['cases'][f'{s}_restricted_dt2048']['area_change_fraction']-result['cases'][f'{s}_restricted_dt4096']['area_change_fraction']),energy=abs(result['cases'][f'{s}_restricted_dt2048']['energy_loss_fraction']-result['cases'][f'{s}_restricted_dt4096']['energy_loss_fraction'])) for s in ('control','shape')}
      timepass=effect_pair(effects['2048'],effects['4096'])['passed'] and all(v['area']<=1e-5 and v['energy']<=1e-6 for v in branches.values())
      decomp={}
      for d in DENS:
        old=prev['comparison']['effects']['n16'][str(d)];full=prev['comparison']['effects']['nested'][str(d)];r=effects[str(d)];total=full-old;parts=[r-old,full-r]
        decomp[str(d)]=dict(coarse=old,restricted=r,full=full,total=total,parts=parts,classifications=[('above' if abs(p)>=.25*abs(total) else 'below') if abs(total)>1e-6 else 'unresolved' for p in parts])
      a,b=decomp['2048'],decomp['4096'];threshold=.25*min(abs(a['total']),abs(b['total']))
      stable=[a['classifications'][i]==b['classifications'][i] and a['classifications'][i]!='unresolved' and (a['classifications'][i]!='above' or a['parts'][i]*b['parts'][i]>0) and abs(a['parts'][i]-b['parts'][i])<=threshold for i in (0,1)]
      result['comparison']=dict(effects=effects,time_branches=branches,time_effect=effect_pair(effects['2048'],effects['4096']),time_passed=bool(timepass),decomposition=decomp,component_stable=stable,qualified=bool(timepass and min(abs(a['total']),abs(b['total']))>1e-6 and all(stable)))
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);args=p.parse_args();run(args.output)
