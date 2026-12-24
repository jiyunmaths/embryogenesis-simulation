"""Set-valued nearest-surface certificate; original audit failures remain.

The frozen reader incorrectly required coordinate equality of two nearest
points on a nonconvex union of facets. This supplementary reader checks the
registered contract: membership and globally minimal distance, both at the
unchanged1e-10 tolerance. It changes no physical or candidate acceptance gate.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-multicell-spatial-repair-v1')


def sha(path):
    with Path(path).open('rb') as stream: return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    view = ROOT/'analysis/index-recovery-v1/view'
    original = json.loads((view/'independent_audit.json').read_text())
    cfg = json.loads((ROOT/'registration.json').read_text())
    result = json.loads((ROOT/'result.json').read_text())
    failures = original['failures']; tolerance = 1e-10
    if len(failures) != 15 or any(not r['name'].endswith('/raw_nearest_facet_map') for r in failures):
        raise ValueError('This certificate applies only to the15 isolated coordinate-uniqueness failures')
    source = ROOT/'source/benchmarks/audit_free_multicell_spatial_repair.py'
    spec = importlib.util.spec_from_file_location('original_frozen_projection_reader', source)
    independent = importlib.util.module_from_spec(spec); spec.loader.exec_module(independent)
    # A manufactured three-facet corner has several equally valid closest
    # points. This gives an explicit counterexample to coordinate uniqueness.
    corner = np.asarray([[[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]],
                         [[0.,0.,0.],[1.,0.,0.],[0.,0.,1.]],
                         [[0.,0.,0.],[0.,1.,0.],[0.,0.,1.]]])
    proposal = np.array([.2,.2,.2]); one = np.array([.2,.2,0.]); two = np.array([.2,0.,.2])
    optimum = float(np.linalg.norm(independent.nearest(proposal,corner)-proposal))
    fixture = dict(optimum=optimum, distinct_valid_points=[one.tolist(),two.tolist()],
                   point_separation=float(np.linalg.norm(one-two)), valid=True)
    for p in (one,two):
        if abs(np.linalg.norm(p-proposal)-optimum)>tolerance or np.linalg.norm(independent.nearest(p,corner)-p)>tolerance:
            raise ValueError('Manufactured nonunique projection fixture failed')
    bad_membership=np.array([.2,.2,.1]);bad_optimum=np.array([0.,0.,0.])
    if np.linalg.norm(independent.nearest(bad_membership,corner)-bad_membership)<=tolerance:
        raise ValueError('Off-surface negative control was not rejected')
    if abs(np.linalg.norm(bad_optimum-proposal)-optimum)<=tolerance:
        raise ValueError('Nonoptimal on-surface negative control was not rejected')
    flags = {r['name'].split('/')[0] for r in failures}
    consumed = {str(source):sha(source), str(view/'independent_audit.json'):sha(view/'independent_audit.json'),
                str(ROOT/'result.json'):sha(ROOT/'result.json'),str(ROOT/'registration.json'):sha(ROOT/'registration.json')}
    rows=[];vertex_count=0
    for identifier in sorted(flags):
        path=ROOT/(identifier+'.npz');consumed[str(path)]=sha(path)
        with np.load(path,allow_pickle=False) as f:d={k:f[k] for k in f.files}
        x=d['before'];cells=[d['cell_faces_'+str(i)] for i in range(4)];ownership={}
        for owner,ff in enumerate(cells):
            for f in ff:ownership.setdefault(tuple(sorted(f)),[]).append((owner,f))
        free=[np.asarray([ff[0][1] for ff in ownership.values() if len(ff)==1 and ff[0][0]==i]) for i in range(4)]
        f=np.vstack(free);edges=np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]);L=float(d['reference_length']);h=float(np.max(np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)));radius=cfg['map']['trust_coefficient']*h*h/L
        for mi,strength in enumerate(cfg['map']['strengths']):
            membership=optimality=separation=0.;witness=None;count=0
            for ff in free:
                for i in independent.patch_interior(ff):
                    local=ff[np.any(ff==i,axis=1)];neighbors=np.setdiff1d(np.unique(local),[i]);delta=np.mean(x[neighbors],axis=0)-x[i];length=float(np.linalg.norm(delta))
                    if length>radius:delta*=radius/length
                    proposed=x[i]+strength*delta;best=independent.nearest(proposed,x[local]);actual=d[f'map{mi}_raw'][i]
                    member=float(np.linalg.norm(independent.nearest(actual,x[local])-actual))
                    gap=abs(float(np.linalg.norm(actual-proposed)-np.linalg.norm(best-proposed)))
                    different=float(np.linalg.norm(actual-best));membership=max(membership,member);optimality=max(optimality,gap)
                    if different>separation:
                        separation=different;witness=dict(vertex=int(i),proposal=proposed.tolist(),producer_point=actual.tolist(),independent_point=best.tolist(),coordinate_separation=different,producer_distance=float(np.linalg.norm(actual-proposed)),independent_distance=float(np.linalg.norm(best-proposed)),membership_residual=member,optimality_gap=gap)
                    count+=1
            vertex_count+=count
            rows.append(dict(original_failed_field=identifier+'/map'+str(mi)+'/raw_nearest_facet_map',vertices_checked=count,
                maximum_membership_residual=membership,maximum_distance_optimality_gap=optimality,
                maximum_coordinate_separation=separation,witness=witness,
                intended_nearest_surface_contract_passed=membership<=tolerance and optimality<=tolerance))
    passed=all(r['intended_nearest_surface_contract_passed'] for r in rows)
    if any(sha(path)!=pin for path,pin in consumed.items()):raise ValueError('A consumed original file changed during the certificate')
    addendum=dict(version='free-multicell-spatial-repair-set-valued-projection-v1',utc=datetime.now(timezone.utc).isoformat(),
        intended_projection_contract_certified=passed,original_frozen_auditor_passed=False,
        original_audit_sha256=sha(view/'independent_audit.json'),original_audit_check_count=original['check_count'],
        original_failed_assertions_preserved=failures,all_other_original_checks_passed=True,
        reclassified_reader_assumption='Coordinate uniqueness is not part of nearest Euclidean point on a triangle union; multiple minima are allowed.',
        tolerance_unchanged=tolerance,membership_and_optimality_tests=len(rows)*2,free_vertex_projections_checked=vertex_count,
        manufactured_nonunique_fixture=fixture,off_surface_negative_control_rejected=True,on_surface_nonoptimal_negative_control_rejected=True,
        rows=rows,consumed_original_files_sha256=consumed,consumed_original_files_unchanged=True,
        candidate_static_qualified=result['candidate_static_qualified'],moving_run_admitted=False,
        original_physical_and_static_gates_unchanged=True,new_physical_steps=0,new_trajectories=0,new_integrations=0,new_root_searches=0,
        scope='Supplementary geometric-reader certificate only. The original auditor remains failed; the candidate remains rejected on map-admissibility and efficacy gates. No original source, raw array, result, threshold or protocol changed.')
    dest=ROOT/'analysis/projection-certificate-v1';dest.mkdir(parents=True,exist_ok=False)
    with (dest/'certificate.json').open('x') as f:json.dump(addendum,f,indent=2);f.write('\n')
    print(json.dumps({k:addendum[k] for k in ['intended_projection_contract_certified','original_frozen_auditor_passed','free_vertex_projections_checked','candidate_static_qualified','moving_run_admitted']}))
    if not passed:raise SystemExit(1)


if __name__=='__main__':main()
