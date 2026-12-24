"""Post-run read-only numerical recount and selected physical snapshot audit.

Snapshot checks reuse the same mechanics implementation; they are not an
independent physics reconstruction. This is not a full replay, a
mesh-convergence study, or an event certificate.
Writes a separate JSON report only; does not alter trajectories or registration.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from benchmarks.centroid_load_release import CentroidPath
from benchmarks.deformable_loaded_contact import area
from embryo.reporting import write_json


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def audit(out):
    report_path = out/'independent_audit.json'
    if report_path.exists():
        raise FileExistsError('refusing to overwrite independent audit')
    registration = json.loads((out/'registration.json').read_text())
    mismatches = [p for p,v in registration['sha256'].items()
                  if not Path(p).is_file() or sha(p) != v]
    paths=[]
    for force,dens in ((4,(512,1024)), (24,(1024,2048))):
        manifest_path = out/f'workflow_F{force}.json'
        manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else None
        manifest_mismatch = [p for p,h in manifest['outputs'].items()
                             if not Path(p).is_file() or sha(p) != h] if manifest else ['missing worker manifest']
        for den in dens:
            prefix = out/f'F{force}'/f'F{force}_dt{den}'
            required=[Path(str(prefix)+suffix) for suffix in ('.npz','.json','_remesh.json')]
            if not all(p.is_file() for p in required):
                progress=Path(str(prefix)+'_progress.json')
                paths.append(dict(label=f'F{force}_dt{den}',status='incomplete_or_missing',
                    missing=[str(p) for p in required if not p.is_file()],
                    progress=json.loads(progress.read_text()) if progress.is_file() else None,
                    outputs_match_manifest=False,source_pins_match=not mismatches))
                continue
            z=np.load(str(prefix)+'.npz', allow_pickle=False)
            j=json.loads(Path(str(prefix)+'.json').read_text())
            log=json.loads(Path(str(prefix)+'_remesh.json').read_text())
            model=CentroidPath(force)
            # Deterministic small sample plus any event on either side.
            candidates={0,len(j['snapshots'])-1}
            candidates.update(range(0,len(j['snapshots']),max(1,len(j['snapshots'])//6)))
            candidates.update(i for i,s in enumerate(j['snapshots']) if s['kind'].startswith('release_'))
            snapshots=[]
            for index in sorted(candidates):
                s=j['snapshots'][index]
                x=z['snapshot_x'][index]; g=float(z['snapshot_gap'][index]); t=float(s['time'])
                # At release the closed and open side have the same time and gap.
                bonded = s['kind'] != 'release_open_side' and (g <= 1e-12)
                at=np.flatnonzero(np.isclose(z['time'],t,rtol=0,atol=1e-10) & (z['bonded']==bonded))
                if not len(at):
                    snapshots.append(dict(index=index,time=t,kind=s['kind'],matched_row=False))
                    continue
                row=at[-1]; rec=model.solve(x,g,t,bonded)
                snapshots.append(dict(index=index,time=t,kind=s['kind'],matched_row=True,
                    reaction_error=float(abs(rec['reaction']-z['reaction'][row])),
                    energy_error=float(abs(rec['energy']-z['energy'][row])),
                    area_error=float(abs(area(x,model.patch)-z['area'][row])),
                    volume_relative_error=float(np.max(abs(rec['volumes']/model.target-1)))))
            budget=z['energy']-z['energy'][0]-z['work']+z['dissipation']
            events=[]
            for event in j['triage']:
                if event['outcome']=='numerical_bracket':
                    lo,hi=event['bracket']
                    events.append(dict(lo=lo,hi=hi,width=hi-lo,reaction_low=event['reaction_low'],
                                       reaction_high=event['reaction_high'],
                                       discrete_sign_bracket=event['reaction_low']>0 and event['reaction_high']<=0))
            applied=[e for e in log['events'] if e.get('applied')]
            paths.append(dict(label=j['label'], status='finished' if j['complete'] else 'incomplete_or_stopped',
                issue=j['issue'], complete=j['complete'], released=j['released'],
                result_npz_sha_matches=sha(str(prefix)+'.npz')==j['npz_sha256'],
                outputs_match_manifest=not manifest_mismatch, source_pins_match=not mismatches,
                energy_budget_log_discrepancy=float(np.max(abs(budget-z['budget']))),
                maximum_budget=float(np.max(abs(budget))),
                minimum_sampled_bonded_reaction=float(np.min(z['reaction'][z['bonded']])),
                sampled_interface_quality_min=float(np.min(z['interface_quality'])),
                remap_count=len(applied), remap_log_count_agrees=len(applied)==j['remaps_applied'],
                remap_jump_max=float(max((abs(e['reaction_after']-e['reaction_before']) for e in applied),default=0.)),
                snapshot_reconstruction=snapshots, discrete_event_brackets=events))
    exits=out/'exit_codes_service.txt'
    qualification=out/'qualification.json'
    write_json(report_path,dict(scope='independently authored saved-array recount and selected snapshot checks using shared mechanics code; not independent physics, replay or a continuous event certificate',
        registration_mismatch=mismatches, worker_exit_codes=exits.read_text() if exits.is_file() else None,
        qualification_present=qualification.is_file(), paths=paths))
    print(report_path,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--output',required=True,type=Path)
    audit(ap.parse_args().output)
