"""Qualification must distinguish a guard stop from a completed path."""
import json
from pathlib import Path

import numpy as np

from benchmarks import centroid_remesh_v2_workflow as workflow


def test_qualification_reports_incomplete_guard_and_checks_hashes(tmp_path, monkeypatch):
    out = tmp_path/'out'
    parent = tmp_path/'parent'
    out.mkdir(); parent.mkdir()
    monkeypatch.setattr(workflow, 'PARENT', parent)
    (out/'registration.json').write_text(json.dumps({'sha256': {}}))
    for force, dens in ((4, (512, 1024)), (24, (1024, 2048))):
        (out/f'F{force}').mkdir(); (parent/f'F{force}').mkdir()
        files=[]
        for den in dens:
            stem=f'F{force}_dt{den}'
            p=out/f'F{force}'/stem
            arrays={k: np.array([0., 0.]) for k in ('reaction','energy','work','dissipation','area',
                'volume_error','kkt','tangent')}
            arrays.update(time=np.array([0.,1.]), quality=np.array([.7,.7]),
                          interface_quality=np.array([.7,.7]))
            np.savez_compressed(str(p)+'.npz', **arrays)
            np.savez_compressed(parent/f'F{force}'/(stem+'.npz'), **arrays)
            (parent/f'F{force}'/(stem+'.json')).write_text(json.dumps({'triage': []}))
            (parent/f'F{force}'/(stem+'_remesh.json')).write_text(json.dumps({'events': []}))
            result=dict(label=stem, npz_sha256=workflow.sha(str(p)+'.npz'), runtime=dict(
                address_space_limit_bytes=[6*2**30]*2,nice=19,threads={k:'1' for k in workflow.THREADS}),
                total_dissipation=0., snapshots=[], complete=force!=4, released=False,events=[],
                issue='quality guard' if force==4 else None, end_time=1., end=dict(reaction=0.,area=0.),
                remaps_applied=0,remaps_during_near_release=0,max_abs_remap_reaction_jump=0.)
            Path(str(p)+'.json').write_text(json.dumps(result))
            Path(str(p)+'_remesh.json').write_text(json.dumps({'events': []}))
            files += [Path(str(p)+s) for s in ('.npz','.json','_remesh.json')]
        (out/f'workflow_F{force}.json').write_text(json.dumps(dict(
            pins_changed=[], outputs={str(p):workflow.sha(p) for p in files})))
    workflow.audit(out)
    report=json.loads((out/'qualification.json').read_text())
    assert not report['loads'][0]['paths'][0]['gates']['completed']
    assert report['loads'][1]['paths'][0]['gates']['completed']
    assert report['loads'][0]['paths'][0]['gates']['outputs_match_manifest']
