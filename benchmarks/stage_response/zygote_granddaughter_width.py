"""A single matched interface-width intervention, with conditional endpoint scoring."""
import argparse
import hashlib
import json
from pathlib import Path
import traceback
import zipfile
import numpy as np

from embryo.reporting import write_json
from . import zygote_granddaughter_grid as grid
from . import zygote_granddaughter_grid_score as score

WIDTH = .070
FOLDER = grid.W.ROOT.parent / 'zygote-granddaughter-grid144-width070-v1'
PROTOCOL = grid.W.M.B.REPO / 'docs/zygote_granddaughter_width_protocol.md'


def archived_arrays(path):
    # Compare the original NPY arrays, independent of ZIP timestamps and compression.
    with zipfile.ZipFile(path) as archive:
        return {k:hashlib.sha256(archive.read(k)).hexdigest() for k in archive.namelist()}


def run(compact=False):
    wave = grid.W.Wave
    overlap = {}
    replay_names = []
    if compact:
        from . import zygote_wave_workspace as workspace
        check=grid.W.M.B.read(FOLDER/'workspace-check.json')
        native=grid.W.M.B.read(FOLDER/'workspace-native-check/comparison.json')
        if not check['passed'] or any(check['source_sha256'].get(p.name)!=grid.W.M.B.sha(p)
                for p in (Path(workspace.__file__),Path(workspace.__file__).with_suffix('.cu'))):
            raise ValueError('The streamed workspace lacks its source-matched equivalence check')
        if (not native['same_arrays'] or native['grid']!=grid.GRID or native['width']!=WIDTH
                or native['workspace_sha256']!=grid.W.M.B.sha(Path(workspace.__file__))):
            raise ValueError('The native geometry and sham chemistry comparison did not pass')
        if not (FOLDER/'latest.npz').exists():
            raise ValueError('Compact continuation requires a saved wave checkpoint')
        wave = workspace.CompactWave
        overlap={p.name:archived_arrays(p) for p in (FOLDER/'geometry').glob('*.npz')}
        with np.load(FOLDER/'latest.npz') as z:
            restart_time=json.loads(str(z['metadata']))['time']
        write_json(FOLDER/'continuation-start.json',dict(time=restart_time,backend=workspace.BACKEND,
                   checkpoint_sha256=grid.W.M.B.sha(FOLDER/'latest.npz'),
                   qualification=workspace.provenance()))
        for name in overlap:
            with np.load(FOLDER/'geometry'/name) as z:
                if float(z['time']) > restart_time:
                    replay_names.append(name)
        write_json(FOLDER/'pre-continuation-arrays.json',overlap)
        error = FOLDER/'error.json'
        if error.is_file():
            write_json(FOLDER/'previous-attempt.json',grid.W.M.B.read(error))
    if not (FOLDER/'geometry/complete.json').exists():
        try:
            grid.run(FOLDER, PROTOCOL, WIDTH, wave_class=wave)
        finally:
            if overlap:
                differences=[name for name,values in overlap.items()
                             if archived_arrays(FOLDER/'geometry'/name)!=values]
                write_json(FOLDER/'continuation-overlap.json',dict(records=len(overlap),different=differences,
                           restart_time=restart_time,archived_records_after_restart=sorted(replay_names)))
                if differences:
                    raise ValueError('Workspace continuation changed archived observations')
    gate = grid.W.M.B.read(FOLDER/'gate.json')
    if gate['passed']:
        score.run(FOLDER, PROTOCOL)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resume-compact',action='store_true')
    args=parser.parse_args()
    try:
        run(compact=args.resume_compact)
    except Exception:
        if FOLDER.exists():
            write_json(FOLDER/'error.json',dict(traceback=traceback.format_exc()))
        raise
