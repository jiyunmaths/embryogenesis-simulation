"""Extract the one tagged phase field from the durable gate restart and audit the trace."""
import json
import zipfile

import numpy as np
from scipy.ndimage import label

from embryo.checkpoint_io import write_npz
from embryo.reporting import write_json
from . import zygote_granddaughter_width as experiment


def run():
    folder = experiment.FOLDER
    wave = experiment.grid.W
    gate = wave.M.B.read(folder/'gate.json')
    transfer = wave.M.B.read(folder/'transfer.json')
    trace = np.array(wave.M.B.read(folder/'gate-trace.json')['peaks'])
    checkpoint=folder/'latest.npz'
    with np.load(checkpoint) as z:
        meta=json.loads(str(z['metadata']))
        if meta['time']!=gate['time']:
            raise ValueError('Extraction needs the t=38.55 restart')
        names=json.loads(str(z['addresses']))
        index=[names[str(k)] for k in z['ids']].index(gate['target'])
        cell=int(z['ids'][index])
    with zipfile.ZipFile(checkpoint) as arc,arc.open('phi.npy') as f:
        if np.lib.format.read_magic(f)!=(1,0):
            raise ValueError('Unexpected NPY version')
        shape,fortran,dtype=np.lib.format.read_array_header_1_0(f)
        if fortran or shape[1:]!=(144,144,144) or dtype!=np.float32:
            raise ValueError('Unexpected visible phase layout')
        size=int(np.prod(shape[1:]))*dtype.itemsize
        f.seek(f.tell()+size*index)
        phi=np.frombuffer(f.read(size),dtype).reshape(shape[1:])
    core=phi>=.5
    count=int(label(core)[1])
    minimum=float(trace[:,1].min())
    dt=transfer['dt']
    if (not np.all(np.diff(trace[:,0])==1) or trace[0,0]!=round(gate['birth']['time']/dt)
            or trace[-1,0]!=round(gate['time']/dt) or minimum!=gate['min_peak']
            or float(phi.max())!=gate['peak_at_gate'] or count!=1 or minimum<=.5):
        raise ValueError('Independent core check disagreed')
    with np.load(folder/'geometry/sample-034.npz') as z:
        volume=float(z['v'][index])
    with np.load(folder/'geometry/birth-110101-1.npz') as z:
        birth_volume=float(z['v'][z['addresses'].tolist().index(gate['target'])])
    write_npz(folder/'gate-target.npz',dict(phi=phi,time=meta['time'],address=gate['target'],dx=transfer['dx']))
    write_json(folder/'gate-audit.json',dict(time=gate['time'],cell=cell,address=gate['target'],
               core_voxels=int(core.sum()),core_components=count,steps=len(trace),minimum=minimum,
               birth_volume=birth_volume,volume=volume,source_sha256=wave.M.B.sha(checkpoint)))


if __name__=='__main__':
    run()
