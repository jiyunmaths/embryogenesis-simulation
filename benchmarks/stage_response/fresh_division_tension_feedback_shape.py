"""Recover tissue and cell shape from retained tension-feedback checkpoints."""
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from numpy.lib import format as npy

from embryo.model import occupancy
from embryo.shape import shape_tensor
from . import fresh_division_tension_feedback_compare as comparison


E = comparison.E
OUT = comparison.OUT/'shape.json'


def field_blocks(stream, expected):
    version = npy.read_magic(stream)
    header = {(1,0):npy.read_array_header_1_0, (2,0):npy.read_array_header_2_0}
    shape, fortran, dtype = header[version](stream)
    if shape!=expected or fortran or dtype not in (np.dtype('float32'),np.dtype('float64')):
        raise ValueError('Unexpected checkpoint field layout')
    count = int(np.prod(shape[1:]))
    for _ in range(shape[0]):
        yield np.frombuffer(stream.read(count*dtype.itemsize),dtype=dtype,count=count).reshape(shape[1:])


def covariance_eigenvalues(weight, axis):
    mass = weight.sum()
    if not mass>0:
        raise ValueError('Cell occupancy is empty')
    axes = range(3)
    marginal = np.stack([weight.sum(tuple(j for j in axes if j!=k)) for k in axes])
    center = marginal@axis/mass
    second = np.diag(marginal@(axis*axis)/mass)
    for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
        second[i,j] = second[j,i] = axis@weight.sum(axis=k)@axis/mass
    return np.linalg.eigvalsh(second-np.outer(center,center))


def asphericity(eigen):
    e = np.asarray(eigen)
    return float(1.5*np.sum((e-e.mean())**2)/e.sum()**2)


def describe(job):
    history, arm, checkpoint, expected = job
    with np.load(checkpoint,allow_pickle=False) as saved:
        metadata = json.loads(str(saved['metadata']))
        ids = saved['ids'].tolist()
        addresses = json.loads(str(saved['addresses']))
    if abs(metadata['time']-expected)>1.e-10 or len(ids)!=(32 if arm=='entry' else 64):
        raise ValueError(f'Unexpected checkpoint time or cell count: {checkpoint}')
    grid,extent = (metadata['config'][k] for k in ('grid','extent'))
    axis = (np.arange(grid,dtype=float)+.5)*(2*extent/grid)-extent
    union = np.zeros((grid,)*3)
    shape = (len(ids),grid,grid,grid)
    cells = []
    with ZipFile(checkpoint) as zipped, ExitStack() as stack:
        phi,carry = (field_blocks(stack.enter_context(zipped.open(f'{k}.npy')),shape)
                     for k in ('phi','phase_carry'))
        for cell,p,e in zip(ids,phi,carry,strict=True):
            weight = occupancy(p.astype(float)+e)
            eig = covariance_eigenvalues(weight,axis)
            if eig[0]<=0 or not np.isfinite(eig).all():
                raise ValueError('Invalid cell shape tensor')
            union += weight
            cells.append(dict(address=addresses[str(cell)],axis_ratio=float(np.sqrt(eig[-1]/eig[0])),
                              asphericity=asphericity(eig)))
    np.minimum(union,1.,out=union)
    tissue = shape_tensor(union,np.stack(np.meshgrid(axis,axis,axis,indexing='ij')))
    tissue['asphericity'] = asphericity(tissue['eigenvalues'])
    return dict(history=history,arm=arm,time=metadata['time'],checkpoint=str(checkpoint),
                checkpoint_sha256=E.sha(checkpoint),tissue=tissue,cells=cells)


def main():
    jobs,controls = [],[]
    for h in comparison.original.HISTORIES:
        folder = comparison.study.ROOT/f'h{h}'
        jobs.append((h,'entry',folder/'entry.npz',comparison.early.ENTRY))
        for arm in comparison.original.ARMS:
            jobs.append((h,arm,folder/arm/'latest.npz',comparison.early.END))
        checkpoint = comparison.early.ROOT/f'h{h}'/'latest.npz'
        with np.load(checkpoint,allow_pickle=False) as saved:
            time = json.loads(str(saved['metadata']))['time']
        controls.append(dict(history=h,checkpoint=str(checkpoint),time=time))
    with ProcessPoolExecutor(max_workers=2) as pool:
        records = list(pool.map(describe,jobs))
    E.write_json(OUT,dict(code_sha256=E.sha(Path(__file__)),shape_records=records,
                         last_available_control_phase_checkpoints=controls))


if __name__=='__main__':
    main()
