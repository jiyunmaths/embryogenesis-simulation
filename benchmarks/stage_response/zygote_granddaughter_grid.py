"""Fixed-physics spatial refinement of the interrupted granddaughter wave."""
from dataclasses import replace
import os
import traceback

import numpy as np
from scipy.ndimage import zoom
import torch

from embryo.checkpoint_io import write_npz
from embryo.model import occupancy
from embryo.proliferation_memory_gpu import WORKSPACE
from embryo.reporting import write_json
from . import zygote_granddaughter_moving as W
from .zygote_granddaughter_diagnostic import inspect

CASE = 'oblique_fine'
GRID = 144
TARGET = '1101010'
GATE = 38.55
FOLDER = W.ROOT.parent / 'zygote-granddaughter-grid144-v1'
PROTOCOL = W.M.B.REPO / 'docs/zygote_granddaughter_144_protocol.md'


def remap(field, size, dx, volume):
    """Cubic reconstruction of carried phase, then conserve integrated occupancy."""
    if field.min() == field.max():
        result = np.full((size, size, size), field.flat[0], dtype=np.float64)
    else:
        result = zoom(field, size / len(field), order=3, mode='reflect', grid_mode=True)
    overshoot = max(0., -float(result.min()), float(result.max()) - 1.)
    np.clip(result, 0., 1., out=result)
    weight = result * (1. - result)
    shift = 0.
    for _ in range(8):
        updated = result + shift * weight
        error = volume - occupancy(updated).sum() * dx**3
        if abs(error) <= 1.e-12 * volume:
            if abs(shift) >= 1. or updated.min() < 0 or updated.max() > 1:
                raise ValueError('Volume correction left the physical phase interval')
            return updated, dict(overshoot=overshoot, shift=shift, peak_before=float(field.max()),
                                 peak_after=float(updated.max()), relative_error=abs(error) / volume)
        slope = (6 * updated * (1. - updated) * weight).sum() * dx**3
        if not np.isfinite(slope) or slope <= 0:
            break
        shift += error / slope
    raise ValueError('Regridding did not preserve cell volume')


@torch.inference_mode()
def prepare(folder=FOLDER, protocol=PROTOCOL, width=None):
    sim = W.Wave.from_entry(W.ROOT / CASE, CASE)
    old = sim.config
    old_v, old_g = (item.cpu().numpy() for item in sim.regulatory_geometry())
    centers = sim.geometry[:, 1:4].cpu().numpy()
    original = sim.phi.cpu().numpy()
    corrections = sim.phase_carry.cpu().numpy()
    del sim.phi, sim.phase_carry, sim.xyz
    for key in WORKSPACE:
        delattr(sim, key)
    torch.cuda.empty_cache()
    sim.config = sim.host.config = replace(old, grid=GRID)
    sim.config.validate()
    sim.dx = sim.host.dx = 2 * old.extent / GRID
    xyz = (np.arange(GRID) + .5) * sim.dx - old.extent
    sim.host.xyz = np.stack(np.meshgrid(xyz, xyz, xyz, indexing='ij'))
    sim.xyz = torch.as_tensor(sim.host.xyz, device=sim.device)
    shape = (len(sim.ids), GRID, GRID, GRID)
    sim.host.phi = np.empty(shape, dtype=np.float32)
    sim.phase_carry = torch.empty(shape, device=sim.device, dtype=torch.float64)
    rows = []
    for j, cell in enumerate(sim.ids):
        out, details = remap(original[j].astype(float) + corrections[j], GRID, sim.dx, old_v[j])
        sim.host.phi[j] = out
        sim.phase_carry[j].copy_(torch.from_numpy(out - sim.host.phi[j]))
        rows.append(dict(address=sim.addresses[int(cell)], **details))
    sim.phi = torch.as_tensor(sim.host.phi, device=sim.device)
    sim._allocate()
    sim.refresh()
    v, g = sim.regulatory_geometry()
    dv = float(np.max(abs(v.cpu().numpy() / old_v - 1)))
    dg = float(np.linalg.norm(g.cpu().numpy()-old_g) / np.linalg.norm(old_g))
    dc = float(np.linalg.norm(sim.geometry[:,1:4].cpu().numpy()-centers, axis=1).max())
    # No time or division elapses. The extensive chemical state is already correct.
    sim.regulatory.v, sim.regulatory.g = v, g
    sim._record_native()
    sim.regulatory.audit()
    sim.validate_capabilities()
    metrics = dict(time=sim.time, original_grid=old.grid, grid=GRID, dx=sim.dx,
                   dt=old.dt, interface_width=old.interface_width, extent=old.extent,
                   max_relative_volume_error=dv, max_centroid_shift=dc,
                   relative_conductance_change=dg, cells=rows,
                   source_sha256=W.M.B.read(W.ROOT / CASE / 'entry.json')['sha256'],
                   protocol_sha256=W.M.B.sha(protocol))
    write_json(folder / 'transfer.json', metrics)
    if dv >= 1e-6 or dc >= .1 * (2*old.extent/old.grid) or dg >= .02:
        raise ValueError('Entry transfer exceeded the registered geometric tolerance')
    if width is not None:
        if not 0 < width < old.interface_width:
            raise ValueError('Expected a narrower physical interface')
        with np.load(FOLDER/'geometry/sample-000.npz') as baseline:
            np.testing.assert_array_equal(baseline['addresses'], [sim.addresses[int(i)] for i in sim.ids])
            for key, val in [('v',v),('g',g),('q',sim.regulatory.q),('u',sim.regulatory.u)]:
                np.testing.assert_array_equal(baseline[key], val.cpu().numpy())
            np.testing.assert_array_equal(baseline['sham_NGF'], sim.regulatory.concentrations(2)[[0,4]].cpu().numpy())
        sim.config = sim.host.config = replace(sim.config, interface_width=width)
        sim.config.validate()
        new_v, new_g = sim.regulatory_geometry()
        if not torch.equal(new_v, v):
            raise ValueError('Width switch changed initial volumes')
        expected = g * (old.interface_width/width)
        torch.testing.assert_close(new_g, expected, rtol=1e-12, atol=1e-14)
        sim.regulatory.v, sim.regulatory.g = new_v, new_g
        sim._record_native()
        sim.regulatory.audit()
        write_json(folder/'width-change.json', dict(time=sim.time, baseline=old.interface_width,
                   width=width, width_in_voxels=width/sim.dx,
                   conductance_ratio=old.interface_width/width,
                   max_conductance_scaling_error=float((new_g-expected).abs().max()),
                   baseline_entry_sha256=W.M.B.sha(FOLDER/'geometry/sample-000.npz'),
                   source_sha256=metrics['source_sha256'], protocol_sha256=metrics['protocol_sha256']))
    return sim


def birth(sim, event, geo, names):
    W.M.event_gate(event)
    change = next(r for r in reversed(sim.regulatory.events) if r['parent']==event['parent'])
    index = next(j for j in range(len(sim.native_epochs)-2, -1, -1)
                 if sim.native_epochs[j][-1][1] == change['ids_before'])
    names.update(zip(event['children'], event['child_addresses'], strict=True))
    for side, (epoch, when) in enumerate(((sim.native_epochs[index][-1], 'before'),
                                           (sim.native_epochs[index+1][0], 'after'))):
        time, ids, v, g = epoch
        if time != event['time'] or ids != change['ids_'+when]:
            raise ValueError('Missing native geometry on one side of division')
        values = W.arrays(time, ids, v, g, change['q_'+when], change['u_'+when], names)
        if side:
            values['transfer'] = np.array(change['transfer'])
        write_npz(geo / f"birth-{event['parent_address']}-{side}.npz", values)
    return dict(time=sim.time, parent=event['parent_address'], children=event['child_addresses'],
                components=event['daughter_components'])


def record_core_stop(gate, folder=FOLDER):
    geo = folder/'geometry'
    with np.load(sorted(geo.glob('sample-*.npz'))[-1]) as last:
        qualified_time = float(last['time'])
    write_json(folder/'progress.json',dict(state='stopped at core gate', time=gate['time'],
               grid=GRID, cells=gate['diagnostics']['living'],
               births=len(list(geo.glob('birth-*-1.npz'))), target_peak=gate['peak_at_gate'],
               last_passing_regular_time=qualified_time, endpoint_scored=False))


def run(folder=FOLDER, protocol=PROTOCOL, width=None, wave_class=W.Wave):
    if os.environ.get('CUDA_VISIBLE_DEVICES') != W.M.B.read(W.M.B.REG)['gpu_uuid']:
        raise ValueError('Wrong GPU')
    geo = folder / 'geometry'
    geo.mkdir(parents=True, exist_ok=True)
    result = folder / 'gate.json'
    if result.exists():
        saved_gate = W.M.B.read(result)
        if not saved_gate['passed']:
            record_core_stop(saved_gate, folder)
            return
    checkpoint = folder / 'latest.npz'
    if checkpoint.exists():
        sim = wave_class.load(checkpoint, CASE)
        ledger = W.M.B.read(folder / f'ledger-{sim.step_number}.json')
    else:
        sim = prepare(folder, protocol, width)
        ledger = dict(births=[], peaks=[], quality_exits=[])
        W.sample(sim, geo, 0)
    if width is not None and sim.config.interface_width != width:
        raise ValueError('Wrong interface width in continuation')
    if sim.config.grid != GRID:
        raise ValueError('Incorrect spatial resolution')
    names = sim.addresses.copy()
    dt = sim.config.dt
    first = round(36/dt)
    every = round(.075/dt)
    gate_step = round(GATE/dt)
    target_id = next((cell for cell,a in names.items() if a == TARGET), None)
    for step in range(sim.step_number+1, round(48/dt)+1):
        previous = len(sim.event_audits)
        sim.step()
        for e in sim.event_audits[previous:]:
            try:
                ledger['births'].append(birth(sim, e, geo, names))
            except FloatingPointError as exc:
                write_json(folder/'abscission-stop.json', dict(time=sim.time, error=str(exc), event=e))
                raise
            if TARGET in e['child_addresses']:
                target_id = e['children'][e['child_addresses'].index(TARGET)]
        if target_id is not None and step <= gate_step:
            row = int(np.flatnonzero(sim.ids == target_id)[0])
            peak = float(sim.phi[row].max())
            ledger['peaks'].append([step,peak])
        if (step-first)%every:
            continue
        i = (step-first)//every
        try:
            W.sample(sim, geo, i)
        except FloatingPointError as e:
            diagnostic = inspect(sim, folder)
            diagnostic['error'] = str(e)
            ledger['quality_exits'].append(diagnostic)
            if step > gate_step or str(e) != 'Cell connectivity or outer boundary failed' or diagnostic['boundary_failed']:
                write_json(folder/'quality-stop.json', diagnostic)
                raise
        if step == gate_step:
            at_gate = inspect(sim, folder)
            peaks = ledger['peaks']
            target_birth = next((b for b in ledger['births'] if TARGET in b['children']), None)
            complete = bool(peaks and target_birth and peaks[0][0] == round(target_birth['time']/dt)
                            and peaks[-1][0]==step and len(peaks)==step-peaks[0][0]+1)
            failed = [r for r in peaks if r[1] <= .5]
            passed = complete and not failed and not ledger['quality_exits']
            write_json(result, dict(passed=bool(passed), time=sim.time, target=TARGET, birth=target_birth,
                       continuous_step_coverage=complete, steps_measured=len(peaks),
                       first_loss=None if not failed else dict(time=failed[0][0]*dt,peak=failed[0][1]),
                       peak_at_gate=peaks[-1][1] if peaks else None,
                       min_peak=min((p for _,p in peaks),default=None),
                       observations_failing=len(ledger['quality_exits']), diagnostics=at_gate))
            write_json(folder/'gate-trace.json', ledger)
            if not passed:
                record_core_stop(W.M.B.read(result), folder)
                return
        latest = dict(time=sim.time, grid=GRID, births=len(ledger['births']), cells=len(sim.ids),
                      target_peak=ledger['peaks'][-1][1] if ledger['peaks'] and step<=gate_step else None)
        write_json(folder/'progress.json', latest)
        if i in (20, 32, 34) or i%20==0:
            write_json(folder/f'ledger-{step}.json', ledger)
            sim.checkpoint(checkpoint)
    if len(ledger['births'])!=64 or set(sim.addresses.values())!={format(i,'07b') for i in range(128)}:
        raise ValueError('Incomplete second division wave')
    records = list(geo.glob('*.npz'))
    def order(path):
        with np.load(path) as z:
            return (float(z['time']),len(z['v']),path.name.startswith('sample'))
    if len(records)!=289:
        raise ValueError('Incomplete regular or division archive')
    write_json(geo/'complete.json',dict(time=48., cells=128,births=64,
               records=[p.name for p in sorted(records,key=order)]))


if __name__ == '__main__':
    try:
        run()
    except Exception:
        if FOLDER.exists():
            write_json(FOLDER/'error.json',dict(traceback=traceback.format_exc()))
        raise
