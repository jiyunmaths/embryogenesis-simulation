"""Replay the failed fine 3D observation and independently measure its two stop conditions."""
import os
import traceback

import numpy as np
from scipy import ndimage

from embryo.reporting import write_json
from .zygote_granddaughter_moving import Wave, M, ROOT, arrays, provenance


CASE = 'oblique_fine'
SOURCE = ROOT / CASE
OUT = ROOT / 'stop-diagnostic-v1'
BOUNDARY_LIMIT = .01


def component_detail(field):
    mask = field >= .5
    labels, count = ndimage.label(mask)
    sizes = np.bincount(labels.ravel(), minlength=count + 1)[1:]
    regions = ndimage.find_objects(labels)
    parts = []
    for component in np.argsort(-sizes):
        box = regions[component]
        piece = labels[box] == component + 1
        parts.append(dict(voxels=int(sizes[component]), peak=float(field[box][piece].max()),
                          bounds=[[s.start, s.stop - 1] for s in box]))
    return dict(count=int(count), peak=float(field.max()), components=parts,
                count_26_neighbors=int(ndimage.label(mask, structure=np.ones((3, 3, 3)))[1]),
                nearby_counts={str(x): int(ndimage.label(field >= x)[1]) for x in (.45, .49, .51, .55)})


def inspect(sim, folder):
    row = sim.observe(sim.time)
    cells = []
    checked = 0
    for i, cell in enumerate(sim.ids):
        if int(cell) in sim.host.divisions:
            continue
        checked += 1
        field = sim.phi[i].cpu().numpy()
        count = ndimage.label(field >= .5)[1]
        if count == 1:
            continue
        address = sim.addresses[int(cell)]
        detail = component_detail(field)
        detail.update(id=int(cell), address=address, parent=int(sim.host.parents[i]),
                      volume=float(row['volumes'][i]), center=row['centers'][i])
        cells.append(detail)
        np.savez_compressed(folder / f'field-{sim.step_number}-{address}.npz', phi=field)
    occ = sim.occupied
    faces = [float(side.max().clamp_max(1)) for side in
             (occ[0], occ[-1], occ[:, 0], occ[:, -1], occ[:, :, 0], occ[:, :, -1])]
    assert max(faces) == row['boundary_occupancy']
    return dict(time=sim.time, step=sim.step_number, living=len(sim.ids), checked=checked,
                dividing=len(sim.host.divisions), boundary_occupancy=row['boundary_occupancy'],
                boundary_limit=BOUNDARY_LIMIT, face_maxima_xyz=faces,
                boundary_failed=max(faces) >= BOUNDARY_LIMIT, connectivity_failed=bool(cells),
                offending_cells=cells)


def compare(path, values, maxima):
    with np.load(path, allow_pickle=False) as ref:
        np.testing.assert_array_equal(values['addresses'], ref['addresses'])
        for key in values.keys() - {'addresses'}:
            actual, expected = np.asarray(values[key]), ref[key]
            np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-12)
            maxima[key] = max(maxima.get(key, 0.), float(np.max(np.abs(actual - expected))))


def run():
    gpu = M.B.read(M.B.REG)['gpu_uuid']
    if os.environ.get('CUDA_VISIBLE_DEVICES') != gpu:
        raise ValueError('Replay requires the original mechanics GPU')
    geo = SOURCE / 'geometry'
    saved = sorted(geo.glob('sample-*.npz'))
    if not saved or not (SOURCE / 'wave-failure.json').is_file():
        raise ValueError('Missing failed campaign or saved geometry')
    OUT.mkdir(exist_ok=True)
    chem = M.B.read(M.B.REG)['chemistry']
    sim = Wave.from_entry(SOURCE, CASE)
    first = sim.step_number
    every = round(.075 / sim.config.dt)
    names = sim.addresses.copy()
    newborns, departures, snapshots, exact = [], [], [], {}
    last_index = int(saved[-1].stem.split('-')[1])
    goal = last_index + 1
    if len(saved) != goal:
        raise ValueError('Gap in archived samples')

    for step in range(first, first + goal * every + 1):
        last = len(sim.event_audits)
        if step != first:
            sim.step()
        for event in sim.event_audits[last:]:
            M.event_gate(event)
            parent = event['parent_address']
            names.update(zip(event['children'], event['child_addresses'], strict=True))
            chem_event = next(e for e in reversed(sim.regulatory.events) if e['parent'] == event['parent'])
            j = next(i for i in range(len(sim.native_epochs) - 2, -1, -1)
                     if sim.native_epochs[i][-1][1] == chem_event['ids_before'])
            for n, (epoch, side) in enumerate(((sim.native_epochs[j][-1], 'before'),
                                               (sim.native_epochs[j + 1][0], 'after'))):
                time, ids, v, g = epoch
                record = arrays(time, ids, v, g, chem_event['q_' + side], chem_event['u_' + side], names)
                if n:
                    record['transfer'] = chem_event['transfer']
                compare(geo / f'birth-{parent}-{n}.npz', record, exact)
            newborns.append(dict(parent=parent, children=event['child_addresses'], time=event['time'],
                                 daughter_components=event['daughter_components']))
            if step > first + last_index * every:
                snapshots.append(inspect(sim, OUT))

        if (step - first) % every:
            continue
        index = (step - first) // every
        if index < goal:
            s = M.observe(sim, chem)
            compare(saved[index], dict(time=sim.time, addresses=s['addresses'], v=s['volumes'],
                    g=s['conductance'], q=s['q'], u=s['u'], boundary=s['boundary_occupancy'],
                    sham_NGF=np.asarray(s['paths']['2']['concentrations'])[[0, 4]]), exact)
            sim.audit()
            if index == last_index:
                snapshots.append(inspect(sim, OUT))
            write_json(OUT / 'progress.json', dict(time=sim.time, verified_samples=index + 1,
                       verified_births=len(newborns), target_time=36 + .075 * goal))
        else:
            snapshots.append(inspect(sim, OUT))
            try:
                M.observe(sim, chem)
            except FloatingPointError as error:
                departures.append(str(error))
    final = snapshots[-1]
    original_error = 'Cell connectivity or outer boundary failed'
    confirmed = (departures == [original_error] and
                 original_error in M.B.read(SOURCE / 'wave-failure.json')['traceback'] and
                 (final['boundary_failed'] or final['connectivity_failed']))
    if 2 * len(newborns) != len(list(geo.glob('birth-*.npz'))):
        raise ValueError('Unmatched archived event sides')
    write_json(OUT / 'result.json', dict(case=CASE, replay_confirmed=confirmed,
               mechanical_dt=sim.config.dt, entry_sha256=M.B.read(SOURCE / 'entry.json')['sha256'],
               gpu=gpu, code=provenance(), original_guard_message=departures, verified_samples=goal,
               maximum_replay_errors=exact, verified_births=newborns, observations=snapshots))
    if not confirmed:
        raise RuntimeError('Original failure did not reproduce')


if __name__ == '__main__':
    try:
        run()
    except Exception:
        if OUT.is_dir():
            write_json(OUT / 'error.json', dict(traceback=traceback.format_exc()))
        raise
