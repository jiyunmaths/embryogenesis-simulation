"""Small saved-path runner for the restricted power-partition contact bridge.

This does not run development, qualify free-surface multicell mechanics or fit
experimental data. The configuration and implementation must be frozen by the
calling study before an accepted panel is launched.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from embryo.power_partition import (PowerPartition, PowerPartitionMechanics,
                                     exchange_amounts_with_flux)


def make_model(config):
    model = config['model']
    partition = PowerPartition(len(model['sites']), lower=model['lower'], upper=model['upper'],
                               geometric_tolerance=model['geometric_tolerance'])
    return PowerPartitionMechanics(partition, model['sites'], model['surface_tensions'],
            model['wall_tensions'], model['anchors'], model['tether_stiffness'],
            force_epsilon=model['force_epsilon'], mobility=model['mobility'],
            volume_tolerance=model['volume_tolerance'], armijo=model['armijo'])


def _json_geometry(geometry):
    return [{"vertices": cell['vertices'].tolist(), 'triangles': cell['triangles'].tolist(),
             'polygons': [{key: value.tolist() if isinstance(value, np.ndarray) else value
                           for key, value in polygon.items()} for polygon in cell['polygons']]}
            for cell in geometry['cells']]


def run_case(config, dt_cap, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    if dt_cap not in config['timestep_caps']:
        raise ValueError('dt is not among the frozen timestep caps')
    model = make_model(config)
    start = time.perf_counter()
    duration = float(config['duration'])
    observations = np.asarray(config['observation_times'], dtype=float)
    if observations[0] != 0 or observations[-1] != duration or np.any(np.diff(observations) <= 0):
        raise ValueError('observations must strictly increase from zero to duration')
    sites = model.initial_sites.copy()
    energy, geometry, constraint = model.evaluate(sites)
    initial_concentrations = np.asarray(config['tracer']['initial_cell_concentrations'], dtype=float)
    n_biological = len(initial_concentrations)
    if n_biological != model.partition.n_cells-1:
        raise ValueError('this fixture requires one explicit medium owner after the cells')
    amounts_direct = model.target_volumes[:n_biological]*initial_concentrations
    amounts_medium = np.r_[amounts_direct, model.target_volumes[-1]*config['tracer']['initial_medium_concentration']]
    no_exchange = amounts_direct.copy()
    time_now = 0.
    accepted, saved, geometry_saved, checks, attempts = [], [], [], [], []
    initial_energy = energy

    def persist_path():
        arrays = {key: np.asarray([state[key] for state in saved]) for key in saved[0]}
        if accepted:
            for key in accepted[0]:
                arrays['accepted_'+key] = np.asarray([state[key] for state in accepted])
        temporary = output/'path.partial.npz'
        np.savez_compressed(temporary, **arrays)
        temporary.replace(output/'path.npz')
        return arrays

    def save_state(t, gradient=None, dissipation=None):
        if gradient is None:
            gradient = model.gradient(sites, geometry['weights'])
        if dissipation is None:
            dissipation = model.mobility*float(np.sum(gradient*gradient))
        saved.append(dict(time=t, sites=sites.copy(), weights=geometry['weights'].copy(),
            areas=geometry['areas'].copy(), volumes=geometry['volumes'].copy(),
            energy=energy, gradient=gradient.copy(), dissipation=dissipation,
            amounts_direct=amounts_direct.copy(), amounts_medium=amounts_medium.copy(),
            amounts_no_exchange=no_exchange.copy()))
        geometry_saved.append(_json_geometry(geometry))
        persist_path()
        if any(abs(t-value) < 1e-12 for value in config['force_check_times']):
            fine = model.gradient(sites, geometry['weights'], epsilon=config['force_check_epsilon'])
            checks.append(dict(time=t, maximum_absolute_error=float(np.max(abs(fine-gradient))),
                relative_vector_error=float(np.linalg.norm(fine-gradient)/max(np.linalg.norm(fine), 1e-12)),
                gradient_primary=gradient.tolist(), gradient_check=fine.tolist()))
        (output/'progress.json').write_text(json.dumps(dict(time=t, duration=duration,
            accepted_steps=len(accepted), elapsed_seconds=time.perf_counter()-start), indent=2)+'\n')

    save_state(0.)
    for target in observations[1:]:
        while time_now < target-1e-14:
            before_sites, before_weights = sites.copy(), geometry['weights'].copy()
            before_areas = geometry['areas'].copy()
            before_volumes = geometry['volumes'].copy()
            proposed_dt = min(dt_cap, target-time_now)
            new_sites, new_geometry, step = model.step(sites, proposed_dt, geometry['weights'])
            actual_dt = step['accepted_dt']
            # Declared forcing for this integrator assay: piecewise-linear areas
            # between accepted mechanical endpoints, evaluated at its midpoint.
            # This is distinct from reconstructing a midpoint mechanical shape.
            transport_midpoint_areas = .5*(before_areas+new_geometry['areas'])
            permeability = config['tracer']['cell_cell_permeability']
            direct_g = permeability*transport_midpoint_areas[:n_biological, :n_biological]
            full_g = permeability*transport_midpoint_areas.copy()
            medium_permeability = config['tracer']['cell_medium_permeability']
            full_g[-1, :] = medium_permeability*transport_midpoint_areas[-1, :]
            full_g[:, -1] = medium_permeability*transport_midpoint_areas[:, -1]
            direct_before, medium_before = amounts_direct.copy(), amounts_medium.copy()
            amounts_direct, direct_transfers = exchange_amounts_with_flux(
                amounts_direct, model.target_volumes[:n_biological], direct_g, actual_dt)
            amounts_medium, medium_transfers = exchange_amounts_with_flux(
                amounts_medium, model.target_volumes, full_g, actual_dt)
            attempts.extend([dict(time_before=time_now, **a) for a in step['attempts']])
            accepted.append(dict(time_before=time_now, time_after=time_now+actual_dt,
                sites_before=before_sites, weights_before=before_weights, sites_after=new_sites.copy(),
                weights_after=new_geometry['weights'].copy(), areas_before=before_areas,
                areas_after=new_geometry['areas'].copy(), areas_transport_midpoint=transport_midpoint_areas,
                volumes_before=before_volumes, volumes_after=new_geometry['volumes'].copy(),
                energy_before=step['energy_before'], energy_after=step['energy_after'],
                dissipation_before=step['dissipation_rate'], gradient_before=step['gradient'].copy(),
                actual_dt=actual_dt, backtracks=step['backtracks'],
                maximum_volume_relative_error=step['maximum_volume_relative_error'],
                amounts_direct_before=direct_before, amounts_medium_before=medium_before,
                amounts_direct=amounts_direct.copy(), amounts_medium=amounts_medium.copy(),
                pair_transfers_direct=direct_transfers, pair_transfers_medium=medium_transfers))
            sites, geometry, energy = new_sites, new_geometry, step['energy_after']
            time_now += actual_dt
            persist_path()
            (output/'progress.json').write_text(json.dumps(dict(time=time_now, duration=duration,
                accepted_steps=len(accepted), elapsed_seconds=time.perf_counter()-start), indent=2)+'\n')
        time_now = float(target)
        save_state(time_now)
    arrays = persist_path()
    (output/'geometry.json').write_text(json.dumps(dict(times=observations.tolist(), cells=geometry_saved), separators=(',', ':'))+'\n')
    # Trapezoid at every accepted clock, not merely common observation times.
    rates = np.r_[arrays['accepted_dissipation_before'], arrays['dissipation'][-1]]
    intervals = arrays['accepted_actual_dt']
    q_left = float(np.sum(intervals*rates[:-1]))
    q_trapezoid = float(np.sum(intervals*(rates[:-1]+rates[1:])/2))
    loss = initial_energy-energy
    summary = dict(kind=config['kind'], status='completed_unassessed', restricted_representation=True,
        free_surface_multicell_qualification=False, dt_cap=dt_cap, duration=duration,
        accepted_steps=len(accepted), rejected_attempts=sum(not a['accepted'] for a in attempts),
        elapsed_seconds=time.perf_counter()-start, energy_loss=loss, integrated_dissipation_left=q_left,
        integrated_dissipation_trapezoid=q_trapezoid,
        energy_budget_relative_error=abs(loss-q_trapezoid)/max(abs(loss), abs(q_trapezoid), 1e-15),
        force_checks=checks, attempts=attempts)
    (output/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--dt', type=float, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    summary = run_case(config, args.dt, args.output)
    print(json.dumps({key: value for key, value in summary.items() if key not in ('force_checks', 'attempts')}))


if __name__ == '__main__':
    main()
