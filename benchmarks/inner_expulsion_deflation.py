"""Drain a late cavity while following re-entry of already exposed inner lineages."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks import inner_expulsion_hold270 as hold270
from benchmarks import inner_expulsion_timing as timing
from benchmarks.inner_expulsion_timing_score import _position
from embryo import pocket_body as pb


OUT = timing.layer.BENCH / 'inner-expulsion-deflation-v1'
PROTOCOL = timing.layer.ROOT / 'docs/inner_expulsion_deflation_protocol.md'
START, TARGET_PL = 34.5, 270.
RATE_PL = 28.
EXPECTED_TARGET_TIME, END = 40.875, 47.25
WATER_TOL, GEOMETRY_TOL_UM = 1e-4, .05
ARMS = ('drain', 'sham')


def input_hashes():
    files = (Path(__file__), PROTOCOL, Path(__file__).with_name('inner_expulsion_deflation_score.py'))
    return hold270.input_hashes() | {str(path.resolve()): timing.pilot.fingerprint(path) for path in files}


class DeflationCavity(timing.TimingCavity):
    def __init__(self, params, chassis, arm, progress):
        super().__init__(params, chassis, 'full', progress)
        self.treatment_arm = arm
        self.step_ligand_removed = 0.

    def water_with_body(self, fluid):
        return float(fluid[:, 0].sum() + self.body_water.sum()) * self.water_pl

    def start_hold(self, t, g, fluid):
        if t != START or self.nb != 1 or not self.compartment or len(self.grn_addresses) != 64:
            raise ValueError('The intervention requires the late 64-cell state and one enclosed body')
        scale_um = self.p.length_um_per_unit(g.dry_volume) / pb.R0
        self.branch = dict(t=t, start_pl=self.water_with_body(fluid), body=self.body_ids[0],
                           pressure_pa=float(self.body_pressure()[0]),
                           centroid_um=(self.full_fit['vol_ctrs'] * scale_um).tolist(),
                           target_t=None, exports=[], exported_water_pl=0., exported_ligand=0.)
        self.arm = 'hold'

    def withdraw(self, t, dt, fluid):
        start_pl = self.water_with_body(fluid)
        remaining = max(0., start_pl - TARGET_PL)
        removal = min(RATE_PL * dt, remaining)
        body_water = float(self.body_water[0])
        removed_units = removal / self.water_pl
        if removed_units >= body_water:
            raise ValueError('Drainage would empty the cavity')
        ligand = float(self.body_ligand[0])
        exported_ligand = ligand * removed_units / body_water
        self.body_water[0] -= removed_units
        self.body_ligand[0] -= exported_ligand
        water_after = self.water_with_body(fluid)
        self.step_ligand_removed = exported_ligand
        self.branch['exports'].append(dict(t=t, dt=dt, water_before_pl=start_pl, water_after_pl=water_after,
                                            exported_water_pl=removal, ligand_before=ligand,
                                            ligand_after=float(self.body_ligand[0]), exported_ligand=exported_ligand))
        self.branch['exported_water_pl'] += removal
        self.branch['exported_ligand'] += exported_ligand
        if removal >= remaining:
            self.branch['target_t'] = round(t + dt, 8)

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        self.step_ligand_removed = 0.
        if t >= START:
            if self.branch is None:
                self.start_hold(t, g, fluid)
            if self.nb != 1 or self.body_ids[0] != self.branch['body']:
                raise ValueError('The original cavity body did not persist')
            if self.treatment_arm == 'drain' and self.branch['target_t'] is None:
                self.withdraw(t, dt, fluid)
        return timing.pilot.native.NormalSourceCavity.lens_step(self, t, g, fluid, stress, supply, rho, seal, dt)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.step_ligand_removed:
            # The existing loss ledger closes over secretion, bulk loss and withdrawal.
            # Record the withdrawn part separately in the intervention ledger.
            reaction = reaction.copy()
            reaction[1] += self.step_ligand_removed
        result = super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        sample = round(t + dt, 8)
        if self.branch is not None and sample in self.local_shell:
            n = len(vols)
            walls = self.full_fit['walls'][:n]
            total_area = self.full_fit['areas'][:n].sum(axis=1) + walls
            share = walls / np.maximum(total_area, 1e-300)
            self.local_shell[sample].update(free_surface_fraction=dict(zip(self.grn_addresses, share.tolist(), strict=True)))
        return result

    def finish(self, result, sites, affine):
        result = super().finish(result, sites, affine)
        final_water = result['snapshots'][-1]['water'] * self.water_pl
        losses = float(self.lens_dropped + self.released_at_remap[0]) * self.water_pl
        native_change = float(self.lens_ledger['volume_change']) * self.water_pl
        if self.branch is not None:
            self.branch['water_balance_error_pl'] = final_water + losses + self.branch['exported_water_pl'] - native_change
        return result


def compare(seed, dt, sham, drain):
    from benchmarks.inner_expulsion_deflation_score import score

    result = dict(seed=seed, dt=dt, clean={r['arm']: r['clean'] for r in (sham, drain)},
                  reached={r['arm']: r['reached'] for r in (sham, drain)},
                  errors={r['arm']: r.get('error') for r in (sham, drain)})
    if any(not r['branch'] for r in (sham, drain)) or drain['branch'].get('target_t') is None:
        return result
    control = timing.archived_full(seed, dt)
    target_t = drain['branch']['target_t']
    start = {r['arm']: next(s for s in r['history'] if s['t'] == START) for r in (sham, drain)}
    anchor = next(r for r in control if len(r['addresses']) == 64)
    original = {a for a, inner in _position(anchor).items() if inner}
    pos = {arm: _position(row) for arm, row in start.items()}
    same_original = all(pos['sham'][a] == pos['drain'][a] for a in original)
    water_difference = abs(start['sham']['water_pl'] - start['drain']['water_pl'])
    centres = np.subtract(sham['branch']['centroid_um'], drain['branch']['centroid_um'])
    centre_difference = float(np.linalg.norm(centres, axis=1).max())
    after = {r['arm']: [s for s in r['history'] if s['t'] >= START] for r in (sham, drain)}
    enclosed = all(s['share'] >= .8 and s['crossing'] == 0 and s['cavity']
                   and s['cavity']['id'] == r['branch']['body']
                   for r in (sham, drain) for s in after[r['arm']])
    plateau = {'sham': max(abs(s['water_pl'] - start['sham']['water_pl']) for s in after['sham']),
               'drain': max(abs(s['water_pl'] - TARGET_PL) for s in after['drain'] if s['t'] >= target_t)}
    ledger_ok = all(abs(r['branch'].get('water_balance_error_pl', np.inf)) <= WATER_TOL for r in (sham, drain))
    result.update(start_water_difference_pl=water_difference, start_max_centre_difference_um=centre_difference,
                  branch_original_flags_match=same_original, enclosed=enclosed, plateau_error_pl=plateau,
                  branch={r['arm']: {k: v for k, v in r['branch'].items() if k not in ('exports', 'centroid_um')}
                          for r in (sham, drain)})
    result['qualified'] = bool(all(result['clean'].values()) and same_original and enclosed and ledger_ok
                               and water_difference <= WATER_TOL and centre_difference <= GEOMETRY_TOL_UM
                               and max(plateau.values()) <= WATER_TOL and target_t == EXPECTED_TARGET_TIME)
    if min(sham['reached'], drain['reached']) >= target_t:
        result['comparison'] = score(control, sham['history'], drain['history'], START, target_t,
                                     persistence=hold270.PERSISTENCE)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('register', 'run', 'score'))
    parser.add_argument('--seed', type=int, choices=timing.SEEDS)
    parser.add_argument('--dt', type=float, choices=timing.STEPS)
    parser.add_argument('--arm', choices=ARMS)
    parser.add_argument('--device', default='cuda:0')
    parser.add_argument('--out', type=Path, default=OUT)
    args = parser.parse_args()
    registration = args.out / 'registration.json'
    if args.command == 'register':
        args.out.mkdir(parents=True, exist_ok=False)
        timing.pilot.write(registration, dict(pins=input_hashes(), seeds=timing.SEEDS, steps=timing.STEPS,
                                             arms=ARMS, branch_t=START, target_pl=TARGET_PL,
                                             drain_rate_pl=RATE_PL, target_t=EXPECTED_TARGET_TIME, end=END))
        return
    if json.loads(registration.read_text())['pins'] != input_hashes():
        raise RuntimeError('Registered inputs changed')
    if args.command == 'run':
        if args.seed is None or args.dt is None or args.arm is None:
            parser.error('run needs --seed, --dt and --arm')
        with patch.multiple(timing, TimingCavity=DeflationCavity, END=END):
            timing.run(args.seed, args.dt, args.arm, args.device, args.out)
        return
    results = []
    for seed in timing.SEEDS:
        for dt in timing.STEPS:
            paths = {a: args.out / f'{timing.pilot.run_name(seed, dt, a)}.json' for a in ARMS}
            if all(p.is_file() for p in paths.values()):
                run = {a: json.loads(p.read_text()) for a, p in paths.items()}
                results.append(compare(seed, dt, run['sham'], run['drain']))
    timing.pilot.write(args.out / 'summary.json', results)


if __name__ == '__main__':
    main()
