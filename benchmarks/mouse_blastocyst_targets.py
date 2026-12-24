"""Extract untreated mouse blastocyst counts from the open Saiz calibration subset."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean, median


PREPARED = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/prepared')
PINS = {
    'calibration_cells.json': 'cb64e80c3119a2768b34c91d90b07296a6e1ebf7bd3af57e036d9aeca731f42c',
    'calibration_embryos.json': '35b891a23eceb44c5e94f2205c88db3f8b47e7d1090a00843439a7070d793741',
    'split.json': '8e12f44075ec736e9869e4728736eaeee6d50c1a08b3de3e3ef1d34b94b291c2',
}
CLASS = {'EPI': 'epiblast', 'PRE': 'primitive_endoderm', 'DP': 'double_positive', 'DN': 'double_negative'}
STAGES = ('<32', '32_64', '64_90', '90_120', '>120')


def _pinned(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != PINS[path.name]:
        raise ValueError(f'Prepared Saiz input hash changed: {path.name}')
    return json.loads(raw)


def extract(prepared=PREPARED):
    """Return actual untreated embryo counts, with no access to the full outcome table."""
    split = _pinned(prepared / 'split.json')
    summaries = _pinned(prepared / 'calibration_embryos.json')
    outcomes = [r for r in split['records'] if r['split'] == 'calibration' and r['Treatment'] == 'Control']
    cohorts = {r['Embryo_ID']: ('Control', 'ep', 'endpoint_control') for r in outcomes}
    for embryo in split['calibration_starting_embryos']:
        if embryo in cohorts:
            raise ValueError(f'Embryo occurs in both untreated cohorts: {embryo}')
        cohorts[embryo] = ('Littermate', 'sp', 'starting_littermate')
    if not cohorts.keys() <= summaries.keys():
        raise ValueError('An untreated embryo is absent from the prepared calibration summary')
    groups = defaultdict(list)
    for row in _pinned(prepared / 'calibration_cells.json'):
        if row['Embryo_ID'] in cohorts:
            groups[row['Embryo_ID']].append(row)
    if groups.keys() != cohorts.keys():
        raise ValueError('An untreated embryo is absent from the prepared calibration cell rows')

    def common(rows, key):
        value = rows[0][key]
        if any(r[key] != value for r in rows[1:]):
            raise ValueError(f'Inconsistent {key} in {rows[0]["Embryo_ID"]}')
        return value

    records = []
    for embryo, rows in groups.items():
        treatment, point, cohort = cohorts[embryo]
        total, stage = int(common(rows, 'Cellcount')), common(rows, 'Stage')
        if (common(rows, 'Treatment') != treatment or common(rows, 'Xpoint') != point or
                common(rows, 'Regime') not in ('R3', 'R5') or stage not in STAGES):
            raise ValueError(f'Unexpected treatment, time point or stage for {embryo}')
        if len(rows) != total or len({r['Cell_ID'] for r in rows}) != total:
            raise ValueError(f'Cellcount disagrees with observed unique cells for {embryo}')
        if any(r['TE_ICM'] not in ('TE', 'ICM') for r in rows):
            raise ValueError(f'Missing TE/ICM designation for {embryo}')
        counts = Counter(r['Identity.km'] for r in rows if r['TE_ICM'] == 'ICM')
        icm = sum(counts.values())
        own = summaries[embryo]
        if (not icm or counts.keys() - CLASS.keys() or dict(counts) != own['counts'] or
                icm != own['icm_source_rows'] or icm != own['unique_cell_ids']):
            raise ValueError(f'Cell and embryo summaries disagree in {embryo}')
        records.append(dict(embryo=embryo, litter=common(rows, 'Experiment'), cohort=cohort,
                            observed_stage=stage, total=total, icm=icm, te=total - icm,
                            **{name: counts[key] for key, name in CLASS.items()}))
    return sorted(records, key=lambda r: (r['total'], r['embryo']))


def summarize(records):
    """Summarize actual observed stages using one row per embryo."""
    stages = {}
    for stage in STAGES:
        embryos = [r for r in records if r['observed_stage'] == stage]
        if not embryos:
            continue
        counts = {k: [r[k] for r in embryos] for k in ('total', 'icm', *CLASS.values())}
        fractions = {k: mean(r[k] / r['icm'] for r in embryos) for k in CLASS.values()}
        stages[stage] = dict(embryos=len(embryos), litters=len({r['litter'] for r in embryos}),
                             starting_littermates=sum(r['cohort'] == 'starting_littermate' for r in embryos),
                             counts={k: dict(min=min(v), median=median(v), max=max(v)) for k, v in counts.items()},
                             mean_embryo_icm_fraction=mean(r['icm'] / r['total'] for r in embryos),
                             mean_embryo_marker_fractions=fractions)
    return stages


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared', type=Path, default=PREPARED)
    records = extract(parser.parse_args().prepared)
    print(json.dumps(dict(records=records, stages=summarize(records)), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
