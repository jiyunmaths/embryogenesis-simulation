"""Compare stronger ligand pulses on the same fixed-volume daughter states."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path

from embryo.reporting import write_json
from . import zygote_partial_sham_terminal_duration as duration


S = duration.S
hold = duration.hold
OUTPUT = duration.OUTPUT.with_name('zygote-partial-sham-pulse-strength-v1')
PROTOCOL = S.B.REPO/'docs/zygote_partial_sham_pulse_strength_protocol.md'
STRENGTHS = (52, 55, 60)


def compare_strength(strength, cohorts, chemistry, output):
    folder = output/f'ligand-{strength:02d}'
    folder.mkdir(exist_ok=True)
    fraction = strength/100
    brackets, minimums = {}, {}
    for key, daughters in cohorts.items():
        targets = sorted(a for a,row in daughters.items() if row['methods']['BDF']['terminal_label']==1)
        if len(daughters)!=64 or set(targets)!={'000111', '001110', '100011'}:
            raise ValueError('Unexpected baseline cohort')
        by_address = {a:{method:duration.bracket(daughters[a], fraction, chemistry, method)
                         for method in hold.METHODS} for a in targets}
        if any(row['BDF']!=row['DOP853'] for row in by_address.values()):
            raise RuntimeError(f'Solvers disagree on the duration at {strength}% for {key}')
        brackets[key] = by_address
        minimums[key] = max(row['BDF'][1] for row in by_address.values())
    common = max(minimums.values())
    write_json(folder/'brackets.json', dict(brackets=brackets, minimums=minimums, common=common))
    print(strength, 'bracketed common duration', common/duration.GRID, flush=True)
    confirmed = {}
    for key, daughters in cohorts.items():
        local = minimums[key]
        confirmed[key] = {}
        for ticks in sorted({local-1, local, common-1, common}):
            result = duration.confirm(daughters, ticks/duration.GRID, fraction, chemistry)
            if any((row['settled_G']==64)!=(ticks>=local) for row in result.values()):
                raise RuntimeError(f'Full trajectory disagrees with the bracket at {strength}% for {key}')
            write_json(folder/f'{key}_{ticks}.json', result)
            confirmed[key][str(ticks)] = {method:{k:v for k,v in row.items()
                                                 if k not in ('individual', 'state_at_return')}
                                         for method,row in result.items()}
    print(strength, 'confirmed', common/duration.GRID, flush=True)
    return str(strength), dict(fraction=fraction, common_minimum=common/duration.GRID,
                              local_minimum_ticks=minimums, brackets=brackets, confirmations=confirmed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    files = [hold.OUTPUT/f'{case}_{variant}.json' for case in S.CASES
             for variant in hold.replay.VARIANTS]
    chemistry_source = hold.OUTPUT/'registration.json'
    reference = duration.OUTPUT/'comparison.json'
    reference_registration = duration.OUTPUT/'registration.json'
    reference_meta = S.B.read(reference_registration)
    files_and_chemistry = {str(p):S.B.sha(p) for p in [chemistry_source, *files]}
    if any(reference_meta['inputs'].get(p)!=digest for p,digest in files_and_chemistry.items()):
        raise ValueError('Starting states differ from the 51.012% duration study')
    chemistry = S.B.read(chemistry_source)['chemistry']
    cohorts = {f'{path.stem}_{source}':daughters for path in files
               for source,daughters in S.B.read(path)['daughters'].items()}
    write_json(args.output/'registration.json', dict(
        strengths_percent=STRENGTHS, low_fraction=hold.FRACTION, duration_grid=duration.GRID,
        protocol_sha256=S.B.sha(PROTOCOL), code_sha256=S.B.sha(Path(__file__)),
        solver_sources={str(p):S.B.sha(p) for p in
                        (Path(duration.__file__), Path(hold.__file__), Path(duration.dose.__file__))},
        inputs={**files_and_chemistry, str(reference):S.B.sha(reference),
                str(reference_registration):S.B.sha(reference_registration)}))
    with ProcessPoolExecutor(max_workers=len(STRENGTHS)) as pool:
        result = dict(pool.map(compare_strength, STRENGTHS, repeat(cohorts),
                               repeat(chemistry), repeat(args.output)))
    write_json(args.output/'comparison.json', dict(
        grid=duration.GRID, reference_common_minimum=S.B.read(reference)['common_minimum'],
        strengths=result))


if __name__=='__main__':
    main()
