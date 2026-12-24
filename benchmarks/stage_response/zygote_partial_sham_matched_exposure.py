"""Compare rectangular pulses with the same ligand exposure above baseline."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import repeat
from pathlib import Path

from embryo.reporting import write_json
from . import zygote_partial_sham_pulse_strength as strength


duration = strength.duration
hold = strength.hold
S = strength.S
OUTPUT = strength.OUTPUT.with_name('zygote-partial-sham-matched-exposure-v1')
BASELINE = Fraction(str(hold.FRACTION))
REFERENCE = (Fraction('0.60'), Fraction('0.96'))
EXPOSURE = (REFERENCE[0]-BASELINE)*REFERENCE[1]


def compare(percent, cohorts, chemistry, output):
    fraction = Fraction(percent, 100)
    width = EXPOSURE/(fraction-BASELINE)
    results = {}
    for name, daughters in cohorts.items():
        comparison = duration.confirm(daughters, float(width), float(fraction), chemistry)
        write_json(output/f'{percent}_{name}.json', comparison)
        results[name] = {method:{k:v for k,v in row.items()
                                 if k not in ('individual', 'state_at_return')}
                         for method,row in comparison.items()}
    return str(percent), dict(width=float(width), exact_width=str(width),
                              return_time=S.END+float(width), results=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    files = [hold.OUTPUT/f'{case}_{variant}.json' for case in S.CASES
             for variant in hold.replay.VARIANTS]
    chemistry_file = hold.OUTPUT/'registration.json'
    reference_file = strength.OUTPUT/'comparison.json'
    source_registration = strength.OUTPUT/'registration.json'
    sources = {str(p):S.B.sha(p) for p in (chemistry_file, *files)}
    prior = S.B.read(source_registration)['inputs']
    reference = S.B.read(reference_file)
    if (any(prior.get(p)!=digest for p,digest in sources.items())
            or reference['strengths']['60']['common_minimum']!=float(REFERENCE[1])):
        raise ValueError('The reference pulse or the source states changed')
    chemistry = S.B.read(chemistry_file)['chemistry']
    cohorts = {f'{path.stem}_{source}':daughters for path in files
               for source,daughters in S.B.read(path)['daughters'].items()}
    write_json(args.output/'registration.json', dict(
        inputs={**sources, str(reference_file):S.B.sha(reference_file),
                str(source_registration):S.B.sha(source_registration)},
        code_sha256=S.B.sha(Path(__file__)), duration_code_sha256=S.B.sha(Path(duration.__file__)),
        baseline=float(BASELINE), reference=[float(x) for x in REFERENCE],
        excess_fraction_time=float(EXPOSURE), exact_excess_fraction_time=str(EXPOSURE)))
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = dict(pool.map(compare, (52,55,60), repeat(cohorts),
                                repeat(chemistry), repeat(args.output)))
    if any(row['settled_G']!=64 for methods in results['60']['results'].values()
           for row in methods.values()):
        raise ValueError('Failed to reproduce the matched-exposure reference')
    write_json(args.output/'comparison.json', results)
    for key,result in results.items():
        counts = {method['settled_G'] for rows in result['results'].values() for method in rows.values()}
        print(key, result['width'], sorted(counts), flush=True)


if __name__=='__main__':
    main()
