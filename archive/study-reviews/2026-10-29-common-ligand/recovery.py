"""Run the separately pinned sampling recovery without editing the failed study."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import argparse
import copy
import importlib.util

from embryo.common_ligand import digest, read
from embryo.common_ligand_sampling import worker
from embryo.frozen_assays import write

REPO = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location('common_input_original_driver', Path(__file__).with_name('run.py'))
BASE = importlib.util.module_from_spec(spec); spec.loader.exec_module(BASE)
BASE.worker = worker
ORIGINAL = Path(read(REPO/'docs/common_ligand_config.json')['root'])
ROOT = ORIGINAL/'sampling-recovery'


def prepare():
    if ROOT.exists():
        raise FileExistsError(ROOT)
    original = read(ORIGINAL/'protocol.json'); BASE.verify(original)
    if read(ORIGINAL/'status.json')['state'] != 'failed':
        raise ValueError('Original failed attempt must remain recorded')
    p = copy.deepcopy(original); p['config']['root'] = str(ROOT); p['created_utc'] = BASE.now()
    extras = [ORIGINAL/'protocol.json', ORIGINAL/'status.json', Path(__file__),
              REPO/'embryo/common_ligand_sampling.py', REPO/'tests/test_common_ligand_sampling.py',
              REPO/'docs/common_ligand_sampling_recovery.md', Path(__file__).with_name('run.log')]
    for f in extras:
        p['pinned_sha256'][str(f.resolve())] = digest(f)
    p['recovery'] = dict(original=str(ORIGINAL), change='Canonical interpolation batching only',
                         unchanged_scientific_protocol_sha256=digest(ORIGINAL/'protocol.json'))
    ROOT.mkdir(); (ROOT/'cases').mkdir(); (ROOT/'sources').mkdir()
    for f in extras[2:]:
        (ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    write(ROOT/'protocol.json', p)
    write(ROOT/'status.json', dict(state='prepared', protocol_sha256=digest(ROOT/'protocol.json'), updated_utc=BASE.now()))
    print(dict(root=str(ROOT), pins=len(p['pinned_sha256'])), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=('prepare', 'run', 'assess'))
    args = parser.parse_args()
    if args.action == 'prepare':
        prepare()
    elif args.action == 'run':
        BASE.run(ROOT)
    else:
        p = read(ROOT/'protocol.json'); BASE.verify(p); result = BASE.assess(ROOT, p)
        result['reviewed_utc'] = BASE.now(); write(ROOT/'saved_data_review.json', result)
        print(dict(passed=result['passed'], cases=len(result['cases'])), flush=True)
