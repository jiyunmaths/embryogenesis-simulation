"""Execute the fixed independent-seed removal/addition robustness protocol."""
import json
import hashlib
import shutil
import sys
import time
from pathlib import Path

import numpy as np
from embryo import noise_addition, noise_removal


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    protocol, root = Path(sys.argv[1]), Path(sys.argv[2])
    c = json.loads(protocol.read_text())
    if sha(protocol) != 'c3bcbcfd0a9ff67f8f08c180a2826f41e7279d23a5c73ae6dc74b40909a98f45':
        raise ValueError('registration does not match fixed protocol')
    root.mkdir(parents=True, exist_ok=False)
    (root / 'source').mkdir()
    shutil.copy2(protocol, root / 'registration.json')
    source = Path(__file__).resolve().parents[2]
    for path in [Path(__file__), *(source/'embryo'/f for f in ('noise_formation.py','noise_removal.py','noise_addition.py'))]:
        shutil.copy2(path, root/'source'/path.name)
    start = time.monotonic()
    files = {}
    for name, module in [('removal', noise_removal), ('addition', noise_addition)]:
        for clock, coarse in [('fine', False), ('coarse', True)]:
            (root/'progress.json').write_text(json.dumps({'running': name+'_'+clock, 'seconds':time.monotonic()-start})+'\n')
            data = module.simulate(c, coarse=coarse)
            path = root/(name+'_'+clock+'.npz')
            np.savez_compressed(path, **data)
            files[path.name] = sha(path)
    receipt = {'registration_sha256':sha(protocol), 'elapsed_seconds':time.monotonic()-start,
               'files':files, 'source_sha256':{p.name:sha(p) for p in (root/'source').iterdir()}}
    (root/'execution_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    (root/'progress.json').write_text(json.dumps({'running':None,'seconds':receipt['elapsed_seconds']})+'\n')


if __name__ == '__main__':
    main()
