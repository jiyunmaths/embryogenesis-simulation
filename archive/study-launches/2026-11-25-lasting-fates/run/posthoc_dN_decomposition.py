"""POST HOC (written after the registered outcome): why L9 (dN <= 0.05) failed.

Counts, per history, the net change in N-class cells between t = 200 and t = 600 and
the class transitions behind it. Classes: 0 N, 1 G, 2 neither, 3 coexpressing.
Not part of the registered scoring; reported as an explanation only.
"""
import collections
import sys

import numpy as np

base = (sys.argv[1] if len(sys.argv) > 1 else
        '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lasting-fates-v1') + '/cases/'
for name in ['none-O25-CV0.15-white', 'none-O100-CV0.00-white', 'none-O25-CV0.15-coloured']:
    z = np.load(base + name + '.npz')
    cls, T = z['cls'][0], z['times']  # level 0 = fine
    i0, i1 = int(np.argmin(abs(T - 200))), int(np.argmin(abs(T - 600)))
    a, b = cls[i0], cls[i1]
    dn = (b == 0).sum(1) - (a == 0).sum(1)
    moved = a != b
    print(name, 'net N-cell change per history:', dict(sorted(collections.Counter(dn.tolist()).items())),
          'transitions 200->600:', dict(collections.Counter(zip(a[moved].tolist(), b[moved].tolist()))))
