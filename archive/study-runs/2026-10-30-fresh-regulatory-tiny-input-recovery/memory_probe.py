"""Local reproduction of diagonal allocation retention, not a science assay."""
import gc
import tracemalloc

from worker import HERE, R, np
from embryo.reference_streaming import reference_diagonal


def main():
    rows=[]
    for label,fn in [('installed_numpy_diag',np.diag),('indexed_diagonal',reference_diagonal)]:
        values=np.linspace(-2.,3.,32)
        tracemalloc.start();gc.collect()
        start=tracemalloc.get_traced_memory()[0]
        for _ in range(10000):result=fn(values)
        np.testing.assert_array_equal(result,reference_diagonal(values))
        del result;gc.collect()
        current,peak=tracemalloc.get_traced_memory()
        rows.append(dict(implementation=label,iterations=10000,retained_bytes=current-start,peak_bytes=peak))
        tracemalloc.stop()
    assert rows[1]['retained_bytes']<128*1024
    R.write(HERE/'memory-probe.json',dict(numpy=np.__version__,created_utc=R.now(),
        scope='Installed local build; allocation probe with identical matrix values',measurements=rows,
        source_sha256=R.sha(__file__)))
    print(rows)


if __name__=='__main__':main()
