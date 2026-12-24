"""Extend the corrected slit law to the later persistence window."""
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch

import run

HERE=run.HERE


def task(step):
    folder=HERE/"extended"
    (folder/"fixtures").mkdir(parents=True,exist_ok=True)
    with patch.object(run,"HERE",folder),patch.object(run.fixed.donor,"END",48.):
        run.task(step)


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(task,run.fixed.donor.STEPS))
