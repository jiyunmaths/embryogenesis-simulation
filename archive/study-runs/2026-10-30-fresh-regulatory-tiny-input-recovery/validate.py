"""Compare full 32-cell streaming reruns with two completed archived references."""
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys

from worker import HERE, OLD, REPO, R, T, np


def validate():
    root = HERE/'validation'
    assert not root.exists(),'Do not overwrite a validation attempt'
    original = T.ROOT
    p = R.read(original/'protocol.json')
    R.verify(p)
    root.mkdir()
    (root/'protocol.json').write_bytes((original/'protocol.json').read_bytes())
    sources = {str(f):R.sha(f) for f in (HERE/'worker.py',HERE/'validate.py',
        REPO/'embryo/reference_streaming.py', REPO/'tests/test_reference_streaming.py')}
    keys = [f'fine_tiny_{m}_tighter' for m in ('Radau','BDF')]
    def run(key):
        with (root/(key+'.log')).open('xb') as log:
            subprocess.run([sys.executable,str(HERE/'worker.py'),str(root),key],cwd=REPO,
                           stdout=log,stderr=subprocess.STDOUT,check=True)
        source,result = [R.read(x/key/'result.json') for x in (original,root)]
        assert source['complete'] and source['passed'] and result['complete'] and result['passed']
        preserved = {str(original/key/'result.json'):R.sha(original/key/'result.json')}
        for name,digest in source['files'].items():
            assert R.sha(original/key/name)==digest
            preserved[str(original/key/name)]=digest
        with np.load(original/key/'native.npz') as a,np.load(root/key/'native.npz') as b:
            assert set(a.files)==set(b.files)
            for field in a.files:
                np.testing.assert_array_equal(a[field],b[field])
        for name in ('samples.json','impulse.json'):
            assert (original/key/name).read_bytes()==(root/key/name).read_bytes()
        for field in ('errors','checks','nfev','njev','nlu','native_knots','matched_records'):
            assert result[field]==source[field],(key,field)
        audit=R.read(root/key/'stream-audit.json')
        assert audit['peak_rss_kib'] < 8*1024**2
        hashes={str(root/key/name):R.sha(root/key/name) for name in result['files']}
        hashes[str(root/key/'result.json')]=R.sha(root/key/'result.json')
        row=dict(key=key,passed=True,all_native_arrays_bitwise_equal=True,
                 samples_and_impulse_identical=True,counters_and_checks_identical=True,
                 max_log_difference=0.,peak_rss_gib=audit['peak_rss_kib']/1024**2,
                 seconds=result['seconds'],internal_states_checked=audit['internal_states_checked'],
                 original_hashes=preserved,output_hashes=hashes)
        print(row,flush=True)
        return row
    with ThreadPoolExecutor(max_workers=2) as pool:
        cases=list(pool.map(run,keys))
    R.verify(p)
    assert all(R.sha(f)==digest for f,digest in sources.items())
    R.write(HERE/'validation.json',dict(passed=True,created_utc=R.now(),cases=cases,
        scope='Execution equivalence on two completed fine tiny-input paths; no new scientific cases',
        original_protocol_sha256=R.sha(original/'protocol.json'),source_hashes=sources))


if __name__=='__main__':
    validate()
