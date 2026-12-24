"""Qualify the scoped independent reference driver before registration."""
import subprocess
import sys
from run import R,HERE,REPO,write


if __name__=='__main__':
    test=REPO/'tests/test_post_pattern_reference.py'
    command=[sys.executable,'-m','pytest','-q',str(test)]
    result=subprocess.run(command,cwd=REPO,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (HERE/'reference-tests.log').write_text(result.stdout);print(result.stdout,flush=True)
    sources=[test,HERE/'reference.py',HERE/'worker.py',REPO/'embryo/reference_streaming.py']
    write(HERE/'reference-check.json',dict(passed=result.returncode==0,checked_utc=R.now(),command=command,
        source_hashes={str(f):R.sha(f) for f in sources},log_sha256=R.sha(HERE/'reference-tests.log')))
    raise SystemExit(result.returncode)
