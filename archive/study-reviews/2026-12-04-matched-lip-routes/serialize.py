"""For this study's two disk-heavy queues only. Never signal a nonmatching command."""
import os,sys,signal,time
from pathlib import Path
S=Path(sys.argv[1]); queue,h,low=map(int,sys.argv[2:])
def matches(pid,script,directory,last=None):
    try:cmd=Path(f'/proc/{pid}/cmdline').read_bytes().decode().split('\0')
    except FileNotFoundError:return False
    return any(s.endswith('/'+script) for s in cmd) and str(directory) in cmd and (last is None or last in cmd)
def set_signal(pid,script,d,last,sig):
    if matches(pid,script,d,last):os.kill(pid,sig);return True
    return False
def wait_check(cond,secs):
    end=time.monotonic()+secs
    while not cond() and time.monotonic()<end:time.sleep(3)
if __name__=='__main__':
    assert matches(queue,'check_joins.py',S) and matches(h,'flow.py',S/'overlay','rh')
    def resume_h():set_signal(h,'flow.py',S/'overlay','rh',signal.SIGCONT)
    def resume_q():set_signal(queue,'check_joins.py',S,None,signal.SIGCONT)
    try:
        set_signal(queue,'check_joins.py',S,None,signal.SIGSTOP)
        if matches(low,'flow.py',S/'fine_join','r0'):
            set_signal(h,'flow.py',S/'overlay','rh',signal.SIGSTOP)
            print(time.ctime(),'writing one factor file at a time',flush=True)
            wait_check(lambda:not matches(low,'flow.py',S/'fine_join','r0'),3600)
        resume_h();print(time.ctime(),'continuing matched interface first',flush=True)
        wait_check(lambda:(S/'overlay/comparison.json').exists(),10800)
    finally:
        resume_h();resume_q()
        print(time.ctime(),'both queues released',flush=True)
