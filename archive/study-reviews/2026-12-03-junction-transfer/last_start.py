"""Include frame 153, the last screen start that leaves three follow-up intervals."""
import json
import sys
from pathlib import Path
from curie import HERE, LOCK, measure, record, map_ids, np, qc
from curie_screen import record as row
def main(raw):
    base=json.loads((HERE/'curie_screen.json').read_text())
    if any(r.get('candidate_needs_visual_check') for r in base['rows']): return
    assert base['rows'][-1]['index']==150
    f=measure(raw,153)
    f['eligible']=all(None not in ids for ids in f['ids'].values())
    r=row(f)
    if f['eligible']:
        g=measure(raw,154)
        ids={k:map_ids(f['labels'][k],v,f['ids'][k],np.zeros(3,int),f['spacing']) for k,v in g['labels'].items()}
        r['second_ids']=ids
        r['second_sha256']=g['sha256']
        if all(None not in p for p in ids.values()):
            r['candidate_needs_visual_check']=True; qc(f,raw/'curie_candidate153.png')
    record(HERE/'curie_last_start.json',dict(protocol=LOCK,row=r));print(r,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
