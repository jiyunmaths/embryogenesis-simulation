from pathlib import Path
from prepare import sha,put
from datetime import datetime,timezone
import json
H=Path(__file__).resolve().parent
paths='protocol.md stage.py prepare.py observe.py phantoms.py assay.py native.py summarize.py lock.py'.split()
if __name__=='__main__':
    out=H/'registration.json'
    with out.open('x') as f:json.dump(dict(registered_utc=datetime.now(timezone.utc).isoformat(),code_and_protocol={p:sha(H/p) for p in paths},evaluation_embryos_opened=[]),f,indent=2)
