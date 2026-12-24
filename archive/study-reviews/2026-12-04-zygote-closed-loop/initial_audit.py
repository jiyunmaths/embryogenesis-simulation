"""Measure how much symmetry the no-cue cleavage geometry actually has."""
import json
from unittest.mock import patch

import run


def main():
    out = []
    for seed,name in ((1314,"full"),(1314,"reverse_cue"),(1314,"no_cue"),(1315,"no_cue")):
        splits = []
        original = run.split

        def observed(*args, **kwargs):
            result = original(*args, **kwargs)
            addrs, _, vol, state, *_ = result
            splits.append(dict(addresses=addrs, volumes=vol.tolist(), marker_ligand_amounts=state.tolist()))
            return result

        with patch.object(run,"split",observed):
            r,*_ = run.run(seed,name,.5,end=3.5)
        out.append(dict(seed=seed,arm=name,cue=r["config"]["cue"],splits=splits,
                        first_snapshot=r["snapshots"][3]))
    (run.HERE/"initial_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
