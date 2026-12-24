"""Refine the one ancillary condition whose 48-to-96 export difference exceeded 2%."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from simulate import Case,run

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    jobs=[(Case('peel',adhesion=4),n,'BDF') for n in (192,384)]
    with ProcessPoolExecutor(2) as pool:
        for row in pool.map(run,jobs):
            (args.output/f"mesh{row['n']}.json").write_text(json.dumps(row,indent=2,allow_nan=False))
