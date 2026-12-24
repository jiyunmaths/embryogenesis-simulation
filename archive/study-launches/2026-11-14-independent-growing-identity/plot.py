"""Draw the held plotting model under an independent-cohort filename namespace."""
import argparse
import json
from common import ARCHIVE, ROOT, FIGURES, load_v1


def plots(root=ROOT):
    from benchmarks.stage_response import growing_identity_challenge_plot as held
    original = held.NAMES
    try:
        held.NAMES = list(FIGURES)
        generated = held.plots(root)
        renderer = load_v1('render.py'); renderer.ARCHIVE = ARCHIVE
        renderer.render(root,names=FIGURES)
        return generated
    finally:
        held.NAMES = original


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',nargs='?',default=str(ROOT))
    print(json.dumps(plots(parser.parse_args().root)))
