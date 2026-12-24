"""The frozen reference model for identity work (9 Dec 2026).

The coupled live model (moving cells, lens-law water, cavity as a pocket body with the shell envelope, cavity ligand
compartment without decay) with the w15 graded commitment of commitment-graded-v1: memory on GATA6 with strength 3,
threshold 1, mean time 8 and a log-normal spread of 1.5 between cells, sensing gain 1, no NANOG lock.

On the four Saiz calibration litters it scores 7.22 points of effect error, which is the noise floor of those
litters (reviews/2026-12-09-claude-benchmark-noise-floor.md).  The spread in commitment time is imposed per cell,
not derived.  Later studies change one thing against `params()` and say so; they do not edit SETTINGS.
"""
from embryo import live_cavity as lc
from embryo import pocket_body as pb

SETTINGS = dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34, cavity_ligand='compartment',
                cavity_ligand_decay=0., commit_strength=3., commit_threshold=1., commit_time=8., commit_spread=1.5)
HISTORIES = (1311, 1312, 1313, 1314, 1315)
STEP, END = .125, 34.5


def params(seed, dt=STEP, end=END, **changes):
    return lc.LiveCavityParams.lens(seed=seed, dt=dt, end=end, **{**SETTINGS, **changes})


def model(seed, dt=STEP, end=END, **changes):
    return pb.BodyCavity(params(seed, dt, end, **changes))


def labels(result, times):
    """{time: {cell address: label}} at the requested snapshot times."""
    return {t: dict(zip(s['addresses'], s['labels'])) for s in result['snapshots'] for t in times if abs(s['t'] - t) < 1e-9}
