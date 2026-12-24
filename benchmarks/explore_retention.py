"""EXPLORATORY search for an inner mass at the embryo's fill rate.  Nothing here is registered and nothing is a test.

Started 13 December 2026 at the user's instruction: try changes to the model aggressively until its output matches
the mouse embryo.  Results from this file are leads only.  A variant that matches goes to a registered confirmation
on histories it was not tuned on.

The chassis is early-clock-division-v1's `early128` arm (pump on at 32 cells at the full rate).  All changes are in
the subclass below; no model file is edited.

    k            outside tension of an apolar cell: (1 + 0.15 pol)(1 + k (1 - pol)); chassis 0.725
    lock         an ICM-class cell cannot regain polarity
    relax_n      guarded descent steps per time step once a cavity body exists (model: 1)
    relax_scale  factor on the descent step length (model: 1)
    free_body    True: when a descent step would put the cavity on the embryo surface, retry it with the cavity
                 sites held in place, instead of only halving the whole step (the model's rule throttles every cell).
                 'hold': the cavity sites never move in the descent (they still move with the tissue and when the
                 model's own correction pushes an exposed cavity inwards)
    k_from       time from which k applies (the chassis value before it; 9.125 is pump onset)
    enclosed     False: the model's hard rule (reject any step that exposes the cavity, and push an exposed cavity
                 towards the centre) is switched off (model parameter body_enclosed)
    seal         factor on the tension of a cavity face on the embryo's outside (model: 2.60); with enclosed=False
                 this is a soft seal: exposure costs energy and the descent closes it
    probe_at     diagnostic: at this time, take `probe_steps` descent steps with nothing else changing (no growth,
                 no division), log energy and exposure each step, then stop the run
    coh          factor on the contact tension between two ICM-class cells
    hetero       factor on the contact tension between an ICM-class cell and any other cell
    cav_icm      factor on the cavity-face tension of an ICM-class cell
    cav_te       factor on the cavity-face tension of every other cell

Screen: step 0.125 to `end` (default 17, just past the first 64-cell step at 16.625; cavity 199 pL).
Embryo target at 64 cells: 22 inside cells (Niwayama 2019).  Archived control: 4-8.  Dry embryo here: 20-22.

Commands: run --batch NAME [--end T] [--seeds ...] [--workers N] ; table --batch NAME
"""
import argparse, json, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
from unittest.mock import patch

import numpy as np

from benchmarks import control_split as cs
from benchmarks import trophectoderm_layer as tl
from benchmarks import engulfment_threshold as et
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from benchmarks import mouse_blastocyst_mechanics as mbm      # Codex's file, imported unchanged (its reaction clock)
from embryo import pocket_body as pb, reference_model as rm
from embryo import lens_hydraulics as lens

OUT = et.BENCH / 'explore-retention'
DT, K0, T32, INNER = et.DT, et.K0, 9.125, 1e-7
BASE = dict(probe_at=None, probe_steps=200, beta=None, settings=None, fgf=False, dt=None, clock=0., clock_z=None, clock_spread=0., clock_slow=False, part=0., part_from=2, k=K0, k_from=0., enclosed=True, seal=1., lock=False, relax_n=1, relax_scale=1., free_body=False, coh=1., hetero=1., cav_icm=1., cav_te=1., cav_n=1., cav_g=1., het_ng=1.)
BATCHES = dict(
    smoke=dict(free8=dict(relax_n=8, free_body=True), lock_k30_coh=dict(k=3., lock=True, relax_n=2, free_body=True, coh=.5, cav_icm=1.2)),
    b1=dict(base=dict(),
            relax8=dict(relax_n=8),
            free8=dict(relax_n=8, free_body=True),
            lock_k15_free8=dict(k=1.5, k_from=T32, lock=True, relax_n=8, free_body=True),
            lock_k30_free8=dict(k=3., k_from=T32, lock=True, relax_n=8, free_body=True)),
    # b2: tension and adhesion changes at the model's own relaxation (cheap runs), all from pump onset
    # b3: strong apolar tension with a descent that the cavity guard does not throttle
    b3=dict(lock_k30_hold1=dict(k=3., k_from=T32, lock=True, free_body='hold'),
            lock_k30_hold4=dict(k=3., k_from=T32, lock=True, relax_n=4, free_body='hold'),
            lock_k60_hold4=dict(k=6., k_from=T32, lock=True, relax_n=4, free_body='hold'),
            lock_k15_hold4=dict(k=1.5, k_from=T32, lock=True, relax_n=4, free_body='hold'),
            k30_hold4=dict(k=3., k_from=T32, relax_n=4, free_body='hold'),
            lock_k30_free4=dict(k=3., k_from=T32, lock=True, relax_n=4, free_body=True)),
    # b4: the hard enclosure rule replaced by a soft seal (an energy cost on a cavity face at the outside)
    b4=dict(soft10=dict(enclosed=False, seal=10.),
            lock_k15_soft10=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10.),
            lock_k30_soft10=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10.),
            lock_k30_soft100=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=100.),
            lock_k30_soft10_r4=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4),
            lock_k30_soft10_coh05=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10., coh=.5)),
    # probe: can the descent cover an exposed apolar cell at all?  200 steps at t = 14 with nothing else changing
    probe=dict(model=dict(k=3., k_from=T32, lock=True, probe_at=14.),
               free=dict(k=3., k_from=T32, lock=True, probe_at=14., free_body=True),
               soft=dict(k=3., k_from=T32, lock=True, probe_at=14., enclosed=False, seal=10.),
               soft_big=dict(k=3., k_from=T32, lock=True, probe_at=14., enclosed=False, seal=10., relax_scale=4.)),
    # b5: the soft seal with face areas recorded (inside counted at 1 and 10 um2 as well as strictly)
    b5=dict(soft10=dict(enclosed=False, seal=10.),
            lock_soft10=dict(lock=True, enclosed=False, seal=10.),
            k30_soft10=dict(k=3., k_from=T32, enclosed=False, seal=10.),
            lock_k15_soft10=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10.),
            lock_k30_soft10=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10.),
            lock_k30_soft3=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=3.),
            lock_k30_soft10_r4=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4),
            lock_k30_open=dict(k=3., k_from=T32, lock=True, enclosed=False)),
    # b6: refinement around lock + strong tension + soft seal + more relaxation
    b6=dict(lock_k15_soft10_r4=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4),
            lock_k15_soft10_r8=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=8),
            lock_k15_soft30_r4=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=30., relax_n=4),
            lock_k15_soft30_r8=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=30., relax_n=8),
            lock_k20_soft10_r4=dict(k=2.0, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4),
            lock_k20_soft10_r8=dict(k=2.0, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=8),
            lock_k20_soft30_r4=dict(k=2.0, k_from=T32, lock=True, enclosed=False, seal=30., relax_n=4),
            lock_k20_soft30_r8=dict(k=2.0, k_from=T32, lock=True, enclosed=False, seal=30., relax_n=8),
            lock_k30_soft10_r4=dict(k=3.0, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4),
            lock_k30_soft10_r8=dict(k=3.0, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=8),
            lock_k30_soft30_r4=dict(k=3.0, k_from=T32, lock=True, enclosed=False, seal=30., relax_n=4),
            lock_k30_soft30_r8=dict(k=3.0, k_from=T32, lock=True, enclosed=False, seal=30., relax_n=8),
            k30_soft10_r4=dict(k=3., k_from=T32, enclosed=False, seal=10., relax_n=4),
            lock_k30_soft100_r4=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=100., relax_n=4),
            lock_k07_soft10_r4=dict(lock=True, enclosed=False, seal=10., relax_n=4)),
    # c1: the b5/b6 leads carried through 128 cells (end 27: 128 cells at 24.625, 420 pL; 486 pL at 27)
    c1=dict(lock_k30_soft10_r4=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4),
            lock_k30_soft10_r8=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10., relax_n=8),
            lock_k20_soft10_r4=dict(k=2., k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4),
            lock_k30_soft10=dict(k=3., k_from=T32, lock=True, enclosed=False, seal=10.)),
    # b7: geometry of the leads at 64 cells, and the division-orientation strength (inner number at 32 cells)
    b7=dict(**{f"lock_k{int(k*10)}_soft10_r4_beta{str(b).replace('.', '')}": dict(k=k, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=b)
               for k in (2., 3.) for b in (1000., 3., 1.5, .8)}),
    # b8: compaction of the inner sheet into a mass (b7: every inside cell lines the cavity) on the beta 0.8 lead
    b8={name: dict(k=2., k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, **o) for name, o in dict(
        cavicm15=dict(cav_icm=1.5), cavicm20=dict(cav_icm=2.), cavicm30=dict(cav_icm=3.), coh05=dict(coh=.5), coh025=dict(coh=.25),
        coh05_cavicm15=dict(coh=.5, cav_icm=1.5), coh05_cavicm20=dict(coh=.5, cav_icm=2.), het13=dict(hetero=1.3),
        cavte07=dict(cav_te=.7), cavicm20_cavte07=dict(cav_icm=2., cav_te=.7)).items()},
    # c2: the compacted lead through 128 cells (ICM-ICM contact tension halved), at k = 2 and at k = 1.5
    c2=dict(coh05_k20=dict(k=2., k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, coh=.5),
            coh05_k15=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, coh=.5)),
    # i1: signalling variants on the retained mass (relax 1 for speed; fates are read among inside cells)
    i1={name: dict(k=2., k_from=T32, lock=True, enclosed=False, seal=10., beta=.8, coh=.5, **o) for name, o in dict(
        ref=dict(), g130=dict(settings=dict(signal_treatment=((0., 1e9, 1.3, 0.),))), fgf=dict(fgf=True),
        fgf_g130=dict(fgf=True, settings=dict(signal_treatment=((0., 1e9, 1.3, 0.),))),
        gate=dict(settings=dict(ligand_exchange_gate='seal')), cue0=dict(settings=dict(cue=0.))).items()},
    # b9: fate-dependent cavity-face tension on the k = 1.5 compacted lead (layering: NANOG cells deep, GATA6 lining)
    b9={name: dict(dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, coh=.5), **o) for name, o in dict(
        cavn20=dict(cav_n=2.), cavn30=dict(cav_n=3.), cavn20_cavg07=dict(cav_n=2., cav_g=.7), cavn20_coh025=dict(cav_n=2., coh=.25),
        cavn20_hetng15=dict(cav_n=2., het_ng=1.5), cavn30_r1=dict(cav_n=3., relax_n=1)).items()},
    # i2: fate timing (i1: every cell labelled by 48 cells in all six arms; exchange gated on sealing loosens clones)
    i2={name: dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., beta=.8, coh=.5, settings=o) for name, o in dict(
        gts2=dict(gene_time_scale=2.), gts3=dict(gene_time_scale=3.),
        gate_gts2=dict(ligand_exchange_gate='seal', gene_time_scale=2.), gate_gts3=dict(ligand_exchange_gate='seal', gene_time_scale=3.),
        gate_leak5=dict(ligand_exchange_gate='seal', ligand_leak=5.), gate_cue0=dict(ligand_exchange_gate='seal', cue=0.)).items()},
    # g1: checks of the lead itself, as Codex ran on its own lead: histories not used for tuning, and half the time step
    g1=dict(lead=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, coh=.5),
            lead_dt=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, coh=.5, dt=.0625),
            layer=dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, coh=.5, cav_n=3.),
            base=dict()),
    # g2: does the lead need its cavity to touch the surface?  (c2: the cavity has a small outside face on 32-65 steps)
    g2={name: dict(dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=10., relax_n=4, beta=.8, coh=.5), **o) for name, o in dict(
        seal30=dict(seal=30.), seal100=dict(seal=100.), hard=dict(enclosed=True, seal=1.)).items()},
    # m1: my mechanics (seal x 100) with Codex's reaction clock (x 4 near balance), as recommended in the 14 Dec review
    m1={name: dict(dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=100., relax_n=4, beta=.8, coh=.5, clock=4.), **o) for name, o in dict(
        combo=dict(), combo_dt=dict(dt=.0625), mech=dict(clock=0.), combo_layer=dict(cav_n=3.)).items()},
    b2=dict(k30=dict(k=3., k_from=T32), k60=dict(k=6., k_from=T32),
            lock_k15=dict(k=1.5, k_from=T32, lock=True), lock_k30=dict(k=3., k_from=T32, lock=True), lock_k60=dict(k=6., k_from=T32, lock=True),
            lock_k15_coh05=dict(k=1.5, k_from=T32, lock=True, coh=.5), lock_k15_coh025=dict(k=1.5, k_from=T32, lock=True, coh=.25),
            lock_k15_het15=dict(k=1.5, k_from=T32, lock=True, hetero=1.5), lock_k15_het07=dict(k=1.5, k_from=T32, lock=True, hetero=.7),
            lock_k15_cavicm15=dict(k=1.5, k_from=T32, lock=True, cav_icm=1.5), lock_k15_cavicm05=dict(k=1.5, k_from=T32, lock=True, cav_icm=.5),
            lock_k15_cavte05=dict(k=1.5, k_from=T32, lock=True, cav_te=.5)),
)


# t1: clock shape against the open Saiz stage table (cheap mechanics: one relaxation step per time step)
BATCHES['t1'] = {name: dict(dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=100., relax_n=1, beta=.8, coh=.5), **o) for name, o in dict(
    c3=dict(clock=3.), c2=dict(clock=2.), c4z40=dict(clock=4., clock_z=.4), c3z40=dict(clock=3., clock_z=.4), c4=dict(clock=4.)).items()}
# m2: the lead mechanics (four relaxation steps) with the best clock from t1 (factor 3, slow-zone half-width 0.4);
# `layer` adds the fate-dependent cavity tension now that fates resolve late
BATCHES['m2'] = {name: dict(dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=100., relax_n=4, beta=.8, coh=.5, clock=3., clock_z=.4), **o)
                 for name, o in dict(lead=dict(), layer=dict(cav_n=3.)).items()}
# t2: clonal fates with the best clock (reference = t1/c3z40): ligand exchange gated on sealing, and no early cue
BATCHES['t2'] = {name: dict(dict(BATCHES['t1']['c3z40']), **o) for name, o in dict(
    gate=dict(settings=dict(ligand_exchange_gate='seal')), cue0=dict(settings=dict(cue=0.))).items()}
# t3: what makes fates follow the four-cell founder?  Ligand range between cells and the inherited commitment memory.
BATCHES['t3'] = {name: dict(dict(BATCHES['t1']['c3z40']), settings=o) for name, o in dict(
    lex02=dict(ligand_exchange=.2), lex5=dict(ligand_exchange=5.), nomem=dict(commit_strength=0.), dil1=dict(commit_dilution=1.)).items()}
# t4: unequal inheritance of NANOG and GATA6 at division (each daughter pair differs by about +-s; the unperturbed spread of N - G between cells is 0.01-0.035), on the t1/c3z40 base.
BATCHES['t4'] = {name: dict(dict(BATCHES['t1']['c3z40']), **o) for name, o in dict(
    p02=dict(part=.02), p05=dict(part=.05), p10=dict(part=.1), p05late=dict(part=.05, part_from=32), p40=dict(part=.4)).items()}   # p40: smoke test only (far too strong)
# c1: the open Saiz inhibitor litters on the new model (t1/c3z40 base: cheaper mechanics, best clock).  A litter's treatment
# starts when the model holds the litter's starting cell count (this model's own clock, interpolated between divisions)
# and lasts the litter's exposure at 1.6 h per unit; the block is a factor 0 on the ligand level genes read.  Each arm
# carries its own end time.  Only the calibration litters are used (benchmarks/saiz_coupled_calibration.observed()).
C1_WINDOWS = {'041114_R5': (10., 28.125), '072814_R3P': (12.125, 27.125), '032514_R4': (19., 31.5), '051514_R3': (18.25, 33.25)}
BATCHES['c1'] = dict(control=dict(BATCHES['t1']['c3z40'], end=33.25),
                     **{'block_' + l: dict(BATCHES['t1']['c3z40'], end=b, settings=dict(signal_treatment=((a, 1e9, 0., 0.),)))
                        for l, (a, b) in C1_WINDOWS.items()})
BATCHES['c1smoke'] = dict(block=dict(BATCHES['t1']['c3z40'], end=12., settings=dict(signal_treatment=((10., 1e9, 0., 0.),))))
# g1: a constant gain on the ligand level genes read (early NANOG excess).  t5: per-cell clock speed (clonal fates).
BATCHES['g1'] = {name: dict(BATCHES['t1']['c3z40'], settings=dict(signal_treatment=((0., 1e9, g, 0.),))) for name, g in dict(g107=1.07, g115=1.15, g130=1.3).items()}
BATCHES['t5'] = {name: dict(BATCHES['t1']['c3z40'], **o) for name, o in dict(s05=dict(clock_spread=.5), s10=dict(clock_spread=1.), s15=dict(clock_spread=1.5),
                                                                      l05=dict(clock_spread=.5, clock_slow=True), l10=dict(clock_spread=1., clock_slow=True)).items()}
BATCHES['t5smoke'], BATCHES['g1smoke'] = BATCHES['t5'], BATCHES['g1']
# t6: late unequal inheritance (from 32 cells) at 10%, and 5% combined with the slow-only clock spread
BATCHES['t6'] = dict(p10late=dict(BATCHES['t1']['c3z40'], part=.1, part_from=32),
                     p05late_l05=dict(BATCHES['t1']['c3z40'], part=.05, part_from=32, clock_spread=.5, clock_slow=True))
# g2: the ligand gain of g1 switched on late (t = 14 = 52 cells, or t = 16 = 60 cells), so early timing is untouched
BATCHES['g2'] = {name: dict(BATCHES['t1']['c3z40'], settings=dict(signal_treatment=((a, 1e9, g, 0.),)))
                 for name, (a, g) in dict(g115_t16=(16., 1.15), g130_t16=(16., 1.3), g115_t14=(14., 1.15)).items()}
# k1: the three partial fixes together: late unequal inheritance (5% from 32 cells), ligand gain switched on at t = 16,
# commitment time 0.5; with the two late-block litters on the gain-1.15 combination (read at t = 27, control = combo115)
def _combo(gain, block=None):
    windows = ((16., 1e9, gain, 0.),) if block is None else ((16., block, gain, 0.), (block, 1e9, 0., 0.))
    return dict(BATCHES['t1']['c3z40'], part=.05, part_from=32, settings=dict(commit_time=.5, signal_treatment=windows))
BATCHES['k1'] = dict(combo115=_combo(1.15), combo107=_combo(1.07),
                     **{f'block_{l}_combo115': _combo(1.15, C1_WINDOWS[l][0]) for l in C1_WINDOWS})
# k2: the k1 identity/signalling combination on the full mechanics lead (m2/lead, relax_n 4) and on its layering variant
# (cav_n 3), with the two late-block litters on the layering variant (read at t = 27, control = layer_combo)
def _full(name, block=None):
    return dict(BATCHES['m2'][name], part=.05, part_from=32, settings=_combo(1.15, block)['settings'])
BATCHES['k2'] = dict(lead_combo=_full('lead'), layer_combo=_full('layer'),
                     **{f'block_{l}_layer_combo': _full('layer', C1_WINDOWS[l][0]) for l in ('032514_R4', '051514_R3')})
# c2: faster commitment memory with the clock on (c1 showed no commitment by the late-block starts); the two late-block
# litters only, each setting with its own control; all read at t = 27 (labels in c1 are static from t = 26)
BATCHES['c2'] = {}
for _tag, _ct in dict(ct05=.5, ct1=1., ct2=2.).items():
    BATCHES['c2'][f'control_{_tag}'] = dict(BATCHES['t1']['c3z40'], settings=dict(commit_time=_ct))
    for _litter in ('032514_R4', '051514_R3'):
        BATCHES['c2'][f'block_{_litter}_{_tag}'] = dict(BATCHES['t1']['c3z40'], settings=dict(commit_time=_ct, signal_treatment=((C1_WINDOWS[_litter][0], 1e9, 0., 0.),)))
BATCHES['t4smoke'] = BATCHES['t4']
BATCHES['m2h'] = {name + '_dt': dict(o, dt=.0625) for name, o in BATCHES['m2'].items()}         # half step
BATCHES['m2a'] = BATCHES['m2b'] = BATCHES['m2c'] = BATCHES['m2']         # replicates of the lead for the run-to-run noise band
BATCHES['m1f'] = BATCHES['m1r'] = BATCHES['m1h'] = BATCHES['m1']         # the same arms; separate folders: m1h half step to 64 cells, m1f half step to 128 cells, m1r replay


class ExploreCavity(et.EngulfCavity):
    def __init__(self, params, beta=0., inherit=False, **opt):
        o = dict(BASE, **opt)
        super().__init__(params, beta=beta, inherit=inherit, k=o['k'], lock=o['lock'])
        self.o = o
        self.x_steps = self.x_accept = self.x_free = self.x_reject = 0
        self.began, self.max_wall, self.progress, self.last_note = time.monotonic(), None, None, 0.
        self.x_open = []                     # per step: share of the cavity's surface lying on the embryo's outside
        self.x_part = 0                      # divisions with unequal inheritance
        self.x_clock = 0                     # network intervals integrated with the reaction clock
        self.x_geo = []                      # per step: cell centroids, cavity centroid, cavity faces (um, um2)
        self.x_out, self.x_depth = [], []    # per step: each cell's outside face (um2); cavity depth (offset / embryo radius)

    def divide(self, plan, addresses, batch, *rest):
        """With `part` = s > 0: unequal inheritance.  At a division of an embryo with at least `part_from` cells the
        "0" daughter receives s * z * (the smaller daughter's amount) more NANOG and the "1" daughter that much less
        (and the same, with its own z, for GATA6); z is a standard normal deviate clipped to +-2, fixed by the history
        seed, the mother's address and the gene.  Totals are conserved; s = 0 is the model's equal-concentration rule."""
        out = super().divide(plan, addresses, batch, *rest)
        s = float(self.o['part'])
        if s <= 0. or len(addresses) < int(self.o['part_from']):
            return out
        out = list(out)
        new, amounts = out[0], np.array(out[3], float)
        before = amounts.sum(axis=0)
        for a in batch:
            i, j = new.index(a + '0'), new.index(a + '1')
            raw = np.frombuffer(hashlib.sha256(f"part|{self.p.seed}|{a}".encode()).digest()[:32], dtype=np.uint64) / 2.**64
            z = np.clip(np.sqrt(-2. * np.log(np.maximum(raw[:2], 1e-300))) * np.cos(2. * np.pi * raw[2:]), -2., 2.)
            for col in (0, 1):
                shift = s * z[col] * min(amounts[i, col], amounts[j, col])
                amounts[i, col] += shift
                amounts[j, col] -= shift
            self.x_part += 1
        assert np.all(amounts[:, :2] >= 0.) and np.allclose(amounts.sum(axis=0), before, rtol=1e-12, atol=1e-12)
        out[3] = amounts
        return tuple(out)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        """With `clock` = s > 1: Codex's state-dependent reaction clock (mbm.maturation_clock): the NANOG and GATA6
        rows run s times slower near balanced expression and at the native rate once one marker dominates.  The
        wrapper is the same as in Codex's runner; ligand rows and fixed points are untouched."""
        scale = float(self.o['clock'])
        if scale <= 1.:
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        native = pb.ref.integrate_grn_interval

        def integrate(net, *args, **kwargs):
            raw_rhs, raw_jac = net.rhs, net.jacobian
            cells = np.arange(net.n)
            # clock_spread = sigma > 0: each cell's NANOG and GATA6 rows also run at its own speed exp(sigma z - sigma^2 / 2),
            # z a standard normal deviate fixed by the history seed and the cell's lineage address (sisters differ);
            # mean speed 1, fixed points untouched.  0: all cells alike.
            sigma, own = float(self.o['clock_spread']), 1.
            if sigma > 0.:
                assert len(self.grn_addresses) == net.n
                z = np.array([lens.seed_deviate(f"clockspeed|{self.p.seed}", (a, "")) for a in self.grn_addresses])
                # clock_slow: cells are only ever slowed, exp(-sigma |z|), so none decides earlier than with the plain clock
                own = np.exp(-sigma * np.abs(z)) if self.o['clock_slow'] else np.exp(sigma * z - .5 * sigma**2)

            def rhs(x):
                value = raw_rhs(x)
                speed, _, _ = mbm.maturation_clock(x, net.volumes, scale)
                value[:2 * net.n] *= np.tile(speed * own, 2)
                return value

            def jacobian(x):
                value = raw_jac(x)
                speed, d_n, d_g = mbm.maturation_clock(x, net.volumes, scale)
                speed, d_n, d_g = speed * own, d_n * own, d_g * own
                value[:2 * net.n] *= np.tile(speed, 2)[:, None]
                rate_n, rate_g = raw_rhs(x)[:2 * net.n].reshape(2, net.n)
                value[cells, cells] += rate_n * d_n
                value[cells, cells + net.n] += rate_n * d_g
                value[cells + net.n, cells] += rate_g * d_n
                value[cells + net.n, cells + net.n] += rate_g * d_g
                return value

            self.x_clock += 1
            # clock_z: half-width of the slow zone in the normalised NANOG - GATA6 difference (Codex's value 0.75);
            # set in this process only, Codex's file is not edited
            width = mbm.MATURATION_IMBALANCE if self.o['clock_z'] is None else float(self.o['clock_z'])
            with patch.object(net, 'rhs', rhs), patch.object(net, 'jacobian', jacobian), patch.object(mbm, 'MATURATION_IMBALANCE', width):
                return native(net, *args, **kwargs)

        with patch.object(pb.ref, 'integrate_grn_interval', integrate):
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)

    def icm(self, n):
        state = np.array([self.layer[a] for a in self.addr], float)
        return tl.classes(state[:n, 1], state[:n, 2]) == -1

    def potential(self, tensions, n):
        o = self.o
        if all(o[key] == 1. for key in ('coh', 'hetero', 'cav_icm', 'cav_te', 'cav_n', 'cav_g', 'het_ng')):
            return tensions
        t = np.array(tensions, float)
        icm = self.icm(n)
        a, b = np.flatnonzero(icm), np.flatnonzero(~icm)
        t[np.ix_(a, a)] *= o['coh']
        t[np.ix_(a, b)] *= o['hetero']; t[np.ix_(b, a)] *= o['hetero']
        t[a, n:] *= o['cav_icm']; t[n:, a] *= o['cav_icm']
        t[b, n:] *= o['cav_te']; t[n:, b] *= o['cav_te']
        if (o['cav_n'] != 1. or o['cav_g'] != 1. or o['het_ng'] != 1.) and self.snapshots:
            # fate-dependent terms: the last recorded NANOG/GATA6 label (a new daughter reads its mother's)
            snap = self.snapshots[-1]
            known = dict(zip(snap['addresses'], snap['labels']))
            lab = np.array([known.get(c, known.get(c[:-1], 0)) for c in self.addr[:n]], int)
            hi, lo = np.flatnonzero(icm & (lab == 1)), np.flatnonzero(icm & (lab == -1))
            t[hi, n:] *= o['cav_n']; t[n:, hi] *= o['cav_n']
            t[lo, n:] *= o['cav_g']; t[n:, lo] *= o['cav_g']
            t[np.ix_(hi, lo)] *= o['het_ng']; t[np.ix_(lo, hi)] *= o['het_ng']
        np.fill_diagonal(t, 0.)
        return t

    def step(self, sites, geom, shares, normals, offsets, tensions, wall, n, step_dt, enclosed):
        """The model's guarded descent step; with free_body, a step that exposes the cavity is retried with the
        cavity sites left where they were."""
        e0 = ref.interfacial_energy(geom, tensions, wall)
        grad = ref.adjoint_site_gradient(sites, geom, normals, tensions, wall)
        if float(np.sum(grad * grad)) == 0.:
            return sites, geom, 0, False
        rejected = 0
        if self.o['free_body'] == 'hold':
            grad = np.array(grad, float)
            grad[n:] = 0.
        for k in range(16):
            candidate = sites - step_dt * (.5**k) * grad
            new = ref.constrain_compartments(candidate, shares, np.zeros(3), normals, offsets, geom['weights'], tol=1e-9)
            if new is None:
                continue
            if enclosed and np.any(new['walls'][n:] > 0.):
                rejected += 1
                if self.o['free_body'] is not True:
                    continue
                candidate = candidate.copy()
                candidate[n:] = sites[n:]
                new = ref.constrain_compartments(candidate, shares, np.zeros(3), normals, offsets, geom['weights'], tol=1e-9)
                if new is None or np.any(new['walls'][n:] > 0.):
                    continue
                self.x_free += 1
            if ref.interfacial_energy(new, tensions, wall) <= e0 + 1e-12:
                return candidate, new, rejected, True
        return sites, geom, rejected, False

    def probe(self, sites, geom, shares, normals, offsets, tensions, wall, n, step_dt, enclosed):
        icm = self.icm(n)
        log = []
        for i in range(int(self.o['probe_steps']) + 1):
            w = np.asarray(geom['walls'], float)
            body = int(np.argmax(geom['volumes'][n:])) + n if len(w) > n else None
            log.append(dict(i=i, energy=float(ref.interfacial_energy(geom, tensions, wall)), icm=int(icm.sum()),
                            icm_exposed=int(np.sum(w[:n][icm] > INNER)), exposed=int(np.sum(w[:n] > INNER)),
                            icm_out_area=float(w[:n][icm].sum()), out_area=float(w[:n].sum()), cavity_out=float(w[n:].sum()),
                            cavity_depth=None if body is None else float(np.linalg.norm(geom['vol_ctrs'][body]) / geom['r_env']),
                            icm_depth=float(np.linalg.norm(np.average(geom['vol_ctrs'][:n][icm], axis=0, weights=geom['volumes'][:n][icm])) / geom['r_env']) if icm.any() else None))
            if i == int(self.o['probe_steps']):
                break
            sites, geom, rejected, moved = self.step(sites, geom, shares, normals, offsets, tensions, wall, n, step_dt * self.o['relax_scale'], enclosed)
            log[-1].update(rejected=rejected, moved=bool(moved))
            if not moved:
                break
        self.probe_log = log
        raise StopIteration('probe finished')

    def relax(self, model_relax, sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed=True):
        o = self.o
        if o['probe_at'] is not None and self.t_now >= o['probe_at'] - 1e-9:
            tensions = self.potential(tensions, n_cells)
            wall = np.array(wall, float)
            wall[n_cells:] *= o['seal']
            self.probe(sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed)
        plain = o['relax_n'] == 1 and o['relax_scale'] == 1. and not o['free_body']
        tensions = self.potential(tensions, n_cells)
        if o['seal'] != 1.:
            wall = np.array(wall, float)
            wall[n_cells:] *= o['seal']
        if plain:
            return model_relax(sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed)
        total = 0
        for _ in range(int(o['relax_n'])):
            sites, geom, rejected, moved = self.step(sites, geom, shares, normals, offsets, tensions, wall, n_cells,
                                                     step_dt * o['relax_scale'], enclosed)
            total += rejected
            self.x_steps += 1
            self.x_accept += int(moved)
            if not moved:
                break
        self.x_reject += total
        return sites, geom, total

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        t0 = self.snapshots[-1]['t'] if self.snapshots else 0.
        now = time.monotonic()
        if self.max_wall and now - self.began > self.max_wall:
            raise TimeoutError(('wall-clock cap of the screen', self.max_wall, t0))
        if self.progress is not None and self.snapshots and now - self.last_note > 20.:
            s = self.snapshots[-1]
            self.progress.write_text(json.dumps(dict(t=s['t'], n=s['n'], inner=int(sum(s['inner'])), wall=round(now - self.began))))
            self.last_note = now
        self.k = self.o['k'] if t0 >= self.o['k_from'] - 1e-9 else K0
        self.t_now = t0
        model_relax = pb.relax_enclosed
        pb.relax_enclosed = lambda *a, **kw: self.relax(model_relax, *a, **kw)
        try:
            out = super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        finally:
            pb.relax_enclosed = model_relax
        share, depth, n = 0., None, len(sites)
        if self.nb:
            w, a = float(self.full_fit['walls'][n:].sum()), float(self.full_fit['areas'][n:].sum())
            share = w / (w + a) if w + a > 0. else 0.
            lead = n + int(np.argmax(self.full_fit['volumes'][n:]))
            depth = float(np.linalg.norm(self.full_fit['vol_ctrs'][lead]) / self.full_fit['r_env'])
        um = self.p.length_um_per_unit(dry_volume) / pb.R0
        geo = dict(ctr=np.round(np.asarray(self.full_fit['vol_ctrs'], float)[:n] * um, 2).tolist() if self.nb else None)
        if self.nb:
            geo.update(cav=np.round(np.asarray(self.full_fit['vol_ctrs'], float)[lead] * um, 2).tolist(),
                       cav_face=np.round(np.asarray(self.full_fit['areas'], float)[n:, :n].sum(0) * um * um, 2).tolist(),
                       r_env=round(float(self.full_fit['r_env']) * um, 2))
        self.x_geo.append(geo)
        self.x_open.append(share)
        self.x_depth.append(depth)
        self.x_out.append([round(float(v) * um * um, 3) for v in np.asarray(out[1]['walls'], float)[:n]])
        return out


# ----------------------------------------------------------------------------- runs
def run_one(job):
    import torch
    torch.set_num_threads(1)
    begin = time.monotonic()
    settings = dict(et.SETTINGS, extra_division_rounds=1)
    dev = cs.device()
    settings['body_enclosed'] = bool(dict(BASE, **job['opt'])['enclosed'])
    settings.update(job['opt'].get('settings') or {})          # signalling-model changes (model parameters)
    model = ExploreCavity(rm.params(job['seed'], dt=job['opt'].get('dt') or DT, end=job['end'], gradient_device=dev, **settings), beta=et.CH['beta'] if job['opt'].get('beta') is None else job['opt']['beta'],
                          inherit=et.CH['inherit'], **{k: v for k, v in job['opt'].items() if k != 'beta'})
    model.fgf = bool(job['opt'].get('fgf', False))               # FGF4 secretion repressed in TE-class cells (the layer study's option)
    folder = OUT / job['batch']
    folder.mkdir(parents=True, exist_ok=True)
    model.max_wall, model.progress = job.get('max_wall'), folder / f"{job['arm']}-{job['seed']}.progress"
    error, result = None, None
    try:
        result = model.run()
    except Exception as e:                                     # the partial history is kept
        error = repr(e) + '\n' + traceback.format_exc()[-1500:]
    snaps = result['snapshots'] if result else model.snapshots
    trace = model.layer_trace[-len(snaps):] if snaps else []
    rows = []
    opened = model.x_open[-len(snaps):] if snaps else []
    for s, lay in zip(snaps, trace):
        cls = tl.classes(lay['u'], lay['v'])
        rows.append(dict(t=s['t'], n=s['n'], water_pl=float(s['water'] * model.water_pl), addresses=list(s['addresses']),
                         inner=''.join('1' if x else '0' for x in s['inner']), labels=[int(x) for x in s['labels']],
                         cls=''.join('TUI'[1 - int(c)] for c in cls), crossing=int(s['crossing']),
                         ng=np.round(np.asarray(s['state'], float)[:, :2] / mbm.UNIFORM_MARKERS, 3).tolist()))
    for row, share, depth, area in zip(rows, opened, model.x_depth[-len(rows):], model.x_out[-len(rows):]):
        row['cavity_open'], row['cavity_depth'] = share, depth
        if len(area) == row['n']:
            row['out_um2'] = area
    for row, geo in zip(rows, model.x_geo[-len(rows):]):
        if geo['ctr'] is not None and len(geo['ctr']) == row['n']:
            row.update(geo)
    out = dict(job=job, device=str(dev), error=error, reached=snaps[-1]['t'] if snaps else None, rows=rows,
               surface_area_max=float(getattr(model, 'surface_area_max', 0.)), rejected_steps=int(getattr(model, 'rejected_steps', 0)),
               x=dict(steps=model.x_steps, accepted=model.x_accept, free=model.x_free, rejected=model.x_reject),
               checks={key: (result or {}).get(key) for key in ('lens_ledger_pl', 'envelope_vol_error', 'max_ligand_error', 'body_surface_area_max')},
               clock_intervals=int(model.x_clock), part_divisions=int(model.x_part), lock_held=int(sum(x['held'] for x in model.lock_log)), icm_outer_last=(model.lock_log[-1]['icm_outer'] if model.lock_log else None),
               probe=getattr(model, 'probe_log', None), status=(result or {}).get('lens_status'), max_crossing=(result or {}).get('max_crossing'),
               wall=time.monotonic() - begin)
    (folder / f"{job['arm']}-{job['seed']}.json").write_text(json.dumps(out))
    return job['arm'], job['seed'], round(out['wall']), (error or '')[:160]


def reading(r, roots=None):
    """Counts at the first 32-, 64- and 128-cell steps and at the last step."""
    rows = r['rows']
    def at(row):
        if row is None:
            return None
        inner = [c == '1' for c in row['inner']]
        icm = [c == 'I' for c in row['cls']]
        root = roots if roots is not None else set()
        area = row.get('out_um2')
        under = lambda cut: None if area is None else sum(v < cut for v in area)
        return dict(t=row['t'], n=row['n'], water=round(row['water_pl'], 1), inner=sum(inner), icm=sum(icm),
                    in1=under(1.), in10=under(10.), icm_in10=None if area is None else sum(v < 10. and c for v, c in zip(area, icm)),
                    out_icm=None if area is None else round(sum(v for v, c in zip(area, icm) if c), 1),
                    out_all=None if area is None else round(sum(area), 1), depth=row.get('cavity_depth'),
                    icm_inner=sum(a and b for a, b in zip(inner, icm)),
                    orig_inner=sum(i for a, i in zip(row['addresses'], inner) if a[:5] in root), orig=sum(a[:5] in root for a in row['addresses']),
                    nanog=sum(x == 1 for x in row['labels']), gata6=sum(x == -1 for x in row['labels']))
    first = lambda n: next((x for x in rows if x['n'] == n), None)
    r32 = next((x for x in rows if abs(x['t'] - T32) < 1e-9), None)
    if roots is None and r32 is not None:
        roots = {a for a, c in zip(r32['addresses'], r32['inner']) if c == '1'}
        return reading(r, roots)
    return dict(c32=at(r32), c64=at(first(64)), c128=at(first(128)), last=at(rows[-1] if rows else None))


def table(batch):
    folder = OUT / batch
    for p in sorted(folder.glob('*.json')):
        r = json.loads(p.read_text())
        m = reading(r)
        cell = lambda d: '-' if d is None else f"{d['inner']:>2} in ({d['orig_inner']}/{d['orig']} orig) icm {d['icm']:>2}/{d['icm_inner']:>2} in  {d['water']:>6} pL  N/G {d['nanog']}/{d['gata6']}"
        flag = ('ERR ' if r['error'] else '') + ('SURF ' if r['surface_area_max'] > 0 else '') + (f"cross{r['max_crossing']} " if r['max_crossing'] else '')
        print(f"{p.stem:<28} reached {r['reached']}  wall {r['wall']/60:5.1f} min  rej {r['rejected_steps']:>5}  x {r['x']}  {flag}")
        for k in ('c32', 'c64', 'c128', 'last'):
            print(f"    {k:<5}{'' if m[k] is None else ' t ' + str(m[k]['t']) + ' n ' + str(m[k]['n'])}: {cell(m[k])}")
        if r['error']:
            print('    ' + r['error'].splitlines()[0][:200])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run'); r.add_argument('--batch', required=True); r.add_argument('--end', type=float, default=17.)
    r.add_argument('--seeds', type=int, nargs='+', default=[1313, 1314]); r.add_argument('--workers', type=int, default=4)
    r.add_argument('--arms', nargs='+', default=None); r.add_argument('--max-wall', type=float, default=1500.)
    t = sub.add_parser('table'); t.add_argument('--batch', required=True)
    args = parser.parse_args()
    if args.cmd == 'table':
        table(args.batch)
    else:
        arms = BATCHES[args.batch]
        jobs = [dict(batch=args.batch, arm=a, seed=s, end=arms[a].get('end', args.end), opt=arms[a], max_wall=args.max_wall) for a in (args.arms or arms) for s in args.seeds
                if not (OUT / args.batch / f'{a}-{s}.json').exists()]
        with ProcessPoolExecutor(args.workers) as pool:
            for f in as_completed([pool.submit(run_one, j) for j in jobs]):
                print('finished', *f.result(), flush=True)
