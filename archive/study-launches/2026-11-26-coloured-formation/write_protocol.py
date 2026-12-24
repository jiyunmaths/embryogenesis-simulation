"""Writes docs/coloured_formation_protocol.json (registration). Refuses to overwrite."""
import json
from pathlib import Path

from benchmarks.stage_response import coloured_formation as C
from benchmarks.stage_response import commitment_speed as M
from embryo.reporting import write_json

OUT = 'output/benchmarks/coloured-formation-v1'
root = '/mnt/data4/Documents/Python/embryogenesis-simulation/'
klin = C.kappa_lin_table()
P = dict(
    version='coloured-formation-v1',
    registered_by="Claude session, 26 November 2026, after the user's 'Yes, register it'. Running needs a separate go-ahead. Pins: archive/study-launches/2026-11-26-coloured-formation/registration_pins.json.",
    design_record='docs/coloured_formation_protocol_DRAFT.md. Build record: docs/coloured_formation_build_notes.md. Design analysis: archive/study-launches/2026-11-26-coloured-formation/design/start_spectrum.json. Where they differ, this file and the runner decide.',
    question='Does formation under slow (coloured, OU) noise at Omega behave like white noise at Omega/kappa, what is kappa, does linear filtering along the slowest one-cell mode predict it, and is one kappa enough per kinetics?',
    status='Simulation only. Coloured noise is a variance-matched stand-in for an mRNA step, not a mechanistic model. No noisy pilot was run on any seed; forecasts use published white results (noise-gain-settled-v1) and lasting-fates-v1 switching ratios.',
    design=dict(
        base='noise-gain-settled-v1 setup imported unchanged: 16-cell shared pool, published start state, kinetics switch at t = 0, gain vectors (6 x 8 replicates = 48 histories), noise stream [seed, 7, history, cell], paired steps 0.00125 / 0.0025, noise on t = 0 to 60, tail to t = 600, rest checks and BDF continuation to t = 3000; integrator high_both_progenitor.Batch unchanged.',
        grid='Kinetics none, Kin2 x0.5, vsn1 x2; gain CV 0 and 0.10. White Omega 12.5, 25, 50, 100, 200, 400 (36 batches). Coloured Omega 25, 50, 100, 200, 400 at tau_c = 2.248 (30 batches). Tau arm: none, Omega 200, CV 0.10, coloured at tau_c 1.0 and 5.0 (2 batches). 68 in all.',
        coloured='During t < 60: fine input c*sqrt(dt)*eta_k, coarse c*sqrt(2dt)*(eta_2j + eta_2j+1)/2; eta_{k+1} = a*eta_k + sqrt(1-a^2)*z_k, a = exp(-dt/tau), c = sqrt((1+tau)/(2 tau)); z the registered stream, eta_0 from stream [seed, 9, history, cell]; eta dropped at t = 60.',
        kappa_lin='kappa_lin = (1+tau)/(1+|lambda| tau), lambda the largest real part of the one-cell Jacobian at each kinetics homogeneous point (fixed pool): ' + ', '.join(f'{k} {v:.4f}' for k, v in klin.items()) + '; none at tau 1.0 and 5.0: ' + ', '.join(f'{C.kappa_lin(C.slowest_rate("none"), t):.3f}' for t in C.TAU_ARM) + '.',
        seed='20261217 (no trajectory exists at registration). Feasibility seed 20261216 (gate values only). Replay on 20261210.'),
    quantities=dict(
        S='Gain share: two-way (cells x replicates) ICC of N and G indicators pooled over 6 vectors (noise_gain_map.gain_share), end classes at t = 600, fine level.',
        both="Share of histories with at least two N and two G cells at t = 600.",
        n_share='N share at t = 600.',
        kappa_hat='At a coloured point (kinetics, Omega_c): the white Omega_w where the white ladder reaches the coloured value, linear in log Omega between neighbours; kappa_hat = Omega_c / Omega_w. Undefined if the ladder is not monotone (ties allowed) or has fewer than two distinct values; censored (a bound, counts as undefined) outside the ladder range or at an extreme held at more than one point; lowest Omega_w at an interior tie.',
        kappa_S='Geometric mean of kappa_hat from S (CV 0.10) over coloured Omega 100, 200, 400; needs 2 defined values.',
        kappa_both="Geometric mean of kappa_hat from 'both' (CV 0, published kinetics) over coloured Omega 100, 200, 400; needs 1."),
    items=dict(
        F1='S_C < S_W at the same Omega (CV 0.10) at Omega 100, 200 and 400, in >= 2 of 3 kinetics',
        F2='kappa_S in [1.5, 8] in >= 2 of 3 kinetics',
        F3='kappa_S within a factor 1.5 of kappa_lin in >= 2 of 3 kinetics',
        F4='kappa_S(Kin2 x0.5) < kappa_S of both other kinetics (any undefined fails)',
        F5="none, CV 0: coloured 'both' at Omega 100 >= 0.75",
        F6="none, CV 0: coloured 'both' at Omega 400 >= 0.25",
        F7='none: kappa_both and kappa_S both defined and within a factor 2',
        F8="coloured, CV 0.10, Omega 25 and 50: 'both' >= 0.75 in all three kinetics",
        F9='coloured, CV 0.10: S rises strictly with Omega over 25 to 400 in all three kinetics',
        F10='tau arm (none, Omega 200, CV 0.10): kappa_hat from S rises strictly with tau_c (1.0 < 2.248 < 5.0); all defined',
        level='Items on the fine level; coarse-level items reported.'),
    interpretation_fixed_before_outcomes=dict(
        F1_and_F2_hold='Slow noise forms fates as if noise were stronger; the white Omega axis understates noise for formation, and the calibrated window (Omega about 18-86) reads as white Omega about 18/kappa to 86/kappa.',
        F1_or_F2_fails='Variance is what matters for formation; white-noise results stand at their Omega, even though switching (lasting-fates L7) does not follow this rule.',
        F3_with_F4_or_F10='Linear filtering along the slowest mode predicts the effective Omega; later studies can convert white results with kappa_lin.',
        F3_without_F4_and_F10='Agreement in level only; mechanism not confirmed.',
        F3_fails_F2_holds='Slow noise matters but not as linear filtering predicts (nonlinear escape); later noise studies need coloured noise built in.',
        F7_fails='No single effective Omega describes formation in published kinetics; a white result cannot be converted by one factor.',
        F5_F6="Whether noise alone forms both groups in published kinetics over a wider Omega range than white noise.",
        F8='Whether formation stays robust inside the calibrated range under slow noise; a failure most likely means Kin2 x0.5 cells staying coexpressing.',
        F9='Whether the gain-noise structure of the white map carries over.',
        not_qualified='Nothing counts; outcomes reported as unqualified.'),
    reported_only='Every kappa_hat with bracket, status and bounds; kappa_hat from N share; T90; class fractions incl. coexpressing at t = 600; coarse-level values and items; S_C against S_W at matched CV*sqrt(Omega/kappa_lin); white arm against noise-gain-settled-v1 B at Omega 25, 100, 400; coloured hit fractions; last class change.',
    checks=dict(
        inputs='input_sha256 equal, else the run refuses',
        complete='68 batches with 48 histories, 4 references, 1 replay, 3 eta checks (tau 1.0, 2.248, 5.0)',
        no_failed_job='no batch, reference, eta check or replay raised',
        start='residual <= 1e-10; both modes decay; class coexpressing',
        budget='<= 1e-10',
        projection='hit fraction <= 0.05 (inherited) on white batches, both levels; normalised projection rate <= 0.005 on every batch; both on the 300-unit basis as in noise-gain-settled-v1; coloured hit fraction reported',
        constant_tail='classes constant over the last 100 units, every batch and level',
        fine_coarse='class fractions at the noise end and at t = 600 within 0.03; mean G and N at t = 600 within 0.03 of published bounds',
        null_share='|S| <= 0.08 at CV 0, every batch and level',
        rest='rest rate <= 1e-6 and largest Jacobian real part <= -0.001 at t = 600; classes at t = 3000 (BDF) equal classes at t = 600; every continuation completes',
        eta='for each tau: the eta streams run alone for 600 units: mean square within 0.02 of 1, autocorrelation at the lag nearest tau within 0.02 of its exact value (all histories, cells, variables, every 8th fine step); eta_prefix: each coloured batch window statistics equal the standalone first 60 units exactly',
        replicate_gains='gains equal within a vector, different between vectors',
        normals_shared='one set of standardised normals underlies every CV',
        replay_identity='seed 20261210, none, Omega 100, CV 0.10, histories 0, 9, 47: classes, levels, times and gains equal noise-gain-settled-v1 Part B saved case bitwise to t = 600',
        reference='noise_gain_settled.reference unchanged (four noise-off runs at t = 600): Euler against BDF endpoint <= 2e-3 and end classes equal; class agreement >= 0.99; order ratio 1.7 to 2.3; BDF against Radau <= 1e-6',
        two_implementations='gain share by two implementations to 1e-12, every batch and level; kappa_hat from S by two implementations to 1e-9',
        seed='output directory created fresh (refuses if it exists)'),
    forecast_probabilities=dict(C.FORECASTS, checks=.80),
    forecast_scoring_notes='Brier over F1-F10 in the runner and the independent scorer (archive/study-launches/2026-11-26-coloured-formation/design/score_coloured_formation.py); the checks forecast is scored separately.',
    pre_registration_disclosures=[
        'kappa_lin from a linearisation at each homogeneous state; for Kin2 x0.5 and vsn1 x2 that state is unstable and the start moves toward it.',
        'Forecasts use known white formation results (noise-gain-settled-v1) and lasting-fates-v1 switching ratios; no noisy run on any seed was made for this design.',
        'Changed at build: hit limit back to the inherited 0.05 (draft proposed 0.10; feasibility white max 0.0088, coloured 0.036).',
        'Changed at build: eta gate over 600 standalone units plus exact window equality (window alone too noisy at tau 5).',
        'Changed at build: kappa_hat ladder allows ties, censors plateau extremes, lowest Omega at interior ties.',
        'Draft kappa_lin rounding corrected (2.71 to 2.70, 2.93 to 2.92) before any outcome.'],
    limits=C.LIMITS, lines=C.LINES, kappa_lin=klin,
    not_used='Late Saiz data, NG-1/3 arrays, NG-6, embryo movies.',
    input_sha256={str(p): M.sha(p) for p in C.input_paths()},
    resources='CPU only, nice 19, 4 workers, one thread each, no GPU; about 1.5-2 h (feasibility 290-400 s per batch with 4 in parallel); timeout 6 h. Check the load before launch.',
    command=f'OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= PYTHONPATH=. timeout 6h nice -n 19 python -m benchmarks.stage_response.coloured_formation --mode run --output {root}{OUT} --workers 4',
    scoring_command=f'PYTHONPATH=. python archive/study-launches/2026-11-26-coloured-formation/design/score_coloured_formation.py {root}{OUT}',
    stop='One run. No change to seed, ladder, items, lines or limits after any outcome. A failed check is reported, not rescued.')
if C.PROTOCOL.exists():
    raise SystemExit('protocol exists')
write_json(C.PROTOCOL, M.jsonable(P)); print(M.sha(C.PROTOCOL))
