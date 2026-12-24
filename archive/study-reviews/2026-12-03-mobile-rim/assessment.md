# What changes when the junction rim can move?

3 December 2026. **The unrestricted three-cell model failed.** A pressure-loaded wall expanded past the outer seal and demanded more water than the donor contained. Refinement reproduced both failures. A separate test with the previous fixture's dry margin enforced passed the numerical checks and transferred more water than a pinned rim. The evidence supports a conditional effect of rim mobility. It does not qualify a freely moving embryo junction.

![Rim position, donor water and net transfer over synthetic time for unrestricted, supported and pinned rims](rim_comparison.png)

The shade marks the load from seconds 1 to 7. The dotted orange curves follow the unrestricted solution after the first sampled exterior crossing. Those portions are diagnostic outputs and cannot be read as physical flow.

## Outcome at the same pressure and starting water

The primary protocol was locked before scoring. The rigid-stop diagnostic was registered separately after the primary failure. Each chamber began with 6 µm³. Every comparison used the same water, load, axial pressure difference and material coefficients. Gross transfer sums water passing in either direction. Net transfer is signed from left to right at 14 s.

| Fine result under positive head | Pinned rim | Mobile, unrestricted | Mobile, stopped at the previous wet-support limit |
|---|---:|---:|---:|
| Peak wall separation, µm | 0.587 | 1.674 | 0.793 |
| Peak central neck area, µm² | 0.698 | 3.986 | 1.216 |
| Maximum left / right rim excursion, µm | 0 / 0 | 0.600 / 1.249 | 0.220 / 0.220 |
| Lowest chamber volume, µm³ | 4.254 | **−0.714** | **2.286** |
| Net transfer, µm³ | 0.821 | 3.238, invalid after breach | **2.047** |
| Gross transfer, µm³ | 0.830 | 3.720, invalid after breach | **2.126** |
| Time the last local wall gap closed, s | 7.907 | 8.349, invalid after breach | **8.047** |

**What went wrong in the primary experiment.** As pressure separates the walls, advancing the rim exposes more area to that pressure. The elastic support resists this expansion but does not represent a finite outer boundary or feed the local shortage of water back into the opening force. The positive-side rim at the central junction first reached the exterior by the saved time **2.950 s**. It reached 2.029 µm from the center where the wall lies at 1.500 µm. The sampled donor first went negative at **5.875 s**. The reconstructed wet region reached the bath at seconds 4 and 7. At peak load the reconstructed enclosed water was only 11.738 of the nominal 12 µm³. The mathematical inventory still summed to 12 because it allowed a negative pocket. This is how a model can conserve its ledger while representing impossible fluid geometry. Negative volume would imply interpenetrating walls in the donor region. No outflow to the bath was solved after the breach.

**What the diagnostic establishes.** Keeping a rigid solid strip outside each rim at the previous neck limit (±1.0 µm) allowed expansion from the initial ±0.78 µm yet prevented lateral breach. No water was added and chamber volumes were never clipped. With the same positive head the supported mobile rim transferred 2.49 times as much net water as the pinned one (2.56 times as much gross). Before reaching the common stop, the two central rim excursions differed by up to 0.089 µm. Reflecting the load interchanged them. A reversed constant head gave −2.047 µm³ net. Reversing the head halfway through loading gave −0.879 µm³ net. Blocked, subthreshold and equal-head controls had zero net and gross inter-chamber transfer. An open pressure pathway disappeared by the sampled time **7.900 s**. The last residual wet patch closed at **8.047 s**, 1.047 s after unloading. These are different observables. All times are synthetic seconds.

## What the equations actually test

The three supported solids form a T. At each axial station, wall vertices can separate normally and the two rim vertices can move independently across the contact. Elastic differences between neighboring displacement values penalize bending of the height profile through a gradient-squared energy. The lower cells share the central dividing plane. The longitudinal positions, no-slip assumption, chamber shape family and exterior accommodation of cell volume are prescribed. The fine neck has 33 axial stations, each with 63 interior separation values plus two rim coordinates. The normal load was strongest near the triple line and deliberately asymmetric across it. Its nominal amplitude was 24 Pa. The opposing adhesive traction was 6 Pa. Unloading, reflected traction and reversed axial head are imposed controls.

The normal force is the derivative of applied pressure work with respect to both height and rim position. It balances elastic, adhesive and drag forces, subject to nonpenetration at zero separation. The spatially varying pressure used to open the wall is externally prescribed. Given the opening, a two-dimensional finite-element Reynolds equation uses the local cubic gap mobility to compute conductance. Two finite reservoirs respond to inter-chamber exchange and to storage in the opening. The resulting longitudinal pressure difference drives through-flow. Expansion and contraction are allocated to the appropriate chamber by geometry. The pressure solver does not resolve the local flow generated by moving walls, and its pressure is not fed back as the normal traction. The numerical work checks apply to the reduced wall system and the lumped hydraulic exchange. They do not demonstrate a closed energy budget for a fully coupled fluid–solid system.

## Numerical qualification

Three meshes had 8, 16 and 32 axial intervals and twice as many transverse intervals. Wall substeps were 0.004, 0.002 and 0.001 s. Flow samples were spaced at 0.100, 0.050 and 0.025 s. The fourth run kept the fine mesh and halved both clocks. All five mechanical arms and all four mobile head histories were retained. The primary and diagnostic panels each took under 45 s on this host, excluding analysis.

- **Primary:** 18/21 grouped checks passed. The three failures were positive chamber volumes, dry outer seal and absence of wall crossing. The maximum registered observable difference from middle to fine was 0.84%, and from fine to the halved clock was 0.017%. Improving resolution did not repair the underlying physics. [Primary protocol](protocol.md) · [Fine results](fine.json) · [All decisions](verification.json)
- **Rigid-stop diagnostic:** 21/21 passed. Maximum middle-to-fine difference was 0.24%, and the halved-clock difference was 0.010%. Maximum relative cell volume error across closed-surface readouts was 0.00059%, and reconstructed water differed from 12 µm³ by at most 0.00285%. Chamber and total analytic inventories balanced within 3 × 10⁻¹⁶ relative. The fine mechanical energy residual was below 0.103% across arms. [Diagnostic protocol](support/protocol.md) · [Fine results](support/fine.json) · [All decisions](support/verification.json)
- The fixed parabolic channel was within 0.057% of exact **thin-gap** conductance, and a blocked path carried no water. Inlet and outlet fluxes agreed with the hydraulic dissipation calculation within 6.3 × 10⁻⁸ relative across the fine runs. An independent time integrator reproduced the supported positive-head net-volume trajectory to within 5.4 × 10⁻⁹ µm³.
- **Remaining flow-model error:** A separate cross-sectional Stokes calculation imposes no slip around the full perimeter of the central section at second 7. Compared with its 24-layer estimate, thin-gap mobility was **19.5% higher** in the stopped-rim fixture, **17.9% higher** in the pinned fixture and 33.4% higher in the already-invalid unrestricted geometry. Doubling the cross-sectional Stokes layers from 12 to 24 changed the supported estimate by less than 0.5%. This comparison diagnoses one straight extrusion of a loaded cross-section. It is not a correction factor for flow through the entire moving junction.

## Imaging and decision

The [source-by-source imaging screen](imaging_screen.md) found no verified public calibration acquisition meeting all of the early-pair, native sampling and optical calibration requirements. Strnad and colleagues actually measured the instrument PSF, but the reported tracking stack has 1.040 µm steps, and a qualifying raw membrane pair was not established. [Acquisition and bead methods](https://sguenther.eu/wp-content/uploads/2016/05/ilsm.pdf) Ryan and colleagues imaged the right developmental event, but their live data are distributed by request. [Data availability](https://doi.org/10.1016/j.devcel.2019.10.011) No evaluation embryo was opened or requested.

**Next test.** Use the contained geometry to benchmark distributed, no-slip flow first with stationary walls and then with the measured wall motion. Compare pressure, signed transfer, and flow needed to fill the opening. Then use the computed pressure and finite available chamber water to drive an elastic surrounding tissue that can resist or lose its seal. Score the first boundary event explicitly and stop when the physical model runs out, retaining the enclosed and leaking alternatives. This gives the model an opportunity to stop opening without a prescribed rim stop. A movie-specific rate, historical opening replay and 64-cell run remain gated.

## Reproduce

Run from the repository root with the scientific Python environment and a new output directory. Both registrations pin the source code. The primary and supported studies have separate receipts. The archived run including the 40 trajectory files is at `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-mobile-rim-v1/`.

```bash
D=archive/study-reviews/2026-12-03-mobile-rim
P=/home/sji/miniforge3/envs/deeplearning/bin/python
S=$(mktemp -d)
mkdir "$S/support"
cp "$D/protocol.md" "$S/"
cp "$D/support/protocol.md" "$S/support/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
"$P" "$D/run.py" "$S"
"$P" "$D/support/run.py" "$S/support"
"$P" "$D/verify.py" "$S"
"$P" -m pytest -q "$D/test_fixture.py"
```
