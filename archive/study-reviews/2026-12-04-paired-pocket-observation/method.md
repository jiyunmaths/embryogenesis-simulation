# Reproducing the calibration

Use the project Python environment with NumPy, SciPy, tifffile and matplotlib. Raw images are never needed from an evaluation embryo. The first frames and their OME companion files are the pre-existing September deployment archives. The twenty additional first-burst frames have been retained losslessly compressed in the study's data-drive bundle. The TIFF UUID, companion UUID, SHA-256 and physical sampling were checked for each input. The first frames also match the independent earlier checksum table.

The detector receives an image sequence and two approximate first-frame positions. It does not receive true sizes, trajectories, ranks or unaltered reference images. Physical geometry enters only the image generator and the separate answer key. The study grid varies lens thickness and footprint radius separately. If the reference radius is r, half-depth h and center spacing along the separation direction s, the volume of a symmetric pair of spherical caps making up one pocket is

$$
V = \frac{\pi h}{3}(3r^2+h^2).
$$

For lateral neighbors, s is twice r plus the declared clear gap. For axial neighbors it is twice h plus that gap. The radii and depths in the grid refer to the instant of equal volume. The sum of the two true pocket volumes is constant. Both profiles scale by the cube root of their assigned volume fraction and both centers undergo a small translation. Imaging applies optical blur to the physical signal, samples it at the acquisition spacing and embeds it in the six native time-ordered stacks. On the diagnostic rerun, an independent classifier reconstructs complete tracks, rank and event timing and checks all 6,336 decisions per cadence against the primary table.

The study uses six defined spatial sites per embryo. Sites can overlap. The 48 positive injections per condition comprise 12 repeated tests in each of four embryos. At least 11/12 correct true crosses and 11/12 correct no-cross sequences are required **separately in every embryo**, with zero false exchanges among the 12 no-cross cases. A pass also requires surviving the registered lower contrast and broader blur. Heatmap cells are raw pooled counts. Use the per-embryo eligibility table to decide whether a condition qualifies.

## Commands

Start with a fresh temporary directory. From the repository root, with the local data-drive archives mounted, use the following sequence. When restoring the archived raw frames, decompress each new TIFF under `$S/raw/<embryo>/` and reuse the original SHA-256 values. The archived registration is fixed. Do not overwrite it to run a reproduction.

```bash
P=archive/study-reviews/2026-12-04-paired-pocket-observation
S=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python "$P/stage.py" "$S/raw"        # or use the verified compressed TIFFs
for mode in minute half_hour; do
  python "$P/prepare.py" "$S" "$mode"
  python "$P/native.py" "$S" "$mode"
  python "$P/assay.py" "$S" "$mode" primary 3
  python "$P/summarize.py" "$S" "$mode"
  python "$P/assay.py" "$S" "$mode" stress 3
  python "$P/diagnostics.py" "$S" "$mode" 3
done
python "$P/late_native.py" "$S"
python "$P/audit.py" "$S"
python "$P/ceiling.py" "$S"
python "$P/finalize.py" "$S"
python "$P/report.py" "$S"
```

Run the reporting commands in an isolated copy of the study directory. For a byte-for-byte release-receipt check, the input-manifest hashes include local paths. If using a different scratch directory, move the copied release receipt aside before finalizing, compare the TIFF digests and derived grid hashes to the originals, and retain the original receipt for transfer decisions. The acquisition depth and the optical-axis thickness of a lens are different measurements. The study controls the latter and samples six central sites at known slice indices. It does not measure depth relative to the embryo surface.

## Interpreting an observation limit

The signal insertion darkens each local image in proportion to its positive camera-corrected signal. Tissue texture, motion and acquisition history come from the recording. An independently measured point-spread function, tissue labels and a calibrated photon-noise model are unavailable. An insertion into a low-signal background can be practically invisible. We retain those sites in the registered results. The separate uniform-background experiment provides a favorable comparison; its thresholds do not describe natural embryos. Optical-axis and lateral separation refer to the direction between pocket centers. The lenses themselves are oriented face-on to the optical sections. Apparent shapes of arbitrarily rotated or fused pockets need different validation.

The reported bracket is the time between the last clearly larger reading for the old leader and the first clearly larger reading for the new leader, confirmed in the following image. That confirmation adds one sample interval to when a call becomes available. If a qualified one-minute observation ever met the rule at minutes 2, 3 and 4, a first overtake could be reported in the interval (2,3] at minute 4. A near tie or a missed identity can make the bracket wider or unscorable. The equality time is never interpolated.
