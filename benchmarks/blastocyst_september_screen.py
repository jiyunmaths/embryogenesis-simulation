"""Automated empirical QC screen across all four September S-BIAD1193 embryos."""
import argparse
import csv
from datetime import datetime
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
import tifffile

from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_september_screen_protocol.md'
ALLOWED_EMBRYOS = ('200907_e4', '200909_e1', '200909_e2', '200909_e3')
EXPECTED_BURSTS = {'200907_e4': 16, '200909_e1': 16, '200909_e2': 16, '200909_e3': 14}
BLOCK = 4
Y_SLICE = slice(30, 226)
X_SLICE = slice(25, 215)
MIN_LUMEN_UM3 = 250.0
THRESHOLDS = (1.5, 1.8, 2.1)


def guard_holdout(path: Path):
    text = str(path)
    if '201123' in text:
        raise PermissionError(f'Holdout November embryo path forbidden: {text}')


def preprocess_plane(raw: np.ndarray) -> np.ndarray:
    binned = raw.reshape(256, BLOCK, 256, BLOCK).mean(axis=(1, 3))
    bg = np.median(np.column_stack((binned[:, :30], binned[:, -30:])), axis=1)
    return ndimage.gaussian_filter((binned - bg[:, None])[Y_SLICE, X_SLICE], 1.2)


def touches_border(mask: np.ndarray) -> bool:
    return any(np.take(mask, i, axis=k).any() for k in range(mask.ndim) for i in (0, -1))


def enclosed_cavities(signal: np.ndarray, threshold: float, voxel_um3: float):
    labels, count = ndimage.label(signal < threshold, structure=np.ones((3, 3, 3), dtype=int))
    if count == 0:
        return [], np.zeros_like(signal, dtype=bool)
    # Vectorized border label exclusion
    border_labels = set()
    for axis in range(3):
        for idx in (0, signal.shape[axis] - 1):
            border_labels.update(np.unique(np.take(labels, idx, axis=axis)).tolist())
    border_labels.discard(0)
    counts = np.bincount(labels.ravel())
    valid = []
    for lbl in range(1, count + 1):
        if lbl in border_labels:
            continue
        vol = float(counts[lbl]) * voxel_um3
        if vol >= MIN_LUMEN_UM3:
            valid.append((vol, lbl))
    valid.sort(reverse=True)
    largest_mask = (labels == valid[0][1]) if valid else np.zeros_like(signal, dtype=bool)
    return [v for v, _ in valid], largest_mask


def cortex_geometry_um(signal: np.ndarray, dx_b: float, dy_b: float, dz: float):
    bright = signal > 2.0
    if not bright.any():
        return None, None
    filled = ndimage.binary_fill_holes(bright)
    zz, yy, xx = np.nonzero(filled)
    pts_um = np.column_stack((xx * dx_b, yy * dy_b, zz * dz))
    center_um = pts_um.mean(axis=0)
    vol_um3 = float(len(zz)) * dx_b * dy_b * dz
    r_eq_um = float(np.cbrt(3.0 * vol_um3 / (4.0 * np.pi)))
    return center_um, r_eq_um


def render_montage(tiles, out_path: Path):
    cols = 4
    rows = (len(tiles) + cols - 1) // cols
    canvas = Image.new('RGB', (cols * 285, rows * 318))
    draw = ImageDraw.Draw(canvas)
    for idx, (hour, plane, mask2d, dx) in enumerate(tiles):
        lum = np.clip((plane + 0.4) / (np.percentile(plane, 99.4) + 0.4), 0.0, 1.0) ** 0.7
        rgb = np.repeat((lum * 255).astype(np.uint8)[:, :, None], 3, axis=2)
        if mask2d.any():
            edge = mask2d ^ ndimage.binary_erosion(mask2d)
            rgb[edge] = [0, 229, 186]
        img = Image.fromarray(rgb).resize((285, 294))
        pdraw = ImageDraw.Draw(img)
        scale_px = 10.0 / (dx * BLOCK * (plane.shape[1] / 285.0))
        pdraw.line([(12, 280), (12 + scale_px, 280)], fill='white', width=3)
        x0, y0 = (idx % cols) * 285, (idx // cols) * 318
        canvas.paste(img, (x0, y0 + 22))
        draw.text((x0 + 4, y0 + 4), f'{hour:g} h', fill='white')
    canvas.save(out_path)


def render_orthogonal_panel(peaks, out_path: Path):
    if not peaks:
        return
    panel = Image.new('RGB', (930, 320 * len(peaks)))
    draw = ImageDraw.Draw(panel)
    for row_i, (emb, hour, vol_um3, signal, mask, dx, dy, dz) in enumerate(peaks):
        zz, yy, xx = np.argwhere(mask).mean(axis=0).astype(int)
        y_off = row_i * 320
        for col_i, (tag, sl_img, sl_msk, hu, vu) in enumerate([
            ('XY', signal[zz], mask[zz], dx * BLOCK, dy * BLOCK),
            ('XZ', signal[:, yy], mask[:, yy], dx * BLOCK, dz),
            ('YZ', signal[:, :, xx], mask[:, :, xx], dy * BLOCK, dz),
        ]):
            lum = np.clip((sl_img + 0.4) / (np.percentile(sl_img, 99.4) + 0.4), 0.0, 1.0) ** 0.7
            rgb = np.repeat((lum * 255).astype(np.uint8)[:, :, None], 3, axis=2)
            rgb[sl_msk ^ ndimage.binary_erosion(sl_msk)] = [0, 229, 186]
            sz = (max(1, round(sl_img.shape[1] * hu * 2.1)), max(1, round(sl_img.shape[0] * vu * 2.1)))
            panel.paste(Image.fromarray(rgb).resize(sz), (col_i * 310 + 6, y_off + 26))
            draw.text((col_i * 310 + 6, y_off + 6), f'{emb} {hour:g}h {tag} ({vol_um3/1e3:.1f}e3 um3)', fill='white')
    panel.save(out_path)


def locate_embryo_dir(emb: str, first_tests_root: Path, screen_root: Path) -> Path:
    guard_holdout(first_tests_root)
    guard_holdout(screen_root)
    if emb == '200907_e4':
        return first_tests_root / 'movie'
    return screen_root / 'raw' / emb


def run(first_tests_root: Path, out_root: Path):
    out_root.mkdir(parents=True, exist_ok=True)
    guard_holdout(out_root)
    frozen_proto = out_root / 'protocol.md'
    if not frozen_proto.exists():
        frozen_proto.write_bytes(PROTOCOL.read_bytes())
    elif frozen_proto.read_bytes() != PROTOCOL.read_bytes():
        raise ValueError('Protocol differs from frozen copy')
    if (out_root / 'summary.json').exists():
        raise FileExistsError(out_root / 'summary.json')

    all_rows = []
    embryo_summaries = {}
    checks = {}
    peaks = []

    for emb in ALLOWED_EMBRYOS:
        folder = locate_embryo_dir(emb, first_tests_root, out_root)
        tifs = sorted(folder.glob('*__t0001_Channel_1.tif'))
        checks[f'{emb}_burst_count'] = len(tifs) == EXPECTED_BURSTS[emb]
        if len(tifs) != EXPECTED_BURSTS[emb]:
            raise ValueError(f'{emb}: expected {EXPECTED_BURSTS[emb]} stacks, found {len(tifs)}')

        start_dt = datetime.strptime(tifs[0].name[:15], '%Y%m%d_%H%M%S')
        tiles = []
        emb_rows = []
        best_peak = None

        for idx, tif_path in enumerate(tifs):
            guard_holdout(tif_path)
            burst = tif_path.name.split('__')[0]
            ome_path = folder / f'{burst}__companion.ome'
            guard_holdout(ome_path)
            hour = (datetime.strptime(burst[:15], '%Y%m%d_%H%M%S') - start_dt).total_seconds() / 3600.0
            checks[f'{emb}_{idx}_cadence'] = abs(hour - 0.5 * idx) < 1e-6

            meta = ET.parse(ome_path).find('.//{*}Pixels')
            dims = tuple(int(meta.attrib['Size' + ax]) for ax in 'XYZC')
            units_ok = all(meta.attrib['PhysicalSize' + ax + 'Unit'] == 'µm' for ax in 'XYZ')
            checks[f'{emb}_{idx}_geometry'] = (dims == (1024, 1024, 41, 1)) and units_ok
            dx, dy, dz = (float(meta.attrib['PhysicalSize' + ax]) for ax in 'XYZ')

            with tifffile.TiffFile(tif_path) as tf:
                pages_ok = len(tf.pages) == dims[2] and all(
                    pg.shape == dims[:2] and pg.dtype == np.uint16 for pg in tf.pages
                )
                checks[f'{emb}_{idx}_pages'] = pages_ok
                signal = np.stack([preprocess_plane(pg.asarray()) for pg in tf.pages]).astype(np.float32)

            with tif_path.open('rb') as stream:
                sha = hashlib.file_digest(stream, 'sha256').hexdigest()

            face_areas = []
            for z_plane in (0, dims[2] - 1):
                lbl, cnt = ndimage.label(signal[z_plane] > 2.0)
                max_vox = int(np.bincount(lbl.ravel())[1:].max()) if cnt else 0
                face_areas.append(float(max_vox) * (BLOCK ** 2) * dx * dy)

            dx_b, dy_b = dx * BLOCK, dy * BLOCK
            vox_um3 = dx_b * dy_b * dz
            c_um, r_um = cortex_geometry_um(signal, dx_b, dy_b, dz)

            row = dict(
                embryo=emb,
                burst=burst,
                time_h=hour,
                sha256=sha,
                dx_um=dx,
                dy_um=dy,
                dz_um=dz,
                within_burst_frames=int(meta.attrib['SizeT']),
                first_z_bright_um2=face_areas[0],
                last_z_bright_um2=face_areas[1],
                axially_untruncated=(face_areas[0] == 0.0 and face_areas[1] == 0.0),
                cortex_equiv_radius_um=r_um,
            )

            mask_1p8 = np.zeros_like(signal, dtype=bool)
            for tau in THRESHOLDS:
                key = f't{str(tau).replace(".", "p")}'
                vols, top_mask = enclosed_cavities(signal, tau, vox_um3)
                tot_v = float(sum(vols))
                row[f'{key}_n_enclosed'] = len(vols)
                row[f'{key}_largest_um3'] = vols[0] if vols else 0.0
                row[f'{key}_second_um3'] = vols[1] if len(vols) > 1 else 0.0
                row[f'{key}_largest_share'] = (vols[0] / tot_v) if tot_v > 0.0 else None
                if tau == 1.8:
                    mask_1p8 = top_mask
                    ecc = None
                    if vols and vols[0] >= 1000.0 and c_um is not None and r_um > 0.0:
                        zz, yy, xx = np.nonzero(top_mask)
                        cav_um = np.array([xx.mean() * dx_b, yy.mean() * dy_b, zz.mean() * dz])
                        ecc = float(np.linalg.norm(cav_um - c_um) / r_eq_guard(r_um))
                    row['t1p8_eccentricity'] = ecc
                    if vols and (best_peak is None or vols[0] > best_peak[2]):
                        best_peak = (emb, hour, vols[0], signal.copy(), top_mask.copy(), dx, dy, dz)

            emb_rows.append(row)
            all_rows.append(row)
            tiles.append((hour, signal[20], mask_1p8[20], dx))
            print(
                f"{emb} t={hour:4.1f}h z0={face_areas[0]:6.1f} z40={face_areas[1]:6.1f} "
                f"n1.8={row['t1p8_n_enclosed']} max1.8={row['t1p8_largest_um3']:8.1f} "
                f"ecc={row['t1p8_eccentricity']}",
                flush=True,
            )

        render_montage(tiles, out_root / f'{emb}_central_z20.png')
        if best_peak is not None and best_peak[2] >= 2000.0:
            peaks.append(best_peak)

        # Detect collapse episodes (>30% drop from >=5000 um3 at tau=1.8)
        v_series = [r['t1p8_largest_um3'] for r in emb_rows]
        collapses = []
        for k in range(1, len(v_series)):
            if v_series[k - 1] >= 5000.0 and v_series[k] < 0.70 * v_series[k - 1]:
                collapses.append(dict(
                    from_h=emb_rows[k - 1]['time_h'],
                    to_h=emb_rows[k]['time_h'],
                    before_um3=v_series[k - 1],
                    after_um3=v_series[k],
                ))

        untrunc_bursts = [r['time_h'] for r in emb_rows if r['axially_untruncated']]
        z0_free_bursts = [r['time_h'] for r in emb_rows if r['first_z_bright_um2'] == 0.0]
        z40_free_bursts = [r['time_h'] for r in emb_rows if r['last_z_bright_um2'] == 0.0]
        multi_bursts = [r['time_h'] for r in emb_rows if r['t1p8_n_enclosed'] >= 2]
        enclosed_5k = [r for r in emb_rows if r['t1p8_largest_um3'] >= 5000.0]
        all3_consistent = [
            r['time_h'] for r in emb_rows
            if r['t1p5_largest_um3'] >= 2000.0
            and r['t1p8_largest_um3'] >= 2000.0
            and r['t2p1_largest_um3'] >= 2000.0
        ]
        embryo_summaries[emb] = dict(
            n_bursts=len(emb_rows),
            untruncated_hours=untrunc_bursts,
            z0_clear_hours=z0_free_bursts,
            z40_clear_hours=z40_free_bursts,
            max_enclosed_1p8_um3=float(max(v_series)),
            peak_hour_1p8=float(emb_rows[int(np.argmax(v_series))]['time_h']) if max(v_series) > 0 else None,
            peak_eccentricity_1p8=emb_rows[int(np.argmax(v_series))]['t1p8_eccentricity'] if max(v_series) > 0 else None,
            multi_pocket_hours_1p8=multi_bursts,
            n_bursts_enclosed_ge_5000_um3=len(enclosed_5k),
            threshold_robust_hours_ge_2000_um3=all3_consistent,
            collapse_or_boundary_loss_events=collapses,
        )

    render_orthogonal_panel(peaks, out_root / 'peak_cavities_orthogonal.png')
    with (out_root / 'september_measurements.csv').open('w', newline='') as f_csv:
        writer = csv.DictWriter(f_csv, fieldnames=list(all_rows[0].keys()))
        writer.writeheader()
        writer.writerows(all_rows)

    summary = dict(
        accession='S-BIAD1193',
        screened_embryos=list(ALLOWED_EMBRYOS),
        holdout_november_opened=False,
        embryos=embryo_summaries,
        checks=checks,
        passed=all(checks.values()),
        n_passed=int(sum(checks.values())),
        n_checks=len(checks),
        hashes={
            str(PROTOCOL.resolve()): hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
            str(Path(__file__).resolve()): hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        },
    )
    write_json(out_root / 'summary.json', summary)
    return summary


def r_eq_guard(r_um: float) -> float:
    return max(float(r_um), 1e-9)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first_tests_root', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    res = run(args.first_tests_root, args.output)
    print(f"Passed {res['n_passed']} of {res['n_checks']} checks")
    if not res['passed']:
        raise SystemExit(1)
