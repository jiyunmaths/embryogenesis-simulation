"""Check channel coverage and compare conditional cavity-expansion models on archived images."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import tempfile
import xml.etree.ElementTree as ET
import zipfile
import zlib

import numpy as np
import tifffile
from PIL import Image, ImageDraw

from benchmarks import blastocyst_full_depth_mouse as mouse
from benchmarks import blastocyst_september_screen as september

HERE = Path(__file__).resolve().parent
STUDIES = mouse.DATA.parent
SCREEN = STUDIES / "blastocyst-ssbd284-coverage-v1"
NOV = STUDIES / "blastocyst-stage5-prediction-v1"
SEP = STUDIES / "blastocyst-september-screen-v1"
ASSIGN = HERE.parent / "2026-12-01-november-continuity/assignment.json"
MOUSE_SCORE = mouse.DATA / "score.json"


def source_screen(directory, tail):
    from collections import defaultdict

    name_pattern = re.compile(r"W1F001T(\d{4})Z(\d{2})C(\d)\.tif")
    inventory = defaultdict(lambda: defaultdict(set))
    with zipfile.ZipFile(tail) as archive:
        members = {}
        for info in archive.infolist():
            name = Path(info.filename).name
            parsed = name_pattern.fullmatch(name)
            if parsed:
                t, z, c = map(int, parsed.groups())
                inventory[c][t].add(z)
                members[name] = info
        if set(inventory) != {1, 2}:
            raise ValueError("Unexpected channels")
        channels = {}
        for channel, times in inventory.items():
            layouts = {tuple(sorted(z)) for z in times.values()}
            if len(layouts) != 1 or set(times) != set(range(1, 494)):
                raise ValueError("Unexpected acquisition schedule")
            planes = sorted(next(iter(layouts)))
            channels[str(channel)] = dict(times=len(times), planes=planes)
    canvas = Image.new("RGB", (6 * 210, 3 * 232), "white")
    draw = ImageDraw.Draw(canvas)
    images = []
    for i, t in enumerate((1, 361, 493)):
        for j, (z, c) in enumerate(((1, 1), (26, 1), (51, 1), (22, 2), (26, 2), (30, 2))):
            name = f"W1F001T{t:04d}Z{z:02d}C{c}.tif"
            path = directory / name
            data = path.read_bytes()
            assert len(data) == members[name].file_size and zlib.crc32(data) == members[name].CRC
            with tifffile.TiffFile(path) as tif:
                meta = ET.fromstring(tif.pages[0].description)
                pixels = tif.asarray()
            assert [int(meta.findtext(k)) for k in ("T", "Z", "C")] == [t, z, c]
            assert meta.findtext("Mip") == "false"
            assert float(meta.findtext("ZResolution_um")) == 2.0
            assert float(meta.findtext("XYResolution_um")) == 0.8
            images.append(dict(name=name, sha256=hashlib.sha256(data).hexdigest(),
                               wavelength_nm=int(meta.findtext("Wavelength")),
                               stage_z_um=float(meta.findtext("PositionZ"))))
            lo, hi = np.percentile(pixels, [2, 99.7])
            thumb = Image.fromarray((255 * np.clip((pixels - lo) / (hi - lo), 0, 1)).astype("uint8"))
            canvas.paste(thumb.resize((210, 210)), (210 * j, 232 * i))
            draw.text((210*j+5, 232*i+211), f"T{t}   C{c}   Z{z}", fill="black")
    return dict(channels=channels, files=len(members), images=images), canvas


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def raw_mask(row, base):
    data = base / row["embryo"] / (row["burst"] + "__t0001_Channel_1.tif")
    assert mouse.digest(data) == row["sha256"]
    with tifffile.TiffFile(data) as tif:
        signal = np.stack([september.preprocess_plane(page.asarray()) for page in tif.pages]).astype("float32")
    spacing = np.array([float(row["dz_um"]), september.BLOCK * float(row["dy_um"]),
                        september.BLOCK * float(row["dx_um"])])
    edge = [np.take(signal, index, axis=axis).max() for axis in range(3) for index in (0, -1)]
    volumes, mask = september.enclosed_cavities(signal, 1.8, spacing.prod())
    center, radius = september.cortex_geometry_um(signal, *spacing[::-1])
    assert np.isclose(radius, float(row["cortex_equiv_radius_um"]), atol=1e-8, rtol=0)
    return float(volumes[0]) if volumes else 0., mask, center[::-1], spacing, max(edge) <= 2.


def measure_edges(mask, center, spacing, radius, expected):
    pts = np.argwhere(mask) * spacing - center
    axis = pts.mean(axis=0)
    ecc = np.linalg.norm(axis) / radius
    assert np.isclose(ecc, expected, rtol=0, atol=1e-7)
    radial = pts @ (axis / np.linalg.norm(axis)) / radius
    return dict(zip(("min", "q01", "q99", "max"), np.quantile(radial, [0, .01, .99, 1]).tolist()))


def select_and_score(rows, early=False):
    measured = [row for row in rows if row["volume"] >= 1000]
    peak = max(measured, key=lambda row: row["volume"])
    assert early or (peak["volume"] >= 15000 and sum(r["volume"] >= 2000 for r in rows) >= 3)
    window = measured[:measured.index(peak) + 1]
    assert len(window) >= 2
    onset = window[0]
    for row in window:
        row["relative_radius"] = float(np.cbrt(3 * row["volume"] / (4*np.pi)) / row["radius"])
    cap = onset["ecc"] + onset["relative_radius"]
    for row in window:
        row["fixed_center"] = onset["ecc"]
        row["expansion"] = abs(cap - row["relative_radius"])
    errors = {name: float(np.mean([abs(r["ecc"] - r[name]) for r in window[1:]]))
              for name in ("fixed_center", "expansion")}
    return dict(frames=window, n_after_onset=len(window)-1, mae=errors,
                peak_residual=peak["ecc"]-peak["expansion"],
                observed_change=peak["ecc"]-onset["ecc"], expansion_change=peak["expansion"]-onset["ecc"])


def edge_summary(first, peak):
    delta = {key: peak[key]-first[key] for key in first}
    return dict(onset=first, peak=peak, change=delta,
                percentile_rule=abs(delta["q99"])<=.10 and delta["q01"]<=-.10,
                extreme_rule=abs(delta["max"])<=.10 and delta["min"]<=-.10)


def bioimage_score():
    changes = json.loads(ASSIGN.read_text())["reassignments"]
    scores = {}
    for early, csv_path, base, embryos in (
        (True, SEP/"september_measurements.csv", SEP/"raw", ["200909_e1"]),
        (False, NOV/"evaluation/november_measurements.csv", NOV/"evaluation_raw/november_lightsheet",
         ["201123_e1", "201123_e2", "201123_e4"])
    ):
        source = read_rows(csv_path)
        for embryo in embryos:
            group = sorted((r for r in source if changes.get(r["burst"], r["embryo"]) == embryo),
                           key=lambda r: r["burst"])
            if len(group) != 16:
                raise ValueError((embryo, len(group)))
            observations = []
            originals = {r["burst"]: r for r in group}
            for r in group:
                if early and not raw_mask(r, base)[4]:
                    continue
                observations.append(dict(frame=r["burst"], volume=float(r["t1p8_largest_um3"]),
                                         radius=float(r["cortex_equiv_radius_um"]),
                                         ecc=float(r["t1p8_eccentricity"]) if r["t1p8_eccentricity"] else None))
            score = select_and_score(observations, early)
            endpoints = []
            for row in (score["frames"][0], score["frames"][-1]):
                vol, mask, center, spacing, _ = raw_mask(originals[row["frame"]], base)
                assert np.isclose(vol, row["volume"], rtol=0, atol=1e-6)
                endpoints.append(measure_edges(mask, center, spacing, row["radius"], row["ecc"]))
            scores[embryo] = dict(**score, edges=edge_summary(*endpoints), retained=len(observations))
    return scores


def mouse_score():
    source = json.loads(MOUSE_SCORE.read_text())
    observations = [dict(frame=r["frame"], volume=r["pockets"]["3"]["vol"], radius=r["radius"],
                         ecc=r["pockets"]["3"]["ecc"]) for r in source["rows"]]
    score = select_and_score(observations)
    endpoints = []
    archive_path = mouse.DATA / "ext_data fig8.zip"
    assert mouse.digest(archive_path, "md5") == mouse.MD5
    with tempfile.TemporaryDirectory() as scratch, zipfile.ZipFile(archive_path) as archive:
        for row in (score["frames"][0], score["frames"][-1]):
            saved = source["rows"][row["frame"]]
            meta = source["metadata"][saved["segment"]-1]
            path = mouse.extract(archive, meta["member"], Path(scratch))
            frame = tifffile.memmap(path)[saved["local_index"]]
            spacing = np.array(meta["spacing_zyx"])
            result, images = mouse.analyze(frame[:, 0], frame[:, 1], spacing)
            assert result["pockets"]["3"] == saved["pockets"]["3"]
            endpoints.append(measure_edges(images[3], result["center_zyx"], spacing, row["radius"], row["ecc"]))
    return dict(**score, edges=edge_summary(*endpoints), retained=len(observations))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip-tail", type=Path, required=True, help="Last 8 MiB of the F001 ZIP")
    parser.add_argument("--out", type=Path, default=SCREEN)
    args = parser.parse_args()
    hashes = {p: mouse.digest(HERE / p) for p in ("protocol.md", "expansion_protocol.md")}
    assert list(hashes.values()) == ["eba7ba3af5cb4d41341769b8aa64a0c71b946cdc387ba9c5d249a4789bb728c0",
                                    "3483e629339c69c9c3a0dd3c40a609fad3a42559a6f726c54cbcb735d9501942"]
    screen, figure = source_screen(args.out, args.zip_tail)
    scores = bioimage_score()
    scores["Bevilacqua_8b"] = mouse_score()
    record = dict(protocols=hashes, producer=mouse.digest(Path(__file__)), source=screen, trajectories=scores)
    for folder in (args.out, HERE):
        (folder / "results.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        figure.save(folder / "ssbd_channel_check.png")


if __name__ == "__main__":
    main()
