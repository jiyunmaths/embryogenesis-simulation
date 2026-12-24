"""Render short cleavage transitions between the saved mother and daughter meshes."""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.spatial import ConvexHull

import render as base
from flythrough import START

OUT = Path(__file__).resolve().parent
FPS = base.FPS
DISPLAY_TIMES = [0., 1.4, 5.2, 9.2, 13.2, 17.7, START]
MODEL_TIMES = [.125, .125, 5., 10.5, 19., 25., 34.5]


@dataclass(frozen=True)
class Cleavage:
    previous: int
    current: int
    mother: str
    start: float
    duration: float


def divisions(frames):
    events = {}
    for i, (old, new) in enumerate(zip(frames, frames[1:])):
        next_addresses = set(new["addresses"])
        for mother in old["addresses"]:
            kids = (mother + "0", mother + "1")
            if mother not in next_addresses and next_addresses.issuperset(kids):
                # The first saved daughter frame becomes visible just after
                # the preceding sample under the renderer's lookup rule.
                start = float(np.interp(old["t"], MODEL_TIMES, DISPLAY_TIMES))
                duration = .93 if len(mother) < 2 else .56 if len(mother) < 4 else .45
                event = Cleavage(i, i + 1, mother, start, duration)
                events.update((a, event) for a in kids)
    return events


def easing(value):
    u = np.clip(value, 0., 1.)
    return u * u * (3. - 2. * u)


def radial_points(rays, center, planes):
    margin = -(planes[:, :3] @ center + planes[:, 3])
    if np.any(margin <= 0.):
        raise ValueError("Cleavage ray origin lies outside its half")
    slopes = rays @ (planes[:, :3] / margin[:, None]).T
    return center + rays / slopes.max(axis=1, keepdims=True)


def vertex_normals(points, triangles, fallback):
    a, b, c = points[triangles].transpose(1, 0, 2)
    face_normals = np.cross(b - a, c - a)
    normals = np.zeros_like(points)
    for corner in range(3):
        np.add.at(normals, triangles[:, corner], face_normals)
    length = np.linalg.norm(normals, axis=1)
    live = length > 1e-15
    normals[live] /= length[live, None]
    normals[~live] = fallback[~live]
    return normals


class CleavageRenderer:
    def __init__(self, frames):
        self.frames = frames
        self.times = np.asarray([x["t"] for x in frames])
        self.indices = [{address: i for i, address in enumerate(f["addresses"])} for f in frames]
        self.events = divisions(frames)

    @lru_cache(maxsize=4)
    def surfaces(self, idx):
        f = self.frames[idx]
        n = len(f["labels"])
        cell_level = 4 if n <= 8 else 3
        return [
            base.smooth_mesh.rounded_surface(base.vertices(f, i), level=4 if i >= n else cell_level,
                                            shrink=1. if i >= n else .978, order=20 if i >= n else 12)
            for i in range(len(f["sites"]))
        ]

    @lru_cache(maxsize=132)
    def halves(self, event):
        previous = self.frames[event.previous]
        current = self.frames[event.current]
        mother_i = self.indices[event.previous][event.mother]
        ids = [self.indices[event.current][event.mother + bit] for bit in ("0", "1")]
        source, _, _ = self.surfaces(event.previous)[mother_i]
        center = source.mean(axis=0)
        axis = base.unit(np.asarray(current["sites"][ids[1]]) - current["sites"][ids[0]])
        hull = ConvexHull(source).equations
        extremes = radial_points(np.vstack((-axis, axis)), center, hull)
        level = 4 if len(current["labels"]) <= 8 else 3
        rays, triangles = base.smooth_mesh.directions(level)
        surfaces = []
        for i, polarity in enumerate((-1., 1.)):
            anchor = center + .36 * (extremes[i] - center)
            cut_normal = -polarity * axis
            cap = np.r_[cut_normal, -cut_normal @ center]
            points = radial_points(rays, anchor, np.vstack((hull, cap)))
            fallback = base.smooth_mesh.normalized(points - anchor)
            surfaces.append((points, fallback, triangles))
        scale = np.linalg.norm(extremes[1] - extremes[0]) * .5
        return center, axis, scale, surfaces

    def daughter(self, event, bit, target, u):
        center, axis, size, start = self.halves(event)
        points, fallback, faces = start[bit]
        end, end_normals, end_faces = target
        if len(end) != len(points):
            # Only possible if the population crosses the display mesh level
            # threshold during the transition. Fit the same target directions.
            end, end_normals, end_faces = base.smooth_mesh.rounded_surface(
                end, level=4 if len(points) > 642 else 3, order=48)
        cross = points - center
        along = cross @ axis
        in_plane = cross - along[:, None] * axis
        pinch = .62 * easing(u / .46)
        neck = np.exp(-np.square(along / max(.34 * size, 1e-12)))
        constricted = points - (pinch * neck)[:, None] * in_plane
        move = easing((u - .19) / .81)
        points = (1. - move) * constricted + move * end
        normals = vertex_normals(points, faces, fallback)
        normals = base.smooth_mesh.normalized((1. - move) * normals + move * end_normals)
        return points, normals, end_faces

    def geometry(self, idx, playback, axis, depth, ligand, body_surfaces=None, colors=None):
        f = self.frames[idx]
        pieces, fluid = [], []
        average = np.mean(f["signal"])
        active = defaultdict(list)
        for i, address in enumerate(f["addresses"]):
            event = self.events.get(address)
            if event is not None and playback < event.start + event.duration:
                active[event].append((i, address))
        active_by_address = {a: e for e, rows in active.items() if len(rows) == 2 for _, a in rows}
        for i, surface in enumerate(self.surfaces(idx)):
            if i >= len(f["labels"]):
                if body_surfaces is not None:
                    body = f["body_ids"][i - len(f["labels"])]
                    surface = body_surfaces.get(body, surface)
                color = base.COLORS["water"]
                part = fluid
            else:
                address = f["addresses"][i]
                color = (base.signal_color(f["signal"][i], average) if ligand else base.COLORS[f["labels"][i]])
                if colors is not None:
                    color = colors[address]
                part = pieces
                event = active_by_address.get(address)
                if event is not None:
                    bit = int(address[-1])
                    progress = np.clip((playback - event.start) / event.duration, 0., 1.)
                    old_idx = self.indices[event.previous][event.mother]
                    old = self.frames[event.previous]
                    parent_color = (base.signal_color(old["signal"][old_idx], np.mean(old["signal"]))
                                    if ligand else base.COLORS[old["labels"][old_idx]])
                    if colors is not None:
                        parent_color = color
                    if progress < .055:
                        if bit == 1:
                            continue
                        surface = self.surfaces(event.previous)[old_idx]
                        color = parent_color
                    else:
                        surface = self.daughter(event, bit, surface, progress)
                        blend = easing((progress - .45) / .55)
                        color = (1. - blend) * np.asarray(parent_color) + blend * np.asarray(color)
            if depth is not None:
                surface = base.smooth_mesh.cut_surface(*surface, axis, depth)
            if surface is not None:
                part.append((surface, color))
        return base.smooth_mesh.mesh_data(pieces), base.smooth_mesh.mesh_data(fluid)


def main(preview):
    frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
    renderer = CleavageRenderer(frames)
    assert len(renderer.events) == 254
    radius = max(frames[0]["offsets"])
    last_cavity = np.asarray(frames[-1]["hints"][-1])
    axis = base.unit(last_cavity)
    up = np.array([0., 0., 1.]) if abs(axis[2]) < .92 else np.array([0., 1., 0.])
    cross = base.unit(np.cross(up, axis))
    first = renderer.events["0"]
    _, cleavage_axis, _, _ = renderer.halves(first)
    side = axis - (axis @ cleavage_axis) * cleavage_axis
    if np.linalg.norm(side) < 1e-6:
        side = np.cross(cleavage_axis, up)
    side = base.unit(side)
    side_up = base.unit(np.cross(side, cleavage_axis))
    if side_up @ up < 0.:
        side_up = -side_up
    width, height = 1920, 1080
    scene = base.Scene(1.36 * radius, 1.5, smooth=True, size=(width, height))
    if preview:
        times = [image_time / FPS for image_time in range(48, 83, 3)]
        encoder = None
    else:
        times = np.arange(round(START * FPS)) / FPS
        encoder = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                                    "-pix_fmt", "rgb24", "-s", f"{width}x{height}", "-r", str(FPS),
                                    "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast",
                                    "-crf", "19", "-pix_fmt", "yuv420p", str(OUT / "smooth-division-intro.mp4")],
                                   stdin=subprocess.PIPE)
    for i, t in enumerate(times):
        model_t = np.interp(t, DISPLAY_TIMES, MODEL_TIMES)
        idx = int(np.searchsorted(renderer.times, model_t))
        frame = frames[idx]
        opening = np.clip((t - 15.4) / 2.3, 0., 1.)
        section = bool(frame["body_ids"]) and opening > 0.
        depth = (1. - opening) * radius * 1.3 + opening * float(last_cavity @ axis) if section else None
        angle = .49 * np.sin(.25 * t + 2.3) * (1. - .87 * opening)
        default_direction = axis * np.cos(angle) + cross * np.sin(angle)
        rotate = easing((t - 3.5) / 7.)
        direction = base.unit((1. - rotate) * side + rotate * default_direction)
        view_up = base.unit((1. - rotate) * side_up + rotate * up)
        meshes = renderer.geometry(idx, t, axis, depth, 5. <= model_t < 10.5)
        image = scene.image(meshes, direction, view_up)
        if preview:
            image.resize((576, 324)).save(OUT / f"division-preview-{i:02}.png")
        else:
            encoder.stdin.write(image.tobytes())
            if i % 100 == 0:
                print(f"Rendered frame {i}", flush=True)
            if i == 68:
                image.save(OUT / "smooth-cleavage-preview.png")
    scene.window.Finalize()
    if not preview:
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Division animation encoding failed")
        clips = OUT / "smooth-division-clips.txt"
        clips.write_text("file smooth-division-intro.mp4\nfile cavity-camera-extension-clean.mp4\n")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                        "-c", "copy", "-movflags", "+faststart",
                        str(OUT / "zygote-to-tissue-smooth-divisions.mp4")], check=True)
        print("Smooth divisions finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    main(parser.parse_args().preview)
