"""Render the captured reference power cells as a narrated, silent 3D animation."""
import argparse
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.spatial import ConvexHull, HalfspaceIntersection, QhullError
import vtk

import smooth_mesh
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy

OUT = Path(__file__).resolve().parent
WIDTH, HEIGHT, FPS = 1280, 720, 24
VIEW_W, VIEW_H = 822, 497
BACKGROUND = (12, 21, 33)
INK = (240, 246, 251)
MUTED = (155, 174, 192)
PANEL = (20, 33, 48)
COLORS = {0: (176, 189, 214), 1: (76, 203, 170), -1: (255, 167, 112), "water": (69, 164, 243)}
SIGNAL_COLORS = [(108, 121, 211), (183, 188, 222), (252, 204, 111)]
SIGNAL_SPAN = .15
DURATION = 26.


def unit(v):
    return v / np.linalg.norm(v)


def frame_at(frames, time):
    return frames[min(int(np.searchsorted([f["t"] for f in frames], time)), len(frames) - 1)]


def stage(time):
    if time < 5:
        return "Cleavage", "A single zygote divides into a three-dimensional cluster."
    if time < 10.5:
        return "Signaling", "As cells divide, local ligand levels begin to differ across the tissue."
    if time < 19:
        return "Two marker profiles", "The regulatory circuit resolves cells into NANOG-high and GATA6-high profiles."
    if time < 25:
        return "Cavity expansion", "Water accumulates inside the tissue as cells continue dividing."
    return "Inheritance", "Both marker profiles persist across the final round of division."


def vertices(frame, idx):
    sites = np.asarray(frame["sites"])
    weights = np.asarray(frame["weights"])
    which = np.arange(len(sites)) != idx
    others = sites[which]
    point = sites[idx]
    normal = 2. * (others - point)
    offsets = (others**2).sum(axis=1) - point @ point - weights[which] + weights[idx]
    planes = np.vstack((np.c_[normal, -offsets], np.c_[frame["normals"], -np.asarray(frame["offsets"])]))
    return HalfspaceIntersection(planes, np.asarray(frame["hints"][idx])).intersections


def cut_vertices(points, direction, depth):
    signed = points @ direction - depth
    inside = signed <= 1e-9
    if inside.all():
        return points
    if not inside.any():
        return None
    hull = ConvexHull(points)
    edges = {tuple(sorted((int(a), int(b)))) for tri in hull.simplices
             for a, b in zip(tri, np.roll(tri, 1)) if inside[a] != inside[b]}
    if not edges:
        return None
    edge = np.array(sorted(edges))
    a, b = edge.T
    cross = points[a] + (points[b] - points[a]) * (signed[a] / (signed[a] - signed[b]))[:, None]
    return np.vstack((points[inside], cross))


def signal_color(read, mean):
    mix = np.clip((read - mean) / SIGNAL_SPAN, -1., 1.)
    center = np.asarray(SIGNAL_COLORS[1])
    side = np.asarray(SIGNAL_COLORS[0 if mix < 0 else 2])
    return (center + abs(mix) * (side - center)).astype(np.uint8)


def polydata(mesh_pieces):
    points, triangles, colors = [], [], []
    offset = 0
    for points0, hull, color in mesh_pieces:
        tri = hull.simplices.copy()
        a, b, c = points0[tri].transpose(1, 0, 2)
        backward = np.einsum("ij,ij->i", np.cross(b - a, c - a), hull.equations[:, :3]) < 0.
        tri[backward] = tri[backward][:, (0, 2, 1)]
        points.append(points0)
        triangles.append(tri + offset)
        colors.extend([color] * len(tri))
        offset += len(points0)
    mesh = vtk.vtkPolyData()
    if not points:
        return mesh
    p = vtk.vtkPoints()
    p.SetData(numpy_to_vtk(np.vstack(points).astype(np.float32), deep=True))
    mesh.SetPoints(p)
    cells = vtk.vtkCellArray()
    indices = np.vstack(triangles).astype(np.int64)
    cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0, indices.size + 1, 3, dtype=np.int64), deep=True),
                  numpy_to_vtkIdTypeArray(indices.ravel(), deep=True))
    mesh.SetPolys(cells)
    mesh.GetCellData().SetScalars(numpy_to_vtk(np.asarray(colors, dtype=np.uint8), deep=True))
    return mesh


def geometry(frame, direction, depth, ligand):
    pieces, fluid = [], []
    mean = np.mean(frame["signal"])
    for i in range(len(frame["sites"])):
        points = vertices(frame, i)
        is_body = i >= len(frame["labels"])
        if not is_body:
            center = points.mean(axis=0)
            points = center + .948 * (points - center)
        if depth is not None:
            points = cut_vertices(points, direction, depth)
        if points is None or len(points) < 4:
            continue
        color = COLORS["water"] if is_body else (
            signal_color(frame["signal"][i], mean) if ligand else COLORS[frame["labels"][i]])
        try:
            hull = ConvexHull(points)
        except QhullError:
            if depth is None:
                raise
            # A section tangent to a vertex can leave a zero-volume sliver.
            if np.linalg.matrix_rank(points - points.mean(axis=0), tol=1e-9) == 3:
                raise
            continue
        (fluid if is_body else pieces).append((points, hull, color))
    return polydata(pieces), polydata(fluid)


def rounded_geometry(frame, direction, depth, ligand, cache, cell_level=3):
    pieces, fluid = [], []
    mean = np.mean(frame["signal"])
    n = len(frame["labels"])
    if frame["t"] not in cache:
        cache.clear()
        cache[frame["t"]] = [
            smooth_mesh.rounded_surface(vertices(frame, i), level=4 if n <= 8 or i >= n else cell_level,
                                        shrink=1. if i >= n else .978, order=20 if i >= n else 12)
            for i in range(len(frame["sites"]))
        ]
    for i, surface in enumerate(cache[frame["t"]]):
        if depth is not None:
            surface = smooth_mesh.cut_surface(*surface, direction, depth)
        if surface is None:
            continue
        if i >= n:
            fluid.append((surface, COLORS["water"]))
        else:
            rgb = signal_color(frame["signal"][i], mean) if ligand else COLORS[frame["labels"][i]]
            pieces.append((surface, rgb))
    return smooth_mesh.mesh_data(pieces), smooth_mesh.mesh_data(fluid)


class Scene:
    def __init__(self, scale, pixel_scale=1., smooth=False, size=None):
        self.renderer = vtk.vtkRenderer()
        self.renderer.SetBackground(*(c / 255 for c in BACKGROUND))
        self.renderer.AutomaticLightCreationOff()
        self.window = vtk.vtkOSOpenGLRenderWindow()
        self.window.SetOffScreenRendering(1)
        self.window.SetMultiSamples(4)
        self.size = size or (round(VIEW_W * pixel_scale), round(VIEW_H * pixel_scale))
        self.window.SetSize(*self.size)
        self.window.AddRenderer(self.renderer)
        self.camera = self.renderer.GetActiveCamera()
        self.camera.ParallelProjectionOn()
        self.camera.SetParallelScale(scale)
        self.mappers = []
        self.actors = []
        for specular in (.23, .47):
            mapper = vtk.vtkPolyDataMapper()
            mapper.SetScalarModeToUseCellData()
            mapper.SetColorModeToDirectScalars()
            actor = vtk.vtkActor()
            actor.SetMapper(mapper)
            if smooth:
                actor.GetProperty().SetInterpolationToPhong()
            actor.GetProperty().SetAmbient(.32 if smooth else .36)
            actor.GetProperty().SetDiffuse(.72)
            actor.GetProperty().SetSpecular(specular)
            if smooth and specular > .3:
                actor.GetProperty().SetOpacity(.74)
            actor.GetProperty().SetSpecularPower(32)
            self.renderer.AddActor(actor)
            self.mappers.append(mapper)
            self.actors.append(actor)
        self.key = vtk.vtkLight()
        self.key.SetLightTypeToCameraLight()
        self.key.SetPosition(-.7, 1., 1.)
        self.key.SetFocalPoint(0., 0., 0.)
        self.key.SetIntensity(.94)
        self.renderer.AddLight(self.key)
        self.fill = vtk.vtkLight()
        self.fill.SetLightTypeToCameraLight()
        self.fill.SetPosition(1., -.5, .65)
        self.fill.SetFocalPoint(0., 0., 0.)
        self.fill.SetIntensity(.30)
        self.renderer.AddLight(self.fill)
        self.window_to_image = vtk.vtkWindowToImageFilter()
        self.window_to_image.SetInput(self.window)
        self.window_to_image.ReadFrontBufferOff()

    def image(self, meshes, direction, up):
        for mapper, mesh in zip(self.mappers, meshes, strict=True):
            mapper.SetInputData(mesh)
        self.camera.SetPosition(*(10. * self.camera.GetParallelScale() * direction))
        self.camera.SetFocalPoint(0., 0., 0.)
        self.camera.SetViewUp(*up)
        self.renderer.ResetCameraClippingRange()
        return self.render_rgb()

    def render_rgb(self):
        self.window.Render()
        self.window_to_image.Modified()
        self.window_to_image.Update()
        pixels = vtk_to_numpy(self.window_to_image.GetOutput().GetPointData().GetScalars())
        return Image.fromarray(pixels.reshape(self.size[1], self.size[0], 3)[::-1].copy())


@lru_cache(maxsize=None)
def font(size, style="Regular"):
    name = {"Regular": "Ubuntu-R.ttf", "Bold": "Ubuntu-B.ttf", "Medium": "Ubuntu-M.ttf"}[style]
    return ImageFont.truetype("/home/sji/miniforge3/envs/deeplearning/fonts/" + name, size)


def label(draw, xy, text, size, color=INK, style="Regular"):
    draw.text(xy, text, font=font(size, style), fill=color, anchor="lt")


def render_panel(image, frame, clock, movie_t, ligand, section, source, story=None):
    draw = ImageDraw.Draw(image)
    topic, caption = stage(clock)
    label(draw, (46, 29), "EMBRYOGENESIS  /  SIMULATION HISTORY 1313", 15, (121, 200, 200), "Bold")
    label(draw, (44, 57), "From one zygote to a 3D tissue", 46, style="Bold")
    view_mode = "CUTAWAY" if section else "3D SURFACE"
    if story is not None:
        view_mode, topic, caption = story
    label(draw, (46, 125), view_mode, 15, MUTED, "Bold")

    draw.rounded_rectangle((861, 136, 1233, 589), radius=23, fill=PANEL, outline=(44, 63, 82), width=1)
    label(draw, (885, 160), topic, 27, style="Bold")
    label(draw, (885, 207), f"{len(frame['labels'])} {'cell' if len(frame['labels']) == 1 else 'cells'}", 43, style="Bold")
    label(draw, (885, 263), f"Model time  {clock:.2f}", 18, MUTED)
    draw.line((885, 303, 1208, 303), fill=(53, 72, 91), width=1)
    if ligand:
        label(draw, (885, 322), "Local ligand", 20, style="Medium")
        for i in range(315):
            field = (2. * i / 314 - 1.) * SIGNAL_SPAN
            draw.line((885 + i, 366, 885 + i, 380), fill=tuple(signal_color(field, 0.)))
        label(draw, (885, 392), "Lower", 16, MUTED)
        label(draw, (1023, 392), "Mean", 16, MUTED)
        label(draw, (1156, 392), "Higher", 16, MUTED)
        label(draw, (885, 429), f"Spread across cells  {np.ptp(frame['signal']):.3f}", 17, MUTED)
        label(draw, (885, 457), "Fixed scale  ±0.15 around the mean", 15, MUTED)
    else:
        counts = Counter(frame["labels"])
        for y, key, name in [(326, 1, "NANOG-high"), (367, -1, "GATA6-high"), (408, 0, "Undecided")]:
            draw.rounded_rectangle((886, y + 2, 901, y + 17), radius=4, fill=COLORS[key])
            label(draw, (914, y), name, 20)
            draw.text((1206, y), str(counts[key]), font=font(20, "Medium"), fill=INK, anchor="rt")
    draw.line((885, 490, 1208, 490), fill=(53, 72, 91), width=1)
    draw.rounded_rectangle((886, 513, 901, 528), radius=4, fill=COLORS["water"])
    label(draw, (914, 510), "Cavity water", 20)
    label(draw, (886, 545), f"{frame['water_pl']:.1f} pL", 21, MUTED)

    label(draw, (46, 625), caption, 23, style="Medium")
    draw.line((46, 664, 1233, 664), fill=(54, 72, 91), width=3)
    draw.line((46, 664, 46 + 1187 * movie_t / DURATION, 664), fill=(111, 214, 203), width=3)
    label(draw, (46, 683), source, 14, MUTED)


def main(poster_only, high_res=False, text_free=False):
    trajectory = json.loads((OUT / "trajectory.json").read_text())
    frames = trajectory["frames"]
    last = frames[-1]
    initial_radius = float(np.max(frames[0]["offsets"]))
    scale = 1.5 if high_res else 1.
    size = (round(WIDTH * scale), round(HEIGHT * scale))
    suffix = "-clean-intro" if text_free else "-high-res" if high_res else ""
    duration = 23. if text_free else DURATION
    scene = Scene(1.36 * initial_radius, scale, smooth=high_res, size=size if text_free else None)
    surface_cache = {}
    last_cavity = np.asarray(last["hints"][-1]) if last["body_ids"] else np.zeros(3)
    section_view = unit(last_cavity) if np.linalg.norm(last_cavity) > 1e-6 else unit(np.array([.7, -1., .5]))
    up = np.array([0., 0., 1.]) if abs(section_view[2]) < .92 else np.array([0., 1., 0.])
    cross = unit(np.cross(up, section_view))
    old_key, meshes = None, None
    encoder = None
    if not poster_only:
        encoder = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                                    "-pix_fmt", "rgb24", "-s", f"{size[0]}x{size[1]}", "-r", str(FPS),
                                    "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast", "-crf", "19",
                                    "-pix_fmt", "yuv420p", "-movflags", "+faststart",
                                    str(OUT / f"zygote-to-tissue{suffix}.mp4")], stdin=subprocess.PIPE)
    for i in ([int(duration * FPS) - 1] if poster_only else range(int(duration * FPS))):
        movie_t = i / FPS
        t = float(np.interp(movie_t, [0., 1.4, 5.2, 9.2, 13.2, 17.7, 23., DURATION],
                            [.125, .125, 5., 10.5, 19., 25., 34.5, 34.5]))
        frame = frame_at(frames, t)
        ligand = 5. <= t < 10.5
        opening = np.clip((movie_t - 15.4) / 2.3, 0., 1.)
        section = bool(frame["body_ids"]) and opening > 0.
        depth = (1. - opening) * initial_radius * 1.3 + opening * float(last_cavity @ section_view) if section else None
        angle = .49 * np.sin(.25 * movie_t + 2.3) * (1. - .87 * opening)
        direction = unit(section_view * np.cos(angle) + cross * np.sin(angle))
        key = (frame["t"], ligand, depth)
        if key != old_key:
            meshes = (rounded_geometry(frame, section_view, depth, ligand, surface_cache)
                      if high_res else geometry(frame, section_view, depth, ligand))
            old_key = key
        view = scene.image(meshes, direction, up)
        if text_free:
            image = view
            if i == int(duration * FPS) - 1:
                image.save(OUT / "poster-clean-intro.png")
        else:
            source = ("128-cell reference run  •  Rounded display meshes  •  Playback time compressed"
                      if high_res else "128-cell reference run  •  Saved geometry and marker profiles  •  Playback time compressed")
            image = Image.new("RGB", size, BACKGROUND)
            image.paste(view, (round(24 * scale), round(111 * scale)))
            overlays = Image.new("RGBA", (WIDTH, HEIGHT))
            render_panel(overlays, frame, frame["t"], movie_t, ligand, section, source)
            if high_res:
                overlays = overlays.resize(size, Image.Resampling.LANCZOS)
            image.paste(overlays, (0, 0), overlays)
            if i in (0, int(duration * FPS) - 1):
                image.save(OUT / f"{'poster' if i else 'opening'}{suffix}.png")
        if encoder:
            encoder.stdin.write(image.tobytes())
            if i % 120 == 0:
                print(f"Rendered frame {i}", flush=True)
    if encoder:
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Video encoding failed")
    scene.window.Finalize()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--poster-only", action="store_true")
    parser.add_argument("--high-res", action="store_true")
    parser.add_argument("--text-free", action="store_true")
    args = parser.parse_args()
    main(args.poster_only, args.high_res or args.text_free, args.text_free)
