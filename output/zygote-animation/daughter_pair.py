"""Show two surface mothers from the same cleavage batch in a text-free split screen."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator

import render as base
from early_closeup import WIDTH, HEIGHT
from smooth_divisions import CleavageRenderer, DISPLAY_TIMES, MODEL_TIMES, easing

OUT = Path(__file__).resolve().parent
FPS = base.FPS
DURATION = 7.5
MOTHERS = ("11011", "01111")  # NANOG-high and GATA6-high surface lineages
PANEL_W = (WIDTH - 8) // 2


class MotherView:
    def __init__(self, renderer, address, expected, radius):
        self.renderer = renderer
        self.address = address
        self.event = renderer.events[address + "0"]
        self.radius = radius
        self.center, cleavage_axis, _, _ = renderer.halves(self.event)
        outward = base.unit(self.center)
        self.view = base.unit(outward - (outward @ cleavage_axis) * cleavage_axis)
        self.up = base.unit(np.cross(self.view, cleavage_axis))
        if self.up[2] < 0.:
            self.up = -self.up
        times, centers = [], []
        for frame in renderer.frames:
            cohort = [i for i, a in enumerate(frame["addresses"]) if a == address or a.startswith(address)]
            if not cohort:
                continue
            centers.append(np.asarray(frame["hints"])[cohort].mean(axis=0))
            times.append(frame["t"])
        self.focus = PchipInterpolator(times, centers, axis=0, extrapolate=False)
        prior = renderer.frames[self.event.previous]
        if prior["labels"][prior["addresses"].index(address)] != expected:
            raise ValueError(f"Unexpected saved mother marker state for {address}")
        self.children = {address + bit for bit in ("0", "1")}
        for frame in renderer.frames[self.event.current:]:
            actual = {a: i for i, a in enumerate(frame["addresses"]) if a in self.children}
            for a in actual:
                if frame["labels"][actual[a]] != expected:
                    raise ValueError(f"Daughter {a} did not keep the mother's marker profile")
        birth = renderer.frames[self.event.current]
        if not self.children.issubset(birth["addresses"]):
            raise ValueError(f"Both newborn daughters must be present for {address}")
        self.scene = base.Scene(radius * .5, 1.5, smooth=True, size=(PANEL_W, HEIGHT))

    def image(self, idx, source, model_t, movie_t):
        frame = self.renderer.frames[idx]
        target = self.focus(model_t)
        if not np.isfinite(target).all():
            raise ValueError(f"Shot extends beyond available data for {self.address}")
        colors = {}
        for address, state in zip(frame["addresses"], frame["labels"], strict=True):
            tracked = address == self.address or address in self.children
            colors[address] = np.asarray(base.COLORS[state]) * (1. if tracked else .76)
        meshes = self.renderer.geometry(idx, source, self.view, None, False, colors=colors)
        self.scene.camera.SetParallelScale(self.radius *
                                          (.63 - .14 * easing(movie_t / 1.3)
                                           + .065 * easing((movie_t - 5.) / 2.5)))
        for mapper, mesh in zip(self.scene.mappers, meshes, strict=True):
            mapper.SetInputData(mesh)
        self.scene.camera.SetPosition(*(target + 12. * self.radius * self.view))
        self.scene.camera.SetFocalPoint(*target)
        self.scene.camera.SetViewUp(*self.up)
        self.scene.renderer.ResetCameraClippingRange()
        return self.scene.render_rgb()


class PairShot:
    def __init__(self):
        frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.renderer = CleavageRenderer(frames)
        radius = max(frames[0]["offsets"])
        self.panels = [MotherView(self.renderer, address, label, radius)
                       for address, label in zip(MOTHERS, (1, -1), strict=True)]
        first, second = [panel.event for panel in self.panels]
        if first.current != second.current or first.start != second.start:
            raise ValueError("The mothers must divide in the same recorded batch")
        self.retime = PchipInterpolator([0., 1.55, 4.65, 5.65, DURATION],
                                        [11.75, first.start, first.start + first.duration, 12.78, 13.08])

    def image(self, t):
        source = float(self.retime(t))
        model = float(np.interp(source, DISPLAY_TIMES, MODEL_TIMES))
        idx = int(np.searchsorted(self.renderer.times, model))
        image = Image.new("RGB", (WIDTH, HEIGHT), base.BACKGROUND)
        for i, panel in enumerate(self.panels):
            image.paste(panel.image(idx, source, model, t), (i * (PANEL_W + 8), 0))
        return image

    def close(self):
        for panel in self.panels:
            panel.scene.window.Finalize()


def deliver():
    shot = PairShot()
    clip = OUT / "daughter-pair-shot.mp4"
    with subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                           "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
                           "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast",
                           "-crf", "19", "-pix_fmt", "yuv420p", str(clip)], stdin=subprocess.PIPE) as encoder:
        for i in range(round(DURATION * FPS)):
            frame = shot.image(i / FPS)
            encoder.stdin.write(frame.tobytes())
            if i % 72 == 0:
                print(f"Rendered paired lineage shot through {i / FPS:.1f} s", flush=True)
            if i == 125:
                frame.save(OUT / "daughter-pair-preview.png")
        shot.close()
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Paired lineage encoding failed")
    clips = OUT / "daughter-pair-clips.txt"
    clips.write_text("file early-cleavage-closeup.mp4\nfile continuous-signal-identity-shot.mp4\n"
                     "file later-mother-tracking-shot.mp4\nfile daughter-pair-shot.mp4\n"
                     "file pocket-closeup-shot.mp4\nfile pocket-development-tail.mp4\n"
                     "file cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-daughter-inheritance.mp4")], check=True)
    print("Paired lineage shot finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    if parser.parse_args().preview:
        shot = PairShot()
        for t in (1.0, 2.4, 3.65, 5.2, 7.0):
            shot.image(t).resize((960, 540)).save(OUT / f"daughter-pair-check-{t:g}.png")
        shot.close()
    else:
        deliver()
