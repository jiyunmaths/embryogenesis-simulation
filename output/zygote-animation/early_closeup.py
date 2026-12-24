"""Replace the first three cleavage rounds with a slower, closer camera view."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator

import render as base
from smooth_divisions import CleavageRenderer, DISPLAY_TIMES, MODEL_TIMES, easing

OUT = Path(__file__).resolve().parent
FPS = base.FPS
CUT_OLD, CUT_NEW = 5.75, 10.50
WIDTH, HEIGHT = 1920, 1080


def camera_for_round(axes, prior):
    sphere, _ = base.smooth_mesh.directions(3)
    score = np.max(np.abs(sphere @ axes.T), axis=1) + .88 * (1. - sphere @ prior)
    return sphere[np.argmin(score)]


class EarlySequence:
    def __init__(self):
        frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.renderer = CleavageRenderer(frames)
        events = self.renderer.events
        first, second, third = (events[a] for a in ("0", "00", "000"))
        ranges = [time for e in (first, second, third) for time in (e.start, e.start + e.duration)]
        self.retime = PchipInterpolator([0., 1.4, 3., 5.05, 5.4, 7.4, 7.75, 9.65, 10.2, CUT_NEW],
                                         [0., 1.4, *ranges, 5.5, CUT_OLD])
        self.radius = max(frames[0]["offsets"])
        self.axis = base.unit(np.asarray(frames[-1]["hints"][-1]))
        self.up = np.array([0., 0., 1.]) if abs(self.axis[2]) < .92 else np.array([0., 1., 0.])
        self.cross = base.unit(np.cross(self.up, self.axis))
        _, first_axis, _, _ = self.renderer.halves(first)
        side = self.axis - (self.axis @ first_axis) * first_axis
        if np.linalg.norm(side) < 1e-6:
            side = np.cross(first_axis, self.up)
        self.side = base.unit(side)
        self.side_up = base.unit(np.cross(self.side, first_axis))
        if self.side_up @ self.up < 0.:
            self.side_up = -self.side_up
        second_axes = np.asarray([self.renderer.halves(events[a])[1] for a in ("00", "10")])
        third_axes = np.asarray([self.renderer.halves(events[a])[1] for a in ("000", "010", "100", "110")])
        self.second = camera_for_round(second_axes, self.side)
        self.third = camera_for_round(third_axes, self.second)
        self.scene = base.Scene(1.36 * self.radius, 1.5, smooth=True, size=(WIDTH, HEIGHT))

    def original_pose(self, t):
        angle = .49 * np.sin(.25 * t + 2.3)
        default = self.axis * np.cos(angle) + self.cross * np.sin(angle)
        turn = easing((t - 3.5) / 7.)
        view = base.unit((1. - turn) * self.side + turn * default)
        up = base.unit((1. - turn) * self.side_up + turn * self.up)
        return view, up

    def image(self, t):
        source = float(self.retime(t))
        model_time = np.interp(source, DISPLAY_TIMES, MODEL_TIMES)
        idx = int(np.searchsorted(self.renderer.times, model_time))
        original, original_up = self.original_pose(source)
        view = self.side.copy()
        view += easing((t - 4.60) / .89) * (self.second - self.side)
        view += easing((t - 7.03) / .95) * (self.third - self.second)
        end = easing((t - 9.35) / (CUT_NEW - 9.35))
        view = base.unit((1. - end) * view + end * original)
        up = base.unit((1. - end) * self.side_up + end * original_up)
        zoom = 1. + .28 * easing((t - .65) / 2.3) * (1. - end)
        self.scene.camera.SetParallelScale(1.36 * self.radius / zoom)
        meshes = self.renderer.geometry(idx, source, self.axis, None, 5. <= model_time < 10.5)
        return self.scene.image(meshes, view, up)


def main(preview):
    shot = EarlySequence()
    if preview:
        for time in (3.5, 4.1, 6.35, 8.75, 10.5):
            shot.image(time).resize((960, 540)).save(OUT / f"closeup-check-{time:g}.png")
        shot.scene.window.Finalize()
        return
    front = OUT / "early-cleavage-closeup.mp4"
    with subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
                           "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS), "-i", "-", "-c:v", "libx264",
                           "-threads", "2", "-preset", "fast", "-crf", "19", "-pix_fmt", "yuv420p",
                           str(front)], stdin=subprocess.PIPE) as encoder:
        for i in range(round(CUT_NEW * FPS)):
            frame = shot.image(i / FPS)
            encoder.stdin.write(frame.tobytes())
            if i == 98:
                frame.save(OUT / "early-cleavage-closeup-preview.png")
            if i % 72 == 0:
                print(f"Rendered close-up through {i / FPS:.1f} s", flush=True)
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Close-up encoding failed")
    shot.scene.window.Finalize()

    # Trim the existing later-development segment precisely by frame.
    tail = OUT / "later-cleavages-cut.mp4"
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-ss", str(CUT_OLD), "-i",
                    str(OUT / "smooth-division-intro.mp4"), "-c:v", "libx264", "-threads", "4",
                    "-preset", "fast", "-crf", "19", "-pix_fmt", "yuv420p", str(tail)], check=True)
    clips = OUT / "early-closeup-clips.txt"
    clips.write_text("file early-cleavage-closeup.mp4\nfile later-cleavages-cut.mp4\n"
                     "file cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-early-cleavage-closeup.mp4")], check=True)
    print("Early close-up finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    main(parser.parse_args().preview)
