"""Render the rise of local ligand differences before the first marker profiles."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator

import render as base
from early_closeup import CUT_OLD, WIDTH, HEIGHT
from identity_closeup import OLD_START
from smooth_divisions import CleavageRenderer, DISPLAY_TIMES, MODEL_TIMES, easing

OUT = Path(__file__).resolve().parent
FPS = base.FPS
DURATION = 8.
SIGNAL_SPAN = .055


def ligand_color(delta):
    level = np.clip(delta / SIGNAL_SPAN, -1., 1.)
    neutral = np.array([185., 192., 213.])
    extreme = np.array([114., 67., 205.]) if level >= 0 else np.array([232., 238., 252.])
    return neutral + abs(level) * (extreme - neutral)


class SignalShot:
    def __init__(self):
        self.frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.renderer = CleavageRenderer(self.frames)
        self.retime = PchipInterpolator([0., 1.25, 3.2, 5.25, 6.8, DURATION],
                                         [CUT_OLD, 6.11, 6.66, 7.14, 7.51, OLD_START])
        self.radius = max(self.frames[0]["offsets"])
        self.axis = base.unit(np.asarray(self.frames[-1]["hints"][-1]))
        self.up = np.array([0., 0., 1.]) if abs(self.axis[2]) < .92 else np.array([0., 1., 0.])
        self.cross = base.unit(np.cross(self.up, self.axis))
        first = self.renderer.events["0"]
        _, first_axis, _, _ = self.renderer.halves(first)
        side = self.axis - (self.axis @ first_axis) * first_axis
        if np.linalg.norm(side) < 1e-6:
            side = np.cross(first_axis, self.up)
        self.side = base.unit(side)
        self.side_up = base.unit(np.cross(self.side, first_axis))
        if self.side_up @ self.up < 0.:
            self.side_up = -self.side_up
        self.close = self.visible_signal_view()
        self.scene = base.Scene(1.36 * self.radius, 1.5, smooth=True, size=(WIDTH, HEIGHT))

    def visible_signal_view(self):
        # Choose an angle where exposed high- and low-ligand cells both
        # remain visible in the latest pre-identity frames of this shot.
        model_t = float(np.interp(OLD_START, DISPLAY_TIMES, MODEL_TIMES))
        idx = int(np.searchsorted(self.renderer.times, model_t))
        frame = self.frames[idx]
        outward, signal = [], []
        for i, value in enumerate(frame["signal"]):
            points = base.vertices(frame, i)
            gap = np.asarray(frame["offsets"]) - points @ np.asarray(frame["normals"]).T
            if gap.min() < 1e-7:
                outward.append(base.unit(points.mean(axis=0)))
                signal.append(value)
        centered = np.asarray(signal) - np.mean(frame["signal"])
        extremes = np.quantile(centered, [.27, .73])
        rays, _ = base.smooth_mesh.directions(3)
        visibility = np.maximum(rays @ np.asarray(outward).T, 0.)
        low = np.mean(visibility[:, centered <= extremes[0]], axis=1)
        high = np.mean(visibility[:, centered >= extremes[1]], axis=1)
        score = 1.8 * np.minimum(low, high) + .28 * (rays @ self.axis)
        return rays[int(np.argmax(score))]

    def image(self, t):
        source = float(self.retime(t))
        model_t = float(np.interp(source, DISPLAY_TIMES, MODEL_TIMES))
        idx = int(np.searchsorted(self.renderer.times, model_t))
        frame = self.frames[idx]
        if any(frame["labels"]):
            raise ValueError("The signal shot must precede both marker groups")
        old = self.frames[idx - 1]
        sampled = dict(zip(old["addresses"], old["signal"], strict=True))
        fraction = np.clip((model_t - old["t"]) / (frame["t"] - old["t"]), 0., 1.)
        local = np.array([(1. - fraction) * sampled.get(address, sampled.get(address[:-1], value))
                          + fraction * value for address, value in zip(frame["addresses"], frame["signal"], strict=True)])
        baseline_mean = np.mean(frame["signal"])
        mean = local.mean()
        hold = easing(t / 1.1) * (1. - easing((t - 7.30) / (DURATION - 7.30)))
        colors = {a: (1. - hold) * base.signal_color(v, baseline_mean) + hold * ligand_color(s - mean)
                  for a, v, s in zip(frame["addresses"], frame["signal"], local, strict=True)}

        angle = .49 * np.sin(.25 * source + 2.3)
        default = self.axis * np.cos(angle) + self.cross * np.sin(angle)
        turn = easing((source - 3.5) / 7.)
        prior_eye = base.unit((1. - turn) * self.side + turn * default)
        prior_up = base.unit((1. - turn) * self.side_up + turn * self.up)
        finish = easing((t - 6.65) / (DURATION - 6.65))
        baseline = (1. - finish) * prior_eye + finish * default
        view = base.unit((1. - hold) * baseline + hold * self.close)
        up = base.unit((1. - max(hold, finish)) * prior_up + max(hold, finish) * self.up)
        self.scene.camera.SetParallelScale(self.radius * (1.36 - .22 * hold))
        meshes = self.renderer.geometry(idx, source, self.axis, None, False, colors=colors)
        return self.scene.image(meshes, view, up)


def deliver():
    shot = SignalShot()
    result = OUT / "signal-closeup-shot.mp4"
    with subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                           "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
                           "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast",
                           "-crf", "19", "-pix_fmt", "yuv420p", str(result)], stdin=subprocess.PIPE) as encoder:
        for i in range(round(DURATION * FPS)):
            frame = shot.image(i / FPS)
            encoder.stdin.write(frame.tobytes())
            if i == 158:
                frame.save(OUT / "signal-closeup-preview.png")
            if i % 72 == 0:
                print(f"Rendered signal close-up through {i / FPS:.1f} s", flush=True)
        shot.scene.window.Finalize()
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Signal close-up encoding failed")
    clips = OUT / "signal-closeup-clips.txt"
    clips.write_text("file early-cleavage-closeup.mp4\nfile signal-closeup-shot.mp4\n"
                     "file identity-closeup-shot.mp4\nfile later-mother-tracking-shot.mp4\n"
                     "file pocket-closeup-shot.mp4\nfile pocket-development-tail.mp4\n"
                     "file cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-slow-signaling.mp4")], check=True)
    print("Signal close-up finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    if parser.parse_args().preview:
        shot = SignalShot()
        for t in (0.4, 2., 3.5, 5.25, 6.6, 7.5):
            shot.image(t).resize((576, 324)).save(OUT / f"signal-shot-check-{t:g}.png")
        shot.scene.window.Finalize()
    else:
        deliver()
