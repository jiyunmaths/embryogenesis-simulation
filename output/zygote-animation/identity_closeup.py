"""Slow the first resolved NANOG-high and GATA6-high profiles in history 1313."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator

import render as base
from early_closeup import CUT_NEW, CUT_OLD, WIDTH, HEIGHT
from smooth_divisions import CleavageRenderer, DISPLAY_TIMES, MODEL_TIMES, easing

OUT = Path(__file__).resolve().parent
FPS = base.FPS
OLD_START, OLD_STOP = 7.75, 10.5
PREFIX = OLD_START + CUT_NEW - CUT_OLD
DURATION = 10.5


class IdentityShot:
    def __init__(self):
        self.frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.renderer = CleavageRenderer(self.frames)
        first_g, orange = self.first_outer_group(-1)
        first_n, teal = self.first_outer_group(1)
        source_g = np.interp(first_g, MODEL_TIMES, DISPLAY_TIMES)
        source_n = np.interp(first_n, MODEL_TIMES, DISPLAY_TIMES)
        self.display = np.array([0., 1.15, 2.1, 3.5, 5.3, 6.5, 8.15, DURATION])
        self.source = np.array([OLD_START, 8.20, source_g, 8.56, source_n, 9.435, 9.965, OLD_STOP])
        self.retime = PchipInterpolator(self.display, self.source)
        self.radius = max(self.frames[0]["offsets"])
        self.axis = base.unit(np.asarray(self.frames[-1]["hints"][-1]))
        self.up = np.array([0., 0., 1.]) if abs(self.axis[2]) < .92 else np.array([0., 1., 0.])
        self.cross = base.unit(np.cross(self.up, self.axis))
        shared = base.unit(orange + teal)
        self.orange_eye = base.unit(shared + .22 * orange)
        self.teal_eye = base.unit(shared + .22 * teal)
        self.colors = self.color_history()
        self.scene = base.Scene(1.36 * self.radius, 1.5, smooth=True, size=(WIDTH, HEIGHT))

    def first_outer_group(self, label):
        frame = next(f for f in self.frames if label in f["labels"])
        points = []
        for i, state in enumerate(frame["labels"]):
            if state != label:
                continue
            vertices = base.vertices(frame, i)
            residual = np.asarray(frame["offsets"]) - vertices @ np.asarray(frame["normals"]).T
            if np.min(residual) < 1e-7:
                points.append(vertices.mean(axis=0))
        if not points:
            raise ValueError("The first marker group has no cell on the tissue surface")
        return frame["t"], base.unit(np.mean(points, axis=0))

    def color_history(self):
        result, previous = [], {}
        for row in self.frames:
            source = float(np.interp(row["t"], MODEL_TIMES, DISPLAY_TIMES))
            if source <= OLD_START:
                onset = -1.
            elif source >= OLD_STOP:
                onset = DURATION - .03
            else:
                # Invert the playback-to-source mapping by bisection so
                # colors start at the saved scoring time.
                low, high = 0., DURATION
                for _ in range(28):
                    midpoint = (low + high) / 2
                    if self.retime(midpoint) < source:
                        low = midpoint
                    else:
                        high = midpoint
                onset = (low + high) / 2
            next_row = {}
            for address, label in zip(row["addresses"], row["labels"], strict=True):
                old_label, prior, started = previous.get(address, previous.get(address[:-1], (0, 0, -1.)))
                next_row[address] = ((label, prior, started) if label == old_label
                                     else (label, old_label, onset))
            result.append(next_row)
            previous = next_row
        return result

    def image(self, t):
        source = float(self.retime(t))
        model_t = float(np.interp(source, DISPLAY_TIMES, MODEL_TIMES))
        idx = int(np.searchsorted(self.renderer.times, model_t))
        frame = self.frames[idx]
        mean = np.mean(frame["signal"])
        reset = easing(t / .95)
        colors = {}
        for address, signal in zip(frame["addresses"], frame["signal"], strict=True):
            label, prior, onset = self.colors[idx][address]
            blend = easing((t - onset) / min(.62, DURATION - onset))
            color = (1. - blend) * np.asarray(base.COLORS[prior]) + blend * np.asarray(base.COLORS[label])
            colors[address] = (1. - reset) * base.signal_color(signal, mean) + reset * color

        angle = .49 * np.sin(.25 * source + 2.3)
        default = self.axis * np.cos(angle) + self.cross * np.sin(angle)
        mix = easing((t - 3.7) / 2.5)
        close = base.unit((1. - mix) * self.orange_eye + mix * self.teal_eye)
        move = easing(t / 1.8) * (1. - easing((t - 7.9) / (DURATION - 7.9)))
        direction = base.unit((1. - move) * default + move * close)
        self.scene.camera.SetParallelScale(self.radius * (1.36 - .22 * move))
        meshes = self.renderer.geometry(idx, source, self.axis, None, False, colors=colors)
        return self.scene.image(meshes, direction, self.up)


def deliver():
    shot = IdentityShot()
    result = OUT / "identity-closeup-shot.mp4"
    with subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                           "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
                           "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast",
                           "-crf", "19", "-pix_fmt", "yuv420p", str(result)], stdin=subprocess.PIPE) as encoder:
        for i in range(round(DURATION * FPS)):
            t = i / FPS
            frame = shot.image(t)
            encoder.stdin.write(frame.tobytes())
            if i % 72 == 0:
                print(f"Rendered identity close-up through {t:.1f} s", flush=True)
            if i == 165:
                frame.save(OUT / "identity-closeup-preview.png")
        shot.scene.window.Finalize()
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Identity close-up encoding failed")

    assemble()


def assemble():
    intro = OUT / "identity-closeup-intro.mp4"
    # Match the other segments' H.264 profile and presentation order.
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(OUT / "tracking-prelude.mp4"),
                    "-t", str(PREFIX), "-c:v", "libx264", "-threads", "4", "-preset", "fast", "-crf", "17",
                    "-pix_fmt", "yuv420p", str(intro)], check=True)
    clips = OUT / "identity-closeup-clips.txt"
    clips.write_text("file identity-closeup-intro.mp4\nfile identity-closeup-shot.mp4\n"
                     "file later-mother-tracking-shot.mp4\nfile pocket-closeup-shot.mp4\n"
                     "file pocket-development-tail.mp4\nfile cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-identity-closeup.mp4")], check=True)
    print("Identity close-up finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--assemble", action="store_true")
    args = parser.parse_args()
    if args.assemble:
        assemble()
    elif args.preview:
        shot = IdentityShot()
        for t in (1.8, 2.75, 3.8, 5.9, 6.8, 7.7, 9.1):
            shot.image(t).resize((576, 324)).save(OUT / f"identity-closeup-check-{t:g}.png")
        shot.scene.window.Finalize()
    else:
        deliver()
