"""Use one camera to connect local ligand levels to subsequent marker profiles."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

import render as base
from early_closeup import CUT_NEW, CUT_OLD, WIDTH, HEIGHT
from signal_closeup import DURATION as SIGNAL_DURATION, ligand_color
from identity_closeup import DURATION as IDENTITY_DURATION, OLD_START, OLD_STOP
from smooth_divisions import CleavageRenderer, DISPLAY_TIMES, MODEL_TIMES, easing

OUT = Path(__file__).resolve().parent
FPS = base.FPS
DURATION = SIGNAL_DURATION + IDENTITY_DURATION
TRACKED = ("01111", "11010")


class ContinuousShot:
    def __init__(self):
        self.frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.renderer = CleavageRenderer(self.frames)
        first_g, first_n = [next(f["t"] for f in self.frames if k in f["labels"]) for k in (-1, 1)]
        self.signal_retime = PchipInterpolator([0., 1.25, 3.2, 5.25, 6.8, SIGNAL_DURATION],
                                                [CUT_OLD, 6.11, 6.66, 7.14, 7.51, OLD_START])
        source_g, source_n = np.interp([first_g, first_n], MODEL_TIMES, DISPLAY_TIMES)
        self.identity_retime = PchipInterpolator(
            [0., 1.15, 2.1, 3.5, 5.3, 6.5, 8.15, IDENTITY_DURATION],
            [OLD_START, 8.20, source_g, 8.56, source_n, 9.435, 9.965, OLD_STOP])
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

        flanking = np.array([self.centers(f) for f in self.frames])
        times = np.array([f["t"] for f in self.frames])
        outward = base.unit(flanking[(times >= 8.25) & (times <= 11.625)].mean(axis=0))
        self.close_eye = base.unit(outward.sum(axis=0))
        separator = outward[1] - outward[0]
        self.close_up = base.unit(np.cross(self.close_eye, separator))
        if self.close_up @ self.up < 0.:
            self.close_up = -self.close_up
        self.center = PchipInterpolator(times, flanking.mean(axis=1), axis=0)
        self.colors = self.color_history()
        self.scene = base.Scene(1.36 * self.radius, 1.5, smooth=True, size=(WIDTH, HEIGHT))

    def centers(self, frame):
        points = np.asarray(frame["hints"][:len(frame["addresses"])])
        pairs = []
        for target in TRACKED:
            related = [i for i, a in enumerate(frame["addresses"]) if target.startswith(a) or a.startswith(target)]
            if not related:
                raise ValueError(f"No matching lineage for {target} at t={frame['t']}")
            pairs.append(points[related].mean(axis=0))
        return pairs

    def color_history(self):
        previous, result = {}, []
        for frame in self.frames:
            source = float(np.interp(frame["t"], MODEL_TIMES, DISPLAY_TIMES))
            if source < OLD_START:
                onset = -1.
            elif source >= OLD_STOP:
                onset = DURATION - .035
            else:
                onset = SIGNAL_DURATION + brentq(lambda t: self.identity_retime(t) - source, 0., IDENTITY_DURATION)
            colors = {}
            for address, label in zip(frame["addresses"], frame["labels"], strict=True):
                former = previous.get(address, previous.get(address[:-1], (0, 0, -1.)))
                colors[address] = former if label == former[0] else (label, former[0], onset)
            result.append(colors)
            previous = colors
        return result

    def image(self, t):
        source = float(self.signal_retime(t) if t < SIGNAL_DURATION
                       else self.identity_retime(t - SIGNAL_DURATION))
        model_t = float(np.interp(source, DISPLAY_TIMES, MODEL_TIMES))
        idx = int(np.searchsorted(self.renderer.times, model_t))
        frame = self.frames[idx]
        old = self.frames[idx - 1]
        prior_signal = dict(zip(old["addresses"], old["signal"], strict=True))
        fraction = np.clip((model_t - old["t"]) / (frame["t"] - old["t"]), 0., 1.)
        local = np.array([(1. - fraction) * prior_signal.get(a, prior_signal.get(a[:-1], v)) + fraction * v
                          for a, v in zip(frame["addresses"], frame["signal"], strict=True)])
        mean = local.mean()
        sampled_mean = np.mean(frame["signal"])
        enter_palette = easing(t / 1.1)
        to_gray = easing((t - 13.55) / 4.3)
        colors = {}
        for a, sample, signal in zip(frame["addresses"], frame["signal"], local, strict=True):
            label, former, onset = self.colors[idx][a]
            signal_rgb = (1. - enter_palette) * base.signal_color(sample, sampled_mean) + enter_palette * ligand_color(signal - mean)
            undecided = (1. - to_gray) * signal_rgb + to_gray * np.asarray(base.COLORS[0])
            old_rgb = np.asarray(base.COLORS[former]) if former else undecided
            new_rgb = np.asarray(base.COLORS[label]) if label else undecided
            progress = easing((t - onset) / min(.66, DURATION - onset))
            colors[a] = (1. - progress) * old_rgb + progress * new_rgb

        angle = .49 * np.sin(.25 * source + 2.3)
        default = self.axis * np.cos(angle) + self.cross * np.sin(angle)
        preamble = easing((source - 3.5) / 7.)
        base_eye = (1. - preamble) * self.side + preamble * default
        base_up = (1. - preamble) * self.side_up + preamble * self.up
        lock = easing(t / 3.05) * (1. - easing((t - 15.5) / (DURATION - 15.5)))
        view = base.unit((1. - lock) * base_eye + lock * self.close_eye)
        up = base.unit((1. - lock) * base_up + lock * self.close_up)
        focus = .23 * lock * self.center(model_t)
        self.scene.camera.SetParallelScale(self.radius * (1.36 - .15 * lock))
        for mapper, mesh in zip(self.scene.mappers, self.renderer.geometry(idx, source, self.axis, None, False,
                                                                          colors=colors), strict=True):
            mapper.SetInputData(mesh)
        self.scene.camera.SetPosition(*(focus + 12. * self.radius * view))
        self.scene.camera.SetFocalPoint(*focus)
        self.scene.camera.SetViewUp(*up)
        self.scene.renderer.ResetCameraClippingRange()
        return self.scene.render_rgb()


def deliver():
    shot = ContinuousShot()
    result = OUT / "continuous-signal-identity-shot.mp4"
    with subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                           "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
                           "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast",
                           "-crf", "19", "-pix_fmt", "yuv420p", str(result)], stdin=subprocess.PIPE) as encoder:
        for i in range(round(DURATION * FPS)):
            frame = shot.image(i / FPS)
            encoder.stdin.write(frame.tobytes())
            if i % 96 == 0:
                print(f"Rendered continuous shot through {i / FPS:.1f} s", flush=True)
            if i in (210, 276, 341):
                frame.save(OUT / f"continuous-signal-identity-frame-{i}.png")
        shot.scene.window.Finalize()
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Continuous shot encoding failed")
    clips = OUT / "continuous-identity-clips.txt"
    clips.write_text("file early-cleavage-closeup.mp4\nfile continuous-signal-identity-shot.mp4\n"
                     "file later-mother-tracking-shot.mp4\nfile pocket-closeup-shot.mp4\n"
                     "file pocket-development-tail.mp4\nfile cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-continuous-identity.mp4")], check=True)
    print("Continuous identity shot finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    if parser.parse_args().preview:
        shot = ContinuousShot()
        for t in (6.8, 8.75, 10.7, 11.5, 13.55, 14.35, 16.8, DURATION):
            shot.image(t).resize((576, 324)).save(OUT / f"continuous-identity-check-{t:g}.png")
        shot.scene.window.Finalize()
    else:
        deliver()
