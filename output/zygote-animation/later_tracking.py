"""Follow a surface mother through cleavage in the crowded reference tissue."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator

import render as base
from early_closeup import CUT_NEW, CUT_OLD, WIDTH, HEIGHT
from smooth_divisions import CleavageRenderer, DISPLAY_TIMES, MODEL_TIMES, easing
from flythrough import START as FLYTHROUGH_START

OUT = Path(__file__).resolve().parent
FPS = base.FPS
OLD_START, OLD_STOP = 10.5, 13.5
DURATION = 9.5
MOTHER = "010000"


class TrackingShot:
    def __init__(self):
        self.frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.renderer = CleavageRenderer(self.frames)
        self.event = self.renderer.events[MOTHER + "0"]
        self.children = (MOTHER + "0", MOTHER + "1")
        event = self.event
        self.retime = PchipInterpolator(
            [0., 1.05, 2.1, 2.45, 3.15, 4., 6.35, 7., 8.8, DURATION],
            [OLD_START, 11.082, 11.54, 11.79, 12.024, event.start,
             event.start + event.duration, 12.86, 13.32, OLD_STOP],
        )
        self.radius = max(self.frames[0]["offsets"])
        self.axis = base.unit(np.asarray(self.frames[-1]["hints"][-1]))
        self.up = np.array([0., 0., 1.]) if abs(self.axis[2]) < .92 else np.array([0., 1., 0.])
        self.cross = base.unit(np.cross(self.up, self.axis))
        _, self.cleavage, _, _ = self.renderer.halves(event)
        centers, times = [], []
        for frame, index in zip(self.frames, self.renderer.indices, strict=True):
            hints = np.asarray(frame["hints"])
            if all(a in index for a in self.children):
                target = hints[[index[a] for a in self.children]].mean(axis=0)
            else:
                ancestor = MOTHER
                while ancestor and ancestor not in index:
                    ancestor = ancestor[:-1]
                if ancestor not in index:
                    continue
                target = hints[index[ancestor]]
            centers.append(target)
            times.append(frame["t"])
        self.centers = PchipInterpolator(times, centers, axis=0)
        self.scene = base.Scene(1.36 * self.radius, 1.5, smooth=True, size=(WIDTH, HEIGHT))

    def image(self, t):
        source = float(self.retime(t))
        model_t = float(np.interp(source, DISPLAY_TIMES, MODEL_TIMES))
        idx = int(np.searchsorted(self.renderer.times, model_t))
        tracking = easing((t - .10) / 2.9) * (1. - easing((t - 7.05) / (DURATION - 7.05)))
        angle = .49 * np.sin(.25 * source + 2.3)
        standard = self.axis * np.cos(angle) + self.cross * np.sin(angle)
        focal = self.centers(model_t)
        outward = base.unit(focal)
        # Look at the surface roughly along its outward normal, adjusted to
        # put the cleavage axis in the image plane.
        close = base.unit(outward - (outward @ self.cleavage) * self.cleavage)
        screen_up = base.unit(np.cross(close, self.cleavage))
        if screen_up @ self.up < 0.:
            screen_up = -screen_up
        eye = base.unit((1. - tracking) * standard + tracking * close)
        up = base.unit((1. - tracking) * self.up + tracking * screen_up)
        scale = self.radius * (1.36 * (1. - tracking) + .43 * tracking)
        target = tracking * focal
        self.scene.camera.SetParallelScale(scale)
        for mapper, mesh in zip(self.scene.mappers, self.renderer.geometry(idx, source, self.axis, None, False), strict=True):
            mapper.SetInputData(mesh)
        self.scene.camera.SetPosition(*(target + 12. * self.radius * eye))
        self.scene.camera.SetFocalPoint(*target)
        self.scene.camera.SetViewUp(*up)
        self.scene.renderer.ResetCameraClippingRange()
        return self.scene.render_rgb()


def deliver():
    result = OUT / "later-mother-tracking-shot.mp4"
    with subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                           "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
                           "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast",
                           "-crf", "19", "-pix_fmt", "yuv420p", str(result)], stdin=subprocess.PIPE) as encoder:
        shot = TrackingShot()
        for i in range(round(DURATION * FPS)):
            t = i / FPS
            frame = shot.image(t)
            encoder.stdin.write(frame.tobytes())
            if i in (0, 72, 144, 216):
                print(f"Rendered tracking shot through {t:.1f} s", flush=True)
            if i == 124:
                frame.save(OUT / "later-mother-tracking-preview.png")
        shot.scene.window.Finalize()
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Tracking shot encoding failed")

    prior = OUT / "zygote-to-tissue-early-cleavage-closeup.mp4"
    prefix = OUT / "tracking-prelude.mp4"
    post = OUT / "tracking-development-tail.mp4"
    encode = ["-c:v", "libx264", "-threads", "4", "-preset", "fast", "-crf", "19", "-pix_fmt", "yuv420p"]
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(prior),
                    "-t", str(OLD_START + CUT_NEW - CUT_OLD), *encode, str(prefix)], check=True)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-ss", str(OLD_STOP),
                    "-i", str(OUT / "smooth-division-intro.mp4"),
                    "-t", str(FLYTHROUGH_START - OLD_STOP), *encode, str(post)], check=True)
    clips = OUT / "later-tracking-clips.txt"
    clips.write_text("file tracking-prelude.mp4\nfile later-mother-tracking-shot.mp4\n"
                     "file tracking-development-tail.mp4\nfile cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-later-mother-tracking.mp4")], check=True)
    print("Later tracking finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    if parser.parse_args().preview:
        seq = TrackingShot()
        for t in (3.6, 4.4, 4.9, 5.4, 5.9, 6.45):
            seq.image(t).resize((576, 324)).save(OUT / f"later-tracking-check-{t:g}.png")
        seq.scene.window.Finalize()
    else:
        deliver()
