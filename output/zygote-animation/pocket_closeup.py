"""Slow and follow the first resolved fluid pocket in the saved reference."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator

import render as base
from flythrough import START as FLY_START
from smooth_divisions import CleavageRenderer, DISPLAY_TIMES, MODEL_TIMES, easing

OUT = Path(__file__).resolve().parent
FPS = base.FPS
WIDTH, HEIGHT = 1920, 1080
OLD_START, OLD_STOP = 13.5, 18.5
DURATION = 10.5


class PocketShot:
    def __init__(self):
        self.frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.renderer = CleavageRenderer(self.frames)
        self.radius = max(self.frames[0]["offsets"])
        last_cavity = np.asarray(self.frames[-1]["hints"][-1])
        self.axis = base.unit(last_cavity)
        self.up = np.array([0., 0., 1.]) if abs(self.axis[2]) < .92 else np.array([0., 1., 0.])
        self.cross = base.unit(np.cross(self.up, self.axis))
        self.depth = float(last_cavity @ self.axis)
        self.first = next(x for x in self.frames if x["body_ids"])
        self.first_wet = next(x for x in self.frames if x["water_pl"] > 0.)
        self.pocket_id = self.first["body_ids"][0]
        self.first_center = np.asarray(self.first["hints"][len(self.first["labels"])])
        self.close_axis = base.unit(self.first_center)
        lateral = base.unit(np.cross(self.up, self.close_axis))
        self.close_eye = base.unit(self.close_axis + .20 * lateral)
        centers, times = [], []
        for x in self.frames:
            if self.pocket_id not in x["body_ids"]:
                continue
            i = len(x["labels"]) + x["body_ids"].index(self.pocket_id)
            centers.append(x["hints"][i])
            times.append(x["t"])
        self.centers = PchipInterpolator(times, centers, axis=0, extrapolate=False)
        open_source = float(np.interp(self.first["t"], MODEL_TIMES, DISPLAY_TIMES))
        self.retime = PchipInterpolator([0., 1.4, 2.2, 4.35, 5.8, 7.4, 9.1, DURATION],
                                         [OLD_START, 13.78, open_source, 14.325, 15.075, 16.2, 17.5, OLD_STOP])
        self.scene = base.Scene(1.36 * self.radius, 1.5, smooth=True, size=(WIDTH, HEIGHT))

    def interpolated_pocket(self, idx, model_t):
        current = self.frames[idx]
        if self.pocket_id not in current["body_ids"]:
            return None
        i = len(current["labels"]) + current["body_ids"].index(self.pocket_id)
        p, normals, faces = self.renderer.surfaces(idx)[i]
        old = self.frames[idx - 1]
        weight = float(np.clip((model_t - old["t"]) / (current["t"] - old["t"]), 0., 1.))
        if self.pocket_id in old["body_ids"]:
            j = len(old["labels"]) + old["body_ids"].index(self.pocket_id)
            previous, old_normals, _ = self.renderer.surfaces(idx - 1)[j]
            p = (1. - weight) * previous + weight * p
            normals = base.smooth_mesh.normalized((1. - weight) * old_normals + weight * normals)
        else:
            # The lens amount was saved one frame before a resolved cavity
            # mesh existed. Grow that mesh from its recorded lens volume.
            previous_water = max(old["water_pl"], 0.)
            water = (1. - weight) * previous_water + weight * current["water_pl"]
            p = self.first_center + np.cbrt(water / current["water_pl"]) * (p - self.first_center)
        return {self.pocket_id: (p, normals, faces)}

    def image(self, t):
        source = float(self.retime(t))
        model_t = float(np.interp(source, DISPLAY_TIMES, MODEL_TIMES))
        idx = int(np.searchsorted(self.renderer.times, model_t))
        frame = self.frames[idx]
        tracking = easing(t / 1.65) * (1. - easing((t - 7.0) / (DURATION - 7.0)))
        target = self.centers(max(model_t, self.first["t"]))
        if not np.isfinite(target).all():
            raise ValueError("The tracked pocket disappeared before the end of the shot")
        opening = np.clip((source - 15.4) / 2.3, 0., 1.)
        angle = .49 * np.sin(.25 * source + 2.3) * (1. - .87 * opening)
        original_eye = self.axis * np.cos(angle) + self.cross * np.sin(angle)
        eye = base.unit((1. - tracking) * original_eye + tracking * self.close_eye)
        cut = base.unit((1. - tracking) * self.axis + tracking * self.close_axis)
        default_depth = (1. - opening) * 1.3 * self.radius + opening * self.depth
        close_depth = float(target @ cut) + .025 * self.radius
        depth = (1. - tracking) * default_depth + tracking * close_depth
        if opening == 0. and tracking == 0.:
            depth = None
        radius_factor = .24 + .46 * easing((model_t - self.first["t"]) / 6.5)
        scale = self.radius * ((1. - tracking) * 1.36 + tracking * radius_factor)
        focus = tracking * target
        meshes = self.renderer.geometry(idx, source, cut, depth, False,
                                        body_surfaces=self.interpolated_pocket(idx, model_t))
        self.scene.actors[1].GetProperty().SetOpacity(.74 + .16 * tracking)
        for mapper, mesh in zip(self.scene.mappers, meshes, strict=True):
            mapper.SetInputData(mesh)
        self.scene.camera.SetParallelScale(scale)
        self.scene.camera.SetPosition(*(focus + 12. * self.radius * eye))
        self.scene.camera.SetFocalPoint(*focus)
        self.scene.camera.SetViewUp(*self.up)
        self.scene.renderer.ResetCameraClippingRange()
        return self.scene.render_rgb()


def deliver():
    shot = PocketShot()
    result = OUT / "pocket-closeup-shot.mp4"
    with subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
                           "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
                           "-i", "-", "-c:v", "libx264", "-threads", "2", "-preset", "fast",
                           "-crf", "19", "-pix_fmt", "yuv420p", str(result)], stdin=subprocess.PIPE) as encoder:
        for i in range(round(DURATION * FPS)):
            t = i / FPS
            frame = shot.image(t)
            encoder.stdin.write(frame.tobytes())
            if i % 72 == 0:
                print(f"Rendered pocket close-up through {t:.1f} s", flush=True)
            if i == 106:
                frame.save(OUT / "pocket-closeup-preview.png")
        shot.scene.window.Finalize()
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Pocket close-up encoding failed")
    late = OUT / "pocket-development-tail.mp4"
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-ss", str(OLD_STOP), "-i",
                    str(OUT / "smooth-division-intro.mp4"), "-t", str(FLY_START - OLD_STOP),
                    "-c:v", "libx264", "-threads", "4", "-preset", "fast", "-crf", "19",
                    "-pix_fmt", "yuv420p", str(late)], check=True)
    clips = OUT / "pocket-closeup-clips.txt"
    clips.write_text("file tracking-prelude.mp4\nfile later-mother-tracking-shot.mp4\n"
                     "file pocket-closeup-shot.mp4\nfile pocket-development-tail.mp4\n"
                     "file cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-pocket-closeup.mp4")], check=True)
    print("Pocket close-up finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    if parser.parse_args().preview:
        shot = PocketShot()
        for t in (1.5, 2.05, 2.3, 3.3, 4.4, 6., 8., 10.5):
            shot.image(t).resize((576, 324)).save(OUT / f"pocket-closeup-check-{t:g}.png")
        shot.scene.window.Finalize()
    else:
        deliver()
