"""Append a camera pass through the final saved cavity to the high-resolution movie."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageDraw
from scipy.spatial import ConvexHull

import render as base

OUT = Path(__file__).resolve().parent
START, END = 23., 40.
W, H = 1920, 1080


def easing(x):
    x = float(np.clip(x, 0., 1.))
    return x * x * (3. - 2. * x)


def camera_pose(t, radius, center, axis, lateral, up):
    scale = 1.36 * radius
    if t < 29.:
        approach = easing((t - START) / 6.)
        pass_time = 0.
    elif t <= 33.:
        approach = 1.
        pass_time = (t - 29.) / 4.
    else:
        approach = 1. - easing((t - 33.) / 5.6)
        pass_time = 1.

    distance = (10. * scale) * (1. - approach)**3
    angle = .49 * np.sin(.25 * START + 2.3) * .13 * (1. - approach)
    direction = axis * np.cos(angle) + lateral * np.sin(angle)
    dwell = np.sin(np.pi * pass_time)**2
    eye = center * approach + direction * distance + .065 * radius * dwell * lateral
    pan = 1.28 * np.sin(np.pi * pass_time)**2
    look = base.unit(-axis * np.cos(pan) + lateral * np.sin(pan) + .19 * dwell * up)
    focus = (center * approach) * (1. - approach) + approach * (eye + radius * look)
    walk_fov = np.degrees(2. * np.arctan(scale / (10. * scale)))
    fov = walk_fov + (88. - walk_fov) * easing(approach)
    return eye, focus, fov, distance


class FlyThrough:
    def __init__(self, text_free=False):
        frames = json.loads((OUT / "trajectory.json").read_text())["frames"]
        self.frame = frames[-1]
        if len(self.frame["body_ids"]) != 1:
            raise ValueError("The reference endpoint must contain one cavity")
        self.radius = float(np.max(frames[0]["offsets"]))
        # Find a safe interior point in the actual rounded display cavity.
        idx = len(self.frame["labels"])
        surface = base.smooth_mesh.rounded_surface(base.vertices(self.frame, idx), level=4, order=20)
        cavity = ConvexHull(surface[0])
        self.center = surface[0].mean(axis=0)
        self.axis = base.unit(self.center)
        self.up = np.array([0., 0., 1.]) if abs(self.axis[2]) < .92 else np.array([0., 1., 0.])
        self.lateral = base.unit(np.cross(self.up, self.axis))
        equations = cavity.equations
        clearance = float(-(equations[:, :3] @ self.center + equations[:, 3]).max())
        if clearance < .11 * self.radius:
            raise ValueError("Cavity clearance is too small for the interior camera move")
        self.clearance = clearance
        self.text_free = text_free
        self.scene = base.Scene(1.36 * self.radius, 1.5, smooth=True, size=(W, H) if text_free else None)
        self.scene.camera.ParallelProjectionOff()
        self.cache = {}
        self.last_depth = object()
        self.meshes = None

    def image(self, t):
        eye, focus, fov, distance = camera_pose(t, self.radius, self.center, self.axis, self.lateral, self.up)
        inside = distance < .36 * self.clearance
        cut = float(self.center @ self.axis)
        # Open a visual section for the approach. Restore the surrounding
        # full tissue once the camera is comfortably within the cavity.
        retract = easing((t - 37.0) / 2.2)
        depth = None if inside or retract >= 1. else cut + 1.55 * self.radius * retract
        if depth != self.last_depth:
            self.meshes = base.rounded_geometry(self.frame, self.axis, depth, False, self.cache, cell_level=4)
            for mapper, mesh in zip(self.scene.mappers, self.meshes, strict=True):
                mapper.SetInputData(mesh)
            self.last_depth = depth
        # Fade the liquid surface as the camera crosses it so the nearby wall is visible.
        opacity = .74 * easing((distance / self.radius - .75) / 1.65)
        self.scene.actors[1].SetVisibility(opacity > 0.001)
        self.scene.actors[1].GetProperty().SetOpacity(opacity)
        self.scene.camera.SetPosition(*eye)
        self.scene.camera.SetFocalPoint(*focus)
        self.scene.camera.SetViewUp(*self.up)
        self.scene.camera.SetViewAngle(fov)
        self.scene.camera.SetClippingRange(.003 * self.radius, 40. * self.radius)
        view = self.scene.render_rgb()
        if self.text_free:
            return view
        image = Image.new("RGB", (W, H), base.BACKGROUND)
        image.paste(view, (36, 166))
        overlays = Image.new("RGBA", (base.WIDTH, base.HEIGHT))
        if inside:
            ImageDraw.Draw(overlays).rounded_rectangle((38, 117, 210, 151), radius=6, fill=(*base.BACKGROUND, 226))
            story = ("INSIDE THE CAVITY", "Cavity lining", "From inside, the camera looks across the cells lining the cavity.")
        elif t < 29.:
            story = ("APPROACH", "Entering the cavity", "The camera moves through the cutaway into the fluid-filled cavity.")
        elif t < 39.2:
            story = ("PULLBACK", "Leaving the cavity", "The camera pulls back to reveal the surrounding tissue.")
        else:
            story = ("3D SURFACE", "Final tissue", "One cavity is enclosed by tissue with two inherited marker profiles.")
        display_progress = START + (base.DURATION - START) * (t - START) / (END - START)
        base.render_panel(overlays, self.frame, self.frame["t"], display_progress, False, depth is not None,
                          "Final saved geometry  •  Camera fly-through  •  Liquid surface fades for visibility", story=story)
        overlays = overlays.resize((W, H), Image.Resampling.LANCZOS)
        image.paste(overlays, (0, 0), overlays)
        return image


def main(preview, text_free=False, segment_only=False):
    shot = FlyThrough(text_free=text_free)
    if preview:
        for t in (23., 27., 29.5, 31., 35., 39.5):
            shot.image(t).save(OUT / f"flythrough-preview-{t:g}.png")
        shot.scene.window.Finalize()
        return
    extension = OUT / ("cavity-camera-extension-clean.mp4" if text_free else "cavity-camera-extension.mp4")
    args = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
            "-s", f"{W}x{H}", "-r", str(base.FPS), "-i", "-", "-c:v", "libx264", "-threads", "2",
            "-preset", "fast", "-crf", "19", "-pix_fmt", "yuv420p", str(extension)]
    with subprocess.Popen(args, stdin=subprocess.PIPE) as encoder:
        for i in range(round((END - START) * base.FPS)):
            t = START + i / base.FPS
            frame = shot.image(t)
            encoder.stdin.write(frame.tobytes())
            if i % 120 == 0:
                print(f"Rendered camera pass through {t:.1f} s", flush=True)
            if i == (31 - START) * base.FPS:
                frame.save(OUT / ("inside-cavity-clean.png" if text_free else "inside-cavity-preview.png"))
        encoder.stdin.close()
        if encoder.wait():
            raise RuntimeError("Camera segment encoding failed")
    shot.scene.window.Finalize()
    if segment_only:
        return
    if text_free:
        join_clean()
        return
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-t", str(START), "-i",
                    str(OUT / "zygote-to-tissue-high-res.mp4"), "-i", str(extension),
                    "-filter_complex", "[0:v]setsar=1[a];[1:v]setsar=1[b];[a][b]concat=n=2:v=1:a=0",
                    "-c:v", "libx264", "-threads", "4", "-preset", "fast", "-crf", "19",
                    "-pix_fmt", "yuv420p", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-cavity-flythrough.mp4")], check=True)
    print("Fly-through finished", flush=True)


def join_clean():
    clips = OUT / "clean-clips.txt"
    clips.write_text("file zygote-to-tissue-clean-intro.mp4\nfile cavity-camera-extension-clean.mp4\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "1", "-i", str(clips),
                    "-c", "copy", "-movflags", "+faststart",
                    str(OUT / "zygote-to-tissue-cavity-flythrough-clean.mp4")], check=True)
    print("Text-free fly-through finished", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--text-free", action="store_true")
    parser.add_argument("--segment-only", action="store_true")
    parser.add_argument("--join-clean", action="store_true")
    args = parser.parse_args()
    if args.join_clean:
        join_clean()
    else:
        main(args.preview, args.text_free, args.segment_only)
