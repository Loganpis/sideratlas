"""Fixed A0 stellar population projection. All inputs are in the galaxy frame."""

import ctypes as ct

import numpy as np
from scipy.special import ndtr
from PIL import Image, ImageFont, ImageDraw
from functools import lru_cache
from shared import C


H, W = 1920, 1080
V = ct.c_void_p
f = lambda z: np.ascontiguousarray(z, dtype="f")


def call(fun, *a):
    fun(*[x.ctypes.data if x is not None else None for x in a])


def args(cam):
    a, b, r = np.deg2rad(cam[:3])
    return f(
        [
            np.cos(a),
            np.sin(a),
            np.cos(b),
            np.sin(b),
            np.cos(r),
            np.sin(r),
            cam[3],
            *C["center"],
            C["slab"] * 0.5 * C["distance"] / C["dust_distance"],
        ]
    )


@lru_cache(None)
def label():
    out = Image.new("RGBA", (W * 2, 430 * 2))
    draw = ImageDraw.Draw(out)

    def text(t, x, y, size, anchor, bold=False, limit=940):
        path = "fonts/lmroman" + ("12-bold" if bold else "10-regular") + ".otf"
        font = ImageFont.truetype(path, int(2 * size))
        if draw.textlength(t, font) > limit * 2:
            font = ImageFont.truetype(
                path, int(4 * size * limit / draw.textlength(t, font))
            )
        draw.text(
            (2 * x, 2 * y),
            t,
            font=font,
            anchor=anchor,
            fill=(249, 247, 241, 255),
            stroke_width=2,
            stroke_fill=(0, 0, 0, 190),
        )

    text("@sideratlas", 76, 279, 39, "ls")
    text("NO.011", 1004, 279, 30, "rs")
    text("THE SOMBRERO GALAXY", 540, 363, 76, "ms", True, 932)
    return out.resize((1080, 430), Image.Resampling.LANCZOS)


def spectrum():
    lam = np.asarray(C["wavelength_um"])
    temp = np.array(C["temperature_K"])
    b = lam**-3 / np.expm1(14387.77 / (lam * temp[:, None]))
    return f(b / b[:, 1:2])


class Scene:
    def __init__(self):
        self.lib = ct.CDLL("cache/optical.so")
        for name, n in [("project", 7), ("stars", 12), ("film", 4)]:
            fn = getattr(self.lib, name)
            fn.argtypes = [V] * n
            fn.restype = None
        for k, v in np.load("cache/light.npz").items():
            setattr(self, k, v)
        self.c = self.c.astype("i")
        self.column = np.load("cache/column.npy")
        self.color = spectrum()
        self.k = f(C["kappa"])
        self.params = f([*C["shutter"], *C["soft_sigma"], C["point_sigma"]])
        self.grade = f([*C["balance"], C["gain"], C["toe"], C["curve"]])
        self.dot = f(self.point)
        self.soft = f(self.soft)
        self.ax = 32.0 * np.linspace(0, 1, 768) ** 2
        self.X = np.exp(-0.5 * (self.ax[None, :] / self.q[:, 1:2]) ** 2) / (
            np.sqrt(2 * np.pi) * self.q[:, 1:2]
        )

    def grid(self, i, p):
        # Exact projection of each 3D Gaussian and conditional depth distribution given sky Y
        ci, si = p[:2].astype(float)
        a = self.q[:, 1]
        b = self.q[:, 2]
        M = self.q[:, 0].astype(int)
        w = C["phase_carry"] * self.weights[i] + (1 - C["phase_carry"]) * self.weights[
            :240
        ].mean(0)
        sy = np.hypot(ci * a, si * b)
        z = self.ax[:, None] / sy
        amp = np.exp(-0.5 * z * z) * (w / sy / np.sqrt(2 * np.pi))
        mean = -z * si * b * b / sy
        sd = ci * a * b / sy
        front = ndtr((mean - p[-1]) / sd)
        back = ndtr((-p[-1] - mean) / sd)
        coeff = np.stack(
            [amp * front, amp * back, amp * np.maximum(0, 1 - front - back)]
        )
        # Matrix products of separable sky Gaussians, sampled on a quadratic grid.
        fg = np.empty((3, 768, 768, 3), "f")
        for j in range(3):
            fg[j] = np.moveaxis(f(coeff * self.color[M, j]) @ f(self.X), 0, -1)
        return fg

    def expose(self, img, pts, typ=True):
        pixels = np.empty((H, W, 3), "uint8")
        call(self.lib.film, img, pts, self.grade, pixels)
        out = Image.fromarray(pixels)
        if typ:
            out.paste(label(), (0, 0), label())
        return out
