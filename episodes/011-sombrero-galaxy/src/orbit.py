"""Project each exposure along the instantaneous 3D line of sight."""

from shared import *
from render import Scene, args, f, call
from integrator import drift, snapshot
from threading import local
import ctypes as ct

states = rec("diagnostics/invariants.csv")
expected = rec("diagnostics/positions.csv")
opts = C
N = settings["frames"]
step = settings["turn_deg"] / N
inc = settings["inclination_deg"]
roll = settings["roll_deg"]
scale = settings["scale_px_kpc"]
dist = settings["distance_kpc"]
assert dist == C["distance"] * 1000


def eye(j):
    angle = np.deg2rad(settings["first_az_deg"] + step * j)
    i = np.deg2rad(inc)
    return dist * np.array(
        [-np.sin(i) * np.sin(angle), np.sin(i) * np.cos(angle), np.cos(i)]
    )


def camera(j):
    # The projector consumes viewing angles; construct them from a Cartesian look-at.
    n = eye(j)
    a = np.degrees(np.arctan2(-n[0], n[1]))
    a += 360 * round((settings["first_az_deg"] + step * j - a) / 360)
    return np.array([inc, a, roll, scale])


def independent(x, j):
    n = eye(j) / dist
    right = np.cross(n, [0.0, 0.0, 1.0])
    right /= np.linalg.norm(right)
    down = np.cross(n, right)
    c = np.cos(np.deg2rad(roll))
    s = np.sin(np.deg2rad(roll))
    axes = np.stack([c * right + s * down, c * down - s * right])
    return np.asarray(x) @ axes.T * scale + np.asarray(C["center"])


off = np.arange(-2, 3) * 0.2


def clock(i, o=0):
    return (i + 0.5 + o) / 6


def pose(i, o=0, fixed=None, freeze=False):
    return f(
        np.r_[
            args(camera(i + o) if fixed is None else fixed),
            0.0 if freeze else clock(i, o),
        ]
    )


def moments():
    m = np.dot(opts["weights"], off**2)
    b = np.sqrt(np.dot(opts["weights"], off**4) / m)
    a = m / b**2 / 2
    return [(-b, a), (0.0, 1.0 - 2 * a), (b, a)]


def motion(points):
    return list(zip(off, opts["weights"])) if points == 5 else moments()


class Orbit(Scene):
    def __init__(self):
        super().__init__()
        self.storage = local()
        self.block = None
        disk = self.c == 0
        self.dot = f(self.point * (~disk))
        self.ddot = f(self.point * disk)
        self.dp = f([*C["weights"], *C["soft_sigma"], C["disk_sigma"]])
        self.ds = np.zeros_like(self.soft)
        self.lib.set_omega.restype = None
        self.lib.set_omega.argtypes = [ct.c_void_p]
        call(self.lib.set_omega, f(np.load("cache/omega.npy")))

    def use(self, b):
        if self.block == b:
            return
        y = np.load(f"cache/part{b}.npy")
        if b > 0:
            assert sha(y) == states[b - 1]["state"]
        self.seq = drift(y)
        assert sha(y) == states[b]["state"]
        self.block = b

    def frame(self, i):
        assert self.block == i // 30
        a = snapshot(self.seq, i % 30)
        assert sha(a) == expected[i]["sha"]
        return a

    def grid(self, i, p):
        # The analytic axisymmetric diffuse grid depends on frame and inclination
        # only. Share it inside this exposure. Dust and stars use every new pose.
        memo = self.storage
        if getattr(memo, "i", None) != i:
            memo.value = super().grid(i, p)
            memo.i = i
        return memo.value

    def image(
        self, i, fixed=None, freeze=False, check=False, points=5, typ=True, nodust=False
    ):
        poses = f([pose(i, k, fixed, freeze) for k in off])
        column = self.column if not nodust else np.zeros_like(self.column)
        img = np.zeros((1920, 1080, 3), "f")
        pts = np.zeros_like(img)
        trans = np.empty((1920, 1080), "f") if check else None
        trace = np.empty((5, 64000, 3)) if check else None
        buf = np.empty_like(img)
        stationary = np.array_equal(poses[0, :10], poses[-1, :10])
        g0 = self.grid(i, poses[2, :10]) if stationary else None
        for v, w in [(0, 1)] if stationary and (freeze or nodust) else motion(points):
            p = pose(i, v, fixed, freeze)
            g = g0 if stationary else self.grid(i, p[:10])
            call(
                self.lib.project,
                p,
                g,
                column,
                self.k,
                buf,
                trans if v == 0 else None,
                None,
            )
            img += buf * w
        x = self.frame(i)
        call(
            self.lib.stars,
            poses,
            column,
            self.k,
            x,
            self.c,
            self.color,
            self.params,
            self.dot,
            self.soft,
            img,
            pts,
            trace,
        )
        call(
            self.lib.stars,
            poses,
            column,
            self.k,
            x,
            self.c,
            self.color,
            self.dp,
            self.ddot,
            self.ds,
            img,
            pts,
            None,
        )
        out = self.expose(img, pts, typ)
        if check:
            return out, dict(img=img, pts=pts, T=trans, xy=trace)
        return out
