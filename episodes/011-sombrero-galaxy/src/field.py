"""Initialize the circular transport and check annular mass and periodic rays."""

from shared import *
from render import args, f, call
from light import dust
import ctypes as ct

t0 = time.monotonic()
print(dust())
view = np.array([48, 0, -45, 56], float)  # probe at zero azimuth
lib = ct.CDLL("cache/radial.so")
lib.radial.argtypes = [ct.c_double, ct.c_void_p, ct.c_void_p]
lib.radial.restype = ct.c_double
g = model["tbl"]
assert g.flags.c_contiguous


def force(r):
    e = np.zeros(1)
    return lib.radial(r, g.ctypes.data, e.ctypes.data)


def omega(r):
    return np.sqrt(-force(r) / r) / 977.79222168


rr = np.arange(16001) * 0.001
om = np.array([omega(r) for r in rr[1:]])
om = np.r_[om[0], om]
assert np.isfinite(om).all()
np.save("cache/omega.npy", om)
rows = []
for r in [
    2.5,
    4.5,
    6.1 * 9.55 / 9.2,
    6.5,
    6.85 * 9.55 / 9.2,
    7.9 * 9.55 / 9.2,
    8.5,
    8.75 * 9.55 / 9.2,
    10.0,
]:
    w = omega(r)
    rows.append(
        dict(
            R=r,
            v=w * r * 977.79222168,
            omega=w,
            period=2 * np.pi / w,
            deg40=np.rad2deg(40 * w),
            deg120=np.rad2deg(120 * w),
        )
    )
table("force", rows)
print(rows)
# Exact periodic azimuthal overlap from initial cell averages at every radius.
d = np.load("cache/column.npy")
assert np.array_equal(d[:, 0], d[:, -1])
assert sha(d) == reference["disk_hash"]
v = d[:, :4096].astype(float)
den = 1.98847e33 / (3.085677581e21**2)
r = rr[::10]
w = om[::10]


def mass(a):
    return np.trapz(2 * np.pi * r * a.mean(1), r) / den


def pattern(a):
    return np.trapz(2 * np.pi * r * abs(a - a.mean(1, keepdims=True)).mean(1), r) / den


def amp(a):
    spec = np.fft.rfft(a, axis=1)[:, :3]
    return np.trapz(2 * np.pi * r[:, None] * abs(spec), r, axis=0)[1:] / np.trapz(
        2 * np.pi * r * a.mean(1) * 4096, r
    )


def shift(a, ph):
    # Positive rotation moves material to increasing azimuth. Periodic, no radial exchange.
    i = np.floor(ph).astype(int)
    b = ph - i
    o = np.empty_like(a)
    for k in range(len(r)):
        x = np.roll(a[k], i[k])
        o[k] = (1 - b[k]) * x + b[k] * np.roll(x, 1)
    return o


def variant(a):
    return np.trapz(r * ((a - a.mean(1, keepdims=True)) ** 2).mean(1), r)


m = mass(v)
var = variant(v)
p0 = pattern(v) / (2 * m)
mm = amp(v)
cases = []
for t in np.arange(0.0, 161.0, 5.0):
    ph = t * w * 4096 / (2 * np.pi)
    vt = shift(v, ph)
    ringErr = max(abs(vt.sum(1) / v.sum(1) - 1))
    # Reverse a re-binned finite-volume map once. The production renderer avoids this extra projection.
    rev = shift(vt, -ph)
    cases.append(
        dict(
            t=t,
            mass=mass(vt),
            rel=abs(mass(vt) / m - 1),
            ring=ringErr,
            minimum=vt.min(),
            variance_loss=1 - variant(vt) / var,
            return_L1=np.trapz(r * abs(rev - v).mean(1), r)
            / np.trapz(r * v.mean(1), r),
            seam_equal=bool(
                np.allclose(
                    vt[:, 0],
                    (1 - np.mod(ph, 1))
                    * v[np.arange(len(r)), (-np.floor(ph).astype(int)) % 4096]
                    + np.mod(ph, 1)
                    * v[np.arange(len(r)), (-np.floor(ph).astype(int) - 1) % 4096],
                    rtol=1.0e-12,
                    atol=0.0,
                )
            ),
        )
    )
    assert cases[-1]["seam_equal"] and cases[-1]["minimum"] >= 0 and ringErr < 1e-12
    if t == 40:
        for i in [633, 820, 908]:
            cc = np.fft.irfft(np.conjugate(np.fft.rfft(v[i])) * np.fft.rfft(vt[i]))
            print("lag", r[i], ph[i], cc.argmax())
            assert abs(cc.argmax() - ph[i]) <= 0.51
table("mass", cases)
# Probe the production C++ bilinear sampler against independent double precision index arithmetic.
a = ct.CDLL("cache/optical.so")
a.set_omega.argtypes = [ct.c_void_p]
a.set_omega.restype = None
call(a.set_omega, f(om))
a.probe.argtypes = [ct.c_void_p] * 4 + [ct.c_int]
a.probe.restype = None
rng = np.random.default_rng(11603)
R = rng.uniform(5.5, 10, 75000)
th = rng.uniform(-np.pi, np.pi, len(R))
xy = f(np.stack([R * np.cos(th), R * np.sin(th)], 1))
angles = np.arctan2(xy[:, 1].astype(float), xy[:, 0])
R = np.linalg.norm(xy.astype(float), axis=1)
from scipy.ndimage import map_coordinates

probe = []
for t in np.arange(0.0, 161.0, 10.0):
    q = f(np.r_[args(view), t])
    out = np.zeros(len(R), "f")
    a.probe(q.ctypes.data, d.ctypes.data, xy.ctypes.data, out.ctypes.data, len(R))
    b = (angles - np.interp(R, rr, om) * t) * 4096 / (2 * np.pi)
    ref = map_coordinates(v, [R * 100, b % 4096], order=1, mode="grid-wrap")
    et = abs(out - ref) / ref
    probe.append(
        dict(
            t=t,
            p50=np.median(et),
            p99=np.percentile(et, 99),
            max=et.max(),
            mean_abs_V=np.mean(
                abs(np.exp(-C["kappa"][1] * out) - np.exp(-C["kappa"][1] * ref))
            ),
        )
    )
table("ray_test", probe)
# Midpoint test of speed table against the smooth acceleration itself.
mid = np.arange(5.5005, 10, 0.001)
w0 = np.array([omega(j) for j in mid])
bias = max(abs(np.interp(mid, rr, om) - w0) * 160 * 4096 / (2 * np.pi))
results = dict(
    mass=m,
    asymmetric_fraction=p0,
    m1=mm[0],
    m2=mm[1],
    speed_table_max_bin=bias,
    probe=probe[-1],
    mass_test=cases[-1],
    runtime=time.monotonic() - t0,
    peak_MiB=resource.getrusage(0).ru_maxrss / 2**20,
)
save("diagnostics/dust.json", results)
print(results)
