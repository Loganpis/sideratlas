"""Staggered population fit, point-light allocation and seeded dust column."""

from shared import *
from scipy.special import erf
from scipy.ndimage import gaussian_filter

pi = np.pi


def em(basis):
    # Basis carries the three-dimensional volume normalization. Solve for nonnegative weights.
    n = basis.shape[1]
    w = np.ones(n) / n
    for k in range(240):
        u = w * (basis.T @ (1 / (basis @ w))) / len(basis)
        w = u / u.sum()
    return w


def templates(j):
    if j in [1, 2]:
        sigma = np.geomspace(0.004, 8, 15) if j == 1 else np.geomspace(0.15, 26, 12)
        i = np.deg2rad(84)
        q = np.sqrt((([0, 0.54, 0.72, 0][j]) ** 2 - np.cos(i) ** 2) / np.sin(i) ** 2)
        return sigma, sigma * q
    f = 1 if j == 0 else 0.10
    sig = np.geomspace(0.058, 9.3, 11) * f
    z = np.array([0.41, 0.63, 0.94, 1.44]) * (1 if j == 0 else 0.8 / 17)
    return np.repeat(sig, len(z)), np.tile(z, len(sig))


def density(r2, z2, s, h):
    a = -0.5 * (r2[:, None] / s**2 + z2[:, None] / h**2) - np.log(s * s * h)
    return np.exp(a - a.max(axis=1, keepdims=True))


def dust():
    t = time.perf_counter()
    a = C["distance"] / C["dust_distance"]
    dr = 0.010
    r = np.arange(1601) * dr
    v = C["inner_mass"] / (2 * pi * 2**2) * np.exp(-r / a / 2)
    ring = r * 0
    for R, s, m in C["annuli"]:
        area = (
            2
            * pi
            * (
                s * s * np.exp(-0.5 * (R / s) ** 2)
                + R * s * np.sqrt(pi / 2) * (1 + erf(R / s / np.sqrt(2)))
            )
        )
        ring += C["ring_mass"] * m / area * np.exp(-0.5 * ((r / a - R) / s) ** 2)
    # A fixed, correlated lognormal column contrast conditioned on radius. No flow is inferred.
    N = 4096
    rng = np.random.default_rng(C["dust_seed"])
    g = np.zeros((len(r), N), dtype="f")
    for f, sd in zip(C["clumping"], [1.1, 3.8, 11.0, 28.0]):
        w = gaussian_filter(
            rng.standard_normal(g.shape, dtype="f"),
            (sd, sd * 1.14),
            mode=("reflect", "wrap"),
        )
        g += w * (f / w.std())
    amp = 0.24 + 0.76 * np.clip((r - 3) / 2, 0, 1)
    m = np.exp(g * amp[:, None])
    m /= m.mean(1, keepdims=True)
    dust = (v[:, None] + ring[:, None] * m).astype("f")
    factor = 1.98847e33 / (3.085677581e21**2)
    expected = (C["inner_mass"] + C["ring_mass"]) * a * a
    mass = np.trapz(2 * pi * r * dust.mean(1, dtype=float), r)
    tau = (v + ring) * factor * C["kappa"][1] / np.cos(np.deg2rad(84))
    np.savetxt(
        "diagnostics/columns.csv",
        np.c_[r, ring, v, dust.mean(1), dust.std(1), tau],
        header="R_kpc,ring,inner,mean,sd,tauV84_thin",
        delimiter=",",
    )
    np.save("cache/column.npy", np.pad(dust * factor, ((0, 0), (0, 1)), mode="wrap"))
    return dict(
        wall=time.perf_counter() - t,
        mass=mass,
        target=expected,
        frac=mass / expected - 1,
        tauV=float(tau.max()),
        Rpeak=float(r[tau.argmax()]),
        max_ring_avg_delta=float(
            np.max(abs(dust.mean(1, dtype=float) / (v + ring) - 1))
        ),
    )
