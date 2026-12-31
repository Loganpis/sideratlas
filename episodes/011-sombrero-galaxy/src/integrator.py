"""Fixed A0 kick–drift–kick and 5 subexposures per displayed frame."""

from shared import *
import ctypes as ct

assert C["dt_Myr"] == 0.05
x, m, c = model["x"], model["m"], model["c"]
ref, tbl = model["ref"], model["tbl"]
assert np.allclose(np.bincount(c, weights=m), [6.65, 2.85, 9.88, 0.19])
A = ct.CDLL("cache/dense.so").evolve
I, D, V = ct.c_int, ct.c_double, ct.c_void_p
A.argtypes = [I, V, V, V, V, D, D, I, V, V, I, V, V, V, V, V]
A.restype = None
acc, s, imp, q, U = [np.zeros(d) for d in ((64000, 3), (64000, 4), 3, (5, 32), 2)]


def ptr(a):
    assert a.flags.c_contiguous
    return a.ctypes.data


def herm(x, v, y, w, u):
    return x + u * (v + u * (3 * (y - x) - 2 * v - w + u * (2 * (x - y) + v + w)))


dt = 0.05 / 977.79222168
Q = ct.CDLL("cache/dense.so").energies
Q.argtypes = [I, V, V, V, V, D, V, I]
Q.restype = None


def integrals(y):
    pe = np.zeros(len(y))
    Q(len(y), ptr(y), ptr(m), ptr(ref), ptr(tbl), 43009.17270677361, ptr(pe), 0)
    return float(m @ (pe + 0.5 * (y[:, 3:] ** 2).sum(1))), float(
        m @ (y[:, 0] * y[:, 4] - y[:, 1] * y[:, 3])
    )


def drift(y):
    x0 = y.copy()
    q.fill(0)
    s.fill(0)
    imp.fill(0)
    p = np.empty((101, len(y), 3))
    A(
        len(m),
        ptr(y),
        ptr(m),
        ptr(ref),
        ptr(tbl),
        43009.17270677361,
        dt,
        100,
        ptr(acc),
        ptr(U),
        0,
        ptr(s),
        ptr(q),
        ptr(c),
        ptr(imp),
        ptr(p),
    )
    assert np.array_equal(p[0], x0[:, :3]) and np.array_equal(p[-1], y[:, :3])
    assert not s[:, :3].any() and U[1] == 0 and np.isfinite(y).all()
    return p, x0[:, 3:] * dt, y[:, 3:] * dt


def snapshot(seq, j):
    p, a, b = seq

    def vel(k):
        if k == 0:
            return a
        if k == 100:
            return b
        return 0.5 * (p[k + 1] - p[k - 1])

    out = np.empty((5, len(m), 3), "f")
    for h in range(5):
        k, z = divmod(10 * j + 2 * h + 1, 3)
        out[h] = p[k] if z == 0 else herm(p[k], vel(k), p[k + 1], vel(k + 1), z / 3)
    return out
