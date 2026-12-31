"""Integrate once. Save one restart per 5 Myr and fit the light on the approved epochs."""

from integrator import *
from light import em, density, templates

en0, lz0 = integrals(x)
ledger, hashes = [], []
# Only the middle position is needed to fit the diffuse component.
centers = np.lib.format.open_memmap(
    "cache/centers.npy", mode="w+", dtype="f", shape=(960, len(x), 3)
)
for b in range(32):
    np.save(f"cache/part{b}.npy", x)
    seq = drift(x)
    en, lz = integrals(x)
    ledger.append(
        dict(
            t=5 * (b + 1),
            state=sha(x),
            rel_energy=abs(en / en0 - 1),
            rel_Lz=abs(lz / lz0 - 1),
        )
    )
    for j in range(30):
        a = snapshot(seq, j)
        centers[30 * b + j] = a[2]
        hashes.append(dict(i=30 * b + j, sha=sha(a)))
table("invariants", ledger)
table("positions", hashes)
assert (
    max(row["rel_energy"] for row in ledger) < 2e-6
    and max(row["rel_Lz"] for row in ledger) < 1e-12
)
print("Integrated 160 Myr", flush=True)


def allocate():
    # Constant luminosity per particle inside a component, bulge M/L 1.25 in A0 units.
    light = m / np.where(c == 1, 1.25, 1.0)
    rng = np.random.default_rng(C["select_seed"])
    pt = np.zeros_like(m)
    soft = np.zeros_like(m)
    for j in range(4):
        mask = c == j
        N = sum(mask)
        # Small amounts of the particles' own light stay on their resolved trajectories.
        # All IDs carry a broad residual and a very small seeing core. Only some carry extra core light.
        sel = rng.random(N) < C["bright_probability"][j]
        tail = (
            np.random.default_rng(C["select_seed"] + 100 + j).random(N)
            < C["bright_tail"]
        )
        mod = (1 + (C["luminosity_ratio"] - 1) * tail) / (
            1 + (C["luminosity_ratio"] - 1) * C["bright_tail"]
        )
        v = C["dot_fraction"][j] * (
            0.044 + sel * mod * (0.956 / C["bright_probability"][j])
        )
        pt[mask] = v
        soft[mask] = C["soft_fraction"][j]
    assert np.max(pt + soft) < 1

    disk = c == 0
    point = pt * light
    subset = np.flatnonzero(disk & (point > 0.02 * light))
    anchors = subset[
        (point[subset] > 0.3 * light[subset])
        | (
            np.random.default_rng(C["selection_seed"]).random(len(subset))
            < C["bright_subset"]
        )
    ]
    point[subset] = light[subset] * C["disk_normal"]
    point[anchors] = light[anchors] * C["disk_anchor"]
    return light, light * soft, point, subset, anchors


light, soft, point, subset, anchors = allocate()
l = light - soft - point
assert np.min(l) > 0
# The original calibration used centers 0.25, 6.25, ..., 114.25 Myr.
# These coincide exactly with frame indices 1, 37, ..., 685 here.
optical = []
rows = []
for j in range(4):
    mask = c == j
    radii, h = templates(j)
    samples = np.vstack(
        [
            centers[3 * i + 1, mask][np.arange(sum(mask)) % 20 == i // 12]
            for i in range(0, 240, 12)
        ]
    ).astype(float)
    w = em(
        density(samples[:, 0] ** 2 + samples[:, 1] ** 2, samples[:, 2] ** 2, radii, h)
    )
    keep = w > 1.0e-5
    radii, h, w = radii[keep], h[keep], w[keep]
    k = slice(len(rows), len(rows) + len(w))
    rows.extend([[j, s, v] for s, v in zip(radii, h)])
    optical.append((mask, k, radii, h, w / w.sum()))
basis = np.array(rows)
assert len(basis) == 77


def decompose(y):
    res = np.empty(len(basis))
    for mask, k, radii, h, w in optical:
        a = y[mask].astype(float)
        mat = density(a[:, 0] ** 2 + a[:, 1] ** 2, a[:, 2] ** 2, radii, h) * w
        res[k] = (l[mask] / mat.sum(1)) @ mat
    return res


weights = np.stack([decompose(a) for a in centers])
err = np.max(abs(weights.sum(axis=1) + sum(point) + sum(soft) - 19))
assert err < 1e-9
np.savez(
    "cache/light.npz",
    q=basis,
    weights=weights,
    light=light,
    soft=soft,
    point=point,
    c=c,
    anchors=anchors,
    subset=subset,
)
result = dict(
    states=sum(r["state"] == s for r, s in zip(ledger, reference["states"])),
    all_positions=sha("".join(row["sha"] for row in hashes).encode())
    == reference["positions_sha256"],
    weights=sha(weights) == reference["weights"],
    max_light_error=err,
    compact=point.sum() / 19,
    broad=soft.sum() / 19,
)
save("diagnostics/replay.json", result)
print(result)
