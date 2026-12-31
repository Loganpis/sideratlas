"""Frozen source at the first epoch. Independent checks of the camera rig and inherited optics."""

from orbit import *
from shared import rec, save, sha
from PIL import Image

sc = Orbit()
sc.use(0)
a, d = sc.image(0, points=3, fixed=camera(0), check=True)
b, e = sc.image(0, points=3, fixed=camera(240), check=True)
c, h = sc.image(0, points=3, fixed=camera(960), check=True)
frozen_match = sha(a.tobytes()) == reference["still"]
assert np.array_equal(a, c)
assert abs(d["T"] - h["T"]).max() < 1.0e-6
s = sc.subset


def position(q):
    return q["xy"][2, s, :2]


x, y = position(d), position(e)
ok = ((x > 0) & (x < [1080, 1920]) & (y > 0) & (y < [1080, 1920])).all(1)
center = C["center"]
change = abs(np.linalg.norm(x - center, axis=1) - np.linalg.norm(y - center, axis=1))
tau = abs(d["xy"][2, s, 2] - e["xy"][2, s, 2])
out = dict(
    original_frame0=sha(a.tobytes()),
    same_after_360=bool(np.array_equal(a, c)),
    selected=int(ok.sum()),
    median_change_sky_radius_px=np.median(change[ok]),
    p90_change_sky_radius_px=np.percentile(change[ok], 90),
    fraction_depth_change_over_01=np.mean(tau[ok] > 0.1),
    max_depth_change=tau[ok].max(),
    geometric_return_px=np.max(abs(x - position(h))),
)
assert (
    out["median_change_sky_radius_px"] > 10
    and out["fraction_depth_change_over_01"] > 0.01
)
save("diagnostics/control.json", out)
print(out)

hits = []
for i, digest in reference["rgb"].items():
    j = int(i)
    sc.use(j // 30)
    img = sc.image(j, points=5)
    hits.append(sha(img.tobytes()) == digest)
    if j == 480:
        img.save("frame480.png")
result = json.load(open("diagnostics/replay.json"))
result.update(frozen_match=frozen_match, masters=hits)
save("diagnostics/comparison.json", result)
print("Local comparison with release", result)
if "--exact" in __import__("sys").argv:
    assert (
        frozen_match
        and all(hits)
        and result["states"] == 32
        and result["all_positions"]
        and result["weights"]
    )
