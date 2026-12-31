"""Check the real 3D camera in world coordinates and the encoded film independently."""

from orbit import *
from shared import table, rec, save, sha, subprocess
import sys, time
from PIL import Image
from scipy.ndimage import map_coordinates

tag = sys.argv[1]
assert tag in ("preview", "reel")
full = tag == "reel"
n = 960 if full else 240
movie = Path(settings[tag])
frames = rec("diagnostics/" + tag + "_frames.csv")

projections = rec("diagnostics/" + tag + "_projection.csv")
assert len(frames) == n
start = time.monotonic()
K = np.arange(n + 1)
E = np.stack([eye(i) for i in K])
rad = np.linalg.norm(E, axis=1)
rho = np.linalg.norm(E[:, :2], axis=1)
inclination = np.rad2deg(np.arccos(E[:, 2] / rad))
angle = np.rad2deg(np.unwrap(np.arctan2(-E[:, 0], E[:, 1])))
measured = np.array([[float(r[key]) for key in ("x", "y", "z")] for r in frames])
assert np.max(abs(measured - E[:-1])) < 1e-10
for i, row in enumerate(frames):
    times = [float(row[k]) for k in ("first", "middle", "last")]
    assert np.allclose(times, (10 * i + np.array([1, 5, 9])) / 60, rtol=0, atol=1.0e-12)
assert all(
    float(r["roll"]) == roll and float(r["incl"]) == inc and float(r["pxkpc"]) == scale
    for r in frames
)
spacing = float(max(abs(np.diff(angle) - 0.375)))
distance = float(max(abs(rad - dist)))
aim = max(np.linalg.norm(independent([0.0, 0.0, 0.0], i) - C["center"]) for i in K)
proj = max(float(r["max_px"]) for r in projections)
assert (
    spacing < 1e-10
    and distance < 1e-9
    and np.ptp(rho) < 1e-9
    and aim < 1e-10
    and np.max(np.abs(inclination - inc)) < 1e-10
)
assert abs(angle[-1] - n * 0.375) < 1e-10 and proj < 0.002
assert np.max(np.abs(np.array([float(r["az"]) for r in frames]) - angle[:-1])) < 1e-10
sub = np.array([camera(i + k)[1] for i in range(n) for k in off])
assert np.max(abs(np.diff(sub) - 0.075)) < 1e-9
# Freeze two spatial markers at distinct heights. A sky roll alone preserves projected distances.
pair = np.array([[7.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
dtest = [
    float(np.linalg.norm(np.diff(independent(pair, k), axis=0)))
    for k in (0, 240, 480, 720, 960)
]
assert abs(dtest[0] - dtest[-1]) < 1e-8 and np.ptp(dtest[:2]) > 200
if full:
    assert np.linalg.norm(E[-1] - E[0]) < 1e-9

# Trace a separate 64-bit calculation through the inclined foreground slab. Use the same
# continuous world azimuth and angular velocity even at the +/- pi wrap of atan2.
v = np.load("cache/column.npy")[:, :4096].astype(float)
w = np.load("cache/omega.npy")
nodes, weights = np.polynomial.legendre.leggauss(10)
ang = np.deg2rad(roll)
ci, si = np.cos(np.deg2rad(inc)), np.sin(np.deg2rad(inc))
co, sn = np.cos(ang) / scale, np.sin(ang) / scale
h = C["slab"] * 0.5 * C["distance"] / C["dust_distance"]
Y, X = np.mgrid[480:1620:2, 0:1080:2]
a, b = X + 0.5 - C["center"][0], Y + 0.5 - C["center"][1]
u = a * co - b * sn
z = (b * co + a * sn) / ci
rng = np.random.default_rng(11611)
select = rng.choice(
    np.flatnonzero((np.hypot(u, z) > 5.6) & (np.hypot(u, z) < 9.5)), 4096, replace=False
)
u, z = u.flat[select], z.flat[select]


def ray(az, t):
    T = np.zeros_like(u)
    for dx in (-0.25, 0.25):
        for dy in (-0.25, 0.25):
            x = u[:, None] + co * dx - sn * dy
            y = z[:, None] + (co * dy + sn * dx + nodes * h * si) / ci
            R = np.hypot(x, y)
            phi = (
                np.arctan2(y, x)
                + np.deg2rad(az)
                - t * np.interp(1000 * R, np.arange(len(w)), w)
            )
            temp = map_coordinates(
                v,
                [100 * R, (phi * 4096 / (2 * np.pi)) % 4096],
                mode="grid-wrap",
                order=1,
            )
            T += 0.25 * np.exp(-0.5 * C["kappa"][1] / ci * (temp @ weights))
    return T


rays = []
for j in range(n):
    if j % 60 and j % 240 != 239:
        continue
    a = np.load("cache/t%d.npy" % j).flat[select]
    q = ray(j * 0.375, clock(j))
    e = np.abs(a - q)
    rays.append(
        dict(
            frame=j,
            mean=e.mean(),
            p99=np.percentile(e, 99),
            peak=e.max(),
            changed_from_stationary_camera=np.mean(np.abs(q - ray(0, clock(j)))),
        )
    )
table(tag + "_rays", rays)
assert (
    max(a["mean"] for a in rays) < 0.001
    and rays[2]["changed_from_stationary_camera"] > 0.02
)
src = json.loads(
    subprocess.check_output(
        [
            "ffprobe",
            "-v",
            "error",
            "-show_entries",
            "stream=codec_name,width,height,avg_frame_rate,duration,nb_frames,pix_fmt,time_base,field_order,color_space:frame=pts,key_frame",
            "-of",
            "json",
            movie,
        ]
    )
)
(stream,) = src["streams"]
assert [
    stream[k]
    for k in [
        "codec_name",
        "width",
        "height",
        "avg_frame_rate",
        "nb_frames",
        "pix_fmt",
        "time_base",
        "field_order",
    ]
] == ["h264", 1080, 1920, "30/1", str(n), "yuv420p", "1/30000", "progressive"]
assert float(stream["duration"]) == n / 30 and [
    a["pts"] for a in src["frames"]
] == list(range(0, n * 1000, 1000))
preview = rec("diagnostics/preview_decoded.csv") if full else []
cmd = [
    "ffmpeg",
    "-nostdin",
    "-v",
    "error",
    "-xerror",
    "-i",
    movie,
    "-vf",
    "scale=in_color_matrix=bt709:in_range=tv:out_range=pc:flags=accurate_rnd+full_chroma_int",
    "-f",
    "rawvideo",
    "-pix_fmt",
    "rgb24",
    "-",
]
tiles = []
scores = []
masters = []
with subprocess.Popen(cmd, stdout=subprocess.PIPE) as p:
    for i in range(n):
        raw = p.stdout.read(1920 * 1080 * 3)
        f = np.frombuffer(raw, "u1").reshape(1920, 1080, 3)
        digest = sha(raw)
        if full and i < 240:
            assert digest == preview[i]["hash"]
        body = f[440:1610]
        g = body[:, :, 1].astype(np.int16)
        scores.append(
            dict(
                frame=i,
                hash=digest,
                pts=src["frames"][i]["pts"],
                mean=g.mean(),
                mad=abs(g - old).mean() if i else 0,
                peak=int(body.max()),
                clipped=int((body == 255).sum()),
            )
        )
        old = g
        tiles.append(g.reshape(39, 30, 36, 30).mean((1, 3)))
        if i % 120 == 0 or i == n - 1:
            Image.fromarray(f).save("stills/%s%03d.png" % (tag, i))
        master = Path("cache/master%d.png" % i)
        if master.exists():
            e = f.astype("f") - np.asarray(Image.open(master))
            masters.append(
                dict(
                    i=i, mae=abs(e).mean(), PSNR=10 * np.log10(255**2 / (e * e).mean())
                )
            )
    assert not p.stdout.read(1) and p.wait() == 0
table(tag + "_decoded", scores)
table(tag + "_codec", masters)
flick = np.abs(np.diff(tiles, n=2, axis=0)) * 0.5
peak = np.unravel_index(flick.argmax(), flick.shape)
mad = np.array([q["mad"] for q in scores][1:])
assert len(set(q["hash"] for q in scores)) == n and mad.min() > 0
summ = dict(
    sha=sha(movie.read_bytes()),
    stream=stream,
    frames=n,
    angle=angle[-1],
    step_error_deg=spacing,
    substep_error_deg=max(abs(np.diff(sub) - 0.075)),
    fixed_distance_error_kpc=distance,
    circle_radius_kpc=rho[0],
    incl_error_deg=max(abs(inclination - inc)),
    aim_error_px=aim,
    final_pose_error_at_32s_kpc=np.linalg.norm(eye(960) - eye(0)),
    projected_markers_px=dtest,
    points=sum(int(a["n"]) for a in projections),
    projection_error_px=proj,
    ray_mae_max=max(q["mean"] for q in rays),
    unique=n,
    mean_step_max=max(abs(np.diff([q["mean"] for q in scores]))),
    mad_min=mad.min(),
    mad_max=mad.max(),
    mad_median=np.median(mad),
    mad_peak_frame=int(mad.argmax() + 1),
    tile_peak=float(flick.max()),
    tile_frame=int(peak[0] + 1),
    tile_xy=[int(peak[2] * 30), 440 + int(peak[1] * 30)],
    ceiling=sum(q["clipped"] for q in scores),
    peak=max(q["peak"] for q in scores),
    min_PSNR=min(q["PSNR"] for q in masters),
    boundaries=[scores[i]["mad"] for i in range(240, n, 240)],
    decoder_seconds=time.monotonic() - start,
)
summ["pass"] = bool(
    summ["ceiling"] == 0
    and summ["mean_step_max"] < 0.5
    and mad.max() < 2.5 * np.median(mad)
    and summ["tile_peak"] < 5
)
save("diagnostics/" + tag + "_check.json", summ)
print(summ, flush=True)
assert summ["pass"]
