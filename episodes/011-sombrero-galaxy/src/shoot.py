"""Capture the quarter orbit first. Reuse its bitstream once approved."""

from orbit import *
from concurrent.futures import ThreadPoolExecutor
from shared import sha, save, table, rec, time, subprocess, meta, resource
from PIL import Image
import sys, render, shutil

preview = Path(settings["preview"])
movie = Path(settings["reel"])
start = time.monotonic()
assert sys.argv[1] in ("preview", "finish")
finish = sys.argv[1] == "finish"
if finish:
    check = json.load(open("diagnostics/preview_check.json"))
    assert check["pass"] and check["sha"] == sha(preview.read_bytes())
cmd = json.load(open("config/encoder.json"))
sc = Orbit()
render.label()


def one(i):
    test = i % 60 == 0 or i % 240 in (1, 119, 239)
    if test:
        im, q = sc.image(i, check=True, points=5)
        x = sc.frame(i)
        errs = []
        for j, k in enumerate(off):
            xp = independent(x[j], i + k)
            ok = ((xp >= 0) & (xp < [1080, 1920])).all(1)
            errs.append(np.linalg.norm(xp[ok] - q["xy"][j, ok, :2], axis=1))
        err = np.concatenate(errs)
        assert (
            err.max() < 0.002
            and q["xy"][:, :, 2].min() >= 0
            and q["T"].min() >= 0
            and q["T"].max() <= 1.00001
        )
        save(
            "cache/pre%d.json" % i,
            dict(
                frame=i,
                n=len(err),
                max_px=err.max(),
                median_px=np.median(err),
                tau_max=q["xy"][:, :, 2].max(),
            ),
        )
        im.save("cache/master%d.png" % i, compress_level=1)
        if i % 60 == 0 or i % 240 == 239:
            np.save("cache/t%d.npy" % i, q["T"][480:1620:2, ::2])
    else:
        im = sc.image(i, points=5)
    raw = im.tobytes()
    p = camera(i)
    xyz = eye(i)
    times = [clock(i, h) for h in [-0.4, 0, 0.4]]
    assert np.allclose(times, (10 * i + np.array([1, 5, 9])) / 60, rtol=0, atol=1e-12)
    return raw, dict(
        frame=i,
        pts=i / 30,
        first=times[0],
        middle=times[1],
        last=times[2],
        incl=p[0],
        az=p[1],
        roll=p[2],
        pxkpc=p[3],
        x=xyz[0],
        y=xyz[1],
        z=xyz[2],
        hash=sha(raw),
    )


def section(j):
    file = Path("cache/quarter%d.mp4" % j)
    info = Path("cache/quarter%d.json" % j)
    if file.exists() and info.exists():
        r = json.load(open(info))
        assert sha(file.read_bytes()) == r["hash"] and len(r["frames"]) == 240
        return r
    rows = []
    t = time.monotonic()
    with subprocess.Popen(
        cmd + [str(file)], stdin=subprocess.PIPE
    ) as enc, ThreadPoolExecutor(3) as pool:
        for b in range(8 * j, 8 * j + 8):
            sc.use(b)
            for i0 in range(b * 30, b * 30 + 30, 6):
                for raw, record in pool.map(one, range(i0, i0 + 6)):
                    enc.stdin.write(raw)
                    rows.append(record)
            print(
                "Finished",
                len(rows) + 240 * j,
                "frames after",
                round(time.monotonic() - start, 1),
                "seconds",
                flush=True,
            )
        enc.stdin.close()
        assert enc.wait() == 0
    res = dict(hash=sha(file.read_bytes()), frames=rows, elapsed=time.monotonic() - t)
    save(str(info), res)
    return res


parts = [section(j) for j in range(4 if finish else 1)]
rows = sum([r["frames"] for r in parts], [])
tag = "reel" if finish else "preview"
assert len(set(e["hash"] for e in rows)) == len(parts) * 240 and all(
    e["frame"] == i for i, e in enumerate(rows)
)
table(tag + "_frames", rows)
table(
    tag + "_projection",
    [
        json.load(open("cache/pre%d.json" % i))
        for i in range(len(rows))
        if Path("cache/pre%d.json" % i).exists()
    ],
)
if finish:
    assert sha(preview.read_bytes()) == parts[0]["hash"]
    Path("cache/concat.txt").write_text(
        "".join("file 'quarter%d.mp4'\n" % k for k in range(4))
    )
    subprocess.run(
        [
            "ffmpeg",
            "-v",
            "error",
            "-y",
            "-f",
            "concat",
            "-safe",
            "0",
            "-i",
            "cache/concat.txt",
            "-map",
            "0:v:0",
            "-c",
            "copy",
            "-video_track_timescale",
            "30000",
            "-movflags",
            "+faststart",
            str(movie),
        ],
        check=True,
    )
else:
    shutil.copyfile("cache/quarter0.mp4", preview)
s = meta(start, movie if finish else preview)
s.update(quarters=[p["elapsed"] for p in parts])
save("diagnostics/" + tag + "_render.json", s)
print(s)
