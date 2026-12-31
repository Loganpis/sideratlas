"""Small file and configuration helpers. Run in a clean build directory."""

import csv, hashlib, json, resource, subprocess, time
import numpy as np
from pathlib import Path

C = json.load(open("config/scene.json"))
settings = json.load(open("config/orbit.json"))
reference = json.load(open("checks/reference.json"))
model = np.load(json.load(open("config/input.json"))["file"], allow_pickle=False)


def sha(v):
    return hashlib.sha256(v).hexdigest()


def rec(f):
    return list(csv.DictReader(open(f)))


def save(p, o):
    Path(p).write_text(json.dumps(o, indent=2, allow_nan=False) + "\n")


def table(path, rows):
    with open("diagnostics/" + path + ".csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def meta(t, name):
    return dict(
        wall_s=time.monotonic() - t,
        peak_MiB=resource.getrusage(0).ru_maxrss / 2**20,
        child_MiB=resource.getrusage(-1).ru_maxrss / 2**20,
        sha256=sha(Path(name).read_bytes()),
        size=Path(name).stat().st_size,
    )
