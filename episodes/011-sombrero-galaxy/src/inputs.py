"""Fetch only the published fixed-field realization. Verify bytes before loading."""

from pathlib import Path
import hashlib, json, subprocess
import numpy as np

cfg = json.loads(Path("config/input.json").read_text())
dest = Path("inputs") / cfg["file"]
if dest.exists():
    raw = dest.read_bytes()
else:
    raw = subprocess.check_output(
        [
            "curl",
            "--fail",
            "--location",
            "--proto",
            "=https",
            "--silent",
            "--show-error",
            cfg["url"],
        ]
    )
if len(raw) != cfg["bytes"] or hashlib.sha256(raw).hexdigest() != cfg["sha256"]:
    raise SystemExit("Incorrect Fixed A0 file. No existing file was overwritten.")
if not dest.exists():
    with dest.open("xb") as f:
        f.write(raw)
with np.load(dest, allow_pickle=False) as data:
    for key, meta in cfg["arrays"].items():
        x = data[key]
        if (
            list(x.shape) != meta["shape"]
            or x.dtype.str != meta["dtype"]
            or hashlib.sha256(x).hexdigest() != meta["sha256"]
        ):
            raise SystemExit("Array mismatch: " + key)
print("Verified", dest)
