# Reproducing the refined film

Use a fresh checkout. The repository supplies the launch conditions, pinned solver changes, grids, original post-processing and refined renderer. It does **not** contain the native gas arrays, restarts or 161 optical volumes. Those can be regenerated or supplied from a compatible production archive. No GitHub release download is required for a new calculation.

## 1. Set up and check without running a simulation

Use Python 3.13, a little-endian 64-bit Unix system, a C++17 compiler, make, patch, curl, tar and FFmpeg with libx264. Production used Apple Clang, Python 3.13 and FFmpeg 8.0. Use a standard Python interpreter with assertions enabled.

```sh
cd episodes/010-cats-eye-nebula
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
sh build.sh optics
python src/replay.py check
```

This compiles two small shared libraries and checks the mesh, conservative weights, reference optical history, clock, camera and font. It does not launch Athena++. For published hashes, compare the [manifest](provenance.json) to a downloaded movie. Extract its cover with

```sh
ffmpeg -v error -i SiderAtlas-No010-The-Cats-Eye-Nebula-Refined.mp4 -vf 'select=eq(n\,959),scale=540:960:flags=lanczos' -frames:v 1 -q:v 2 cover-replay.jpg
```

## 2. Full path from initial conditions

Skip this section if you have the gas or optical files. Allow at least 15 GB of free work space for a full run, including retained uncompressed segments and restarts. The recorded parent and continuation solver times totaled about 61 minutes on the production machine. This excludes building, optics and rendering. Budget more on slower hardware.

```sh
CXX=clang++ JOBS=2 sh build.sh
python src/replay.py check
python src/hydro.py init
```

[The build](build.sh) fetches the exact MacLeod fork archive, verifies SHA-256, applies the [mesh, limiter and inlet changes](solver/inlet.patch) and builds B0. The [radial patch](solver/radial.patch) replaces its radial generator for B2. The numerical configuration is frozen in [defs.hpp](solver/defs.hpp) and [Makefile](solver/Makefile). To prepare offline, place the verified tarball in `cache/athena-24c23b9f6954db015870caa262f9f5dc23e177cf.tar.gz`.

The initialization command generates the B0 volume averages in `cache/B0.bin`. It never advances time. Hashes of the production executables, initial arrays, restarts and every gas snapshot are in [hydro.json](config/hydro.json). Rebuilt executable hashes and floating-point results can differ across toolchains. Reference mode stops on mismatches. For an explicitly **independent local run**, first inspect the differences, start with fresh output directories and set `export LOCAL_REPLAY=1`. This permits differing reference hashes for local products. It does not certify their physical equivalence. Retain the physical and numerical checks and compare the results below. Never transfer binary restarts between different builds.

The following two commands are the expensive steps. The driver sets the actual stop time on each invocation, overriding the legacy template value. Do not execute the input templates directly.

```sh
python src/hydro.py B0
python src/hydro.py B2
```

The [driver](src/hydro.py) follows the archived stops at years 4, 48, 96, 288 and then 296, 352, 400, 448, 496, 544, 592, 640. It refuses to overwrite a run segment. Year 288 uses the parent’s double-precision final restart. Each angular ray is remapped in r³/3 for density, three momenta, total energy and four tracers. Checks include positivity, restart timing, component integrals and agreement between the double restart and single-precision output. The original campaign's convergence and morphological controls are summarized separately. This runner does not repeat those studies.

## 3. From saved gas to optical fields

Supply saved `gas/B0/s000.z` through `s071.z` and `gas/B2/s072.z` through `s160.z` if skipping the solver. Indices count four-year outputs. Files are zlib-compressed little-endian float32 byte planes, ordered by variable, byte, azimuth, polar angle and radial cell. The fifth stored gas variable is pressure. A restart instead stores total energy. The two representations are not interchangeable.

```sh
python src/diagnostics.py
python src/replay.py atomic
python src/replay.py optics --year 640
python src/replay.py optics
```

The [endpoint measurement](src/diagnostics.py) needs only `gas/B2/s160.z`. It measures the contiguous clean supersonic wind, interpolates the midpoint of the velocity drop on each resolved ray, weights by solid angle and averages pressure by hot volume. This diagnostic is specific to the accepted endpoint where the shock is detected across the sphere.

The atomic step retrieves the [three small provider tables](config/atomic.json), checks their hashes and builds local PyNeb coefficients with the original ion files. For offline use, stage the listed tables under `data/atomic/` first. The optical step reports differences from [the 161 original line powers and compressed field digests](config/optical.csv). The lone year-640 step is sufficient for the last still. Existing verified cache entries are reused. Work in a new directory if changing any scientific inputs.

## 4. Replay from optical volumes

With existing volumes, skip sections 2 and 3. Restore `cache/opt0.bin`, `opt4.bin`, …, `opt640.bin` and their paired `.json` records containing `sha`. These are zlib-compressed shuffled float32 bytes of shape (4, 96, 44, 158) after decoding. The fourth channel is a pressure integral. They are distinct from the original fluid arrays.

```sh
python src/replay.py still --frame 959
python src/film.py
```

The still goes to `analysis/frame-959.png`. A typical interior still needs both bounding optical outputs. The shared angular table occupies about 790 MiB. The [refined renderer](src/film.py) uses two ordered projection workers and 16 independently encoded 60-frame chunks. It writes `movies/SiderAtlas-No010-The-Cats-Eye-Nebula-Refined.mp4`, the frame table and run report. Font rasterization, processor, compression and encoder versions may affect bytes.

## What was checked for publication

- Both executables were rebuilt and matched the accepted binary hashes. The recreated parent input and independently remapped year-288 input were bitwise identical to the originals. No gas evolution was restarted.
- The archived B2 endpoint reproduced the four numerical measurements in the README. A fresh year-640 optical calculation matched the archived field hash. Its refined projection matched the saved four-channel image exactly.
- The time and azimuth matched the original record at all 960 frames. Production's maximum relative projection error was 1.84 × 10⁻⁶ or less. The archived maximum photon-budget residual was 1.65 × 10⁻⁷ or less.
- The original sensitivity comparison is preserved in [final40.csv](config/final40.csv). The [measurement summary](README.md) records the historical shell, slit and Hubble comparisons. Repeating those analyses needs the separate B1 series, comparison products, calibrated HST observations and slit reductions. These are outside this compact release.
- The accepted movie was checked by full decode, timestamps and hash. The full gas evolution and full 960-frame re-encode were not repeated for publication.
