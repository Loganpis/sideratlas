# Reproducing the Sombrero Galaxy

The starting point is the selected **Fixed A0** phase space and tabulated potential. The package rebuilds the trajectories, light, dust transport and camera orbit. It does not repeat the original fit to observations or the earlier experiments with live gravity. No development movies, separately stored trajectories or private data are required.

## Run

Clone the collection so the two Latin Modern fonts in [shared/fonts](../../shared/fonts) are available. The tested host used Apple Silicon, Python 3.12.2, Apple Clang 21 and FFmpeg 8.0 with libx264 and ffprobe. Use a shell with `c++`, `curl` and `python` available. Allow about 2 GB of work space per run.

```sh
git clone --depth 1 --branch no011-v1.0.0 https://github.com/Loganpis/sideratlas.git
cd sideratlas/episodes/011-sombrero-galaxy
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
sh build.sh check
```

The [runner](build.sh) downloads the [4.86 MB model input](https://github.com/Loganpis/sideratlas/releases/download/no011-v1.0.0/SiderAtlas-No011-Fixed-A0.npz) on first use and verifies the file and each array against [the input manifest](config/input.json). For offline use, place that file in `inputs/` under its published filename. The runner refuses a changed file.

Choose one mode per build. Each invocation writes to a new directory under `output/` and prints its path.

| Command | Output |
| --- | --- |
| `sh build.sh check` | Replay all orbits, rebuild the light and dust fields, test a frozen view and compare six native frames. Inspect `diagnostics/comparison.json` and `frame480.png`. |
| `sh build.sh exact` | Run the same checks and require bitwise agreement on all reference states, exposure positions, optical weights, frozen view and six masters. |
| `sh build.sh preview` | Run the checks and encode the first 90° in eight seconds. |
| `sh build.sh film` | Build and test the preview, render the remaining 270°, join the four sections without re-encoding and verify the assembled MP4. |

The full build writes `SiderAtlas-No011-Sombrero-Orbit-360deg.mp4` in the new output directory. Frame 480 from the encoded movie supplies the cover. The diagnostic PNG uses the uncompressed image. Differences in compiler math, fonts or numerical libraries can change exact pixel hashes. The dust field requires the reference grid digest in every mode. A different encoder may produce different bytes even for identical frames.

## Numerical inputs and clocks

The compressed archive contains the original five runtime arrays, stored without changing their precision. `x` holds Cartesian position in kpc and velocity in km/s. `m` uses 10¹⁰ solar masses and `c` stores population IDs 0–3 in [table order](README.md#what-the-light-represents). `tbl` is the smooth potential grid. The integrator accepts `ref` for compatibility with the earlier response operator, which is disabled here. The underlying model includes the stellar distribution, a spherical halo and a softened central mass. No self-gravitating response is added during playback.

- [Gravity](src/grav2.cpp) uses a 0.05 Myr kick–drift–kick step in blocks of 100 steps. The camera never enters the force calculation. Five exposure positions per frame use cubic interpolation within integration steps.
- [Starlight](src/light.py) uses staggered stellar samples to fit a positive mixture. [Replay](src/replay.py) implements the original calibration epochs directly on the 160 Myr timeline and checks the total light allocation.
- [Dust](src/field.py) uses the radial acceleration in the disk plane. At radius R the angular speed is √(−aᵣ/R). Each ray samples the original grid at azimuth φ − Ω(R)t. This avoids repeated interpolation of a previously sheared map. [Scene settings](config/scene.json) specify the populations, radial profiles, opacity, display and seeds.
- [Camera settings](config/orbit.json) fix the scale at 63 pixels/kpc and roll at −45°. The orthographic projection maintains the same field of view. One second covers 5 Myr. The five physical samples for frame j occur at (10j + 2k + 1)/60 Myr for k from 0 to 4.
- [Encoding](src/shoot.py) uses the [production settings](config/encoder.json) for silent, progressive H.264 at 1080 × 1920 and 30 fps. The [film checks](src/check_orbit.py) decode every frame, check timing, compare RGB samples and independently project stars and trace dust rays.

## Verification

| Test | Result from the selected production |
| --- | --- |
| Energy and axial angular momentum | Maximum relative errors of 1.38 × 10⁻⁶ and 6.67 × 10⁻¹⁶ over 32 checkpoints |
| Dust | Sampled mass 8.5183 × 10⁶ solar masses. Maximum relative annular drift 2.23 × 10⁻¹⁶ or less across 33 checks. Finite radial extent leaves a 0.020% initial deficit. |
| [Frozen camera test](checks/control.json) | 2,279 selected disk samples visible at both 0° and 90°. Median absolute change in projected radius 76.30 px. At 360° the frozen scene returned pixel for pixel. |
| [Projection and film](checks/reel_check.json) | 8,566,091 projected positions checked. Largest discrepancy 0.000185 px. Center drift 0 px. All 960 frames distinct with uniform timestamps. |

The compact publication build was checked against the [reference hashes](checks/reference.json). All 32 phase-space checkpoints, the aggregate digest of 960 five-sample position arrays, the light weights and six uncompressed frames matched. The chosen zero-based frames were 0, 239, 240, 480, 720 and 959. The [comparison record](checks/comparison.json) lists the results. The accepted MP4 was independently decoded and checked. Publication reused the existing encode. A complete second render was not performed.

These are checks of numerical replay and image formation. The ideal circular flow and smooth gravitational field remain modeling choices. The viewing-angle test does not constrain the true distribution of dust on the far side of M104.
