# NO.008 — THE MOLECULAR CLOUD

[Watch the 32-second film](https://github.com/Loganpis/sideratlas/releases/download/no008-v1.0.0/SiderAtlas-No008-The-Molecular-Cloud.mp4) · [Caption](instagram-caption.text) · [File manifest](provenance.json) · [Attribution](NOTICE.md)

<img src="cover.jpg" width="270" alt="Embedded star cluster lighting the ridges of a blue-green molecular cloud">

Gravity draws gas into filaments. Bright points appear as the simulation forms stars. A source can brighten as foreground dust clears, even when its intrinsic luminosity barely changes.

**Simulation by Dávid Guszejnov, Mike Grudić, and the STARFORGE Project.** SiderAtlas reconstructed the motion between outputs, calculated line-of-sight images, combined the bands in false color and edited the film. [STARFORGE media terms](https://starforge.space/stuff.html) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## What the camera sees

| Display | Input and calculation |
|---|---|
| Red | Hα case-B recombination from ionized gas at 5,000–25,000 K and electron densities 0.001–10⁸ cm⁻³, with dust extinction |
| Green and blue | Thermal dust emission at 160 and 250 μm, using grain absorption and the simulation's local dust abundances and temperatures |
| Points | Stellar sink positions, births, radii and luminosities. Approximate blackbody flux in three 80 nm bands centered at 650, 550 and 450 nm passes through intervening dust |

One fixed view spans 15 × 26.67 pc. The [projection](src/project.py) integrates compact cubic kernels. The [transfer calculation](src/transfer.py) accumulates foreground dust and mixed emission through 32 central slabs and six outer slabs. It omits scattered light. The six opacity coefficients are production values interpolated in log space from the Draine Milky Way Rᵥ = 3.1 model. The same nonlinear stretch applies to every frame. Color and point size are display choices.

[Motion reconstruction](src/motion.py) matches the three gas ID fields and uses velocities and cubic Hermite positions across periodic boundaries. It interpolates positive densities, lengths and temperatures in log space. Unpaired gas contributes decreasing or increasing mass across the interval. Sink positions follow linear segments, with births gated by the catalogue. Specific dust and stellar channels hold measured values where interpolation failed checks. Each Hα image comes from a selected snapshot and stays fixed until its successor. Rapid changes in the red channel can reflect sampling. Ionization-front motion within those intervals remains unresolved.

## Reproduction

The initial state belongs to the [STARFORGE data release](https://starforge.space/data.html). This film uses **v1.3, Res126, seed 42**, one solar-metallicity sphere of 20,000 M☉ with a 10 pc initial radius. The upstream team ran the radiation magnetohydrodynamics and stellar feedback. SiderAtlas starts with their saved outputs. This project did not generate the turbulent initial conditions or run a cloud solver. The [configuration](config/production.json) names the exact archive, rotation matrix, clock, output choices, exceptions and source-table digests. A different realization will produce a different film.

### Check the bundle offline

Use a complete checkout. The renderer reads the existing [No.006 case-B table](../006-planetary-nebula/data/atomic/pyneb-v3.npz) and [shared Latin Modern fonts](../../shared/fonts). From the repository root, with Python 3.12 and FFmpeg with libx264, zscale and ffprobe available, run

```sh
cd episodes/008-molecular-cloud
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python src/run.py check
python src/run.py inputs --first 953 --last 953
```

The offline check compares all 960 frame ages, gas brackets and held Hα epochs against [production records](config/reference.csv). It exercises the fonts, camera, interpolation and radiative transfer on a tiny unit fixture. The second command lists URLs without downloading anything.

### Restore the data and render

Use the original ordinary `output/` snapshots. For frame 953 the following example fetches three full HDF5 files, roughly 1 GB. Use a fresh data directory. Each file must keep its original name and units.

```sh
export STARFORGE_DATA="$PWD/data"
mkdir -p "$STARFORGE_DATA"
python src/run.py inputs --first 953 --last 953 > work-inputs.txt
while read -r role url; do
  curl -fLS --retry 3 "$url" -o "$STARFORGE_DATA/${url##*/}"
done < work-inputs.txt
python src/run.py render --first 953 --last 953
python src/run.py verify --first 953 --last 953
```

For the entire film, list all files using the next command. Populate the directory from that list before rendering, or work in inclusive frame ranges with their corresponding lists. Budget over 100 GB if retaining all full snapshots, plus space for native frames and line maps. Production used rolling extracts. A field subset must preserve the header, row order, units and star catalogue. [The reader](src/snapshots.py) declares the gas fields for each role.

```sh
python src/run.py inputs > all-inputs.txt
# After staging the listed snapshots
python src/run.py render
python src/run.py verify
python src/run.py encode
```

The 346 required epochs comprise 178 tracked gas outputs, 87 additional line outputs and 81 catalogue-only outputs. Gas anchors also supply line images. Full-file downloads include fields the renderer will ignore. The script reuses completed frames and line maps in `work/`. Use an empty work directory when changing inputs. The H.264 export appears there after all 960 frame records pass integrity checks. The output depends on continued upstream access. Different numerical, font and encoder builds can change pixel and movie hashes.

### Reference results

The clock runs from 0.493498 to 9.993326 Myr at nonuniform speed. Frame 238 (7.933 s) contains the first recorded sink. All 303 sinks appeared on the earliest eligible frame. The first pixel above the production Hα threshold appeared at 16.20 s and the corresponding projected area reached 1 pc² at 19.40 s. Those are image detections, dependent on the camera and threshold.

The [original audit](config/accepted.json) found a maximum relative gas interpolation mass discrepancy of 9.31 × 10⁻⁸ and 960 distinct decoded frames. It checked the 176 interval transitions. The mean source-to-decoded difference was 1.08 levels in 8-bit sRGB. Source hashes there describe the original pipeline before packaging. The CSV holds original pre-encode RGB digests. The portable wrapper reports exact matches separately from the numerical checks.

To extract the cover from the downloaded master, run

```sh
ffmpeg -v error -i SiderAtlas-No008-The-Molecular-Cloud.mp4 -vf 'select=eq(n\,833),scale=540:960:flags=lanczos' -frames:v 1 -q:v 2 cover-replay.jpg
```

[References and rights](NOTICE.md) · [Selected source and movie checksums](provenance.json)

For this release, frame 953 was regenerated from original selected fields at epochs 3990, 4000 and 4010. Its pre-encode RGB digest matched exactly with the pinned Python 3.12 environment on macOS and Pillow's basic font layout. A test with Pillow 13 and a different numerical stack changed the title rasterization and some image pixels. Use the accepted movie as the release master.
