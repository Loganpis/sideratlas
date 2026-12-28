# Scientific sources and rights

The gas fields, optical synthesis, camera and refined film were made for SiderAtlas. No Hubble pixels, telescope spectra, published 3D models or third-party animation were composited into the movie. The cover is frame 959 of that movie.

## Software and data

- [Athena++](https://doi.org/10.3847/1538-4365/ab929b), Stone et al. (2020). The [MacLeod fork at 24c23b9](https://github.com/morganemacleod/MM-athena-public-version/tree/24c23b9f6954db015870caa262f9f5dc23e177cf) supplies the base solver. The [original BSD 3-Clause notice](solver/LICENSE) is retained for Athena++ and derived portions. SiderAtlas added the wind problem, synchronized output timing, a fallback to donor-cell states near steep velocity variations, inner face flux updates and radial mesh refinement. The upstream tree and compiled programs are excluded.
- [Verner et al. (1996)](https://arxiv.org/abs/astro-ph/9601009) supply photoionization cross sections. The [recombination compilation](https://www.pa.uky.edu/~verner/rec.html) supplies the low-temperature fits. The [input register](config/atomic.json) identifies files and digests. The tables remain with their providers.
- [Storey & Hummer (1995)](https://doi.org/10.1093/mnras/272.1.41) give case-B hydrogen coefficients. [Luridiana, Morisset & Shaw (2015)](https://doi.org/10.1051/0004-6361/201323152) describe PyNeb. Its installed ion files are used locally. The conventional [N II] λ6583 transition uses the rounded PyNeb identifier 6584 Å.
- Matplotlib supplies DejaVu Serif for titles at runtime. The font, PyNeb data, FFmpeg and other installed dependencies retain their own terms. See the [collection notice](../../LICENSE). This publication adds no license grant for the original SiderAtlas source or media.

## Observational and physical context

- [Clairmont, Steffen & Koning (2022)](https://doi.org/10.1093/mnras/stac2375) motivate the jet scenario and supply the slit and shell context. The archived imaging comparison used HST/WFPC2 Planetary Camera observations, program 5403, 18 September 1994, with F502N, F656N and F658N. It measured light radii from 0.6″ to 16″ after stellar masking and local background subtraction.
- [Schure et al. (2009)](https://arxiv.org/abs/0909.5204) inform the hot cooling prescription. [Georgiev et al. (2008)](https://doi.org/10.1086/587864) provide stellar-atmosphere context for the assumed ionizing source.
