# NO.011 — THE SOMBRERO GALAXY

[Watch the 32-second film](https://github.com/Loganpis/sideratlas/releases/download/no011-v1.0.0/SiderAtlas-No011-Sombrero-Orbit-360deg.mp4) · [Model inputs](https://github.com/Loganpis/sideratlas/releases/download/no011-v1.0.0/SiderAtlas-No011-Fixed-A0.npz) · [Reproduce the film](REPRODUCE.md) · [Caption](instagram-caption.text) · [Source manifest](provenance.json)

<img src="cover.jpg" width="270" alt="The Sombrero Galaxy seen diagonally with a narrow dust lane crossing the bright central bulge">

**One camera orbit, 160 million years of stellar motion.** Watch how the dark lane crosses the bright bulge. More starlight lies behind the dust on the near side of the disk, so the same ring can look much darker there. As the camera circles M104, the stars continue along their orbits and the dust pattern stretches.

The film uses a model of the Sombrero Galaxy constrained by observations. The view from Earth constrains its appearance from one direction. The other views come from the model.

## Three kinds of motion

| Component | How it moves |
| --- | --- |
| Stars | The [integrator](src/integrator.py) follows 64,000 samples of stellar populations in a fixed, axisymmetric gravitational potential. The samples exert no new forces on one another. |
| Dust | The [transport model](src/field.py) carries an initially mottled ring along prescribed circular paths. Different angular speeds shear the pattern. There is no gas pressure, cloud formation, feedback or vertical mixing. |
| Camera | The [observer](src/orbit.py) circles the symmetry axis at 11.25° per playback second. Inclination stays at 84° from the disk normal. The sightline always points to the center. |

The virtual camera returns to its starting position at 32 seconds. The galaxy has evolved in the meantime, so restarting the film resets the physical clock. The last displayed frame begins at 359.625°, one normal step before the endpoint.

## What the light represents

The four stellar components have a combined mass of 1.957 × 10¹¹ solar masses. The model adopts a distance of 9.55 Mpc.

| Component | Samples | Share of intrinsic reference light |
| --- | ---: | ---: |
| Main disk | 19,200 | 35% |
| Bulge | 19,200 | 12% |
| Extended spheroid | 23,040 | 52% |
| Nuclear disk | 2,560 | 1% |

The [light model](src/replay.py) assigns 1.17% of intrinsic luminosity to compact moving sources and 1.99% to broader moving patches. Each source represents part of a stellar population. A mixture of 77 three-dimensional Gaussians carries the remaining 96.84%. The renderer combines the mean weights of the first 40 Myr with 17% instantaneous weight. This reduces sampling noise and suppresses some real asymmetry.

The [optical calculation](src/optical.cpp) integrates direct extinction through a thin, finite dust layer. The [display model](src/render.py) uses broad color proxies at 650, 550 and 450 nm, fixed exposure and a fixed highlight curve. Scattering back into the beam and thermal reradiation are omitted. The colors are illustrative.

## How closely does this match M104?

The adopted potential gives ideal circular speeds of 419–426 km/s at the three narrow ring radii. [Jiang et al.](https://arxiv.org/abs/2308.06750) estimate a CO maximum of 381 ± 32 km/s with different distance and inclination assumptions. This offset affects the timing of the modeled dust. Individual clumps are statistical, and the central stellar kinematics are less well constrained than those farther out. This calculation cannot predict the long-term survival of a particular cloud or the galaxy's response to a perturbation.

[Scientific references and credits](NOTICE.md) · [Numerical and camera checks](REPRODUCE.md#verification) · [Encoded video measurements](checks/reel_check.json)
