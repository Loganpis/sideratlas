# NO.010 — THE CAT’S EYE NEBULA

[Watch the refined 32-second film](https://github.com/Loganpis/sideratlas/releases/download/no010-v1.0.0/SiderAtlas-No010-The-Cats-Eye-Nebula-Refined.mp4) · [Caption](instagram-caption.text) · [Reproduction](REPRODUCE.md) · [File manifest](provenance.json)

<img src="cover.jpg" width="270" alt="Faint opposing arcs outside the blue-green shell and violet hot-gas pressure map">

**This is a physically motivated planetary-nebula formation simulation inspired by NGC 6543. It is not a unique reconstruction of the actual nebula, and the video is not a telescope observation.**

## What produced the arcs?

A brief precessing jet carves two cavities. A dense asymptotic giant branch (AGB) superwind follows. A faster post-AGB wind catches the slow gas, producing a termination shock and a hot bubble inside a swept-up wall. The calculation follows **640 years** in three dimensions. The central star and the launch region lie inside the computational boundary.

The [inlet history](solver/globalwind.cpp) specifies what enters at 1.12 × 10¹⁶ cm. Times refer to arrival there.

| Years | Prescribed boundary condition |
|---|---|
| 0–48 | Opposed 801.06 km/s beams, each peaking at 5 × 10⁻⁸ M☉/yr, within 10°. The 38° cone is tilted 17°. Only 54° of the 320-year precession cycle is active. |
| 48–288 | Slow 15 km/s, 8,150 K superwind enhanced toward the equator. The additional mass is 0.0056448 M☉ with 48-year ramps. |
| 288–640 | Underlying wind accelerates to 800 km/s over 300 years. Its mass-loss rate decreases from 6 × 10⁻⁷ to 10⁻⁷ M☉/yr over 100 years. |

[Initial conditions](src/hydro.py) use radial cell averages of a slow envelope with a smooth transition to the denser, latitude-dependent outer flow. Athena++ evolves the Euler equations on a full sphere, using a single double-precision block, γ = 5/3, HLLE, second-order reconstruction, RK2 and CFL 0.30. The angular grid concentrates resolution near the equator. The outer boundary at 1.60 × 10¹⁷ cm allows outflow. A split thermal update includes relaxation toward 8,150 K and approximate high-temperature losses. Four advected labels distinguish old gas, jet, superwind and post-onset wind. The calculation prescribes the central engine and omits magnetic fields and coupled radiation hydrodynamics.

## Accepted solution

The [B0 parent](solver/B.in) has 120 × 44 × 96 cells. At year 288 a conservative radial volume overlap maps the double-precision checkpoint onto [B2](solver/E.in), the selected 158 × 44 × 96 mesh. The continuation refines the inner wind and preserves the outer 92 radial cells. The historical label E means B2. Earlier outputs are conservatively mapped to the same grid for imaging. No higher proposed resolution is represented as a completed run.

| B2 at year 640 | Result |
|---|---:|
| Cells | 667,392 |
| Mean free-wind cells | 19.5 |
| Mean termination-shock radius | 1.941 × 10¹⁶ cm |
| Median post-shock temperature | 8.77 MK |
| Volume-weighted hot-bubble pressure | 7.91 nPa |
| Additional persistent inner shells | 0 |

One dominant connected shell remains. Two exterior density ridges persist over years 560–640. The nearer ridge produces faint, point-symmetric optical arcs. The farther ridge blends with other emission. Antipodal injection and a symmetric background favor paired structure. **The observed partial-ring system remains unexplained.**

Over the last 40 years, the mean B1–B2 difference was 0.84% in matched shock radius and 4.07% in hot volume-mean pressure. The pressure remains resolution-sensitive. See the [archived convergence measurements](config/final40.csv) and [endpoint diagnostic](src/diagnostics.py).

## Comparison with NGC 6543

| Measurement | Simulation | Observation |
|---|---:|---:|
| [O III] 90% light radius | 5.67″ | 9.93″ |
| Equatorial expansion | 32.8 km/s | ~25 km/s |
| Polar expansion | 44.9 km/s | ~33.5 km/s |
| Central [N II] velocity splitting | 56–57 km/s | 35–43 km/s |

The simulation is more compact and faster in these comparisons. A light radius, a gas velocity on the swept rim, a fitted outer-shell speed and a separation between Doppler peaks sample different physical surfaces. The observed and simulated nebulae may also represent different evolutionary stages. The observed knots, projected orientation and velocity pattern are not fully reproduced. The central splitting measures the separation of two peaks.

The observational interpretation follows [Clairmont, Steffen & Koning (2022), *Morphokinematic modelling of the point-symmetric Cat's Eye, NGC 6543: Ring-like remnants of a precessing jet*](https://doi.org/10.1093/mnras/stac2375). The table combines the earlier image and slit comparisons with the accepted numerical study. The publication bundle omits the telescope datasets and their reduction pipeline.

## Reading the refined film

[Direct UV rays](src/ray.cpp) from a fixed 63,000 K, 3,400 L☉ blackbody illuminate every epoch in post-processing. [Approximate equilibrium ionization](src/lines.py) uses 11 energy groups, hydrogen and helium absorption, simplified metal ions and fixed O/H and N/H of 5.5 × 10⁻⁴ and 2.3 × 10⁻⁴. PyNeb supplies emissivity coefficients. Gas up to 30,000 K contributes optically thin Hα, [O III] λ5007 and [N II] λ6583. There is no dust attenuation. This illumination is particularly uncertain at early times.

The [refined camera](config/refined.json) at 1,310 pc spans 16.65″. The alternating views come from continuous camera motion. The model clock interpolates monotonically through year 288 at frame 480. The renderer interpolates **cell-integrated** optical and pressure contributions between 161 four-year outputs before projecting them. It uses a 521 × 521 angular grid and a 0.074″ Gaussian response. The final [false-color transfer](src/transfer.py) enhances line ratios, including a 68-fold nitrogen scale. Violet maps integrated pressure in gas hotter than 200,000 K. It is a qualitative diagnostic, separate from the optical lines.

[Reproduction, checks and exclusions](REPRODUCE.md) · [Scientific references and rights](NOTICE.md) · [Optical history](config/optical.csv)
