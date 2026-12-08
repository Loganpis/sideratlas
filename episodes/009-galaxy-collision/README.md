# NO.009 — THE GALAXY COLLISION

Two model galaxies interact through gravity over **493.3 million years**. They draw out stellar tidal tails, make four close passages and form a dominant stellar concentration containing stars from both progenitors.

**[Watch the 32-second Reel](https://github.com/Loganpis/sideratlas/releases/download/no009-v1.0.0/SiderAtlas-No009-460k-Galaxy-Collision-Exploratory-Provisional.mp4)** · [Release](https://github.com/Loganpis/sideratlas/releases/tag/no009-v1.0.0)

<a href="https://github.com/Loganpis/sideratlas/releases/download/no009-v1.0.0/SiderAtlas-No009-460k-Galaxy-Collision-Exploratory-Provisional.mp4"><img src="cover.jpg" width="270" alt="The two simulated galaxies and their tidal structures at 13 seconds"></a>

H.264 MP4 · 1080 × 1920 · 30 fps · 960 frames · 32.000 seconds

## Physical model

AGAMA supplied action-based initial models. A patched GADGET-4 build evolved **460,000 particles** under collisionless gravity using symmetric fast multipole forces and hierarchical timesteps. The calculation includes 148,000 stellar particles and 312,000 particles in live dark-matter halos. The 230,000- and 460,000-particle runs show broadly similar orbital decay and returning passages. In the refined run, the shared stellar concentration persists through the last 68.8 Myr.

The renderer interpolates stellar trajectories between saved states and maps projected stellar density to light at two spatial scales. Playback advances linearly through simulation time. This is a numerical visualization and contains no telescope observations.

## Scientific limitations

The collisionless model omits gas dynamics and star formation. The estimated third and fourth core separations, 0.18 and 0.24 kpc, fall below the 0.28 kpc stellar spline softening scale. Precise late core motion and coalescence timing therefore remain unresolved. The isolated-progenitor qualification requirement was unmet. This is an exploratory calculation. The resolution comparison supports the broad encounter sequence and leaves quantitative convergence unestablished.

## Sources and attribution

- Galaxy initial conditions. [Vasiliev 2019, AGAMA](https://arxiv.org/abs/1802.08239)
- Gravitational integration. [Springel et al. 2021, GADGET-4](https://arxiv.org/abs/2010.03567)

SiderAtlas · @sideratlas. The video, cover and caption retain their existing rights under the [collection's licensing policy](../../LICENSE). This compact release identifies the local run and approved export through [provenance](provenance.json). The simulation inputs, source and particle histories are outside the bundle, so reproducing the run requires additional material.

[Instagram caption](instagram-caption.text)
