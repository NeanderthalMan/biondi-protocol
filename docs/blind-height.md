# Blind height test

Entry 6 in [PREREG.md](../PREREG.md). `scan.heights` reads height from how a point shifts between
look pairs. It was tuned on Giza, so its accuracy there was not a fair test. Here the sites,
settings and pass marks were committed in a1ffbd7 before either image was downloaded, and each
site was scored once.

**Outcome: fail.** The preset rule needed both sites to pass. One did.

| | Mark | A, Syrian desert | B, near Agadir, Morocco |
|---|---|---|---|
| Usable cells | at least 100 | **13** | 156 of 8,379 |
| Responds to terrain | p < 0.05 | not scored | 1.05 m per m, p = 0.012 |
| Calibrated | 0.75 to 1.25 m per m | not scored | 1.05 |
| Useful: held-out median error | below the best guess without the scan | not scored | 9.7 m against 11.4 m |
| Result | | **Fail** | Pass |

B's scrambled-looks run fails the second and third marks (0.41 m per m; 12.2 m against 9.9 m).
It passes the first, as it did at Giza: scrambling keeps the average look separation, so some
height survives it.

## After the fact

These checks were chosen after seeing the result (`experiments/blind_height_posthoc.py`). They do
not change the outcome.

- **A had too few cells because the ground is featureless.** The file is intact and the ridge is
  plain in the image. The method needs sharp points that stay put between looks, and natural
  desert has few. The rule that picked the site looked for bare ground and relief, and did not
  ask for such points.
- **With a lower correlation threshold, A does follow the terrain.** At 0.12 instead of 0.22 it has
  140 cells, 0.85 m per m, p = 0.011. This suggests the threshold is too strict, but needs a new
  preset test to count.
- **B's pass is thin on usefulness.** Resampling whole 800 m strips, the 1.6 m margin over the guess
  has a 95% range of -0.5 to 18.9 m, from only six strips. Most of its cells are in the built-up
  strip by the coast.
- **B needed an offset of 59 to 71 m and a tilt of -28 to -37 m per km.** Giza needed a similar
  tilt. Neither is explained.

## What it means

The height axis is probably right: the scale is close to 1 at B, and at Giza where it was tuned.
As it stands the method works only where there are buildings or other sharp points, it covers about
2% of cells there, and it needs a fitted offset and tilt. It measures the surface. Nothing here
bears on what is underground.

Limits: two sites; the elevation model is itself good to a few metres and dates from 2011 to 2015;
the displaced-terrain test has about 80 offsets, so p cannot go below 0.012.

Data: Capella Open Data, items `CAPELLA_C21_SP_SLC_HH_20261124060830_20261124060904` (A) and
`CAPELLA_C10_SP_SLC_HH_20240801012607_20240801012639` (B); Copernicus DEM GLO-30; ESA WorldCover 2021.
