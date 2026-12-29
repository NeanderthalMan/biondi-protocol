# Ways to lock on to bare ground

A single scan follows points that look the same from every angle. Bare ground has few, so the
blind height test found 13 usable windows in a Syrian desert scene and failed
([blind-height.md](blind-height.md)). Two ways round that were tried on 24 December 2026, on open data
(beads bp-qiv.12 and bp-qiv.14). Both work. Neither sees underground.

All of this is exploratory. No area, statistic or pass mark was fixed beforehand.

## Two scans from the same place

Speckle repeats when a second scan is taken from nearly the same orbit position, so all
undisturbed ground can be compared. `biondi/pair.py` aligns two Capella scans, removes the phase
the orbits and elevation model predict, and measures coherence: 1 is unchanged ground, 0 is none
in common. `experiments/west_angelas.py` runs it on five scans of an iron-ore mine in Western
Australia, 25 July to 14 August 2024, with baselines of 12 to 277 m. They were picked from
metadata. A strip of 0.48 km by 3.3 km of slant range is used.

![coherence and phase](../experiments/out/west_angelas.png)

| Ten pairs, 3 to 20 days apart | |
|---|---|
| Median coherence | 0.49 to 0.54 |
| Median with the second scan slid 60 m (the floor) | 0.035 |
| Boxes of about 5 x 7 m above the floor's 99th percentile | 90 to 92% |
| Loops of three scans, median misclosure | 3 to 8 degrees (noise gives 90) |

- **The geometry is right without fitting.** After removing the predicted phase of the 25 to 28
  July pair, 0.05 cycles per km is left. With the sign reversed, 28 are.
- **It follows the terrain** in pairs with enough baseline. In the eastern part, seven pairs of
  98 m or more give 0.90 to 1.05 metres per metre. The western part is less steady, 0.8 to 1.7,
  and in the pits the match is poor. The split into areas was made after seeing the maps. The elevation
  model is about ten years older than the scans, so mining since then is a likely reason; it was not checked.
- **What it could detect.** The phase of a patch of about 55 x 85 m against its surround differs by
  0.08 to 0.10 mm of line-of-sight motion in the median, and 0.3 to 0.5 mm at the 95th percentile, for the three pairs
  with baselines of 40 m or less. A patch that sank by a millimetre between scans should stand
  out. At 98 m and above, errors in the elevation model push the 95th percentile to 1.4 to 5.4 mm.
- The dark lines and areas look like haul roads and working faces. That is a reading of the
  picture, not checked against a mine plan.

Aligning these images took four corrections: a timing offset per scan, a rotation (up to 2.8 range
pixels across the strip), a pixel-size difference (0.05% for 14 August), and a focus difference
between scans. Leaving any out lowers coherence and can look like disturbed ground.

A motion of known size was tried next, at Kilauea. The preset test failed, mostly because of weather: [kilauea.md](kilauea.md).

## Adding weak patches of one scan

`experiments/height_pooling.py` averages the height curves of k x k neighbouring windows, after
taking out each window's own level and the range tilt that `Scene.range_defocus` predicts. A patch is kept
if it beats 99% of patches whose curves were first rolled by random heights. One offset per scene is fitted.

| Scene | Single windows kept | 9 x 9 patches kept | Error, 9 x 9 | Best guess without the scan | Metres per metre |
|---|---|---|---|---|---|
| Syria | 7 (0.1%) | 3,315 (35%) | 7.5 m | 14.8 m | 0.79 |
| Morocco | 144 (2%) | 2,506 (30%) | 7.2 m | 14.3 m | 0.86 |
| Giza, September | 654 (9%) | 4,625 (64%) | 7.5 m | 6.3 m | 0.63 |
| Giza, October | 715 (8%) | 4,334 (50%) | 7.8 m | 6.9 m | 0.82 |

- Windows too weak to use alone do hold height. Lined up on the elevation model, those with a
  peak below 0.08 beat every one of 200 random deals of the same heights, in all four scenes.
- The scan follows the real terrain better than any elevation model slid 1 km or more, at every
  patch size in all four scenes (p = 0.011 to 0.013, the smallest these scenes allow).
- At this patch size it beats guessing in Syria and Morocco. At Giza, where the ground is nearly a smooth slope, it does not.
- The price is detail. A 9 x 9 patch is about 0.3 km of azimuth by 0.5 km of slant range, and patches overlap, so
  the counts are not independent readings. The scale falls below 1 as patches grow, which smoothing would cause.
- A first version averaged raw curves against a scrambled-looks threshold and found nothing. This
  version was written after seeing that, so it needs a preset test on an unseen scene.

## What was already done

Bright points measured by refocusing the whole aperture, and the source of the range tilt, are in
the README under "Where the height tilt came from". The offset per scene is still unexplained.
