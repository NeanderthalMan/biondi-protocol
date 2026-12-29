# Back to basics: did we miss anything?

28 December 2026, bead bp-qiv.51. The physics was worked out again from the start, and Biondi's other papers and his patent were read, not only the three
used before. Everything here is exploratory. No preset test was run.

> **29 December 2026:** the second open route below, P- and L-band radar through thin dry roofs, was tried on its control site and stopped. See [safsaf.md](safsaf.md).

**We missed several things. None of them rescues the pyramid claim, and two make it weaker. Two open routes to a real void, both under a thin roof.**

## What changed

| Earlier statement | Now |
|---|---|
| Biondi never states the offset between looks | **Wrong.** His patent explains it and his Morandi bridge paper gives it: 1.9 Hz, 800 pairs, 20 x 20 pixels, 600x oversampling. Tested below. |
| A better detector for one scan is what is needed | **Partly wrong.** We knew ours could miss ground that all shakes together. It turns out no comparison of a single scan with itself can see it, on plain ground. Two scans from the same place can. |
| A void multiplies ground motion by 3 at most | **Wrong for thin roofs.** Up to 60 times has been measured over a lava tube. It still looks right for deep voids. |
| Khufu's chambers add 0.00006 to 0.0009 µm | **Too low.** The formula left out a term. Now 0.0007 to 0.007 µm, and up to about 0.03 if one field survey is taken at face value. |
| Radar cannot see into dry rock at L or P band | **Too strong.** About 5 m of very dry rock is possible on paper. At X band the old statement holds. |

## Why Khufu stays out of reach

Three separate limits, each enough alone.

**1. The ground does not move enough, whatever the chamber does.** All the shaking between 1 and 50 Hz at a site beside a large city comes to about 0.5 µm. If a chamber doubled every
bit of it, that would still be half the smallest motion any method could take from one scan, and that limit needs the whole face of the pyramid, not the part over a chamber:

| Patch moving together | Smallest motion, ground 10 dB above noise | 20 dB |
|---|---|---|
| 10 x 10 m | 66 µm | 21 µm |
| 50 x 50 m | 13 µm | 4 µm |
| The whole face of Khufu | 3.6 µm | 1.1 µm |

These are limits set by radio noise alone, for cells of 0.2 x 0.2 m. The best confirmed measurement from orbit is
[0.10 mm RMS](https://strathprints.strath.ac.uk/95237/), on reflectors fixed to shakers. Averaging scans does not close the gap: the King's Chamber would need about 600 million in the most favourable case.
The city figure is a noise model times ten. No measured amplitude at Giza was found.

**2. Radar does not get in.** Engineers from SRI and Ain Shams University [measured the rock at Giza in 1974](https://www.ldolphin.org/egypt/egypt1/index.html): 6 dB lost per metre at 10 MHz and 25 dB per metre at 150 MHz.
Their one echo from a known space came through 1.65 m. They blamed damp in the rock. X-band is 60 times higher in frequency. Through 40 m and back, even the driest limestone we found figures for would cost over 1,000 dB.

**3. The depth axis has no source.** In every version of the method depth comes from a speed and a frequency the authors pick. The wave they cite never appears in the calculation. Between the preprint and the published paper two of the
constants changed, and the stated resolution went from 3.71 m to 0.92 m.

## What Biondi's other papers say

- **The 12,500 Hz is probably a sampling rate.** An offset of 1.9 Hz is about 0.4 ms of flight, and the fastest rate that spacing can carry is about 1,250 Hz, the "vibration" the bridge paper reports. The pyramid's figure looks like the same thing. This is our inference.
- **The volcano check cannot be right as described.** The Vesuvius paper lays radar spectra reaching about 1 kHz over records from two seismometers, VCRE and VBKN. Both record 100 samples a second
  ([INGV station list](https://webservices.ingv.it/fdsnws/station/1/query?network=IV&station=VCRE,VBKN&level=channel&format=text)), so they hold nothing above 50 Hz. It is the only comparison with a ground sensor we found in his own papers.
- **Motion on the surface can be measured, and that part is sound.** Former co-authors tested it on shakers (1 to 4 Hz, down to 0.10 mm) and on a [Glasgow bridge](https://strathprints.strath.ac.uk/95029/). They also read [87 Hz from a van](https://strathprints.strath.ac.uk/92694/) with its engine running.
  They follow one bright point through short looks. None of it concerns depth.
- **No missing step that brings in depth was found.** The papers mention splitting the range band as well, but no working description uses it.
- **Not read:** two papers on combining frequency bands, his power-line paper (its site refused), and two conference papers from 2014 and 2015 on radar tomography and buried targets. The last two could matter.

## Biondi's own settings, tried

`experiments/stated_offset.py`, on the Capella scan of 4 October 2024, 24 places per scene. The tile grid allows steps of 0.59 ms, against his 0.4 ms.

| Scene | How far the strongest rhythm stands out |
|---|---|
| Khufu, west face | 6.7 |
| Open desert | 3.5 |
| Noise | 3.1 |
| Khufu's brightness with random detail and nothing moving, 8 copies | 6.6 to 7.5 |

**Khufu does stand out from the desert, and nothing has to move for that.** Copies that keep only its brightness score the same. With the brightness blurred over 3 or 5 pixels, 16 more copies give 5.8 to 7.3. Bright blocks on the face are enough. Anyone who
compared only pyramid with desert would take this for a detection.

Shaking all the ground by 1 mm added a little power at the right rate, 2 to 5 times the background at a typical place where 0.6 to 1.6 is normal, at 30, 300 and even 700 Hz. So our statement that nothing above 30 Hz reaches the output does not hold for these settings.
A millimetre at 700 Hz is a speed of 4 m/s, though, which no standing building has.

## One scan is blind to ground that shakes as one

Shaking puts a faint copy of the ground, a ghost, to either side of it. If everything in view shakes, the ghosts from the two sides cancel in any comparison of the image with itself. That is exact for plain speckle. Only contrast in
the scene, such as a bright post on dark ground, can give it away.

A second scan from the same place has the same speckle and a different shake, so subtracting leaves the ghosts. `experiments/two_scan_shake.py` tried this on two real scans of West Angelas, 11 days apart, with motion planted at 12 places:

| Motion planted | Patch of about 28 m, still ground round it: one scan / two scans | All the ground in view: one scan / two scans |
|---|---|---|
| none | 0 / 0 | 0 / 0 |
| 25 µm | **9** / 2 | 0 / **6** |
| 74 µm | **12** / 6 | 0 / **10** |
| 250 µm | 12 / 10 | 0 / 12 |
| 740 µm | 12 / 11 | 0 / 12 |

- For a patch, one scan does better. The ground changed between the scans (coherence 0.52), and the two shakes sometimes happened to be in step, which leaves nothing to see.
- 25 µm is the smallest motion found in this repository on real ground. The patch is large, 28 m along the track by the full 154 m of slant range used, and the motion was one steady rate.
- It matters for test 19, which found no shaking at Khufu or the Osiris Shaft. That test could not see the whole pyramid moving as one, as its write-up says.

## Two routes left open

**Thin roofs.** A roof much thinner than it is wide rings like a drum. At a lava tube in Utah with a roof of 0.5 to 1 m, the ground moved [up to 60 times](https://iris.uniroma1.it/retrieve/14f48333-7de2-4b7c-b8e3-6c1301fb803e/Grechi_Modal_2024.pdf) as much as the tube floor, near 17 Hz. Our estimate is 0.3 µm in ordinary ground noise and 3 µm beside a city.
That is still 10 to 100 times under what one scan can see over a patch that size. It would take a strong source, such as traffic, blasting or an earthquake, during the pass.

**P- and L-band radar through a few metres of very dry rock.** On paper a flat-walled room 10 m long under 5 m of the driest limestone stands 11 dB above the ground's own echo at P band and 16 dB at L band. Both figures are best cases: walls smooth and in line with the satellite's track, and rock losses assumed.
At 20 m it fails. Giza's rock is about 30 times too lossy.

What is new is the data. ESA's BIOMASS satellite is flying its repeated passes over Egypt and Arabia now, and NASA's NISAR released checked L-band images in November. Both are in public catalogues, and need a free account to download.
Nobody appears to have published a void seen through a rock roof from orbit.

A fair test, in order:

1. **Bir Safsaf, Egypt.** Old river channels under 1 to 2 m of sand. If these do not show, stop.
2. **Lava tubes in Arabia or Jordan with mapped roofs under 5 m**, against stretches of the same lava with no tube. Collapsed openings are visible from above, so only roofed stretches away from them count.
3. The limestone caves of the Nullarbor in Australia, if step 2 works.

The likely result is a null: real tube walls are rough and curved. But this is the first route in this project where the signal could come from the void itself.

## Limits

- The papers were read by three separate agents. The claims this page leans on most were checked again at the source: the offset, the seismometer rates, the Giza losses and the 0.10 mm.
- The ground-motion figures are good to a factor of three at best. The survey behind the 0.03 µm, over a cavern 70 m down in Hungary, rests mainly on one station and shows in sideways motion only.
- The numbers for rock losses at P and L band are for other rocks. No figure for dry limestone at a desert surface was found.
- Limits set by noise assume a steady shake. Irregular shaking is harder to find.

## Running it

```
PYTHONPATH=.:experiments python experiments/basics.py           # 3 seconds, no data
PYTHONPATH=.:experiments python experiments/two_scan_shake.py   # 4 minutes
TILE_CACHE=<folder> PYTHONPATH=.:experiments python experiments/stated_offset.py   # a minute once the tiles are read
```
