# biondi-protocol

A re-implementation of the processing chain in Biondi & Malanga, "Synthetic Aperture
Radar Doppler Tomography Reveals Details of Undiscovered High-Resolution Internal
Structure of the Great Pyramid of Giza", Remote Sens. 2022, 14(20), 5231
(<https://www.mdpi.com/2072-4292/14/20/5231>), run on simulated data, on five open
real images of Giza, and as a blind test over mapped tunnels at Hoover Dam.

The paper was retracted on 10 August 2026 (Remote Sens. 2026, 18(16), 2679). The notice
cites "serious methodological flaws and statistical errors" without listing them, and
says the authors disagree.

## Verdict

**Start with the [final report](docs/final-report.md)**, 29 December 2026, updated 31 December. It stands on its own.

The chain as published does not detect voids, and a single-pass method of this kind
cannot: see [docs/negative-result.md](docs/negative-result.md). For a step-by-step
account written for a general reader, see
[docs/biondi-protocol-explained.pdf](docs/biondi-protocol-explained.pdf).

The physics and Biondi's other papers were gone through again on 28 December 2026:
[docs/back-to-basics.md](docs/back-to-basics.md) lists what we had missed. The verdict stands.

A different and ordinary method does find voids that make the ground sink: many radar passes over years.
A preset test over Germany's salt caverns passed on 24 December 2026 ([below](#salt-caverns-from-many-passes)),
and another over mapped potash mines in New Mexico on 25 December ([below](#mapped-mine-workings-from-many-passes)).

## What can and cannot be reproduced

The paper's images cannot be regenerated. Its inputs are COSMO-SkyMed Second Generation
spotlight SLCs from the Italian Space Agency, its Data Availability Statement reads "Not
applicable", and no code was released. The method section also leaves out most of what
an implementation needs. So this repo reproduces the chain, block by block as the paper
describes it, and tests it on scenes where the truth is known.

| Paper (Fig. 9) | Here | Left open by the paper, and the choice made |
|---|---|---|
| 1. One SLC | `biondi/sim.py` | Real data unavailable. Simulated spotlight SLC: point scatterers with a range-displacement history, speckle, noise. |
| 2–3. Doppler band-pass, master and slave | `biondi/subaperture.py` | Each sub-look keeps half the Doppler band (stated). Number of sub-looks, master–slave offset and taper are not stated in this paper: 32 looks, adjacent pairs, no taper. His bridge paper gives 800 pairs 1.9 Hz apart; tried in [docs/back-to-basics.md](docs/back-to-basics.md). |
| 4. Tomographic line | `line` argument | A list of pixels. |
| 5. Pixel tracking | `biondi/tracking.py` | No equation in the paper. Normalised cross-correlation of detected patches with a 1/100-pixel peak, after the 2019 ships paper (Remote Sens. 11, 1637). Window 16 × 32 pixels. |
| 6. Eqs. 21–24 | `biondi/tomo.py` | How the complex series is formed (here range + j·azimuth shift), where a baseline comes from in one pass (here sub-look centres spread over a 42 km aperture), which wavelength enters K_z (here the 0.24 m acoustic one), number of depth bins (here one per look). |

Two precursor papers were read first for the missing parameters; the rest and his patent on 28 December 2026 (Remote Sens. 14, 3828 and
11, 1637). The first repeats the same description without numbers. The second gives
numbers that conflict with each other (128 × 128 against 48 × 48 windows, 64× against
200× oversampling).

## Could any version of this detect a void?

The test this repo is working towards is a blind detection of mapped voids. Every preset
test so far and its outcome is in [PREREG.md](PREREG.md).

[docs/forward-model.md](docs/forward-model.md) works out how far the ground over a void
moves and compares it with the smallest motion one radar pass can register.

![forward model](experiments/out/forward_model.png)

A passive void, including the chambers in Khufu, moves the surface by a few thousandths of a
micrometre or less (corrected on 28 December 2026). The best floor a single pass could reach is a few micrometres, and
the floors measured here are 400 to 1,000. Only a tunnel with trains in it comes within a
factor of ten.

[docs/wave-simulation.md](docs/wave-simulation.md) simulates waves passing over buried rooms. The rooms do change the
surface motion, by 8 percent at most for a chamber 60 m down and about eight times over a 4 m roof, but one radar pass could not see either.

[docs/bridge-check.md](docs/bridge-check.md) tries the phase detector on real motion, two Nile
bridges under traffic. It found none, though it finds 0.2 mm planted on the same decks.

## Results

All of this is simulated data. Numbers are in `experiments/out/results.json`.

![tomograms](experiments/out/tomograms.png)

**The chain returns a tomogram for any input.** With evenly spaced looks, Eq. 24 is a
Fourier transform of the tracked-shift series with the frequency axis relabelled as
depth. Fed white noise it produces an image with peak-to-median contrast 3.3; fed
speckle, 4.6; fed a field of scatterers, 5.1 to 5.8.

**A 12.5 kHz vibration leaves the output unchanged.** The scene with every scatterer
vibrating at 12.5 kHz and 1 mm gives the same tracked shifts as the identical scene
with nothing moving (rms 0.029 against 0.029 pixel in azimuth, 0.009 against 0.009 in
range), and the two tomograms correlate at 0.97. The largest difference in any single
shift is 0.02 pixel, and it comes from the simulator: paired echoes of the vibration
land far outside the image and wrap back in as faint ghosts at full strength, which a
real processor would attenuate. The single-target sweep below, sized so nothing wraps,
shows exactly zero.

**Shuffling the look order does not destroy the image.** If depth were encoded in the
order of the looks, permuting them should wreck the result. Contrast goes from 5.1 to
4.0, about where speckle sits.

![sweep](experiments/out/sweep.png)

**The tracker responds only to motion slower than the sub-aperture.** Each sub-look
integrates 7.5 s of a 15 s aperture. A 1 mm vibration moves the tracked azimuth
position by up to 0.08 pixel when its period is several seconds, by less than the
tracking step above about 2 Hz, and by nothing at all from 30 Hz to 12.5 kHz (with 32 looks; closely
spaced looks do let a little through, see [docs/back-to-basics.md](docs/back-to-basics.md)). The
range shift never changes: 1 mm is 1/300 of a range pixel. The slow-drift scene (20 s
period, 5 mm) confirms the tracker works when there is something for it to see: shifts
change by up to 0.2 pixel and the tomogram decorrelates from the stationary one (0.31).

One test pins the physics the tracker does measure. A scatterer under constant range
acceleration should appear shifted in azimuth between sub-looks by
`(2 a Δt / λ) · (T / B) · fs` pixels. Predicted 0.629, measured 0.62 to 0.64.

What these results do not show: anything about the real Giza data, or about processing
steps the authors used and did not describe. They show that the chain as published
has no path by which kilohertz vibration, or anything below the surface, reaches the
output, and that structured-looking output appears without any structure in the input.

## Results on real data

`experiments/umbra.py` runs the same chain, with the same settings, on two of Umbra's
open spotlight images of Giza (X-band, VV, CC BY 4.0, Umbra Lab Inc.):

| Collect | Aperture | Pixel, range x azimuth |
|---|---|---|
| 8 February 2023 | 1.2 s | 0.385 m x 0.80 m |
| 8 March 2023 | 5.0 s | 0.23 m x 0.21 m |

The second is close to the staring-spotlight regime the paper used. Numbers are in
`experiments/out/umbra_results.json` and `umbra5s_results.json`.

![lines](experiments/out/umbra5s_lines.png)

![5 s tomograms](experiments/out/umbra5s_tomograms.png)

![1.2 s tomograms](experiments/out/umbra_tomograms.png)

| Input | rms azimuth shift (px), 1.2 s / 5 s | tomogram contrast, 1.2 s / 5 s |
|---|---|---|
| Khufu, across the lit face | 0.031 / 0.026 | 4.7 / 3.9 |
| Khufu, apex down into the dark side | 0.032 / 0.026 | 4.2 / 4.0 |
| Open desert | 0.028 / 0.025 | 5.6 / 3.4 |
| White noise in the image's band | 0.022 / 0.020 | 3.3 / 3.7 |
| Khufu across, look order shuffled | 0.031 / 0.026 | 4.6 / 3.4 |

**The pyramid is not distinguishable from open desert, at either aperture.** The
tracked shifts over Khufu are a few hundredths of a pixel, the same size as over bare
ground and a little above white noise. Tomogram contrast for every input falls between
3.3 and 5.6, and which input ranks highest changes from one image to the other: desert
in the first, the pyramid in the second, with white noise in between.

**A longer aperture did not bring out a signal.** Going from 1.2 s to 5 s quadrupled
the azimuth resolution and the time between sub-looks. The shifts over the pyramid
stayed at the noise floor.

One thing seen in the first image did not hold up. On the 1.2 s line from the apex
into the shadow, shift noise correlated with radar brightness at -0.69 and the
tomogram seemed to change where the line left the lit face. In the 5 s image the same
line shows no such change (correlation 0.02), and the white-noise control alone gives
correlations of -0.31 and +0.38. Neighbouring pixels on a line share most of their
correlation window, so 64 pixels are far fewer than 64 independent samples, and that
statistic is not reliable at this length.

Limits of these runs. They are two images from a different sensor than the paper's,
and 5 s is still a third of its 15 s. The lines were placed by eye, because the
February file's geolocation puts Khufu about 450 pixels from where it appears. The
correlation window is fixed at 16 x 32 pixels, so it covers less ground in the finer
image. The depth axis is whatever Eq. 24 assigns under the choices listed above and
has no calibration against the building.

## Blind test on known tunnels: Hoover Dam

Giza offers no ground truth the method can be scored against, so the chain was also
run where large voids are mapped: the tunnels in the canyon walls at Hoover Dam.
Umbra's open archive has one spotlight collect (14 June 2023, 2.4 s aperture,
0.39 m x 0.42 m pixels). This file's geolocation was checked first: the four intake
towers and both spillways project onto their images to within a few tens of pixels.

The lines and the scoring were fixed and committed (`experiments/hoover_plan.py`,
`hoover_lines.json`, commit 27e0726) before any tomogram was computed.

- Twelve lines, 192 m long with 64 points, cross a tunnel corridor at right angles:
  three each over the Nevada and Arizona penstock corridors (a 30 ft steel header in a
  37 ft tunnel plus the 50 ft inner diversion tunnel, 90 to 180 m below ground) and
  three each over the two outer 50 ft spillway tunnels (160 to 260 m down).
- A point is "void" within 25 m in plan of a mapped tunnel and "clear" at 60 m or more.
- Each line has a control: the same line moved 350 m inland, scored with the same mask.
- Per point, E is the tomogram energy and C its peak over its median. Per line,
  D is the mean over void points minus the mean over clear points.

![hoover lines](experiments/out/hoover_lines.png)

![hoover scores](experiments/out/hoover_scores.png)

| Pre-set statistic | Over tunnels, mean D (p against zero) | Controls, mean D (p) | Tunnels against controls, paired p |
|---|---|---|---|
| E, tomogram energy | -0.005 (0.75) | 0.73 (0.66) | 0.37 |
| C, peak over median | 0.10 (0.59) | -0.09 (0.55) | 0.45 |

**Neither statistic separates ground over a tunnel from ground beside it.** The
p-values are from random sign flips over the twelve lines.

One thing in the scores looked like a signal, so it was followed up after the fact.
E is higher over the tunnel on 10 of the 12 lines (sign test p = 0.04; the mean test
misses this because two lines have large outliers). It does not survive two checks.
The controls show a larger effect of the same kind (median E ratio 0.17 in log10
against 0.11 over tunnels; tunnels beat their control on 8 of 12 lines, paired
p = 0.84). And the ground over the tunnels is on average 4.1 dB darker in the radar
image than the ground beside them, against 0.15 dB on the controls; across all 24
lines the E ratio correlates with that brightness difference at -0.60. Darker ground
tracks worse, and the tunnel corridors happen to run under the darker canyon-side
slopes. These follow-ups were not pre-set and are marked `post_hoc` in
`experiments/out/hoover_results.json`.

Limits. The tunnel positions are OpenStreetMap traces with no stated survey source;
their lengths agree with Bureau of Reclamation figures to about 10 percent, and they
are probably good to 20 m. Reclamation publishes sizes and elevations but no
coordinates. "Above the tunnel" means vertically above. The canyon is steep and the
image is laid over, so a pixel also holds returns from other ground at the same range.
Some of the tunnels hold water or steel pipe, not air. The dam's own galleries and
elevator shafts were left out because their plan positions are not published. One
control line crosses a spot where the tracker lost lock (shifts of several pixels),
which is the outlier in the left panel. Twelve lines can only detect a large effect.

## Seyfzadeh's version of the method

Manu Seyfzadeh reports an independent replication and describes his settings in public
posts (facebook.com/manu.seyfzadeh.2025, mainly "The Great Pyramid Experiment. Part III").
`biondi/seyfzadeh.py` implements that description: 50 look pairs offset by 88 Hz, 32 x 32
complex correlation, subtraction of two flanking arcs, an ellipse test on every 25-look
window, and a cosine and sine fit per depth scored by adjusted R². His code was not
available. What he does not state, and what was chosen instead, is listed in the module.

| Input | Pixels passing, 0.7 s | Median best R², 0.7 s | Pixels passing, 5 s | Median best R², 5 s |
|---|---|---|---|---|
| Khufu, four range lines | 58% | 0.22 | 98% | 0.31 |
| Open desert, four range lines | 62% | 0.24 | 99% | 0.32 |
| White noise | 39% | 0 | 86% | 0.29 |
| Khufu, look order shuffled | 36% | 0 | 85% | 0.24 |

**The pyramid does not score above open desert.** Both score above noise and shuffled
looks, so the images do hold ordered shifts, but they are not specific to the pyramid.

On the pre-set Hoover Dam lines the mean best R² over tunnels exceeds the ground beside
them by 0.022 (p = 0.28), against 0.007 on the controls (paired p = 0.55): no detection.

He also keeps a cell only if at least seven neighbouring positions are positive at the
same depth. That filter keeps 47% of cells on Khufu, 56% in open desert and 15% in noise:

![persistence](experiments/out/seyfzadeh_persistence.png)

His later models use about 3,200 looks, 1,900-look windows and a 1 Hz offset, and their
best adjusted R² is 0.004. The same settings here give at most 0.007 on Khufu, 0.008 in
desert and 0.011 in noise. At so small an offset 80 to 99.9% of the shifts are exactly
zero at the tracker's 0.01 pixel step, and on 10 of 12 Khufu pixels all of them are.

Limits: Umbra data, not his Capella or ICEYE scenes; one image per aperture length; the
unstated choices could matter; the high-count run has 12 pixels per input.

### The one published repeat, rebuilt

P. Canini reproduced Seyfzadeh's figure of the Osiris Shaft from an open ICEYE scan. We get the
same map (rank correlation 0.87), but the cluster over the shaft is missing from 8 other slices of the same
scan (p = 0.79) and moves from 14 m to 6 m when the filter is widened. See
[`docs/osiris.md`](docs/osiris.md).

### A vibration detector from the whole scan

`experiments/whole.py` separates motion from still clutter by the two ghosts a vibrating point
leaves. It finds planted 1 mm motion at every desert spot tried, where pixel shifts find 0 to 31%,
with the right rate and size. It finds no vibration at the Osiris Shaft or on Khufu, though it
would miss all the ground there moving together. See [`docs/whole-scan.md`](docs/whole-scan.md).

A version for bridge decks finds no motion on two Cairo bridges, where 0.1 to 0.4 mm would have
shown, and none at an iron-ore plant. See [`docs/known-motion.md`](docs/known-motion.md).

## How small a vibration could be detected?

`experiments/injection.py` makes a disc of real desert in the 5 s Giza image move by a
known amount along the line of sight, in its own phase history, and asks whether each
version notices. The scores and the 5 percent false-alarm threshold were fixed first.

![injection](experiments/out/injection.png)

- **At 1 mm and below, no version detects anything**, at any frequency from 0.1 to 100 Hz.
- At 3 mm our tomogram peak finds 5 Hz motion at 83% of sites, and the plain shift series
  finds 1.6 to 100 Hz at 83 to 100%. At 10 mm most frequencies above 1 Hz are found.
- Adjusted R² with Seyfzadeh's settings never passes 50%, even at 10 mm. It measures how
  well a sinusoid fits, not how large the motion is, so it discards most of the evidence.

3 mm is about a tenth of the radar wavelength, where the motion starts to break up the
image. So the null results above exclude millimetre motion only. They cannot exclude
smaller motion, and a map made with these settings on this image cannot show it either.

The same script tests why real scenes beat white noise. Noise given Khufu's smoothed
brightness (5 pixels) and no motion has a median best R² of 0.32, against 0.31 for Khufu,
so brightness variation is enough to explain Khufu's score. It is not enough for the
desert (0.28 against 0.32), and in both scenes the real shift series is 14% larger than
its look-alike's. That remainder is unexplained.

Limits: one image, 24 desert sites per cell, and motion uniform across the disc. The
3,200-look settings were not tested.

## Do the tomograms repeat?

Voids do not move, so a real detection must recur at the same place on another date.
Capella's archive has two long scans of Giza, 16 September 2024 (31.9 s) and 4 October
2024 (32.9 s). `experiments/repeat.py` compares depth profiles at 96 matched positions on
the east faces of Khufu and Khafre and in two areas of desert. Areas, scores and the
threshold (p < 0.0125 on four tests) were committed in c08235b before scoring.

![repeat](experiments/out/repeat.png)

| Area | Our chain, r (p) | Seyfzadeh's score, r (p) |
|---|---|---|
| Khufu | 0.09 (0.050) | 0.06 (0.19) |
| Khafre | 0.07 (0.20) | -0.12 (0.95) |
| Desert B | 0.06 (0.15) | 0.21 (0.013) |
| Desert C | 0.04 (0.20) | 0.01 (0.43) |
| Desert B, 3 mm vibration planted | 0.53 (0.008) | 0.29 (0.008) |

**No pyramid profile repeats at the threshold set beforehand.** The test does respond to
motion: 3 mm planted at 1 Hz repeats clearly. Khufu in our chain comes closest, and is not
far from chance; it fails on a third scan (below). The best match in unaltered data with
Seyfzadeh's score is empty desert.

The longer aperture does help. At 1 Hz our chain now finds 1 mm at 82% of sites, where it
found almost none at 5 s. At 0.3 mm and below, nothing is found at 0.2, 1, 5 or 20 Hz.

Limits: the two scans look from different directions, so motion that is not vertical would
differ between them. Neighbouring positions are averaged, so features under about 20 m
across are blurred. 400 looks were used, not 50, to reach 50 m of depth without aliasing.

### A third scan

Khufu's near miss was tested once more, on ICEYE's open 17.8 s dwell of Giza from 2 June
2025 (`experiments/repeat_third.py`, plan committed in ba5298f before scoring). The single
test was whether Khufu's profiles in our chain agree with the two Capella dates.

| Area, against both Capella dates | Our chain, r (p) | Seyfzadeh's score, r (p) |
|---|---|---|
| Khufu (the test) | **-0.01 (0.52)** | -0.03 (0.62) |
| Khafre | 0.01 (0.45) | -0.07 (0.93) |
| Desert B | 0.01 (0.39) | 0.05 (0.23) |
| Khufu, 1 mm planted in all three | 0.02 (0.38) | -0.01 (0.57) |
| Khufu, 3 mm planted in all three | 0.37 (0.013) | 0.21 (0.056) |

**The near miss does not hold up.** The planted 3 mm vibration is recovered, 1 mm is not, so
this excludes repeating motion of about 3 mm, not smaller.

Limits: ICEYE looks from the east and Capella from the west, so the face is laid over here,
and patches are smaller on the ground (3 m of slant range against 8 to 10 m). The metadata
placed Khufu 11 m off; positions were corrected by fitting the pyramid's outline.

## 5,000 looks on 32-second data

Capella's open archive holds two spotlight collects of Giza, 16 September and 4 October 2024,
with apertures of 31.9 and 32.9 s. That is twice the paper's 15 s, and enough Doppler
bandwidth for 5,000 distinct look positions. `biondi/scan.py` runs at that count.

![5000 looks](experiments/out/giza_5000.png)

**As published, it still does not single out the pyramid.** (`experiments/giza_5000.py`,
one line per input.) The tracker no longer has a step size, so no shift is exactly zero.

| Input | Tomogram contrast |
|---|---|
| Khufu, west face | 21.6 |
| Open desert | 18.5 |
| White noise | 16.0 |
| Khufu, look order shuffled | 2.8 |

Most of the image comes from neighbouring looks sharing nearly all their data: noise gives it
too. Khufu is highest, on one line, which is not enough to call a difference. Shaking the whole
Khufu chip by 1 mm at 30 Hz moves the tracked position by 0.00001 pixel.

**With a height axis taken from the orbit, the scan responds to real terrain, imprecisely.**
Over 16 to 18 degrees of view the orbit leaves its plane slightly, so a scatterer's height shifts
it between looks by a known amount. `scan.heights` averages the correlation of 5,000 look pairs
and reads height from that shift.

- Against the Copernicus elevation model the response is 1.12 (95% 0.92 to 1.24) and 0.92
  (0.66 to 1.13) metres per metre, after removing a quadratic surface in image position.
  Sliding the elevation model to any of 78 and 87 wrong positions never does as well (p = 0.01).
- It is not a usable elevation map. Only 9% of cells pass the correlation threshold. An offset of
  21 to 30 m and a tilt of about -43 m per km of slant range had to be fitted (the tilt is explained
  [below](#where-the-height-tilt-came-from)). Held-out
  median error is then 21 and 16 m, worse than guessing height from range alone (11 and 8 m).
- On the pyramids' west faces in October the median absolute error is 12 to 17 m; with the pairing
  scrambled it is 25 to 52 m. The other nine faces range from 16 to 133 m, and on several the scrambled
  version does better. They are steeper to the radar, so one window spans much of the pyramid's height.
- Scrambling is a leaky control: it keeps the average look separation, so some height survives.
- The height peaks are roughly 200 m tall (top row of the figure). A single surface can be placed more
  finely than that, but two layers closer together would merge into one.
- 128 pairs give the same answer as 5,000. The extra looks overlap and add no information.

**Nothing was seen below ground.** Echoes added 40 m under the flat ground west of Khufu pull
the peak down once they reach about -6 dB of the surface return, so a strong one would show. This
says nothing about weaker ones, and X-band is not expected to return from depth in rock.

**No vibration was found from 0.5 to 76 Hz** on Khufu, desert or city, reading 5,000 separate looks
of 150 bright points as phase. The test is weak: its limit is about 0.4 mm on Khufu, and it missed a
30 micrometre vibration that was added on purpose.

The height method was changed after seeing the data. The first version, fixed beforehand, failed
on Khufu and Menkaure by about 200 m; the steps since are listed in `experiments/giza_heights.py`.
A blind test on two other sites then failed its preset rule, one site passing: [docs/blind-height.md](docs/blind-height.md).

## Where the height tilt came from

**The tilt is a focusing error in the delivered images, and the metadata predicts it.** Cutting a
rectangle out of the fan-shaped frequency data trims the top of the band, which moves the band's
centre down by about 42 MHz (500 MHz pulse) or 50 MHz (600 MHz). Images from Capella processor versions
2.57 to 3.8 behave as if that shift was left out: points away from the centre row are defocused in
proportion to their distance, which reads as height. `Scene.range_defocus` computes it with nothing fitted.

`experiments/height_tilt.py` measures heights of single bright points by refocusing the whole aperture
(`scan.point_height`) in 16 scenes. Thirteen are from affected versions; three are later.

| Scenes | Tilt, m per km | After the correction |
|---|---|---|
| 11 used to find the cause | -34 to -54, within 6 of the prediction | -2 to 6 |
| Detroit, not used | -54.2 ± 1.0, predicted -52.6 | -1.9 |
| Shanghai, not used | -42.1 ± 2.4, predicted -46.7 | 3.1 |
| Syria, version 3.27 | 1.9 ± 1.8 | no correction applied |
| Mongolia, version 3.21, not used | -5.5 ± 8 | no correction applied |

Height error after the correction, fitting only one offset per scene, on held-out strips:

| Scene | As delivered | Corrected | Guess from range alone |
|---|---|---|---|
| Giza, September | 28.0 m | 6.1 m | 6.7 m |
| Giza, October | 29.0 m | 6.2 m | 11.0 m |
| Morocco | 10.4 m | 4.4 m | 9.9 m |
| Cairo | 30.9 m | 10.6 m | 5.1 m |

- Not explained: the offset, -36 to 58 m, different in each scene. One point of known height removes it.
- The cause is inferred from images, not from Capella's documentation. That it is fixed in later
  versions rests on two scenes, one with 11 points; a third had no usable points.
- Refocusing needs bright points. Plain ground still has no height in a single image.
- This is exploratory. The blind height test keeps its result.

## Locking on to bare ground

Two ways work, both exploratory ([docs/lock-on.md](docs/lock-on.md)). Two scans from the same orbit
position keep a median coherence of 0.49 to 0.54 over a desert mine for up to 20 days, where noise gives 0.035.
In a single scan, averaging the height curves of 9 x 9 neighbouring windows takes the Syrian scene from
7 usable windows to 3,315 overlapping patches, with a median error of 7.5 m. Neither sees underground.

A preset test of real motion failed ([docs/kilauea.md](docs/kilauea.md)). GPS recorded several centimetres of
sinking at Kilauea in August 2025. The scored pair gave 0.15 of it, and a repeat gave 0.73 but missed the second
pass rule. Weather delays of 10 to 20 mm across the frame are the likely reason.

## Salt caverns, from many passes

The first preset void test here to pass ([docs/caverns.md](docs/caverns.md)). It uses the vertical ground motion that
Germany's BGR publishes from years of Sentinel-1 data, not the single-image chain.

- 9 of 16 mapped cavern sites sink more than 95% of random places nearby. Chance gives about 1. Two halves of the
  sites each pass alone (p = 6e-6 and 5e-6).
- 2 of 10 stores in porous rock, with the same plant and no cavity, were flagged too. The caverns rank lower (p = 0.030).
- Seven real cavern sites gave nothing. A void that does not move the surface stays invisible, and sinking ground alone does not prove a void.

![caverns](experiments/out/caverns.png)

Searching without knowing the sites did not pass ([docs/blind.md](docs/blind.md)). Of the 20 strongest sinking places in the rest of
Germany, 5 had a mapped mine within 5 km and 4.2 were expected; most were lignite pits. With pits and similar causes ruled out, 20 new
picks gave 10 hits with 6.8 expected (p = 0.068). Several are at real deep mines, but sinking alone does not point reliably to a void.

## Mapped mine workings, from many passes

At Carlsbad, New Mexico, a preset test compared NASA's Sentinel-1 ground velocities with the government's outlines of the potash
workings ([docs/carlsbad.md](docs/carlsbad.md)). It passed from both viewing directions. The mined ground sinks about 2 mm per year more
than the ground beside it, more than at any of 2,000 wrong places, and the outline fits best exactly where the map puts it.
The mines were already known to sink, so this shows that the motion follows the voids, not that unknown ones can be found.

![carlsbad](experiments/out/carlsbad.png)

## Collapsed mines, from two height surveys

The first search here that finds underground workings without being told where they are ([docs/height-drop.md](docs/height-drop.md)). It is not
radar. It subtracts an old public lidar height model from a newer one and lists ground that fell by 0.9 m or more, using no mine map.

- **Exam:** a coalfield in southwest Pennsylvania, chosen by a separate referee and searched once. All 14 places listed were at longwall mines, and all 8
  mines that counted were found, with 1.2 expected by chance (p = 1.3e-7).
- **Flaw:** the session coordinating the work had read that region's mine map beforehand, though none of its heights. A clean second region is still needed.
- **Limits:** it finds ground that fell in between the two surveys. It cannot see voids that still stand, and gives no depth or size. Settling fill, landslides
  or pumping could fool it.

![height exam](experiments/out/height_exam1.png)

## Coal being mined, from repeated passes

A longwall coal face leaves a collapsing void behind it, and the ground above loses radar coherence as the
face goes by. At two mines in New South Wales with the panel's position known, that loss was found on free
Sentinel-1 data, p = 0.007 and 0.006 ([docs/longwall-test.md](docs/longwall-test.md), [docs/longwall-test-2.md](docs/longwall-test-2.md)).

A search with no mine map then failed its preset rule ([docs/blind-coal.md](docs/blind-coal.md)). It listed two places in a district
picked by a referee. One lies on a panel at the Ashton mine, within 134 m of where the coal face stood. The other
is a false alarm, probably an open cut. Five more working panels were missed, though the loss was measurable at all of them once
their positions were known.

A new search program then passed at two sealed sites, in Montana and Utah ([docs/blind-coal-2.md](docs/blind-coal-2.md)). Of three places listed, two lie on panels being
worked at the time, with the right direction and dates, p = 0.0002. The third is a false alarm, and two of the four panels scored were missed. The method sees ground failing over a void
as it is made. It cannot see a stable one.

## Old voids before they collapse, from repeated passes

![Ground sinking over the Stebnyk potash mine](experiments/out/collapse_stebnyk.png)

The abandoned potash mine at Stebnyk, Ukraine, collapsed into a 250 m hole in September 2017. Free Sentinel-1 data show the ground there sinking
from the first passes checked, in February 2016. The rule was fixed before the list of collapses was opened, and it passed: p = 0.0002 over two sites ([docs/collapse-test.md](docs/collapse-test.md)).
The other sealed site, a salt dome in Texas, showed nothing. Of six known collapses looked at first, one had a warning ([docs/collapse-warning.md](docs/collapse-warning.md)).

The places were given, not searched for. The method needs a roof that is already sagging, and it gives no date for the collapse.

A search of five other old mining regions with no map then failed its preset rule ([docs/old-mines.md](docs/old-mines.md)). It listed five places: one over an old mine, which chance would explain, and three landfills.
A search of seven salt and potash regions, with years of velocities, also failed its rule ([docs/salt-search.md](docs/salt-search.md)). It listed four places: one on open ground over a mine in use, one over a mine but on its tailings heap, two on other waste heaps, and no caverns.
It finds sinking ground, but most of the old coal and ore mines there are not sinking.

## Pooling points in phase

`scan.pool_in_phase` adds the vibration spectra of many points as amplitudes, not powers, so points that
move together reinforce each other. `experiments/pooling.py` plants motion at 80 sites of 40 points each
in the October image. Smallest motion found at 80% of the 60 city sites:

| Frequency | In phase | Powers averaged |
|---|---|---|
| 2 Hz | 0.27 mm | 0.47 mm |
| 7 Hz | 0.22 mm | 0.36 mm |
| 30 Hz | 0.29 mm | 0.41 mm |

- False alarms, against a target of 5%: in phase 5 of 80, powers 12 of 80. The averaged-power column
  is therefore flattered.
- If the points move out of step the advantage reverses: at 7 Hz, 0.35 mm for powers, and in phase never
  reaches 80%.
- In the desert neither reaches 80% even at 0.96 mm.
- **Khufu, 150 points on the west face: nothing found.** Planted 0.48 mm is found there and 0.24 mm is
  not, so the limit is about where it was. These sensitivities are still far above what a void would cause.

## Real data

The paper's COSMO-SkyMed scenes are not public. Open X-band spotlight complex data
over the same site is:

| Source | What | Access |
|---|---|---|
| Umbra Open Data, task "Pyramids of Giza" | Four spotlight collects, 7, 8 and 10 February and 8 March 2023, VV. Three have SICD (complex image) and two also CPHD (phase history). Apertures run from 1.2 s (8 February) to 5.0 s (8 March). | Anonymous S3, CC BY 4.0. `s3://umbra-open-data-catalog/sar-data/tasks/ad hoc/Pyramids of Giza/` |
| Umbra Open Data, task "Hoover Dam, NV" | One spotlight collect, 14 June 2023, VV, SICD and CPHD, 2.4 s aperture. | Same bucket, `.../ad hoc/Hoover Dam, NV/` |
| Capella Open Data | Two spotlight collects of Giza: 16 September 2024 (31.9 s) and 4 October 2024 (32.9 s), HH, X-band, each as SLC, SICD (5.0 and 5.9 GB) and CPHD. Used by `experiments/repeat.py` and `experiments/giza_*.py`, from the SLCs (3.1 and 3.6 GB). | Anonymous S3 with a STAC catalog, CC BY 4.0. `s3://capella-open-data/data/2024/9/16/` and `.../2024/10/4/`, items `CAPELLA_C13_SP_*` |
| ICEYE Open Data | One 17.8 s dwell of Giza, 2 June 2025, VV, 10 GB SLC. Used by `experiments/repeat_third.py`. | Anonymous S3. `s3://iceye-open-data-catalog/data/dwell-precise/ICEYE_STQ4S3_20250602T202139Z_4806740_X50_SLEDP/` |
| COSMO-SkyMed, first and second generation | The sensor the paper used. | By approved research proposal: ASI's Open Call for Science, or ESA's Third Party Missions programme. Not a download. |

The Umbra apertures are 1.2 to 5 s against the paper's 15 s, so the sub-looks are
shorter, but the chain runs on them unchanged. Sentinel-1 is free but
unsuitable: C-band TOPS with roughly 20 m azimuth resolution and a sub-second dwell.

## Run it

```sh
python3 -m venv --system-site-packages .venv && .venv/bin/pip install -e . pytest
.venv/bin/python -m pytest -q            # 76 tests, about half a minute
.venv/bin/python experiments/run.py      # about 2 minutes, a few GB of RAM at the top of the sweep
.venv/bin/pip install sarpy               # then download the SICDs named in experiments/umbra.py
.venv/bin/python experiments/umbra.py    # about a minute
.venv/bin/pip install tifffile imagecodecs   # hoover_plan.py also needs the USGS tile it names
.venv/bin/python experiments/hoover.py   # about 2 minutes; lines come from hoover_lines.json
.venv/bin/python experiments/seyfzadeh.py               # about 2 minutes on 10 cores
.venv/bin/python experiments/seyfzadeh_persistence.py   # about 30 seconds
.venv/bin/python experiments/injection.py               # about 2 minutes on 8 cores
PYTHONPATH=. .venv/bin/python experiments/repeat.py     # about 2.5 minutes; Capella SLCs and a Copernicus DEM tile
.venv/bin/python experiments/repeat_figure.py
PYTHONPATH=. .venv/bin/python experiments/repeat_third.py   # about a minute; also the ICEYE SLC
export PYTHONPATH=.                                     # the rest need the Capella SLCs and tifffile, imagecodecs
.venv/bin/python experiments/giza_5000.py
.venv/bin/python experiments/giza_terrain.py            # also the Copernicus tile it names
.venv/bin/python experiments/giza_terrain_null.py
.venv/bin/python experiments/giza_heights.py
.venv/bin/python experiments/giza_figure.py
.venv/bin/python experiments/height_tilt.py             # about 5 minutes; fetches strips of 11 scenes
.venv/bin/python experiments/pooling.py                 # about 30 seconds
.venv/bin/python experiments/height_pooling.py          # needs 12 GB of scratch space
.venv/bin/python experiments/west_angelas.py /tmp/wa    # about 90 seconds, after a 1.5 GB download; the folder must exist
.venv/bin/python experiments/west_angelas_figure.py /tmp/wa
.venv/bin/python experiments/kilauea_gps.py             # GPS prediction, downloads 0.1 GB
.venv/bin/python experiments/kilauea_fetch.py 0816 0819 0825 0820 0823    # 9 GB, about 25 minutes
.venv/bin/python experiments/kilauea.py quiet           # then episode, during, skip19; a minute each. Needs USGS_13_n20w156.tif in data/dem
.venv/bin/python experiments/kilauea_figure.py
.venv/bin/python experiments/caverns.py develop         # Epe and Etzel; `score` refuses if caverns.json exists
.venv/bin/python experiments/caverns_check.py
.venv/bin/python experiments/caverns_figure.py
.venv/bin/python experiments/carlsbad.py develop        # downloads 70 MB; the mine map is linked in docs/carlsbad.md. `score` refuses if carlsbad.json exists
.venv/bin/python experiments/carlsbad_after.py          # then carlsbad_figure.py
.venv/bin/python experiments/height_drop.py NAME WEST SOUTH EAST NORTH    # United States, two lidar surveys needed; then height_score.py
.venv/bin/python experiments/longwall_site.py district fetch    # after `submit`; needs an Earthdata login in ~/.netrc
.venv/bin/python experiments/blind_coal.py find district        # 30 seconds; refuses if blind_coal_district.json exists
.venv/bin/python experiments/blind_coal2.py known district 0    # the second search on an opened site, about a minute; `find` is the sealed run
```

## Problems in the paper found while reading it

- PRF 2.0 kHz with PRT 0.23 ms and a 22 kHz Doppler bandwidth: no two of the three agree.
- The acoustic wavelength is given as 6000 / 25,000 = 0.24 m against a stated
  frequency of 12,500 Hz. The aperture is 42 km in the text and 84 km in the formula.
  With the stated 12.5 kHz and 42 km the resolution is about 3.7 m, not 0.92 m.
- Y is k × 1 and A is k × F, yet h is given as 1 × F. K_z already contains 4π and the
  exponent multiplies by another 2π.
- Eq. 6 varies the range band while the method is described as Doppler.
- The vibration model (Eqs. 13–20) never enters the inversion.
