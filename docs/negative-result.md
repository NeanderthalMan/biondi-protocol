# Result: the protocol does not detect voids

**Corrected on 28 December 2026, see [back-to-basics.md](back-to-basics.md).** The figures for chambers are too low by about ten, and L and P band may reach a few metres into very dry rock. The verdict on X-band and on Khufu stands.

23 December 2026. This is the closing report of the void-detection plan (bead bp-qiv).

## The claim

Biondi and Malanga (Remote Sens. 2022, 14(20), 5231; retracted 2026) say that one
spotlight radar image, split into Doppler sub-apertures, tracked pixel by pixel and
inverted, gives a cross-section of the inside of the Great Pyramid. The goal set for this
project was narrower and testable: on a site with mapped voids, a test fixed beforehand
separates ground over a void from ground beside it, and repeats on a second date or site.

## Verdict

That goal was not met, and the forward model says it cannot be met by any single-pass
version of the method. The plan stopped at its first gate.

## What was tested

Each row was fixed in a commit before it was scored. Commits and thresholds are in
[PREREG.md](../PREREG.md); the write-ups are in the [README](../README.md).

| Test | Data | Outcome |
|---|---|---|
| Does vibration reach the output? | Simulation | No. A scene vibrating at 12.5 kHz and the same scene at rest give the same shifts. The tracker sees nothing faster than about 2 Hz at 1 mm. |
| Does the output need structure in the input? | Simulation | No. White noise gives a tomogram with contrast 3.3; a real scene gives 3.4 to 5.6. |
| Is the pyramid different from desert? | Umbra, 1.2 s and 5 s | No. |
| Is ground over a mapped tunnel different? | Umbra, Hoover Dam, 12 lines and 12 controls | No. p = 0.37 and 0.45. With Seyfzadeh's settings, p = 0.55. |
| How small a planted motion is found? | Umbra 5 s, Capella 32 s | 3 mm at 5 s; 1 mm at 1 Hz at 32 s; nothing below 0.3 mm. |
| Does a profile repeat on another date? | Capella, two 32 s scans | No. Khufu was closest at p = 0.050 against a mark of 0.0125. |
| Does Khufu's near miss hold? | ICEYE, 17.8 s | No. r = -0.01, p = 0.52. |
| Do 5,000 sub-looks help? | Capella 32 s | No. 128 pairs give the same answer. |
| Could a better detector work? | Forward model, no image | No. See below. |

## Why a better version cannot work

X-band does not return from inside rock, so a void can only show through motion of the
surface above it. [forward-model.md](forward-model.md) estimates that motion and the
smallest motion one pass can register.

- A passive void adds a thousandth of a micrometre or less to the surface motion. For the
  chambers in Khufu it is under a ten-thousandth.
- The floor is set by how bright a scatterer is against its surroundings. One 28 dB point
  gives 0.4 mm, which is the floor measured on Khufu. Three hundred 45 dB points moving
  together would give 3.4 µm.
- The Khufu chambers would need about 145 to 165 dB of signal-to-clutter. Strong man-made
  reflectors give about 50.
- A tunnel with trains in it is the nearest case, 1.4 to 14 times below the best-case
  floor. A detection there would be of the trains.

So the nulls above are the expected outcome. The Hoover tunnels, for example, move the
surface about a million times less than the tracker could see.

## What would have to be true for the claim to hold

- The pyramid's surface would have to move by about a millimetre at a few hertz or
  slower, differently over a chamber than beside it. That is a million times the ambient
  motion the model gives. The repeatability tests would have seen motion of that size, and
  they found none on Khufu across three scans.
- Or X-band would have to return from tens of metres inside limestone. It does not.
- Or the authors used processing steps that the paper does not describe. Nothing here can
  test an undescribed step. The inversion as printed returns an image for any input.

## What the repo does show working

- The tracker measures slow apparent motion correctly (predicted 0.629 pixel, measured
  0.62 to 0.64).
- Planted motion of 1 to 3 mm is recovered, so the tests were able to see an effect of
  that size.
- The 5,000-look scan responds to surface height through orbit geometry, with errors of
  16 to 21 m. A blind test of it on a new site is running (PREREG test 6).

## Limits

- The original COSMO-SkyMed scenes were not available. The open scenes used are from other
  X-band satellites, two of them with twice the paper's aperture.
- The paper leaves most parameters unstated. The choices made are listed in the README and
  in each module. Seyfzadeh's published settings were also run; his code was not available.
- Hoover Dam is one site with twelve lines, and its tunnel positions come from
  OpenStreetMap, good to about 20 m.
- The forward model is a scaling law. A wave simulation could move a passive case by a
  factor of ten against gaps of a thousand to a million. Its Peterson and FTA inputs have
  not yet been checked line by line against the source tables.

## What is left

- A detector check on a bridge deck (bead bp-qiv.7): real motion of a millimetre or so, no
  void involved.
- Seyfzadeh's code, if it becomes available, run on the planted-motion scenes.
- Repeat-pass interferometry does find mines, tunnels and karst from orbit, through
  subsidence of millimetres per year over many passes. It is a different measurement and
  was not part of this project.

A step-by-step account for a general reader is in
[biondi-protocol-explained.pdf](biondi-protocol-explained.pdf).
