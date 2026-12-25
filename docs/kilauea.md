# Does a pair of scans recover a motion of known size? Kilauea, August 2025

Test 11 in [PREREG.md](../PREREG.md), bead bp-qiv.12. West Angelas showed that bare ground can be
compared between two scans ([lock-on.md](lock-on.md)). It did not show that a real motion comes out
at its real size. Episode 31 of the Kilauea summit eruption can: the ground sank and drew inward while GPS
stations recorded it.

## What is known beforehand

Lava fountained from 14:04 on 22 August to 02:52 on 23 August 2025, Hawaii time (USGS). A pressure source
1.4 km under the crater, losing 0.76 million cubic metres, fits the GPS motion between the scans of
19 and 25 August. That fit was committed (98a033d) before any August scan had been downloaded.

| Pair | Scans | Role |
|---|---|---|
| quiet | 16 and 19 August, descending | Used to build and adjust the method. Not a test. |
| episode | 19 and 25 August, descending | The test. |
| during | 20 and 23 August, ascending; the second scan is 8.3 hours into the episode | A repeat with other scans, another direction and another GPS estimate. |

Ten strips of each scan are read, 130 m wide and 490 m apart. The crater is left out (an ellipse of 1.5 by 1.3 km
half-widths), because the USGS elevation model still shows it before the 2018 collapse and is up
to 180 m wrong there.

## What the quiet pair taught

- The ground stays comparable: median coherence 0.28 against a floor of 0.035.
- The phase varies smoothly by 10 to 20 mm over 1 to 2 km, much more than the 13 mm of slow
  inflation that GPS predicts at most. Moist air and the volcanic plume are the likely cause; this was not checked. The
  predicted inflation is not recovered (scale -0.76).
- The first score compared wrapped phases and could not cope with that. It was replaced by a fit to the
  unwrapped curves along each strip.
- With the episode's predicted motion added to the quiet pair, the new score returns a scale of 1.24. With nothing added it
  returns 0.23. Weather alone therefore moves the scale by about a quarter.

## Plan, frozen before the episode scans are opened

`experiments/kilauea.py episode`, then `during`, each run once at the frozen commit. The fit has one
free plane, one constant per unbroken piece of strip, and the scale of the GPS motion.

A pair passes if both hold:

1. The scale is between 0.5 and 1.5. Full motion is 1 and none is 0.
2. The GPS source explains more of the variance than the same source at each of 36 wrong places, 1.5 to
   2.5 km away, counting only those that fit with a positive scale. (p = 1/37.)

The test passes if `episode` passes. `during` is reported by the same rule, and the result is called
repeated only if it passes too. If a run stops with an error, the fault may be fixed and the pair run
again, and that will be said here.

A pass means the processor measures real ground motion of a few centimetres. It would say nothing about
voids that do not move the surface.
