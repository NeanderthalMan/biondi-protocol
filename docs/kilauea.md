# Does a pair of scans recover a motion of known size? Kilauea, August 2025

**It failed its preset rule on both pairs.** The motion does appear in the images, but on this volcano the weather is about as large,
and one bad day was enough to cancel it. Details are under Outcome.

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

## Outcome, 24 December 2026

Everything above this heading except the bold opening paragraph is as frozen in f3b197b. Each pair was run once at that method.

| Pair | Scale (0.5 to 1.5 needed) | Variance explained | Misplaced sources that did better (0 needed) | Verdict |
|---|---|---|---|---|
| episode | 0.15 | 4% | 16 of 36 | Fail |
| during | 0.73 | 45% | 1 of 36 | Fail, on the second rule |
| 16 to 25 August, chosen afterwards | 0.76 | 40% | 0 of 36 | Not a test |

![GPS and radar](../experiments/out/kilauea.png)

**Why `episode` failed (worked out afterwards).** The northern strips follow the GPS curve. The southern ones are flat where GPS
says the ground moved by up to 50 mm. In the quiet pair the same southern strips have a false wave of the
opposite shape. Both pairs use the scan of 19 August, once as the second scan and once as the first, so a
weather pattern on that day would add motion to one and take it away from the other. Comparing 16 August with
25 August directly leaves that scan out, and the motion comes back at 0.76. No weather data was checked.

**What this supports.** Two independent pairs, from two directions, give about three quarters of the GPS motion. That is
good evidence that the processor sees real motion. It is not a pass: one pair missed the rule and the other was chosen
after the failure. The shortfall from 1 is within the error of a quarter seen in the quiet pair, and could also come from the simple source.

**What went wrong in the plan.** The error from weather was estimated from one pair of days. 19 August was worse than that,
and the plan had no way to notice a bad scan.

**For voids.** A single pair cannot be trusted for motion spread over a kilometre or more unless it is well above
20 mm. Small patches are a different matter, because this weather is smooth: West Angelas found 0.3 to 0.5 mm of scatter between a
55 by 85 m patch and its surround, in a dry place. Several scans on each side of an event would average the weather down and
expose a bad day, and a new test should require that.
