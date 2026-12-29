# Buried rivers at Bir Safsaf: the control passes, but does not show deeper reach

29 December 2026, bead bp-qiv.52. Rule: `PREREG_safsaf.md`, pushed as 691dc72 before any NISAR or BIOMASS pixel was read.

**Both satellites show the river channels under the sand. Whether BIOMASS sees deeper than NISAR is not settled, and the one direct sign says it does not. These channels are full of sand; no void was looked for or found.**

## Result against the rule

| Score | Needed | Got | Best of 300 shifted copies | |
|---|---|---|---|---|
| A. NISAR sees the known channels | 0.5 | 0.97 | 0.08 | pass |
| B. BIOMASS sees them | 0.3 | 0.92 | 0.08 | pass |
| C. BIOMASS agrees with itself on something new in the darkest channels | 0.3, and above 0.53 | 0.60 | 0.11 | pass |

The channels cannot be seen in the optical image of the same ground.

## Score C passed, and does not mean what it was meant to

It was meant to show deeper reach. The check afterwards (`experiments/safsaf_doubt.py`, not part of the rule) found a hole in it: BIOMASS images are blurrier, so bright banks spill into dark channels, the same way from both directions.
NISAR images that were only blurred and passed off as BIOMASS scored 0.33, 0.76 and 0.91 as the blur grew. **C as written could have passed with nothing new to see.**

With blurred copies of the known images added to what is already known, and both satellites treated alike:

| Images | Agreement between directions | Best shifted copy |
|---|---|---|
| BIOMASS | 0.57 | 0.18 |
| NISAR | 0.14 | 0.12 |
| NISAR, blurred | 0.20 to 0.26 | 0.17 to 0.24 |

So BIOMASS does carry something the other images do not, about 0.45 dB of it. That could be depth. It could also be stones and slopes that matter at 70 cm and not at 24 cm. This test cannot tell them apart.

**The direct sign is against depth.** If the longer wave reached the beds, the dark channels should brighten against their banks. They are 4.1 dB darker than the rest of the zone in BIOMASS and 4.3 dB in NISAR, nearly the same.

## What it means for finding voids

- The files, the map placement and the scoring work for both satellites.
- By the rule, B passing lets the route go on to roofed lava tubes. The rule also said that failing to show deeper reach counts against it. C passed on paper only, so we count it as not shown.
- A lava-tube test would need its own rule, with blur built into the comparison from the start.

## Limits

- One site, one zone, and channels picked because other radars already show them.
- One technical fix after the rule was pushed: NISAR files come in two map zones, and the first run stopped on that before reading pixels.
- BIOMASS used HH only, brightness only. The seven passes of each stack could be combined to give height, which would separate surface from depth directly. That was not tried.

## Running it

```
PYTHONPATH=.:experiments python experiments/safsaf_reference.py <folder>                      # 2 minutes, public data
PYTHONPATH=.:experiments python experiments/safsaf_nisar.py <folder> data/nisar_safsaf        # needs NASA Earthdata files
PYTHONPATH=.:experiments python experiments/safsaf_biomass.py <folder> data/biomass_safsaf    # needs ESA files
PYTHONPATH=.:experiments python experiments/safsaf_doubt.py <folder>                          # 2 minutes
```
