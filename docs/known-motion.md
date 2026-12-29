# Trying the vibration detector on things that should move

**No motion was found on two Cairo bridges or at a working iron-ore plant. The detector would have
found 0.1 mm on the better bridge deck and about 0.4 mm on bright steel at the plant. It has still not
been shown to find a vibration that we did not plant.**

## What had to change first

The detector in [whole-scan.md](whole-scan.md) looks for the ghosts a vibrating point leaves on its
neighbours. It failed on planted deck motion, 0 of 20 trials at 0.4 mm. A deck moves as one piece, so the ghost
of a on b and the ghost of b on a cancel. `experiments/known_motion.py` therefore weights each pair by the
gain expected from it: the brightness of the end that is on the deck, less that of the other end if
it is on the deck too. The same pairs without the sign of the weight are the null.

On land in the same scan, with motion planted in a deck-shaped band:

| | Passes the rule |
|---|---|
| Quiet land | 0 of 72 |
| 0.2 mm, 0.9 Hz / 2.1 Hz | 1 of 10 / 5 of 10 |
| 0.4 mm, 0.9 Hz / 2.1 Hz | 8 of 10 / 10 of 10 |

Sizes come back at about half the planted value on the decks. The even part of the echo still cancels.

## Two bridges in Cairo

Capella scan of 23 November 2024, 35 s. The rule was frozen in e23e2a7 (`PREREG.md`, test 20) before any
deck was measured: p < 0.002, and p < 0.05 in each half of the scan, at the same rate from 0.5 to 4 Hz.

| Parapet | p | Verdict | Smallest planted motion that passes at both 0.9 and 2.1 Hz |
|---|---|---|---|
| 6 October, north-west | 0.87 | **No motion found** | 0.2 mm |
| 6 October, south-east | 0.53 | **No motion found** | 0.1 mm |
| 15 May, north-west | 0.78 | **No motion found** | 0.4 mm |
| 15 May, south-east | 0.73 | **No motion found** | 0.4 mm |

So on the south-east side of the 6 October bridge, a steady motion of 0.1 mm along the line of
sight at those rates would have been seen. These limits are for the whole deck moving in step at one steady rate.
Traffic that shakes different spans at different times would be harder to find. The scan was taken at 08:27 on
a Saturday, and we have no record of the traffic.

## An iron-ore plant

West Angelas, Western Australia, has crushers, conveyors and probably vibrating screens, which in this industry
usually shake by several millimetres near 12 to 17 Hz. Capella's open archive holds many
passes. `experiments/plant.py` measures three of them (25 and 28 July, 11 August 2024) from 3 to 25 Hz in cells
of 5 by 6 m. This was a search, not a frozen test. The method was adjusted on the first date and
run unchanged on the other two.

| | Best cell, motion channel | Best cell, still channel |
|---|---|---|
| 25 July | 3.4 at 9.3 Hz | 3.1 at 21.8 Hz |
| 28 July | 3.4 at 3.1 Hz | 3.4 at 9.1 Hz |
| 11 August | 3.4 at 5.3 Hz | 4.0 at 24.8 Hz |
| Mean of the three | 2.2 at 9.3 Hz | 2.2 at 9.3 Hz |

A score of 1 is noise. Motion planted at 15 Hz in 20 bright cells of the plant scores a median of 5 at 0.2 mm
and 12 at 0.4 mm, where 19 of 20 cells pass 4.5. No real cell stands above the still
channel, and nothing repeats across the dates at a machine-like rate. The cells that do recur, at 8 to 9 Hz, are as
strong in the still channel, so they are bright neighbours 14 to 16 m apart.

Possible reasons, none of them checked: the screens are indoors or outside the part we read, the plant was idle,
or the machines' speeds wander. We do not know where the screens are.

## What would settle it

A target with its own record of motion. Researchers at Strathclyde and Trento measured the South Portland Street
footbridge in Glasgow from single Umbra scans, with accelerometers on the deck at the same time
([paper](https://strathprints.strath.ac.uk/97090/)). Their peak speeds of 1 to 2 mm/s at 1 to 2 Hz mean about 0.1 to
0.2 mm, at the edge of what this detector finds. The data are available from them on request.

## Running it

```
PYTHONPATH=. python experiments/known_motion.py land                # 6 minutes on 5 cores
PYTHONPATH=. python experiments/known_motion.py score               # 1.5 minutes
PYTHONPATH=.:experiments python experiments/plant.py fetch          # then plant, 40 s, and measure, 10 minutes
```
