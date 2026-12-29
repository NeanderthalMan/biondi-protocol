# Bridge check

Entry 9 in [PREREG.md](../PREREG.md). Can this repo's phase detector register real motion, a
bridge deck under traffic, in one long scan? No void is involved, and neither outcome would say
anything about voids.

The scan is Capella's open 35 s spotlight of central Cairo, 23 November 2024, 08:27 local time on
a Saturday. The decks, controls, statistic and marks were committed in d93aa66 before the image
was downloaded. It was scored once.

**Outcome: fail.** The two scored decks show no more shared motion than land does.

| | Preset mark | Result |
|---|---|---|
| Still controls above z = 2 | at most 10 % | 5.6 % of 390 |
| Controls above z = 2 with 1 mm planted | at least half | 98 % of 130 |
| Z of the 6 October and 15 May decks | above 2, p < 0.05 | **-0.07, p = 0.49** |
| Smallest motion planted on the decks and found in 80 % of draws | 1 mm or less, else inconclusive | 200 µm |

Motion is rms along the line of sight, 0.5 to 4 Hz. One millimetre of vertical motion is 0.73 mm
along this line of sight. Singly, 6 October gave z = 0.2 and 15 May z = -0.3. Of the bridges that
were listed but do not count, Qasr El Nil gave 2.3, Al Gala' 0.5 and University -0.3. One 2.3 among
five bridges is weak: about 5 % of still land outlines exceed 2.

![decks](../experiments/out/bridge.png)

## After the fact

These checks were chosen after seeing the image (`experiments/bridge_posthoc.py`). They do not
change the outcome.

- **The outline mostly caught a smeared band, not the deck's own sharp points.** The band is
  probably echo that bounces between the deck and the moving water. The bridges are wider than
  the outline allowed, so the south-east parapet of each lies just outside it. The planted-motion
  control moves every echo alike, so it could not reveal this. The 200 µm limit therefore applies
  to that mixture of echoes, and is less firm for the deck itself.
- **The sharp edges show no clear motion either.** The same measurement on thin strips along the
  parapets, against 242 land strips of the same shape:

| Parapet | z | p | Median z with 100 / 200 / 400 µm planted |
|---|---|---|---|
| 6 October, south-east | 1.7 | 0.06 | 8.7 / 18.6 / 23.3 |
| 6 October, north-west | 0.0 | 0.48 | 2.3 / 9.8 / 35.0 |
| 15 May, north-west | 0.5 | 0.30 | 1.1 / 2.1 / 3.4 |
| 15 May, south-east | -2.2 | 0.96 | -0.2 / 4.1 / 18.2 |

- The 6 October south-east parapet is the best of the four. Motion of 100 µm shared along it would
  have stood out. Its measured value, 42 µm, is not distinguishable from zero.
- The first run of this check traced the 15 May south-east strip wrongly, onto the smeared band
  (z = 2.0, and no response to planted motion). The figure showed the error and all four strips
  were run again with that one corrected.

## What it means

The detector finds planted motion of 0.2 mm in a real scene, with a false-alarm rate near the
nominal one. It has still never registered motion that was really there. Either the 6 October
deck moved by less than about 0.1 mm rms along the line of sight in those 35 s, or it moved in a
way the statistic misses. This scan cannot tell which, because nobody measured the deck.

The forward model's 1 mm for a typical deck under traffic looks too high for this case. Its range
of 0.1 to 10 mm describes amplitudes, not rms over half a minute, and its low end is close to the
limit here.

## Limits

- No traffic count or accelerometer record exists for that minute, so the true motion is unknown.
- Planted motion was the same along the whole deck. A real mode differs along the span and
  reverses between spans, which would raise the limits somewhat.
- Main spans (110 and 115 m) come from Wikipedia's list of bridges in Egypt. The 80/L to 120/L rule
  that puts the first mode near 0.7 to 1.1 Hz was read in a search summary, not in the source paper.
- The deck height, 47 m above the ellipsoid, was an estimate.
- A better second try needs a bridge with sharp fittings over land, or a sensor on the deck during
  the pass.

Bridge and river outlines: © OpenStreetMap contributors, ODbL.
