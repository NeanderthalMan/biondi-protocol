# Did free satellite radar see collapses coming?

Tests 10 to 25 found voids while they were being mined. This asks about voids nobody is digging: before the roof of an
old mine or a natural cavity gives way, does the ground above it sag enough for Sentinel-1 to see?

This is a first look at known cases. No rule was set beforehand, so nothing here is a preset test.

## The cases

A separate agent collected 36 dated collapses since 2017 from public records, in 24 groups by place. A hash of each group's name put
14 groups (21 events) in the open half and 10 groups (15 events) in a sealed half that has not been opened
(SHA-256 `1c2648ccc41b0290274ea6135759df346961cdca2b62286ea5e456e432fc5aee`). Of the open events, eight have a position good to
150 m and a date good to a few days. Seven were measured. For the eighth, a road at Carletonville in South Africa, no passes were found in the catalogue.

## The measurement

`experiments/collapse_pairs.py`, `experiments/collapse_look.py`, `biondi/local_sag.py`. For each site, 18 radar pairs of about 12 days end just before
the collapse, about seven months in all (11 pairs in Chile). In each pair the phase of a disc 60 m across is compared with
the ring from 100 to 300 m around it, and the differences are added up. The same sum is made at 13,000 to 75,000 places within 10 km with
similar coherence, and p is the share that moved at least as much, in either direction.

| Site | Void | Hole | Moved before, against its ring | p | Verdict |
|---|---|---|---|---|---|
| Zacatepec, Mexico, May 2021 | natural cavity | 126 m | 15 mm of sinking, two tracks | 0.003 | **warning seen** |
| Kerdabad, Iran, August 2018 | natural cavity | 40 m | 6 mm, two tracks | 0.37 | nothing unusual |
| Tierra Amarilla, Chile, July 2022 | working copper mine | 36 m | 2 mm | 0.45 | nothing |
| Alton, Illinois, June 2024 | working limestone mine | 30 m | 12 mm | 0.89 | nothing |
| Pinzan Morado, Mexico, July 2018 | old metal mine | 40 m | 13 mm | 0.97 | nothing |
| Drumgoosat, Ireland, September 2018 | old gypsum mine | wide sag | 45 mm | 0.67 | nothing; noisy pasture, one track |
| Olkusz, Poland, January 2022 | old zinc and lead mine | 65 m | 27 mm, two tracks | 0.34 | nothing; forest, would miss less than about 80 mm |

Where the collapse is not placed exactly, the largest value within the position error is used, there and at the comparison places alike. That is why
some large sums mean nothing. At Zacatepec and Kerdabad a place scores the smaller of its two tracks' sums, if they agree in sign. A second track at Drumgoosat did not cover the site.
The first two tracks tried at Olkusz did not cover it either, and it was at first called unmeasurable. Its row comes from two other tracks, measured with the program of `docs/collapse-test.md`.
Loss of coherence before the collapse was unusual nowhere. Across the collapse itself it was among the top 5 percent at Zacatepec on one track, in Chile and at Drumgoosat, so a hole of
30 to 40 m is close to the smallest that can be seen even once it is there.

## Zacatepec

![The Zacatepec sinkhole before it opened](../experiments/out/collapse_zacatepec.png)

- Both tracks look from opposite sides and use different passes. Both show the spot sinking, 14.5 and 16.4 mm more than its ring.
- The sinking starts in January or February 2021 and goes on until the last pass, three and six days before the hole opened on 29 May.
- Against ground 600 to 900 m away it is about 20 mm, deepest where the hole opened, and down to about 6 mm at 150 m.
- In the same months a year earlier the spot did not move (p = 0.87), so it is not a yearly habit of the field.

One of seven sites with p = 0.003 would come up by luck about 2 percent of the time. The year before was checked only because the site stood out, and it could have
undone the finding. Two web searches found no earlier report of this sinking. That does not show there is none.

## What it means

- A large natural cavity, not being mined, gave about four months of warning on free data.
- It could not have been picked out blind. About 3 in 1,000 similar places nearby moved as much, mostly noisy fields to the south-west, and there are many thousands of such places.
- Holes of 30 to 40 m gave no warning. Whether size is the reason cannot be told from one success.
- The published record is similar. A South African study with sharper radar saw nothing before any of seven recorded sinkholes, and most reported successes are in salt or were found afterwards.

## Next

The sealed half tests one prediction with a rule fixed first: that places about to collapse sink more than similar ground nearby. See `docs/collapse-test.md`.
