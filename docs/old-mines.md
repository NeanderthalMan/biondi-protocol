# Test 27: finding old mines by the sag above them

Test 26 (`docs/collapse-test.md`) showed that the ground over an abandoned potash mine had been sinking for at least 19 months before it collapsed. The place was given.
This test takes the place away. A program searches whole regions with no mine map, and its finds are compared with sealed maps of old workings.

## The program

`biondi/sag_field.py` and `experiments/old_mines.py`.

1. Two Sentinel-1 bursts cover a region, one from each side, in about 18 pairs of passes 12 to 24 days apart.
2. In each pair the phase of a disc is compared with the ring around it, everywhere on a 40 m grid, for discs of 60, 120 and 200 m radius.
3. The pairs are averaged. A pair counts for less where ground of the same coherence is noisy in that pair.
4. The average is divided by its spread over the scene. A place scores the lower of its two directions, so both must see it sink, and the best of the three sizes.
5. A place is listed if it scores at least 9 and no more than 30 percent of the ground within 250 m is bare or built up in ESA WorldCover 2021. That drops landfills, dumps and open pits.
   It also drops mines under towns. At most ten places are listed in a region, at least 500 m apart.

WorldCover is a map of land cover. No mine map is used.

## Tuning

The cut-offs were set on these opened scenes, so the table is not evidence.

| Scene | Seen from both sides | Listed | What it is | Dropped as bare or built ground | Next best score |
|---|---|---|---|---|---|
| Stebnyk 2017 | 138 km² | 43.3 | the mine that collapsed (test 26) |  | 6.0 |
| Stebnyk 2016 | 140 km² | 34.7 | the same |  | 5.7 |
| Zacatepec 2021 | 551 km² | none |  |  | 6.2 |
| Zacatepec 2020 | 553 km² | none |  |  | 6.4 |
| Hamadan 2018 | 1055 km² | none |  | 18.6 steelworks yard | 7.6 |
| Olkusz 2021 | 244 km² | none |  | 24.5 landfill beside an old zinc mine | 6.9 |
| Pinzan Morado 2018 | 465 km² | none |  |  | 5.7 |
| Daisetta 2023 | 806 km² | 11.6 | fields 2.7 km from the hole, on or beside the same salt dome; not checked against a cavern map |  | 8.7 |

Both cut-offs are tight at one end. The landfill has 32 percent bare or built ground, just over the limit. The Zacatepec sinkhole scores 5.5 and would be missed.

Bowls planted in three of the scenes show what the program can find. The two figures are for bowls about 300 m and 600 m across.

| Sinking at the centre, per 12 days | Stebnyk 2016 | Zacatepec 2020 | Daisetta 2023 |
|---|---|---|---|
| 2 mm | 36% and 43% | 59% and 76% | 6% and 4% |
| 4 mm | 79% and 79% | 90% and 97% | 54% and 61% |
| 8 mm | 86% and 100% | 100% and 100% | 80% and 94% |


## The sealed regions

A separate referee chose five regions in four countries and sealed the maps of their old workings. All five are searched. The session that wrote this plan knows only these figures:

| Region | Area searched | Old mines on the map | Ground within 250 m of an old void | Without tree cover | Map |
|---|---|---|---|---|---|
| R1 | 708 km² | 42 | 19.9% | 92% | good |
| R2 | 545 km² | 19 | 15.4% | 50% | fair to good |
| R3 | 643 km² | 31 | 4.0% | 76% | fair |
| R4 | 618 km² | 52 | 5.1% | 80% | good |
| R5 | 561 km² | 16 | 5.5% | 78% | good |

Sealed file SHA-256 `67e5f68faad3c1a90fafa0c522948f630dafe24f110a3d0098dd98c297f54275`. No region has mines in use that the referee could find. Each has some public report of ground sinking or collapsing
over old workings, weakest at R5, where the cause is unconfirmed. Published radar studies of the regions were not looked for by this session. The search covers only ground where the referee trusts the map.

## The rule

A find is **right** if it lies within 250 m of a mapped old void: a closed underground mine or an old solution-mined cavern, not worked for at least a year before the first pass.
If it lies only near workings in use, or near old workings whose mapped position is uncertain (widened by that uncertainty), it is left out. Anything else is a **false alarm**, whatever its cause.

The search passes if all of these hold, over the drawn regions together:

- at least three separate old mines are hit, entries that overlap counting as one;
- there are at least as many right finds as false alarms;
- p is at most 0.01 when the finds are dropped at random on ground the search could use;
- p is at most 0.05 when they are dropped at random within 5 km of where they were.

Finds within 1 km of each other move together. `experiments/old_mines_score.py` does the scoring.

The referee tried the scorer on the sealed maps with made-up finds. As scored, unnamed workings included and overlapping entries joined, there are 177 separate mines.
Three right finds and no false ones pass 89 times in 100, three and one 72, three and three 32, four and one 96.

**Order of work.** This plan and the programs are pushed. Then only the bursts, dates and search areas are copied out of the sealed file, by `old_mines.py bare`. The search runs once, and the list of finds is pushed before the maps are opened. Up to two failed pairs a track are let go.

## What each result would mean

- **Pass:** old voids whose roofs are giving way can be found from free data without knowing where to look.
- **Fail with few finds:** such sagging is rare or too slow. The planted bowls show what would have been seen.
- **Fail with many false alarms:** other things sink the same way, and the search needs another way to tell them apart.
