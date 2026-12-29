# Test 27: finding old mines by the sag above them

**Result: fail.** Five places were listed in five regions. One is over an old mine, about what chance would give. Three of the other four are landfills.
The search finds ground that is sinking, but the old mines in these regions are hardly sinking. The plan below is as pushed in 633dbe9, before the regions were opened; the result follows it.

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

## Result

The finds were pushed at 214fe75 and the maps opened after that.

| Region | Listed place | Score | What is there | Counted as |
|---|---|---|---|---|
| Borsod, Hungary | 48.28565, 20.67782 | 9.7 | farmland over old lignite workings (Albert, Edelény, Rudolf) | right |
| Boulder-Weld, Colorado | 40.04950, -105.13576 | 9.6 | ponds in a gravel-pit area; cause unknown | false |
| Colorado Springs, Colorado | 38.83669, -104.88409 | 12.6 | a closed landfill under grass, in use from 1970 to the 1980s | false |
| Edmonton, Alberta | 53.60266, -113.33985 | 13.6 | a landfill | false |
| Edmonton, Alberta | 53.54325, -113.71697 | 11.7 | a landfill | false |
| Kutná Hora, Czech Republic | none | | | |

| | Needed | Got |
|---|---|---|
| Separate old mines | 3 | 1 |
| Right against false | at least as many | 1 against 4 |
| p in the regions | 0.01 | 0.44 |
| p within 5 km | 0.05 | 0.68 |

All 201 pairs were present. The search stopped with an error at Edmonton, whose two tracks come in different map projections. One track was moved to the other's projection, the search was run again from the start,
and the first three regions gave the same places. No rule or cut-off changed, and the maps were still sealed.

## Looked at afterwards

**The search does find sinking ground.** Two more places, with scores of 37 and 33, were dropped because the ground is bare. Both are landfills in Colorado. So five of the seven strongest places in the five regions are
buried waste settling. The one in Colorado Springs is under grass, and the find is about 30 m from the middle of its outline in OpenStreetMap.
The rule for bare ground was meant to remove landfills and does not remove the ones that have been covered.

**The old mines are hardly sinking.** `experiments/old_mines_after.py` compares ground over the mapped workings with ground away from them. About 0.4 percent of any ground scores above 3 by noise and other causes.

| Region | Workings, km² | Scoring above 3, over workings | Away from them | Mines with any place scoring 5 |
|---|---|---|---|---|
| Borsod | 52.5 | 1.07% | 0.44% | 3 of 10 |
| Boulder-Weld | 82.6 | 0.20% | 0.30% | 1 of 56 |
| Colorado Springs | 14.1 | 0.02% | 0.34% | 0 of 29 |
| Edmonton | 12.9 | 0.00% | 0.45% | 0 of 30 |
| Kutná Hora | 12.4 | 0.05% | 0.45% | 0 of 52 |

In four of the five regions the ground over old workings is, if anything, quieter than the rest. Lowering the cut-off would not have helped there. Borsod is the exception, with more than twice as much sinking over the workings,
and it is the region with the one right find. This was noticed afterwards and is not a test.

## What it means

- Being old is not enough. These coal and ore mines have either already fallen in or are standing still, and radar sees neither. Small holes over them open without a wide sag, as the known collapses of 30 to 40 m did.
- What gave Stebnyk away was salt. Salt and potash creep and dissolve, so the ground over them can keep sinking for decades. Daisetta's strongest place is also on or beside a salt dome.
- A fair next test is old salt and potash mines and caverns, with mapped landfills left out. Landfills are on open maps that say nothing about mines.
