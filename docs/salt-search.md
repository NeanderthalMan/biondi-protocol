# Test 29: finding salt and potash voids with no mine map, from years of radar

**Result: fail.** Four places were listed in seven regions. Two lie over underground mines, the other two on waste heaps. Three mines were needed.
One of the two mine finds is on the mine's own tailings heap, so only one place is likely to show ground sagging over a void.
Both mines were being worked during the radar years, so this is no evidence for finding voids left standing. The plan below is as committed in 555e9d7; the result follows it.

Test 27 (`docs/old-mines.md`) looked for old coal and ore mines and mostly found landfills. Those mines hardly sink. Salt keeps creeping, so ground over
salt and potash voids can sink for decades after mining ends. This test searches salt districts, with data about 40 times more sensitive to slow sinking.

It is ordinary radar interferometry over many passes, processed by NASA. It is not the single-scan method of Biondi and Malanga.

## The program

`experiments/salt_search.py` and `biondi/velocity_field.py`.

1. Read NASA's OPERA ground velocity from mid-2016 on, from ascending and descending passes, averaged to pixels of about 100 m.
2. At every place, compare a disc of 300 m radius with the ring from 600 to 1,200 m round it. Both directions must see it sink; the smaller figure is the score. If one direction measures less than half as much of a region as the other, the better one is used alone. Then sideways motion can pass for sinking.
3. List places that sink at least 12 mm per year against their ring, at most ten a region, at least 1 km apart.
4. Leave out places within 250 m of a landfill, quarry, waste heap or tailings pond in OpenStreetMap. That is the only map used.

## Tuning

Set on scenes that were already open, so none of this is evidence. The mines at Carlsbad were known, and known to sink, before the program was written (test 15).

| Scene | Searched | Places at 12 mm per year or more |
|---|---|---|
| Carlsbad, New Mexico, with the oil fields round it | 66,203 km² | list of ten full |
| Boulder-Weld, Colorado, old coal | 1,519 km² | none |
| Colorado Springs, Colorado, old coal | 1,342 km² | none |
| Daisetta, Texas | 62 km² measured, too little to say | none |

At Carlsbad, 8 of the ten listed places lie over mapped potash workings, which cover 0.6 percent of the ground. They are at four mines, one of which stands for two entries that overlap. With the region cut to one degree round the mines the count is again 8 of 10,
at five mines, and the two misses are 1.3 and 0.3 km outside an outline that dates from 2007. By the rule below both versions pass (`experiments/out/salt_rehearsal.json`).

The cut-off of 12 and the disc of 300 m were chosen after seeing these scenes.

## The sealed regions

A separate referee chose seven regions in North America and sealed the maps of their voids. The session that wrote this plan knows only these figures:

| Region | Area, km² | Searchable, km² | Measured, ascending and descending | Mines or cavern fields with measured ground | Idle since before 2016 | Within 250 m of a void | Map |
|---|---|---|---|---|---|---|---|
| R1 | 6,067 | 5,972 | 0.99, 0.98 | 1 | 0 | 0.88% | good |
| R2 | 5,074 | 5,052 | 0.99, 0.98 | 1 | 0 | 0.19% | good |
| R3 | 9,263 | 1,325 | 0.30, 0.23 | 1 | 0 | 3.28% | fair |
| R4 | 2,043 | 240 | 0.18, none | 13 | 4 | 0.81% | good |
| R5 | 3,211 | 1,498 | 0.49, none | 15 | 5 | 0.64% | good |
| R6 | 10,200 | 8,614 | 0.85, 0.88 | 23 | none proven | 0.10% | fair |
| R7 | 9,703 | 3,384 | 0.38, 0.39 | 3 | none proven | 0.21% | good |

Sealed file SHA-256 `21c05510c734ebf0a529182acfb3d997b675874addba7a5efdfa29495bc33fff`. A light search by the referee found public reports of sinking in R1, R3, R5 and R7, and none in the others.
R4 and R5 are seen from one side only, so finds there are weaker and are reported by themselves. R2's outline comes from one published report.

The referee read the programs first. Four faults were fixed before this plan was fixed: the chance test punished several right finds on one mine, random drops used ground the search refuses, a refused download could pass for empty ground, and a run that stopped lost its list.

## The rule

A find is **right** if it lies within 250 m of a mapped underground void in salt, potash or trona: a mine, or a cavern made by dissolving. Voids in use count, and those idle since before 2016 are reported by themselves.
A find near workings newer than the map, near a void whose position is uncertain, or near a natural salt sinkhole is left out. Anything else is a **false alarm**, whatever its cause.

The search passes if all of these hold over the regions together:

- at least three separate mines or cavern fields are hit, entries that overlap counting as one;
- there are at least as many right finds as false alarms;
- p is at most 0.01 when the finds are dropped at random on ground the search could use;
- p is at most 0.05 when they are dropped at random within 10 km of where they were.

Finds within 5 km of each other move together in the random drops, and the count compared is the number of right finds. Random drops avoid ground beside mapped waste and ground where a find would be left out.
The program is `experiments/salt_score.py`. Places between 6 and 12 mm per year are kept in the list of finds for later study and are not scored.

**Order of work.** The plan and programs are committed. Then only names and search areas are copied out of the sealed file. The search runs once, and its list is committed before the maps are opened.

## What each result would mean

- **Pass:** voids in salt can be found from free data without being told where to look, on ground the program was not built on.
- **Fail:** either such sinking is rarer than Carlsbad suggests, or other causes look the same.

Neither says anything about a sealed chamber in hard rock. Ground over such a void does not move, and this method would not see it.

## Result

Run once. The finds were committed at 5fddfdb and the maps opened after that. The commits had not been pushed when the search ran, so their order rests on this repository's own history.

| Region | Listed place | mm per year | What is there | Counted as |
|---|---|---|---|---|
| R1, Green River, Wyoming | 41.71278, -109.73127 | 18.0 | the Big Island trona mine | right |
| R3, south-east Saskatchewan | 50.46067, -101.53410 | 16.3 | the Rocanville potash mine | right |
| R5, Detroit and Windsor | 42.01474, -83.22573 | 13.6 | a terraced mound under grass that looks like a closed landfill; not on the map as one | false |
| R7, Houston and the coast | 29.72279, -95.18709 | 22.2 | a phosphogypsum stack | false |
| R2 Moab, R4 St Clair, R6 Midland | none | | | |

| | Needed | Got |
|---|---|---|
| Separate mines or fields | 3 | 2 |
| Right against false | at least as many | 2 against 2 |
| p in the regions | 0.01 | 0.0015 |
| p within 10 km | 0.05 | 0.13 |
| Idle since before 2016 | reported only | none |

## Looked at afterwards

None of this is a test.

- **One right find is probably a heap.** At Rocanville the place stands 61 m above the ground around it (Copernicus height map), on the mine's tailings. The rule counts it as right because workings lie below,
  but the heap settling would look the same. Big Island is on open ground, 1 m above its surroundings.
- **The tuning scene had the same fault.** Of the 20 places at Carlsbad that sink by 12 mm per year or more over workings, 6 are on tailings heaps: at Amax, HB, National Potash, Mosaic and Intrepid's East and West mines.
  The other 14 are not raised. Two of them were looked at from the air, and both are natural ground.
- **Large underground mines.** Three were in the regions and two were found, one of them by its heap. The third, Cane Creek at Moab, sinks by 4.2 mm per year at most.
- **Caverns.** None of the 54 cavern fields with measured ground was listed. The strongest, at 29.046, -95.357 in Texas, reaches 11.8, just under the cut-off. Most show 1 mm per year or less.
  A single cavern hundreds of metres down moves the surface too little.
- **Waste again.** Four more places passed the cut-off and were dropped, three as landfills and one as a quarry. So all six strong places that are not mines are on or beside waste or pits. The map filter caught four of six.
- **Away from cities.** In the five regions without a big city, about 21,000 km² searched, two places were listed and both are mines.
- **Closed mines.** No sign of old voids is left. The place over National Potash, reported closed in 1982, is on its tailings.

## What it means

- One place in seven regions, Big Island, is good evidence of a void found with no map. That mine was in use. Small caverns were not found.
- Height maps must be part of the next search, for the finds and for the scoring. The heap at National Potash stands only 4 m above its surroundings by the measure used here, so height alone will miss some; bare ground may catch those.
- Voids that do not move the surface stay out of reach.
