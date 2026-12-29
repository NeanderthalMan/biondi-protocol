# Second sealed test of the height-drop rule: design

**Frozen 25 December 2026, test 21 in [PREREG.md](../PREREG.md), bead bp-qiv.35.** No region had been chosen. An independent reviewer went through it three times.

## Outcome: not run

The referee stopped at step 1, before any draw, so this is neither a pass nor a fail and no attempt was used. No heights were opened. The text below is as frozen.

- **Mined regions that meet every condition: 0, where 4 were needed.** At most 2 have both 5 mines that may have collapsed between the flights and two surveys on 85 percent of the box. For
  neither did the referee find a public map with method, year and mine name.
- **Quiet regions:** at least 4 looked usable; not all checks were finished.
- **Why:** in the United States, most districts with enough such mines have hardly any ground with two dated surveys in the elevation editions the program reads.
- **How sure:** the mines came from federal accident and production records, which can miss some, and one federal map layer could not be read.

The design was reviewed three times, but nobody first counted whether enough regions exist. That count should have come before freezing.

## The question

Given only a box on the map, does the frozen program list places where underground mines have collapsed,
in a coalfield that nobody involved has looked at? The first exam (test 16) passed, 8 of 8 mines, but the
coordinating session had read that region's mine map. The charter asks for the same rule to pass unchanged on a second region.

A pass would mean the method finds **ground that fell in between two surveys**. It would not mean it finds standing voids, and
it does not use a satellite: the heights come from aircraft.

## Why not a combined score

The plan was to combine sinking rate, bowl shape and height change. Three results from ground already open speak against it:

- **In south Illinois the satellite product has nothing to add.** NASA's product has a value on 7 percent of the ground from ascending passes, and no
  tile was served for descending. Of the 8 places the height rule listed there, 7 have a value on 2 percent or less of the ground within 500 m and only one has enough to
  compare with its surroundings (`experiments/height_motion.py`). Drier coalfields may do better; that was not tested.
- **Bowl shape separates causes weakly.** That is from scouting in the Permian Basin and Germany, not a preset test.
- **Old mines hardly move now.** Two looks with the satellite search in southern Alberta did no better than chance; the second hit 1 of 20.

A new score would also have to be tuned again, and would start with no passes. So height and satellite motion stay separate
tools for now.

## What is frozen

- `height_fetch.py`, `height_drop.py`, `height_score.py` and `giza_heights.py`, which they import, as at d320c41, and the versions of the Python packages
  (Python 3.14.0, numpy 2.4.6, scipy 1.17.1, shapely 2.2.0, pyproj 3.8.0, rasterio 1.5.2, pillow 12.2.0).
- `height_strike.py`, which applies the look-alike check below to the scorer's output.
- USGS replaces its files now and then. The runner saves the names of the editions used.

No threshold may be changed after freezing.

## Two regions

| | Mined region | Quiet region |
|---|---|---|
| Purpose | Does it find collapse? | Does it stay silent where the ground changes for other reasons? |
| Must have | At least 5 separate mines worked by a collapsing method **between the two flights**, on a public map with method, year and mine name, on under 15 percent of the ground | No mine worked by a collapsing method from 5 years before the older flight onwards. At least 5 separate look-alikes that changed between the flights: pits, spoil, slides, or sinking from pumping |
| Both | Box of 7,500 to 10,000 km² with two lidar surveys on at least 85 percent, so at least 6,000 km² can be searched. A public map of surface mines | The same |
| Not allowed | Illinois, Indiana, Germany, Alberta, the Permian Basin, and the coalfield of the first exam across state lines | The same |

The quiet region is new. The first exam's coalfield held none of the look-alikes that an earlier reviewer planted, so false alarms were not tested.

## Who does what

1. **The referee** is a fresh session, given only this document and the list of regions not allowed. It lists every region that meets the conditions, from
   survey dates, map fields and mine counts. It opens no heights. It checks the list against the logs of what earlier sessions opened and removes any region on them.
   It needs at least 4 of each kind, each in a different coalfield or district and none overlapping; with fewer it stops and says only that.
2. It writes one sealed file: the numbered list, the boxes, the map files with their hashes, the exact scorer command for every region, one file of look-alikes for every region, a named public random source with a time in the future, and the formula from
   its number to a region, and 32 random characters so that the hash cannot be tested against guesses. It publishes the file's SHA-256 and the two list lengths, **before that time**.
   - **Scorer command:** `--attempt 2`, `--method`, `--mine` and `--years`, with `--from` on the field of the last year worked (the year of the older flight) and `--to` on the field of the first year worked
     (the year of the newer flight). An outline with an unknown year is dropped by the scorer, so mines still open and without a closing year get the newer flight's year in a copy of the map, which is sealed too.
   - **Look-alikes:** pits, spoil, slides and pumping areas that were active between the flights, from named public layers with their filters written down. The shafts, refuse and yards of the counted mines themselves are
     left out. Nothing may be added after the picks are seen.
3. When the source publishes, the referee takes the two regions the formula gives. The number is published at once; the file is published after scoring.
4. **The runner**, a second fresh session, gets the two boxes in random order without being told which is which. In a private clone it runs `height_drop.py` once on each and commits the
   picks there. The coordinator sees nothing until step 6.
5. The referee runs the sealed scorer command once on the mined region, and commits its output even if it refuses. Then it runs
   `height_strike.py` with the sealed file of look-alikes, which turns every hit within 300 m of one into a miss.
6. Picks, scores and the sealed file are published together, whatever they say.

If a program crashes, the runner reports the error message without place names or coordinates. After a fix, both regions are run again from the start.

## Pass rule

All of these:

1. **Mined region:** `height_strike.py` says passed. That needs at least 3 separate mines hit, hits on at least half of the separate places, and p < 0.005 (0.01 divided by 2 attempts), both before and after look-alikes are
   struck.
2. **Quiet region:** at most 1 place listed.

An empty list on the mined region is a fail. If the scorer refuses because there are too few mines or too much mined ground, no pick has been judged. The referee then takes the next region by the
formula and the attempt stays 2. The same goes for a region
where under 6,000 km² turns out to be searchable, whatever it lists. After two such regions of one kind the test is void.

## What the numbers can and cannot show

- **Luck:** in the reviewer's simulation random picks never passed (150 runs). Picks on look-alikes that lie only within 2 km of mines passed 45 percent of the time under the old rule. That is why
  hits on look-alikes are struck.
- **Quiet region:** it is a check, not a measured false alarm rate. With 6,000 km² searched, a program that lists 0.8 false places per 1,000 km² would still pass 1 time in 20.
- **It can fail although the method works.** With 3 hits of 3, the chance per pick must average under 0.17. With 3 of 5 it must be under 0.083. In south Illinois single picks had chances of 0.08 to 0.49.
- South Illinois gave 5 of 5 mines worked between the flights, and the first exam 8 of 8. Both are longwall fields with drops of about 1 to 2 m. Indiana, 8,800 km², gave 0 places under the
  final rule, but Indiana was used to set it.
- **Likely to be missed:** thin seams, narrow panels, steep wooded ground, survey pairs only a year or two apart. The referee must not leave regions out for these reasons.

## After the test

- **Pass:** the project has one viable tool, for one kind of void, in one country. The next step is a public list for a region with no mine map, checked against news and state records.
- **Fail:** the failure is published with its cause. No third try with the same rule.
