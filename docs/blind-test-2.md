# Second sealed test of the height-drop rule: design

**Draft for review. Nothing is frozen and no region has been chosen.** Bead bp-qiv.35.

## The question

Given only a box on the map, does the frozen program list places where underground mines have collapsed,
in a coalfield that nobody involved has looked at? The first exam (test 16) passed, 8 of 8 mines, but the
coordinating session had read that region's mine map. The charter asks for the same rule to pass unchanged on a second region.

A pass would mean the method finds **ground that fell in between two surveys**. It would not mean it finds standing voids, and
it does not use a satellite: the heights come from aircraft.

## Why not a combined score

The plan was to combine sinking rate, bowl shape and height change. Three results from ground already open speak against it:

- **Satellite sinking rate has no data where the height rule works.** In south Illinois NASA's product has a value on 7 percent of the ground from
  ascending passes and none from descending. At the 8 places the height rule listed, at most 17 percent of the ground within 500 m
  has a value, and 6 of the 8 have 1 percent or less (`experiments/height_motion.py`).
- **Bowl shape does not separate causes well.** In the Permian Basin and Germany it told mines from other sinking only weakly (scouting, not a preset test).
- **Old mines hardly move now.** The satellite search in southern Alberta hit 1 of 20, no better than chance.

A new score would also have to be tuned again, and would start with no passes. So height and satellite motion stay separate
tools. Motion suits dry, bare ground over slow-sinking salt or potash; height suits fast collapse in the United States.

## What is frozen

`height_fetch.py`, `height_drop.py` and `height_score.py` as at d320c41. They have not changed since. No threshold may be changed after this
document is frozen. If a program crashes, only the crash may be fixed, the fix is logged, and no pick may be looked at first.

## Two regions

| | Mined region | Quiet region |
|---|---|---|
| Purpose | Does it find collapse? | Does it stay silent, or list false places? |
| Must have | At least 5 separate mines worked by a collapsing method between the two flights, on a public map with method, year and mine name | No underground mine worked by a collapsing method since 5 years before the older flight. At least one surface coal pit of 1 km² or more, or a large landslide or pumping area |
| Size | 1,500 to 9,000 km², two lidar surveys on at least 80 percent | 3,000 to 9,000 km², same |
| Not allowed | Illinois, Indiana, Germany, Alberta, the Permian Basin, and the coalfield of the first exam across state lines | The same |

The quiet region is new. The first exam's coalfield held none of the look-alikes that an earlier reviewer planted, so false alarms were not tested.

## Who does what

1. **The referee** is a fresh session. It is not told what the coordinator or builders have opened beyond the list above. It lists every region that meets the
   conditions, using only survey dates, the map's fields and mine counts. It opens no heights.
2. It numbers the list and draws one region of each kind with a random number from a public source not yet published when the list is
   fixed. It writes the list, the boxes, the maps and all scorer options to its sealed folder, and publishes only the SHA-256 of that file.
3. The coordinator checks nothing except that the hash is committed. It does not ask which regions were listed.
4. **The runner**, a second fresh session, gets only the two boxes, unlabelled and in random order. It runs `height_drop.py` once on each and commits the picks.
5. The referee runs `height_score.py` once on the mined region with `--attempt 2`, and compares the quiet region's picks with maps of mines and pits.
6. Anyone who knows one of the regions from earlier work says so before step 4, and the referee draws again.

## Pass rule

All of these:

1. **Mined region:** the scorer's own rule. At least 3 separate mines hit, at least half of the separate places are hits, and p < 0.005 (0.01 divided by 2 attempts).
2. **Quiet region:** at most 1 listed place per 3,000 km² searched, rounded down, that is not on a collapsing mine.

If the scorer refuses the mined region for too few mines or too much mined ground, that region cannot answer. The referee draws once more
and the attempt number goes to 3. An empty list on the mined region is a fail. Both results are published whatever they are.

## What to expect

- South Illinois: 5 of 5 mines worked between the flights. First exam: 8 of 8. Both are longwall fields with drops of about 1 to 2 m.
- Indiana, 8,800 km²: 0 places under the frozen rule, but Indiana was used to set it.
- Likely to fail on: thin seams, narrow panels, steep wooded ground, and survey pairs only a year or two apart. The referee must not avoid
  regions for these reasons.

## After the test

- **Pass:** the project has one viable tool, for one kind of void, in one country. The next step is a public list for a region with no mine map, checked against news and state records.
- **Fail:** the failure is published with its cause. No third try with the same rule.
