# Where did the ground fall between two height surveys?

Test 16 in [PREREG.md](../PREREG.md), bead bp-qiv.25. When coal is taken out in wide panels the roof comes down behind the machine, and the ground above drops by a metre or
more within months. The United States has been scanned from aircraft with lidar more than once. A place that fell between two scans is a place where something
underground collapsed, unless water, digging or the scans themselves explain it.

The program takes only a bounding box. It lists at most 20 places and reads no map of mines, permits or mine symbols.

## Data

- **Heights:** the USGS 1/3 arc-second elevation model, public, no login, read at 20 m. USGS keeps the old editions of each tile.
- **Dates:** every edition comes with a map of the surveys it was made from and their flight dates. For each pixel the program takes the oldest and the newest lidar survey
  that any edition holds. Ground without two lidar surveys at least a year apart is left out. Each pick is printed with both surveys and their dates.
- **Land cover:** NLCD 2011, 2016 and 2021, for open water and bare ground.

Some older surveys are dated only to the year, and USGS survey names and dates are taken as they stand.

## The rule

1. Subtract the old heights from the new. For each pair of surveys remove a plane, a smooth surface some 4 km wide, and a sideways shift of one survey against the other.
   The shift matters: in the Shawnee hills one survey lies about 4 m to the side of the other, and slopes seemed to fall or rise by 0.7 m.
2. Leave out missing ground, lakes (levelled by the survey, or water in NLCD), bare ground in NLCD, a strip of 100 m along the border between two surveys, and 500 m at the
   edge of the box.
3. Keep patches that fell by 0.4 to 3 m, at least 120 m wide and 0.15 km² in area, and whose small shapes survived (roughness of the change under 0.25 m).
   Dug ground fails this. Drop a patch if it is as level as a lake bed (relief under 0.5 m) or if more than a tenth of the ground within 300 m changed by over 4 m.
   Beside digging, where more than 0.1 km² within 1 km changed by over 4 m, a patch must have dropped 0.9 m or more, because spoil settles.
4. Patches within 1 km of each other are one place. A place counts if one of its patches has a median drop of 0.6 m or more.
5. Rank by volume lost and list the first 20. **If fewer qualify, fewer are listed.** The list is never filled up.

## Scoring

`experiments/height_score.py` is a separate program. It refuses picks that are not committed, and refuses to score twice.

- **Hit:** the pick lies within 1 km of a mapped underground outline.
- **Count by mine:** each pick belongs to the mine nearest to it. A second pick on the same mine is set aside, neither hit nor miss.
- **Chance:** 1,000 places per pick, drawn 2 to 15 km from it, from ground the search could also have picked and at least 2 km from every pick. The share of them within 1 km of an outline is the
  chance for that pick. p is the probability of at least as many hits if every pick had only its chance.
- **Pass, all three:** at least 3 separate mines hit; hits on at least half of the separate places; p < 0.01 divided by the number of sealed attempts so far.
- An empty list, or one with fewer than 3 mines, is a fail, not a missing result.

The region is sealed and chosen by the referee. Before the search runs, the referee writes down the box, the map and which outlines on it count as underground.
If the map tells how or when a mine worked, limiting the outlines to workings that collapse, or that were active between the surveys, is a fair choice, but only then.

## What a pass would not mean

- It finds only ground that collapsed **between the two surveys**. Standing voids, and workings that fell in before the first flight, cannot be seen.
- It says "ground here fell in". It does not give the depth or the size of what is below.
- With few mines in the box the count by mine cannot reach p < 0.01, however good the picks are. In a field where most ground is already near old workings, control places hit too, and more
  mines are needed.
- A drop can still have another cause: spoil that settles, a drained slurry pond, peat, pumping. Small drops of 0.6 to 0.7 m are the least certain.

## Check on Indiana: what is expected, written before the first look

Indiana's coal mines are room and pillar, taken as standing, so little should fall. It also has some of the largest surface coal pits in the east. This is a test for false alarms.

- **Box:** -87.8 to -87.01 E, 38.15 to 39.3 N, about 8,800 km², which holds all the mines dated 2013 to 2015. Heights from 2013 or before against 2017 to 2020.
- **Expected:** 0 to 4 places.
- **Bad:** more than 3 places farther than 1 km from every underground outline, or a place on a surface pit, a waste pile or water among the first three.
- The exam's pass mark is not expected to be met here. A few drops within 1 km of an outline would be allowed, not counted as success.
- If it goes badly, the cause may be fixed on Illinois ground only, and there is one second look. Both are logged here.

### First look, 25 December 2026: bad

Picks at efe87b5, compared once. Four places, as many as expected; 2 lie within 1 km of an outline, 1.0 expected. But by the second condition the look was **bad**: all four sit
beside filled or dug pits, and the ground that fell there by about 0.7 m is most likely spoil settling. The first is 3 km² of it.

Illinois has the same thing once. Of 56 patches in the south, the one at 37.768 N, 88.415 W lies on a surface mine; it dropped 0.68 m with 0.7 km² of fill beside it. The state's
longwall panels fell by 1.07 m or more, some of them with more than 1 km² of fill beside them. So the rule on digging was added to step 3, with its numbers taken from Illinois. The same four conditions
hold for the second look, which is the last.
