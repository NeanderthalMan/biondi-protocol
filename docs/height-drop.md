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

1. Subtract the old heights from the new. For each pair of surveys remove a plane, a surface smoothed with a Gaussian of 4 km sigma (it follows changes
   some 10 km wide and up), and a sideways shift of one survey against the other.
   The shift matters: in the Shawnee hills one survey lies about 4 m to the side of the other, and slopes seemed to fall or rise by 0.7 m.
2. Leave out missing ground, lakes (levelled by the survey, or water in NLCD), bare ground in NLCD, a strip of 100 m along the border between two surveys, and 500 m at the
   edge of the box.
3. Keep patches that fell by 0.4 to 3 m, at least 120 m wide and 0.15 km² in area, whose small shapes survived (roughness of the change under 0.25 m) and whose
   **median drop is 0.9 m or more**. Dug ground fails on roughness. Drop a patch if it is as level as a lake bed (relief under 0.5 m) or if more than a tenth of the ground
   within 300 m changed by over 4 m.
4. Patches within 1 km of each other are one place. Each pick also shows how much ground within 1 km changed by over 4 m (`dug`), a warning that spoil may be near.
5. Rank by volume lost and list the first 20. **If fewer qualify, fewer are listed.** The list is never filled up.

## Scoring

`experiments/height_score.py` is a separate program. It refuses picks that are not committed, and refuses to score twice.

- **What counts:** only outlines worked by a method that brings the roof down, such as longwall or high extraction. Old room-and-pillar workings lie near surface mines, so counting them
  lets settling spoil pass. The scorer also filters on other fields and on years.
- **Hit:** the pick lies within 1 km of such an outline. If the map gives no method, every underground outline counts but the distance is 250 m.
- **Count by mine:** each pick belongs to the mine nearest to it, by the map's mine number. A second pick on the same mine is set aside, neither hit nor miss. The scorer also prints the
  count with outlines within 500 m joined into one mine. The verdict uses the mine number if the map has one.
- **Chance:** 1,000 places per pick, drawn 2 to 15 km from it, from ground the search could also have picked and at least 2 km from every pick. The share of them near a counted outline is the
  chance for that pick. p is the probability of at least as many hits if every pick had only its chance.
- **Ground off the map:** given the area that the map covers, picks and control places outside it are left out.
- **Refusal:** the scorer first prints the number of counted mines in reach and the share of searchable ground near one. With fewer than 5 mines or more than 20 percent it stops, without
  saying anything about the picks. That is neither a pass nor a fail; the region cannot answer the question.
- **Pass, all three:** at least 3 separate mines hit; hits on at least half of the separate places; p < 0.01 divided by the number of sealed attempts so far.
- An empty list, or one with fewer than 3 mines, is a fail.
- **By year, for information:** if the map has years, the same score for mines that closed before the first flight, worked between, and opened after the last. Real finds should be in the
  middle group.

The region is sealed and chosen by the referee. Before the search runs, the referee writes down the box, the map and the options of the scorer.

## What a pass would not mean

- It finds only ground that collapsed **between the two surveys**. Standing voids, and workings that fell in before the first flight, cannot be seen.
- It says "ground here fell in". It does not give the depth or the size of what is below.

## Known limits

- **Thin seams are missed.** The ground usually falls by less than the height taken out, so drops under 0.9 m over thin or narrow workings are not listed.
- **The 0.9 m rule has no independent check for false alarms.** It was set after both Illinois and Indiana had been seen.
- **Other things that fall evenly by 0.9 m or more are listed.** An independent reviewer planted these changes and the program picked them: settling fill with no digging nearby, spoil that settles 1 m or
  more beside a pit, bowls from pumping or in peat, landslides, even stripping of a surface, and scour on a flood plain. No filter was added, because the practice areas hold no
  example to set one on. The planted depths began at 0.7 m; the 0.9 m rule stops only the weakest.

## Check on Indiana: what is expected, written before the first look

Indiana's coal mines are room and pillar, taken as standing, so little should fall. It also has some of the largest surface coal pits in the east. This is a test for false alarms.

- **Box:** -87.8 to -87.01 E, 38.15 to 39.3 N, about 8,800 km², which holds all the mines dated 2013 to 2015. Heights from 2013 or before against 2017 to 2020.
- **Expected:** 0 to 4 places.
- **Bad:** more than 3 places farther than 1 km from every underground outline, or a place on a surface pit, a waste pile or water among the first three.
- The exam's pass mark is not expected to be met here. A few drops within 1 km of an outline would be allowed, not counted as success.
- If it goes badly, the cause may be fixed on Illinois ground only, and there is one second look. Both are logged here.

### First look, 25 December 2026: bad

Picks at efe87b5, compared once. Four places, as many as expected; 2 lie within 1 km of an outline, 1.0 expected. But by the second condition the look was **bad**: all four sit
beside filled or dug pits, and the ground that fell there by about 0.7 m is most likely spoil settling. The first is 3 km² of it. (Judged from the heights; no map of surface mines was read.)

Illinois has the same thing once. Of 56 patches in the south, the one at 37.768 N, 88.415 W lies on a surface mine; it dropped 0.68 m with 0.7 km² of fill beside it. The state's
longwall panels fell by 1.07 m or more, some of them with more than 1 km² of fill beside them. So the rule on digging was added to step 3, with its numbers taken from Illinois. The same four conditions
hold for the second look, which is the last.

### Second look, 25 December 2026: fewer false places, still bad by the letter

Rule at ec9a39e, picks at 65e14c6, compared once. One place, 1,046 m from the nearest outline, so a miss. It is what remains of the third pick of the first look: 0.27 km² of ground that
fell 0.67 m beside a pit, with 0.09 km² of digging near it where the rule asks for 0.1. The first condition is met (1 false place, 3 allowed). The second is not, because it is the first on
the list. Changing the rule again would be tuning on Indiana, so it stands. Settling spoil can still produce a false place, with a small drop.

## Independent review, and the frozen rule

A reviewer who had not built the program found it fit for the exam only after changes. The minimum drop was raised to 0.9 m everywhere, which replaces the rule on digging. The scorer now counts
only collapsing methods, prints both ways of counting mines, handles years and the map's cover, and refuses regions that cannot answer. In south Illinois, with every outline counted,
the older scoring gave p = 0.007 by mine number and 0.022 with outlines joined, and random picks near surface mines passed 9.5 percent of the time (the reviewer's figure).

Indiana was no longer a check by then; it is now a practice area like Illinois.

### Practice under the frozen rule

Program at d320c41. All of this ground was seen while building. Illinois counts longwall and high-extraction outlines within 1 km; the Indiana map gives no method, so 250 m.

| Area | Places, before | Places, 0.9 m rule | Counted mines in reach | Ground near one | Result |
|---|---|---|---|---|---|
| South Illinois | 8 | 8 | 22, or 27 joined | 10.4% | 5 of 5 separate mines, 1.4 expected, p = 0.0006 by either count. Would pass. |
| Macoupin and Montgomery | 3 | 1 | 2, or 3 joined | 1.5% | Refused, too few mines. The one place is on the longwall mine there. |
| Fulton | 0 | 0 | 0 | 0% | Refused, no counted mines. |
| West Illinois, box moved to stay inside the state | 0 | 0 | 7, or 5 joined | 4.9% | Nothing listed. By the letter a fail; all 7 mines closed before the first flight. |
| Indiana | 1 | 0 | 620, or 174 joined | 11.5% | Nothing listed, as hoped. By the letter a fail. |

- **By year, south Illinois:** 5 mines worked between the flights and all 5 were found (1.0 expected, p = 0.0001). 17 had closed before, and none of those was hit.
- **What got worse:** the two places of 0.64 and 0.66 m over old room-and-pillar mines are gone. Whether they were real collapse was never settled.
- Of 300 random lists of 8 places in south Illinois, none passes the new scoring.
- The refusal counts mines that no search could find, because they closed long before the first flight. If the map has years, limiting the outlines to mines worked between the flights makes
  the limit of 5 mean something.

## The exam, 25 December 2026: passed, with a flaw

Searched once and scored once by the referee, in a private copy of this repo at e4b6fc7. The settings were written down before the search (SHA-256 40c52f4df7d75745192b74afcc0520dc8f83bd07448393090c14a2f3c2eaf15a).
Picks at 68c55f7, score at 34cfb89.

**Region:** the longwall coalfield of southwest Pennsylvania, 2,826 km² searched. Heights of 2007 against November 2019 to May 2020 on 99 percent of it. Counted: panels completed from 2008 to 2020.

| Counted by | Separate places | Hits | Expected by chance | p |
|---|---|---|---|---|
| Mine name (decides) | 8 | 8, of 8 mines in reach | 1.23 | 1.3e-7 |
| Outlines within 500 m joined | 13 | 13, of 14 in reach | 1.78 | 1.7e-12 |

The program listed 14 places and all 14 were hits; 6 of them repeat a mine already hit.

![exam](../experiments/out/height_exam1.png)

Red ground fell, black outlines are all panels on the state's map, drawn afterwards, and the numbers are the program's places.

**The flaw.** The session that coordinated the work had read this mine map that morning, while looking for sites: mine names, panel counts and typical panel size. It could also guess which region was sealed.
No heights there had been opened, and nothing from the map was in the instructions to the builder. The referee found no sign that it shaped the rule. That rests on logs, so this does not count as a
clean sealed test.

Looked at afterwards:

- Place 8 lies on a panel completed in 2006, 660 m from one that counts. As a miss it leaves 7 of 8, p about 8e-6.
- Of 118 counted panels with enough searchable ground, 95 were at least a tenth covered by listed ground. Of the other 23, 5 were completed in 2020 and had hardly moved, 9 fell by less than 0.9 m, and 9 fell by 0.94 to
  1.12 m and were lost at a step that was not traced.
- By completion year, separate mines hit: 3 of 14 before 2007 (4.0 expected), 2 of 5 in 2007 (0.35), 8 of 8 from 2008 to 2020 (1.23), 2 of 7 later (1.3).

A second region that nobody has seen is still needed. The known limits above have not changed: this coalfield held none of the look-alikes the reviewer planted, so it did not test them.

## Practice under the older rule (0.6 m)

The programs and results of this section are in commit 10278d6.

Everything here was used to build the rule. None of it is a preset test. Counted by mine; "any" means any underground outline, "longwall" only longwall and high-extraction panels.

| Area | Places listed | Within 1 km of a mine, any | Separate mines, any | Expected | p | Longwall mines | Expected | p |
|---|---|---|---|---|---|---|---|---|
| South, 8,900 km² | 8 | 8 | 5 of 5 | 2.3 | 0.007 | 5 of 5 | 1.4 | 0.0006 |
| Macoupin and Montgomery, 4,700 km² | 3 | 3 | 3 of 3 | 1.4 | 0.07 | 1 of 3 | 0.06 | 0.06 |
| Fulton, 4,800 km², no recent longwall, old surface mines | 0 | | | | | | | |

![south Illinois](../experiments/out/height_south_illinois.png)

South Illinois with the picks. The longwall and high-extraction outlines were drawn on afterwards. Many outlines show no drop; most of those mines are older than the first survey,
but the years were not checked panel by panel.

- The longwall drops are 1.15 to 1.85 m. Without collapse, 200 m squares scatter by about 0.06 m.
- Dates: 2011, 2012 or April 2014 against February to December 2020 in the south; April 2017 against November 2024 to March 2026 at the mine in Montgomery County.
- The two small places in Macoupin and Montgomery fell by 0.64 and 0.66 m over old room-and-pillar mines. Whether the mines are the cause was not checked.
- The south passes the exam's mark, but not by much when every old mine on the map counts: 5 mines, each with a chance of 0.13 to 0.79 of being hit by accident.

### Every version

Places on a mine (any underground outline within 1 km) out of places listed. The scout's area is part of the south; the others were not used by the scout.

| Version | Scout's area | North of it | Macoupin, Montgomery | West | Shawnee hills | Fulton |
|---|---|---|---|---|---|---|
| 0. The scout's rule: 200 m squares, 20 picks 2 km apart | 20 of 20, 5 mines | 17 of 20, 3 mines | 12 of 20, 7 mines | | | |
| 1. Patches, water and land cover, places joined | 7 of 7 | 3 of 3 | 3 of 3 | 1 of 5 | 0 of 12 | |
| 2. Version 1 with the sideways shift removed | 6 of 6, 4 mines | 3 of 3, 2 mines | 3 of 3, 3 mines | none listed | none listed | none listed |
| 3. Version 2 with the rule on digging (frozen first) | in the south | in the south | 3 of 3, 3 mines | not run again | in the south | none listed |
| 4. 0.9 m everywhere, no separate rule on digging (now frozen) | in the south | in the south | 1 of 1, 1 mine | none listed, smaller box | in the south | none listed |

Version 0 is the scout's rule written anew, at 20 m; counted the scout's way (100 m, longwall only) it gives 18 of 20 with 3.9 expected, as the scout found. Those 18 lie in 3 mines.
In Macoupin and Montgomery its 20 picks count as 15 separate places, 7 of them on a mine, 2.7 expected.
Version 2 over the whole south listed 9 places, all within 1 km of a mine. One of them was the spoil described above, a hit by luck; version 3 drops it.
A slip in the first try at version 2 left most of the shift in place and gave 11 false places in the Shawnee hills.
