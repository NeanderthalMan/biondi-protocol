# Second blind search for working longwalls

Test 25 in `PREREG.md`. Test 24 (`docs/blind-coal.md`) found one of six working panels and failed, although
the loss of coherence could be measured at all six. This is a new search program and new sealed sites.

## What changed

The first search kept the 80 most promising starts and improved those, and it dropped good ones early.
`biondi/face_path.py` drops nothing early:

1. The scene is turned to each of 36 headings, on a 100 m grid.
2. For each pair and place, the loss in the 300 m behind an imagined face is compared with the ground beside,
   ahead and well behind, and with what the same ground loses at other times. The last part matters most.
   Ground over a panel is quiet before and after the face passes, and ground at a pit keeps changing.
   The result is divided by the spread of the same measure within about 2 km.
3. The best path through time is found exactly, moving up to 300 m per pair and never pausing twice in a row.

Open cuts can advance much like a coal face. `experiments/blind_coal2.py` therefore drops a path if over
30 percent of the ground within 400 m of it is bare or built up in ESA WorldCover 2021. That is a map of land
cover, made without reference to mines, and it is the only map used.

A place is listed if its score is at least 14.2 and the path covers at least 500 m. At most ten are listed per burst.

## Tuning

The weights and cut-offs were set on sites whose panels were known, so these figures are not evidence.
The windows at Ulan and at Narrabri overlap.

| Window starting | Listed | On a known panel | What the first search listed correctly |
|---|---|---|---|
| Hunter, November 2020 (test 24) | 3 | 3 of 6 | 1 |
| Ulan, May 2023 | 1 | 1 | 1 |
| Ulan, September 2023 | 2 | 1, and 1 at Ulan Underground | 1 |
| Ulan, December 2023 | 3 | 2, and 1 at Ulan Underground | 2 |
| Narrabri, June 2024 | 1 | 1 | 1 |
| Narrabri, January 2025 | 1 | 1 | 1 |

The margin is thin. The weakest true find scores 14.4 and the strongest false one 14.0, both seen before the
cut-off was set. The find at Ulan Underground matches the area of that mine's longwalls, which was not in the
list used for tuning; its dates were not checked. All three sites are in New South Wales, so snow, crops and desert are untried.

The program was committed at 95a7fa5, before the new sites were drawn, and has not changed since.

## The sites

The first request, for one burst with four panels at two mines, turned up a single candidate in southern Illinois. Its mine
outlines had already been seen in this project's height work, so it was refused. The design then
changed to several bursts in different coalfields, one mine being enough in each, scored as one test. No radar had been looked at.
The referee found two that qualify and used both. The lottery chose only the window.

| | Site 1 | Site 2 |
|---|---|---|
| Where | Montana | Utah |
| Burst | 027_056645_IW2, track 27, descending | 100_213488_IW1, track 100, descending |
| Passes, 12 days apart | 29, 21 April 2021 to 23 March 2022 | 28, 13 March 2018 to 12 February 2019; 29 June 2018 is missing |
| Open land | 86% | 66% |
| Panels worked in the window | 2 | 3 |
| Sealed list, SHA-256 | `329c91d97db65a1018462d7255c750913c35cb12eb2af4f0c553c72b8c0fa1d3` | `4388f5f5c274f7a8ba4cb01f0145c21d20078208095fcb994da790f9d815b986` |

The 24-day pair over the missing pass stands in for both of the pairs it covers. Start and end dates are good to about a month at
site 1 and three to six weeks at two panels of site 2. Site 2's dates are inferred, and an undated map allows a reading up to two months
later. Its third panel is dated poorly, so a find there is left out of the score, neither right nor wrong. Snow is
likely at site 2, and may well fall at site 1.

## The rule

A find is judged as in test 24: at least half its path within 300 m of one panel, and dates that overlap. Anything else is a false alarm.
Both sites are scored together. The search passes if all of these hold:

- panels are hit at two different mines, which here means at both sites;
- there are at least as many hits as false alarms, over both sites;
- p is at most 0.01 with the finds turned and dropped at random in their bursts;
- p is at most 0.05 with them dropped at random within 5 km of where they were.

As before, finds within 3 km of each other move together. The referee checked against the sealed lists that two right finds and one
wrong one can pass.

Order of work: push this plan, order the pairs, run `find` once per site, commit the finds, then open the lists.

## Result: pass

Plan frozen at fd4051d, finds committed at 47f89d6 and 56e2d25, then the lists were opened and scored once.
The download of site 1 failed on a dropped connection, so its search was started, stopped for lack of data, and run after the download was repeated.

| Listed place | Score | Path and dates | What is there |
|---|---|---|---|
| Montana 1 | 30.4 | 2,800 m, 3 May to 23 November 2021 | Bull Mountains Mine No. 1, the panel worked from June 2020 to 30 November 2021. All points inside it |
| Utah 1 | 20.1 | 800 m, 13 March to 29 June 2018 | SUFCO mine, the panel worked from about 20 February to 30 June 2018. All points inside it |
| Utah 2 | 16.1 | 700 m, 25 March to 9 September 2018 | False alarm. A forested mountainside 61 km from the mine; cause unknown |

Two hits at two mines, one false alarm. p = 0.0002 in the bursts, the smallest that 5,000 trials can give, and 0.0008 within 5 km.
The search had no mine map, and each path runs the way the coal was cut, and at the pace. Its distance from the face, as interpolated from public records,
has a median of 110 m in Montana and 59 m in Utah. Most face positions are estimates; only one, in Montana, is printed on a map.

The referee moved the start and end dates by up to 60 days in 81 combinations. The search passed in every one, with p within 5 km at most 0.0022.
No find fell on the poorly dated panel, so leaving it out changed nothing.

### What it missed

Two of the four scored panels were not listed. Measured afterwards at the known faces, `experiments/blind_coal2_after.py`:

| Panel | Worked | Loss at the face | Places nearby with as much | In the search |
|---|---|---|---|---|
| Bull Mountains, June 2020 to November 2021 | 19 pairs in the window | 0.40 | none | listed |
| Bull Mountains, January 2022 to April 2023 | 7 pairs, in winter | 0.18 | 0.3% | second at its site with 11.1, below the cut-off of 14.2 |
| SUFCO, February to June 2018 | 9 pairs | 0.37 | none | listed |
| SUFCO, July to October 2018 | 7 pairs | 0.31 | none | not among the finds |
| SUFCO, about November 2018 to January 2019, left out of the score | 6 pairs, in winter | 0.18 | 1.0% | not among the finds |

The missed panels were seen for seven pairs or fewer. A score adds up over time, so a panel needs about four months in view to be listed.

## What this does and does not show

A free satellite record, searched blind, can pick out a mine void while it is being made, among about 1,900
square kilometres of other ground per site. It has done so at two sealed sites in two coalfields.

- It finds the ground failing over a new void. An old or stable void gives it nothing to see.
- It is not a survey: it missed half the panels and one listed place in three was wrong.
- It measures no depth and no shape, only where the face is and which way it moves.
- The sites were ones with good public records and mostly open land. Two sites are few.
- It has nothing to do with the published single-scan method, which has found no real void in any test here.

Panel dates come from Montana's permit map, SUFCO's annual reports to the State of Utah, and federal production records. Land cover: ESA WorldCover 2021, CC BY 4.0.
