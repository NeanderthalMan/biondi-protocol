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
