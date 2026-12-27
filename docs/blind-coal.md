# Blind search for working longwalls

Test 24 in `PREREG.md`. Tests 10 and 22 asked whether radar coherence falls over a coal
panel whose position was known. This one gives the program a whole radar burst and
no map, and asks it where coal is being mined underground.

It looks for voids that are being made. A longwall face cuts a panel 2 to 3 m high and
lets the roof fall in behind it, so the ground above is disturbed for a few weeks and
then settles. An old, stable void gives no such signal (`docs/stable-voids.md`).

## What the program looks for

`biondi/moving_band.py`, run by `experiments/blind_coal.py`:

1. Coherence of every 12-day pair, in 120 m cells, each measured against its own usual
   level and against the level nearby in that pair.
2. A loss that moves in a straight line at 50 to 230 m per pair and recovers behind.
   Rain and harvest strike whole fields at once. A pit stays put.
3. For the 80 strongest, r: how well a moving band explains the patch of ground around
   the line, up to 700 m to each side and a few pairs before and after.
4. The best path of the face along that line, pauses allowed, and the distance it covers.

A place is listed if r is at least 0.42 and the path covers at least 500 m. A find lying along a
stronger one's path is dropped. At most ten are listed, strongest first.

## Tuning

The cut-offs were chosen on Ulan and Narrabri, whose panels were known, so these figures
are not evidence that the search works. Three overlapping 28-pair windows were cut from each site.

| Window starting | Listed | On a known panel | Strongest find off the panels that travels 500 m |
|---|---|---|---|
| Ulan, May 2023 | 1 | 1 | 0.37 |
| Ulan, September 2023 | 1 | 1 | 0.38 |
| Ulan, December 2023 | 2 | 2 | 0.40 |
| Narrabri, June 2024 | 1 | 1 | 0.41 |
| Narrabri, October 2024 | 0 | 0 | 0.37 |
| Narrabri, January 2025 | 1 | 1 | 0.35 |

The weakest true find has r = 0.43, so the margin over the strongest false one is thin.
The off-panel finds were not checked against every mine in those scenes. The search also misses
panels: it listed none of the wooded ones at Ulan Underground, and none at all in one Narrabri window.

## The district

A separate agent, the referee, screened coal districts, drew one by lottery and sealed
the list of panels worked during the window, taken from public company plans.

- Burst 009_019129_IW2, track 9, New South Wales, EPSG:32756.
- 29 passes, every 12 days from 3 November 2020 to 5 October 2021. 28 pairs.
- 38 percent open land, 61 percent trees. There are open cuts in the burst.
- Sealed list, SHA-256 `a48e58081695106c883817e1fc65bfafdd4fb2010af6c59f0b853992691e5ea5`.
- Selection record, SHA-256 `c3b6fc9969300e1f19dc799f29e903ff1595bc66ccdc0b715360bcb03be0ea11`.

Three things to hold against the choice. The brief asked for about 40 percent open land, and the
referee moved the limit to 37 after measuring 37.6 here, though before the draw. Only two
entries were eligible, both in one mining district, so the lottery decided little. The
window was picked for the most mining, which makes the test easier than a random year.

## The rule

A find is a hit if at least half its path lies within 300 m of one panel and its dates
overlap the panel's. The nearest panel gets it. Everything else is a false alarm, including
finds on open cuts and on panels finished before the window. The position of the face
along the panel is not scored.

The search passes if all of these hold:

- at least two separate panels are hit;
- there are at least as many hits as false alarms;
- p is at most 0.01 when the finds are turned and dropped at random in the burst;
- p is at most 0.05 when they are dropped at random within 5 km of where they were.

Finds within 3 km of each other are moved together, because two finds at one
mine are not two independent successes. One hit alone does not pass.

The referee ran the scorer on made-up finds against the sealed list before this was
frozen. Two right finds and one wrong one can pass. It reported only "yes".

Order of work: commit and push this plan, order the pairs, run `find` once, commit
the finds, then open the sealed list.
