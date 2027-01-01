# Is there a sweet spot among the settings the paper leaves open?

29 December 2026, bead bp-qiv.54. The rule is [PREREG_sweep.md](../PREREG_sweep.md), pushed in 5717fbb before any chamber was scored.

**No. We tried 7,200 combinations and both fixed tests failed.** The best one for Khufu's chambers did worse than chance on two other scans.

## What was tried

Look length, gap between looks, window size, taper, tracking method and shift direction give 1,200 settings. Six ways of setting the depth axis make that 7,200 for the chambers. Three scans of Giza were used: Capella on 16 September and 4 October 2024, and ICEYE on 2 June 2025.

A setting's score is how many of 96 neighbouring positions the King's, Queen's and Subterranean chambers beat together. Chance gives about 48. Solid masonry got the same search: 2,000 random groups of three places, each with its own best setting.

## The chambers

| | Chambers | Solid masonry, or motionless copies | Needed | |
|---|---|---|---|---|
| Best setting on 16 September | 92 of 96 | Typical group of solid places: 94 | Not a test | |
| **Tuned:** that setting on the other two scans, lower score | 39 | 54% of solid groups did as well or better | Under 0.5% | **Fail** |
| Its neighbours, one setting changed | 49 | 42% did as well or better | Under 5% | **Fail** |
| Motionless copies of the pyramid | 39 | 14 of 20 copies scored higher | None | **Fail** |
| **Untuned:** the setting best at finding motion on desert, lowest of three scans | 47 | 40% did as well or better | Under 0.5% | **Fail** |

**The 92 shows why tuning on one scan misleads.** Alone it looks like a detection of all three chambers. The same search gives solid stone a typical 94.

## Where the settings do work

On open desert we moved the ground by known amounts and looked for it.

| Motion | Settings, of 1,200, that found it at 80% of places or more, at the best of four rates |
|---|---|
| 1 mm | 207 |
| 0.6 mm | 100 |
| 0.3 mm | 21 |
| 0.1 mm | 0 |

The best had looks 1/8 of the pass, 0.02 of a look apart, no taper, a window of 64 by 9.6 m and phase tracking. It found 1 mm at 98 to 100% of places at 1.1, 3.3 and 9.7 Hz, and at 31% at 31 Hz.

So there is a sweet spot for motion of the surface. It does not bring out the chambers.

## What this does not show

- Motion of 0.1 mm was missed by every setting, and a chamber is expected to add under 0.00001 mm. This search could only have found an effect far larger than the physics allows.
- The planted motion was on desert, not on the pyramid.
- The settings are a grid. The number of looks was fixed at 384, and a step missing from the paper is not covered.
- The three scans had been used before, and groups of solid places overlap, so the percentages are approximate.

## Running it

200 jobs took 9 hours on five workers of an M4 Pro. None failed. The desert step was run twice: at 15:30 by another session, with the pushed scoring code split over four processes, and again when scoring began. Both gave the same file byte for byte. The chambers were scored once. Program and thresholds were unchanged.

    python experiments/sweep.py cut FOLDER
    python experiments/sweep.py all FOLDER 5
    python experiments/sweep_score.py motion FOLDER
    python experiments/sweep_score.py chambers FOLDER

Results: `experiments/out/sweep_motion.json`, `experiments/out/sweep_chambers.json`.
