# Measuring vibration from a whole scan

**Corrected on 28 December 2026, see [back-to-basics.md](back-to-basics.md).** No comparison of one scan with itself can see plain ground that all shakes together; two scans from the same place can.

**We now have a detector that reports the rate and size of ground vibration correctly, down
to 1 mm at a single spot and 0.2 to 0.4 mm over a group, as long as the ground around each spot is
still. It finds none at the Osiris Shaft or on Khufu. If all the ground there moved together it
would miss even 2 mm. It measures the surface, not what is under it.**

## Why it was needed

The published settings use 3 percent of a scan, and their maps from different parts of one scan
hardly agree (rank correlation 0.09 over ten control lines, four slices each; 1 is perfect).
They also cannot tell motion from interference between still points ([osiris.md](osiris.md)).

## How it works

Ground that moves back and forth gives every radar echo two faint ghosts, one on each side, in
opposite phase. The distance to the ghosts gives the rate and their strength gives the size.
A still neighbour makes a ghost on one side only, which splits evenly into a motion part and a
clutter part. So the clutter part measures how much of the motion part is false, at the same
spot and the same rate. `experiments/whole.py` compares every pixel of a box with the places
where its ghosts would fall, over the whole scan.

## Tuning, on desert and planted motion only

Share of single spots where planted 1 mm motion was found at the right rate, with 5 percent
false alarms (`experiments/out/whole_dev.json`):

| | Desert B, 3 Hz | 9 Hz | Desert C, 3 Hz | 9 Hz |
|---|---|---|---|---|
| Pixel shifts, whole scan | 21% | 0% | 31% | 0% |
| Ghosts | 100% | 100% | 100% | 100% |

The box size was chosen on desert B. At 0.3 mm a single spot finds 4 to 8 percent, which is
chance. Planted sizes come back right: 0.56 to 0.64 mm for 0.6 mm.

Agreement between halves of the scan turned out to be no use as a tuning score. Quiet ground
should not agree, and it does not (0.01 or less for real ground, up to 0.02 for motionless
copies). The final test instead requires a detection to appear in both halves.

## The test

Frozen in a4cad02 (`PREREG.md`, test 19). A detection needed p < 0.002, and p < 0.05 in each
half of the scan at the same rate.

| Target | Boxes | p | Halves | Verdict | Planted motion that passes the same rule |
|---|---|---|---|---|---|
| Osiris Shaft | 27 | 0.11 | 0.24, 0.65 | **No vibration found** | 0.4 mm at 9 Hz; at 3 Hz not even 1 mm |
| Khufu, east face | 48 | 0.93 | 0.04, 0.23 | **No vibration found** | 0.4 mm at 3 and 9 Hz |

Without the two-halves rule, 0.2 mm is found on Khufu and on both deserts.

## What this does and does not say

- No set of small patches on Khufu's east face was moving by 0.4 mm or more at 3 or 9 Hz during
  this pass. The planted motion moved a patch 36 pixels wide under each box and left the ground
  between still. Patches with different rates might be missed.
- **Correction, 25 December 2026.** This page first said the test ruled out the face moving as one
  piece. It does not. When a point and its neighbour move together, the ghost each puts on the
  other cancels. With all the ground moved, 0.4, 1 and 2 mm all fail the rule on both targets and
  both deserts (`experiments/whole_solid.py`). The shaft's weakness at 3 Hz is probably the same effect: its
  boxes nearly touch, so its patches formed one moving piece.
- [known-motion.md](known-motion.md) has a version that handles a deck moving as one piece, because
  the deck's outline is known. Even ground with no bright points or edges, moving as one piece,
  cannot be detected this way at all: speckle shaken as a whole is still speckle.
- The motion expected over an empty chamber is 0.001 µm or less
  ([forward-model.md](forward-model.md)), at least 200,000 times below what this finds. No amount
  of tuning closes that.
- Four of 50 quiet desert patches fell below p = 0.025, a little more than chance, which is why
  the limit is strict.
- All vibration found so far was planted. Bridges and an ore plant gave none either
  ([known-motion.md](known-motion.md)).

## Running it

```
PYTHONPATH=.:experiments python experiments/whole.py dev     # 1.5 minutes on 5 cores
PYTHONPATH=.:experiments python experiments/whole.py test    # 15 seconds
```
