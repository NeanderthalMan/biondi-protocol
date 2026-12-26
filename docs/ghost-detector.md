# The shared ghost detector

**`biondi/ghosts.py` replaces three separate versions for new work. From one scan it gives a candidate, never a
confirmed vibration. Nothing real has been found with it yet.** The older scripts stay as they were, because frozen tests point to them.

It looks for shaking at a steady rate in two ways: small patches moving over still ground, and ground moving as one piece. [whole-scan.md](whole-scan.md)
and [known-motion.md](known-motion.md) explain the method.

## What it catches and what it misses

Motion of each shape was planted in 17 pieces of quiet land (16 by 86 m) in the Cairo scan. The table gives the number passed as a candidate at the right rate.
`experiments/motion_shapes.py`, one scene only.

| Shape | 0.2 mm, 2 Hz | 0.2 mm, 6 Hz | 0.4 mm, 2 Hz | 0.4 mm, 6 Hz | 1 mm, 2 Hz | 1 mm, 6 Hz |
|---|---|---|---|---|---|---|
| Patches | 0 | 0 | 6 | 0 | 17 | 2 |
| Patches, own phases | 0 | 0 | 4 | 4 | 17 | 16 |
| Band | 0 | 0 | 0 | 3 | 2 | 2 |
| Band, outline known | 0 | 0 | 0 | 3 | 4 | 3 |
| Everything | 10 | 12 | 16 | 17 | 16 | 17 |
| Everything, as a wave | 3 | 0 | 10 | 1 | 8 | 1 |
| Everything, rate drifts 2% | 4 | 3 | 11 | 10 | 16 | 13 |

On 391 quiet pieces it gives 0 candidates, and 0 when told to look for a band. That supports a false alarm rate below about 0.8 percent per piece in this scene, no better.

- **A long narrow band is mostly missed**, even at 1 mm and with its outline known. The separate bridge script did better on the Cairo
  decks ([known-motion.md](known-motion.md)); use it for bridges.
- **Evenly spaced patches moving in step cancel** when the ghost distance is a whole number of spacings. Here that happens near 6 Hz.
- **Very strong motion of everything is missed too.** At 3 mm the reviewer got 6 of 17 at 2 Hz and none at 6 Hz.
- **Test 19 on Khufu and the Osiris Shaft** used a version that could not see everything moving as one piece. This one can, on ground with contrast. It has not been run there.

## Why one scan is not enough

An independent reviewer built still scenes that pass. The worst is a row of evenly spaced posts on a gentle curve, such as a fence or railing: five such rows passed in 24 of 24 trials, one row in 15 of 24. We first
tried to reject even spacing by brightness. That also rejected real strong motion, and other bright points in the row hid the posts. So `spacing` is now only a warning, and two checks are needed:

1. **A second scan** whose ghosts move a different distance on the ground per hertz. The false rate of a row of posts changes with that distance, while a machine at a steady speed
   keeps its rate. `confirmed` compares the two, and refuses pairs of scans where posts could agree by accident.
2. **Distant ground in the same scan.** If the rate is there too, the radar moved. Plain ground often cannot show this, so the check first plants the measured motion there. If that is not seen, the answer
   is "not known", and `confirmed` does not accept it.

A machine that runs at another speed on the second day would fail the first check. That is the price of not being fooled.
