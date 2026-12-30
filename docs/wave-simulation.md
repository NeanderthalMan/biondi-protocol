# Waves passing over a buried room

29 December 2026, bead bp-qiv.55. Code: `biondi/waves.c`, `biondi/waves.py`, `experiments/wave_sim.py`. Numbers: `experiments/out/wave_sim.json`.

**A buried room does change the shaking above it, sometimes a lot. One radar pass still could not see it. A chamber 60 m down changes the surface motion by at most 8 percent, and with a large survey truck shaking the ground 40 m away that change is 0.004 µm. The best a single pass could do is about 3 µm.**

![waves over three rooms](../experiments/out/wave_sim.png)

## Question

Vibrations reach the surface as waves, and a void should alter their shape. [forward-model.md](forward-model.md) used a rule of thumb for how much. This replaces it with a simulation of the waves in three dimensions, run with and without the room. The difference between the two runs is what the room does.

## Result

| | King's Chamber size, 60 m down | 16 x 16 m room, 20 m down | 12 x 12 m room, 4 m roof |
|---|---|---|---|
| Largest change, share of the ground's own motion | 8%, at 94 Hz | 126%, at 94 Hz | 830%, at 36 Hz |
| Change at 20 Hz | 0.6% | 48% | 50% |
| Change from natural shaking, noisy site | 0.0003 µm | 0.013 µm | 0.07 µm |
| Change from natural shaking, beside a city | 0.003 µm | 0.13 µm | 0.7 µm |
| Change with one 270 kN truck, at its best rate | 0.004 µm | 0.18 µm | 1.2 µm |
| Trucks in step to reach 3.4 µm, the best case for one pass | 810 | 19 | 3 |
| Trucks in step to reach 300 µm, the smallest planted motion found on desert | 72,000 | 1,600 | 260 |

- **A thin roof rings.** It moves about eight times as much as the ground around it, near 36 Hz, in a patch the size of the room.
- **A room 20 m down leaves a bullseye**, a strong spot over the room with a faint ring around it.
- **A deep chamber leaves no mark above itself.** Its ripples have spread more than 40 m each way by the time they arrive, so the change is faint and nearly even. A map of it would not show where the chamber is.
- **The old rule of thumb was too low** at faster rates, by up to 16 times for the deep chamber and 10 times for the room at 20 m. At 10 to 20 Hz it was within 4 times for those two.

## What it means

The idea behind the method is sound physics: voids do reshape waves. The change is too small for a radar in orbit, by a factor of about 1,000 for a deep chamber beside a city and 10,000 at an ordinary noisy site.

The nearest case is a thin roof with a strong source running during the pass. It needs three large trucks in step, and 300 very bright points all moving together. The room is 12 m wide, so that many bright points are unlikely to fit on it.

Sensors on the ground can record motion far below a micrometre. With a hammer or a shaker, a room 20 m down should be within their reach, though that was not simulated with real sensor noise.

## How it was done

- Uniform limestone: 2,600 m/s for pressure waves, 1,500 m/s for shear waves, 2,300 kg/m³. Cells of 1 m in a block 200 x 160 x 140 m. The room is air.
- Two kinds of shaking: a plane wave from straight below, pressure and shear, and a vertical force on the surface 40 m from the room's centre.
- "Largest change" is the biggest over the ground within 40 m of the centre, over 10 to 100 Hz, and over both plane waves.
- Natural shaking uses the levels in [forward-model.md](forward-model.md), 1 to 50 Hz. Below 10 Hz the room's share is taken to fall in step with the rate.

## Checks

- Plane waves arrive at the surface with the size theory gives, within 4%.
- Motion from a surface force matches Lamb's exact solution within 10%, at 10 to 30 m and 60 to 80 Hz.
- The room's waves do not come back from the sides: a wider block gives the same change within 10%.
- Cells of 0.5 m, on the thin roof: peak 6.9 times at 40 Hz, against 7.6 times at 38 Hz with 1 m cells. This used a smaller block and a shorter record, too short to compare below about 40 Hz.

The first batch let the room's waves wrap round the block in the plane-wave runs. That was caught before anything was reported, and all runs were repeated with absorbing sides.

## Limits

- The rock loses no energy and has no cracks, layers or joints. Real rock would weaken the change and add clutter of its own. This favours seeing the room.
- The ground is flat. The pyramid's slope and stepped faces are not modelled, nor are its blocks. In stone with waves half as fast, a given force moves the ground about four times as much, and the same changes appear at half the rate.
- Only one source position was tried. Moving it could change the truck figures by a few times.
- Truck counts assume the change adds up perfectly.
- The radar figures are for vertical motion seen in full. A real look angle sees less.
