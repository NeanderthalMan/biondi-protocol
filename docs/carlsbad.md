# Carlsbad: does the ground sink where the mine map says the workings are?

Test 15 in [PREREG.md](../PREREG.md), bead bp-qiv.18. Tests 13 and 14 ([blind.md](blind.md)) compared sinking with shafts, which are points. Here the
government's map shows the workings themselves.

The Carlsbad district in New Mexico has mined potash since the 1930s, 250 to 500 m down in a flat salt bed. Published studies already report sinking there, so
finding some would be no news. The question is whether it lies inside the mapped outline and stops at its edge.

## Data

- **Workings:** Bureau of Land Management outlines as of 2007, from the
  [Internet Archive](http://web.archive.org/web/20150908094652/http://www.nm.blm.gov/shapeFiles/cfo/CFO_POTASH_MW.zip); the original page is gone. Lines are
  joined across gaps of up to 120 m, enclosed ground is filled in, and tunnels narrower than 200 m are dropped. That leaves 298 km², some of it unmined pillars.
- **Motion:** NASA OPERA velocities from Sentinel-1, mid-2016 onwards, read from the public map tiles. Pixels are 32 m. The satellite looks from the west on
  ascending passes and from the east on descending ones. Velocities are along its line of sight; negative is away from it. The sign was checked at three places known to sink
  (Coso, Brady Hot Springs, Wink): all come out negative from both sides.

This is ordinary radar interferometry over years of scans, processed by NASA. It is not the single-scan method of the paper.

## Plan, frozen before any velocity within 5 km of the workings is read

- **Score:** the outline is cut into blocks of 4 km. In each, the median velocity inside the workings minus the median in a ring 300 m to 2 km outside them. The
  score is the mean over blocks, so wide slopes in the data cancel.
- **Wrong places:** the same outline, in all 8 turns and mirrorings, moved at random up to 100 km, 2,000 copies per direction. Ground within 5 km of the real workings is blanked,
  and a copy counts if 70 percent of it still has data.
- **Slide:** the true outline is also moved in steps of 500 m up to 6 km each way, to see where it fits best.

The test passes if both hold for ascending and again for descending:

1. The score is below zero and lower than at all but 1 percent of the wrong places (p < 0.01).
2. The lowest score of the slide is within 1 km of the outline's true position.

It is scored once. The program refuses to run before the rule is committed, and refuses to run twice.

**Away from the mines** half the copies score above zero and 99 percent above -0.6 mm per year. The score was chosen there, between a mean and a median over
blocks, which behaved alike.

**What a pass would not mean.**

- It would say that the mapped workings sink more than the ground beside them, not that an unknown void could be found.
- The two directions are separate scans of the same ground. They rule out radar error, not another cause that follows the same outline. Brine wells, oil and gas,
  salt dissolving on its own and waste piles at the mines all move ground here.
- Mining went on after 2007. New workings beside the outline make the ring sink too, which works against a pass.
