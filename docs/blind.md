# Blind search: pick the places first, then open the mine map

Test 13 in [PREREG.md](../PREREG.md), bead bp-qiv.16. It follows [caverns.md](caverns.md), where the sites were known beforehand.

A program picks the 20 places in Germany that sink most against their surroundings, from BGR's published ground motion alone. The picks are
committed. Only then are they compared with a map of mines.

## Plan, frozen before any pick is made

- **Area:** Germany, except everything within 25 km of a store used in test 12. That excluded area was used to build this method.
- **Score:** as in test 12. Median vertical velocity within 1.5 km, minus the median 3 to 5 km away, on a 0.5 km grid.
- **Picks:** the 20 lowest scores, at least 10 km apart.
- **Mine map:** every mine shaft, adit and old mine in OpenStreetMap, disused ones included. The map of all Germany is downloaded after the picks are
  committed. So far only its size (3,093 shafts) and the part inside the excluded area have been read.
- **Hit:** a mapped mine within 5 km. Workings can run for kilometres from a shaft.
- **Controls:** up to 200 random places 8 to 20 km from each pick that could also be scored, none within 8 km of any pick. They tell how often
  a place in the same district has a mine within 5 km anyway.

The test passes if both hold:

1. The number of hits is above what one random control per pick gives, p < 0.01 in 20,000 draws.
2. At least 10 of the 20 picks are hits.

The program refuses to check picks that are not committed, and refuses to check twice.

**In the excluded area** the same rule gives 8 hits of 20, 3.6 expected, p = 0.002. Five more of those picks are listed cavern stores, which have no shaft on the
map. The number of picks (30, then 20) and the 5 km distance (from 2, 3 and 5) were chosen there.

**What a pass would not mean.** Sinking also comes from peat, pumping, gas fields and open pits. A hit says a mine is near, not that the sinking is its doing. Each
pick will be looked up by hand afterwards; that part is not blind and does not change the outcome.
I know in general where Germany's mining districts are. The program does not.
