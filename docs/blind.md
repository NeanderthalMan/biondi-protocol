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

## Outcome, 25 December 2026

**It failed.** 5 of the 20 picks have a mapped mine within 5 km, and 4.2 were expected by chance (p = 0.40). At least 10 were needed.
Picks at 742dade, checked once. The text above is as frozen.

Looked at afterwards, with BGR's map of energy deposits (BSK1000):

- 14 of the 20 lie inside a lignite field or within 1.2 km of one. Open pits and the pumping around them sink the ground by up to 45 mm per year.
- Of the other 6, 4 are hits. A fifth, near Zielitz, is 5.8 km from the nearest shaft on the map, so by the rule it is a miss.

The rule had no way to tell a pit from a hidden mine. The excluded area holds little lignite mining, so building the method there did not show it.

# Second blind search: other causes ruled out first

Test 14, frozen 25 December 2026 after test 13 failed. The change was prompted by that failure, so only places not yet checked count.

- **Ruled out:** everything within 3 km of a lignite, peat or oil and gas field (BGR, BSK1000), or of a pit or quarry of 1 km² or more (OpenStreetMap). Also
  everything north of 53 degrees, where the marsh coast sinks by itself.
- **Not used again:** the area within 25 km of the stores of test 12, and everything within 10 km of the 20 earlier picks.
- **The rest as before:** score, 20 picks at least 10 km apart, a mapped mine within 5 km, controls that obey the same limits.
- **Pass:** p < 0.01 against the controls, and at least 10 hits of 20. The picks are committed before the check, which runs once.

In the excluded area, with the known cavern stores left out, this rule gives 11 of 20, 4.3 expected. The mine map of Germany is on disk since test 13,
but has only been compared with the first 20 picks. Leaving those out takes away the strongest mines, so this is the harder test.
