# Does the ground over salt caverns stand out? All of Germany

Test 12 in [PREREG.md](../PREREG.md), bead bp-qiv.15.

Germany stores gas and oil in caverns dissolved out of salt, 500 to 2,000 m down. The mining authority LBEG
publishes the list. Salt creeps, so caverns shrink and the ground above them sinks. The federal institute BGR
publishes the vertical motion of the whole country from years of Sentinel-1 radar passes. This test asks
whether the two match.

**It passed, 24 December 2026.** 9 of 16 cavern sites sink more than 95% of the random places around them, where chance would give about 1.

It is ordinary satellite interferometry over many dates. It is not the single-image method of Biondi and Malanga, and it can only
find a void that moves the surface. It gives a place, not a shape or a depth.

## Plan, frozen before any scoring site is looked at

- **Building the method:** Epe and Etzel only. Published studies had already measured subsidence there. Both rank first of 501
  (-15.5 and -17.0 mm per year). They do not count.
- **Scored:** 17 cavern sites whose position is confirmed by a named object in OpenStreetMap. Left out for lack of a confirmed position:
  Bernburg, Heide and Teutschenthal.
- **Decoys:** 10 stores that keep gas in porous rock. They have the same wells and plant, and no cavity. Two more in LBEG's table
  were not found on the map, and Bad Lauchstaedt's shares its place with a cavern site.
- **Score of a place:** median vertical velocity within 1.5 km, minus the median 3 to 5 km away.
- **p of a site:** its rank among 500 random places 8 to 20 km from it, none within 8 km of a known store. Other causes of
  sinking, such as old mines, peat and pumping, stay in the comparison.
- A site with fewer than 20 measured points inside has no score and is reported as such.

The test passes if all three hold:

1. Cavern sites in half A (every second name in alphabetical order) combine to p < 0.01 by Fisher's method.
2. So do those in half B. This is the repeat on other sites.
3. Cavern sites have lower p values than the decoys, Mann-Whitney p < 0.05.

The number of single sites at p of 0.05 or below is reported beside the number expected by chance. The script refuses to score twice.

Tiles over Ruestringen were downloaded with Etzel's surroundings, 14 km away. Its score was not computed or shown. No other scoring
site's tiles had been downloaded.

What I knew beforehand: a search result mentioned up to 28 mm per year at unnamed gas stores in Lower Saxony, and Stassfurt is known for
sinking over flooded potash mines, which are voids too but not the listed caverns.

## Outcome, 24 December 2026

Run once, at 0727cdb. The text above is as frozen, except the bold line.

| Condition | Needed | Found |
|---|---|---|
| Half A of the cavern sites, combined | p < 0.01 | 0.000006 |
| Half B, other sites | p < 0.01 | 0.000005 |
| Caverns lower than decoys | p < 0.05 | 0.030 |

![result](../experiments/out/caverns.png)

| | Sites at p of 0.05 or below | Expected by chance |
|---|---|---|
| Salt caverns | 9 of 16 | 0.8 |
| Porous rock | 2 of 10 (Rehden, Stockstadt) | 0.5 |

- **Found:** Bad Lauchstaedt, Harsefeld and Ohrensen, Huntorf, Jemgum and Nuettermoor, Katharina, Kiel-Roenne, Peckensen, Ruestringen,
  Stassfurt. Rates run from 0.2 to 5.9 mm per year.
- **Not found:** Blexen, Bremen-Lesum, Empelde, Reckrod, Ruedersdorf, Sottorf, Xanten. Kraak has 12 measured points and no score.

### Checks made afterwards (`experiments/caverns_check.py`)

- Without Stassfurt the caverns still combine to p of 7e-9, and beat the decoys at 0.040.
- Sites with more caverns sink faster (Spearman -0.62, p = 0.011).
- With a radius of 1 km, 10 of 15 sites are found. With 2 km, 7 of 16, and the lead over the decoys is no longer significant (p = 0.12).
- **Looking the other way.** Within 20 km of the 19 cavern sites, Epe and Etzel included, 23 places sink by 3 mm per year or more. 8 are within 3 km of a
  listed store. The other 15 are not all false: one is 0.5 km from the Borth salt mine, and at least one lies inside the
  official subsidence zone of the Werra potash mine. The rest were not traced. The third strongest unlisted place (50.906, 9.838; -14 mm per year) is about 2 km
  outside that zone as mapped in 2019 and is unexplained.

## What it means

Voids whose surface moves can be found from orbit, on several sites, under a rule set beforehand. The limits:

- **It sees the sinking, not the void.** Pumping, old gas fields and peat sink too. Both decoys that were flagged could be such cases. Sinking
  ground alone does not prove a cavity.
- **It misses stable voids.** Seven sites with real caverns gave nothing. A sealed chamber in hard rock, as claimed under Giza,
  does not move the surface and would not appear.
- **The radar processing is BGR's,** not this project's. The site positions were known; nothing here gives depth or shape.
- **It does not support the method of Biondi and Malanga,** which claims to image still structures from one pass. Every preset test of
  that here has failed.
- Halves A and B are different sites in one dataset. A repeat on another country's data would be stronger.
