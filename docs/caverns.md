# Does the ground over salt caverns stand out? All of Germany

Test 12 in [PREREG.md](../PREREG.md), bead bp-qiv.15.

Germany stores gas and oil in caverns dissolved out of salt, 500 to 2,000 m down. The mining authority LBEG
publishes the list. Salt creeps, so caverns shrink and the ground above them sinks. The federal institute BGR
publishes the vertical motion of the whole country from years of Sentinel-1 radar passes. This test asks
whether the two match.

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
