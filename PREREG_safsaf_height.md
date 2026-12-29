# Fixed rule: does the BIOMASS echo in the buried channels come from below the sand?

29 December 2026, bead bp-qiv.52. Written and pushed before the channels' height was computed and before any laser height was read.

**What had been seen:** brightness images; phase statistics and false height differences north of the channels only; ESA's settings, which show that its own ground-height correction was not applied and that the surface map is the Copernicus one.

**Measured:** the height of the echo in the channels (darkest 30% at L band, southern 12 km) minus the rest of that zone, against 4 km surroundings, from the low-resolution phase tables of the two seven-pass stacks. Code: `experiments/safsaf_height.py`.

**Checks first**
1. **Surface map.** ICESat-2 ATL06 v007 minus the surface map, channels against the rest. The margin is its size plus two standard errors, from redrawing tracks. If the margin is over 1 m: "surface map too uncertain", no result.
2. **Sign.** ESA's tables do not say which phase sign means lower. In the north, the radar height is compared with laser minus surface map. The slope must be at least 3 standard errors from zero with both directions agreeing. If not: "no sign, no result". The unsigned size is still reported.

**Below the sand** only if, in both viewing directions:
- the channels read at least 0.5 m low after giving up the whole margin;
- passes on each side of the reference pass both read low;
- the difference is more than twice the worst false one in the north.

Otherwise: **not shown**, and the route to lava tubes stops, unless one of the two checks above failed.

**Dry run on made-up phases:** no depth gives "not shown"; an apparent 3 m gives -1.7 to -1.8 m and "below the sand", for either sign.

**One run.** Technical faults may be fixed and are disclosed. Thresholds do not change.
