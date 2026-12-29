# Fixed rule: do buried river channels show at Bir Safsaf?

28 December 2026, bead bp-qiv.52. Written and pushed before any NISAR or BIOMASS image was opened. File names, sizes and layouts have been read, no pixels.

This is a positive control for the thin-dry-roof route in `docs/back-to-basics.md`. The channels are sand-filled, not empty, and other radars have already mapped them. **A pass is not a void detection.**

**Area:** 29 x 38 km in UTM 35N, scored on its southern 12 km, where PALSAR and Sentinel-1 show a river network that optical images do not. The area and zone were picked from those older images.

**Reference:** PALSAR HH, minus what Sentinel-2 and terrain predict (`experiments/safsaf_reference.py`).

**Images:** NISAR L2 GCOV, VV: 158_A of 22 December and 007_D of 23 December 2026 as the two directions; 079_D HH of 16 December is reported separately and used as a known layer in C. BIOMASS L1c, HH: mean power of the 7 passes of M03 F021 (ascending) and of the 7 of M06 F135 (descending). All put on the 50 m reference grid and turned into dB.

**Scores** (`experiments/safsaf_score.py`). Each is a correlation, and must also beat every one of 300 copies slid sideways by at least 2 km.

- **A, NISAR sees the known channels:** at least 0.5. If A fails, our processing is at fault; stop and say so.
- **B, BIOMASS sees them:** at least 0.3.
- **C, BIOMASS sees deeper:** in the darkest 30% of the zone at L band, where the radar does not reach the channel bed, the two BIOMASS directions agree at 0.3 or more on structure that PALSAR, NISAR, Sentinel-1, optical and terrain do not predict, and by more than the two NISAR directions do with NISAR left out of the known layers.

**What follows:** the route goes on to lava tubes only if B passes. If B passes and C fails, P band reaches sand no deeper than L band does here as far as we can tell, and that is reported as a mark against the route.

**Dry run on made-up layers:** PALSAR plus noise gives C = 0.12 (fail); with a hidden 1 dB pattern added, 0.70 (pass); noise alone fails B and C.

**One run.** A technical fault, such as a wrong axis or an empty image, may be fixed and is then disclosed. Thresholds do not change.
