# Fixed rule: is there a sweet spot among the settings the paper leaves open?

29 December 2026, bead bp-qiv.54. Written and pushed before any chamber was scored with this program.

The report says many settings are not stated and that others might give other pictures. This runs them. The trap is that the best of many settings always looks good somewhere, so the pyramid's solid places get the same search.

## What is varied

| Setting | Values |
|---|---|
| Length of each look, share of the pass | 1/2, 1/4, 1/8, 1/16, 1/32 |
| Gap between the two looks of a pair, in look lengths | 0.005, 0.02, 0.06, 0.125, 0.5 |
| Window | about 4, 8, 16, 32 resolution cells along the track; 2.4, 4.8, 9.6, 9.6 m across |
| Taper | Hamming, none |
| Tracking | phase, brightness |
| Direction of the shift used | along the track, across, both |
| Depth axis, chambers only | wavelength 0.24, 0.30 or 0.48 m; along-track or elevation baseline |

1,200 settings, times 6 depth axes for the chambers: 7,200. Fixed: 384 looks, no step size in the tracker. Biondi's own burst of 800 looks 1.9 Hz apart was tried before (`docs/back-to-basics.md`).

## Seen before this was written

- The three Giza scans have been used by us and by others, and the King's Chamber position has been scored with 36 other recipes (`docs/kings.md`).
- Trial runs on desert only. With 96 looks, 1 mm of planted motion was hardly found, so the number was raised to 384. Looks of 1/8 of the pass then found it at 96 to 100% of places, looks of 1/2 at 15 to 21%.

## Step 1: motion on desert

Capella, 16 September 2024. 48 patches of 12 m radius are shaken by 0.1, 0.3, 0.6 or 1 mm at 1.1, 3.3, 9.7 or 31 Hz; 16 places stay still. A place counts as found if the share of its shifts explained by that rate beats 95% of the values with nothing moving.
The **desert setting** is the one with the highest mean share found. This step names a setting; it does not pass or fail.

## Step 2: the chambers

Each place in Khufu gets a score at a height label, and beats some of its 32 neighbours 8 to 32 m away. A setting's total is the sum over the King's (+43 m), Queen's (+21.5 m) and Subterranean (-30 m) chambers, 96 at most.
The same is done for 2,000 random triples of the 38 places in solid masonry, each with its own best setting.

- **Tuned.** The best setting on 16 September is carried unchanged to 4 October (Capella) and 2 June (ICEYE). It passes if the lower of the two totals beats all but 0.5% of the triples, and settings one step away also do well on those scans (p < 0.05), and it beats all 20 motionless copies of the pyramid.
- **Untuned.** The desert setting on all three scans, best depth axis. It passes if the lowest total beats all but 0.5% of the triples.

**Neither passes:** no sweet spot for chambers among these settings. **Either passes:** a lead, not a detection. It would need a new scan, since these three have all been used.

**Dry runs on random numbers:** no signal and a one-setting spike fail; a broad signal passes both.

## Limits known now

- Rates above about 6 Hz are sampled too slowly by 384 looks and fold to lower ones. Motion there can be found, but its rate would be wrong.
- Solid places are at least 48 m from the pyramid's axis, and triples share places, so p is approximate.
- One step at a time from the best setting is a coarse test of a broad hill.

One run. Technical faults may be fixed and are disclosed. Thresholds do not change.
