# The map beside the Osiris Shaft

**The published picture can be rebuilt from open data. It does not show the shaft: the
bright cluster is missing from the rest of the same scan, and moves when the filter is widened.**

## Who has repeated Biondi's result

The reports of repeats lead back to one person. On 11 November 2026 the Archaeological Rescue
Foundation, which supports Biondi's work, announced
[the "very first" independent replication](https://archaeologicalrescue.org/biondi-validation/),
by Manu Seyfzadeh. His settings were found by trial and error at places where the answer was
known. His code is not public.

The other rebuilds we found, by
[Foreman](https://github.com/Hassanforeman/subsurface-sar-tomo),
[Pomposi](https://github.com/simossss/sar-tomography-reproduction) and
[Canini](https://github.com/pietro3d/giza-sar-open-check), do not recover known chambers
repeatably. Canini did get one positive result: with the settings he documents, the open ICEYE
scan of 2 June 2025 gives Seyfzadeh's figure of the Osiris Shaft. He left its cause open.

## The rebuild

`experiments/osiris.py` is a separate program for the same settings. Its map agrees with
Canini's (rank correlation 0.87) and with Seyfzadeh's figure (0.64). The strongest cell past
position 100 is at position 135 and 14.25 m; Canini has position 135 and 13.25 m.

The map uses about 3 percent of the scan, half a second of an 18-second pass. That leaves
plenty of unused data from the same pass to check it with.

## The test

The rules were frozen in 7140a26 (`PREREG.md`, test 18), before any of these maps existed. A
real shaft had to pass all three.

| Question | Rule | Result |
|---|---|---|
| Does the cluster come back in 8 other slices of the same scan? | Beat 140 boxes on 20 other lines, p < 0.05 | **Fail.** p = 0.79. Six of the 8 slices are empty there; the other two give 0.14 and 0.01, against 1.75 in the published slice. |
| Does it stay at 13 m when the filter width changes? | Within 3 m at half and at double width | **Fail.** At double width it is at 6.25 m. At half width the box is empty, which says nothing either way. |
| Is it stronger than the scene's brightness alone can produce? | Beat 20 copies with the same brightness and no motion | **Pass.** The highest copy scores 1.08. |

A planted signal at 13.25 m explaining 1 percent of the variance, about the strength of the
published cluster, was found at 17 of the 20 other lines. So the first test would probably have
seen a steady source of that strength.

![Osiris Shaft maps](../experiments/out/osiris.png)

The blue box is the extent of the published cluster. Averaging dims any map whose bright
patches move around, which is what the top right panel shows.

## What makes the cluster

Interference between still points on the surface is the likely cause. As the filter slides
along the band, echoes from neighbouring points drift in and out of step, and the measured shift
swings. The swing has a characteristic "depth" of 10,621 divided by the filter width in hertz:
12.5 m at 850 Hz, 6.2 m at 1,700 Hz. The cluster was at 13 to 14 m, then 6.25 m.

This is not proven. Clusters on the other lines do not follow the same scaling cleanly, and
the published slice beat all 20 motionless copies. But 3 of the 140 other boxes in the
published slice score higher than the shaft, up to 4.4 against 1.75, on lines 1.2 and 1.4 km
away. A bright cluster like this turns up without the Osiris Shaft under it.

## Limits

- One scan, one shaft, and the settings Canini documents. Seyfzadeh's own program may differ.
- The other lines cross real ground, some of it with tombs. None was checked for voids.
- A source that shook only during the half second of the published slice would fail the first
  test. The change of depth would still need explaining.
- It does not test Biondi's private program or his COSMO-SkyMed images.

## Running it

```
python experiments/osiris.py spectrum                 # 3 seconds
python experiments/osiris.py gate intera_vera.npz     # 1 minute; the file is in Canini's repository
python experiments/osiris.py run                      # 55 minutes on 5 cores
python experiments/osiris.py score
python -m experiments.osiris_figure
```
