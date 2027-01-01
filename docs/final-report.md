# Does the Biondi method reproduce? Final report

29 December 2026, bead bp-qiv.53; updated 31 December with the settings sweep, the wave simulation and two searches for new data (bp-qiv.59). This page stands on its own. Each section links to the detailed notes.

## Verdict

**No. The method as published can be rebuilt and it returns pictures of an interior, but nothing in those pictures was found to come from below the surface.** Motionless scenes, open desert and noise give pictures of the same kind.

This is a finding about the published description, run on open radar data. The authors' own images and program were not available, so it cannot show what a step they left unpublished might do.

## The claim

Biondi and Malanga ([Remote Sens. 2022, 14(20), 5231](https://www.mdpi.com/2072-4292/14/20/5231)) say one satellite radar scan can show the inside of the Great Pyramid. The scan is split into many short looks. Small shifts between looks are read as
vibration, and the vibration is turned into a picture with a depth axis. The journal retracted the paper on 10 August 2026. Its notice cites serious flaws in method and statistics without listing them, and says the authors disagree.

## What we did

- **Rebuilt it** block by block from the paper, filling gaps from two earlier papers, and later from his patent and his bridge paper ([README](../README.md)).
- **Ran it** on simulated scenes and on five open images of Giza from three satellite operators: Umbra, Capella and ICEYE.
- **Rebuilt two versions by others:** Seyfzadeh's settings, which are the basis of the announced independent replication, and Kravtsov's King's Chamber recipe.
- **Fixed most tests in advance.** Areas, scores and pass marks were committed before scoring, and failures were kept. The [register](../PREREG.md) lists them and the follow-ups that were not fixed in advance.

## What we found

### 1. It draws a picture whatever goes in

![The same processing on the pyramid, open desert, noise and shuffled looks](../experiments/out/umbra5s_tomograms.png)

These are the pyramid, desert, pure noise, and the pyramid with its looks in random order. Contrast, the peak over the middle value, runs from 3.4 to 4.0 across the five, with no gap between pyramid and the rest.

### 2. With his own settings the pyramid does stand out, because it is bright

His bridge paper gives 800 pairs of looks 1.9 Hz apart. On the Capella scan of 4 October 2024:

| Scene | How far the strongest rhythm stands out |
|---|---|
| Khufu | 6.7 |
| Open desert | 3.5 |
| Noise | 3.1 |
| Copies with Khufu's brightness and nothing moving | 6.6 to 7.5 |

**Comparing only pyramid with desert would look like a detection.** The motionless copies show that bright blocks are enough. This check was exploratory ([back-to-basics](back-to-basics.md)).

### 3. It does not repeat, and does not find known tunnels

| Fixed test | Result |
|---|---|
| Mapped tunnels at Hoover Dam, 12 lines and 12 controls | No difference, p = 0.37 and 0.45 |
| The same place on Khufu, two scans | Just missed, p = 0.050 against a mark of 0.0125 |
| That near miss, on a third scan | Gone, p = 0.52 |
| The published Osiris Shaft map, in 8 other slices of the same scan | Missing, p = 0.79 |
| The King's Chamber result, against 38 places in solid masonry | Not reproduced under the fixed rule |
| The best of 7,200 settings for Khufu's three chambers, carried to two other scans | Gone, p = 0.54 |

The repeat tests on Khufu recovered planted motion of 3 mm and not 1 mm, so they rule out repeating motion that large, not smaller. The Osiris repeat could not see real ground motion at all at the rate tested, so that failure alone does not rule motion out ([osiris](osiris.md)).

**One result leans the other way.** With Kravtsov's recipe held fixed, the King's Chamber position ranked 31st and 30th of 32 on two scans it was not chosen on, and none of the 38 other places did as well. It was looked at after the fixed test failed. It breaks with small
changes, the other two chambers fail, and its depth is not measured. A scan we have not used would settle it ([kings](kings.md)). We searched the open Capella, ICEYE and Umbra catalogues on 29 December and found no other Giza scan of 15 seconds or longer. Umbra's could only be searched by name, not by the ground covered.

### 4. No setting we tried brings out the chambers

The paper leaves many settings open, so we ran 1,200 combinations of them with six depth axes each, 7,200 in all ([settings-sweep](settings-sweep.md)).

- **The best one looked like a detection on the scan it was picked on.** The King's, Queen's and Subterranean chambers together beat 92 of 96 neighbouring places. The same search on solid masonry typically reached 94.
- **Carried to two other scans, its lower score was 39 of 96**, where chance gives about 48. Of 20 motionless copies of the pyramid, 14 scored higher.
- **The setting best at finding real motion failed too.** It was picked on open desert, where it found planted motion of 1 mm at nearly every place at three of the four rates tried. On the chambers its lowest score was 47 of 96.

No setting reliably found planted motion of 0.1 mm. A chamber should add under 0.00001 mm, so the sweep could only have caught an effect far larger than the physics allows.

### 5. The physics leaves no room for it

Any one of these is enough to stop it:

- **The ground moves too little.** All shaking from 1 to 50 Hz beside a big city comes to about 0.5 µm. The best any method could take from one scan is 1.1 to 3.6 µm, using the pyramid's whole face. The part a chamber adds is under 0.01 µm, or about 0.03 at the most generous reading.
  A 3-D simulation of the waves agrees: a room the size of the King's Chamber, 60 m down, changes the surface motion by at most 8%. That is 0.003 µm beside a city, about 1,000 times too little ([wave-simulation](wave-simulation.md)).
- **The radar does not get in.** Rock at Giza was [measured in 1974](https://www.ldolphin.org/egypt/egypt1/index.html) at 25 dB lost per metre at 150 MHz. The radar here works at about 60 times that frequency.
- **The depth is not measured.** It is set by a wave speed and a frequency that the authors choose.

Shaking at the 12.5 kHz in the paper left our output unchanged. The figure is probably a sampling rate and not a vibration; that is our reading, not something he states.

The city figure is modelled. Nobody appears to have published the actual shaking at Giza.

## What is sound

- Voids do reshape the waves that pass them. In the simulation a 12 m room under a 4 m roof moves about eight times as much as the ground around it, near 36 Hz. Even that is about 0.7 µm beside a city, below what one scan can show.
- Radar satellites can measure vibration **at the surface**. Former co-authors of Biondi measured 0.10 mm on test shakers. None of that work concerns depth.
- Our tracking step measures slow motion correctly, and planted motion of 1 to 3 mm is recovered.
- Voids can be found from orbit when the **ground above them sinks**, using many passes. Fixed tests passed over German salt caverns and New Mexico potash mines at known places. Most searches without a map failed. That is a different method and cannot see a stable chamber.
- Whether that sinking gives warning of a collapse is open. It showed beforehand at two of the nine known collapses we measured ([first look](collapse-warning.md), [fixed test](collapse-test.md)). A search for new cases found four with enough radar passes, too few to give a rate.
- A last attempt at seeing into the ground, with longer-wave radar over buried rivers in Egypt, saw the rivers but gave no sign of reaching their beds ([safsaf](safsaf.md)).

## What this report cannot say

- We did not have the original COSMO-SkyMed images or any code from Biondi or Seyfzadeh.
- Many settings are not stated in the paper. We tried 7,200 combinations and none brought out the chambers under a fixed rule. A setting outside that grid, or an unpublished step, is not covered.
- Five papers by Biondi or his co-authors could not be obtained. Two, on radar tomography and buried targets, could matter.
- We made mistakes and corrected them. We first said he never gives the spacing between looks, and our first figure for how much Khufu's chambers move the surface was about ten times too low. The simulation then showed our rule of thumb for that was still too low at fast rates, by up to 16 times. None of these changes the verdict.
- The work was done by one person with AI agents. Nobody outside has reviewed it.

## What would change the verdict

1. **A blind test.** The authors get scans of places whose voids are known to a third party, commit their answers, and are then scored. This would settle it whatever the theory says.
2. **The program, or one worked example** from raw image to published picture, run on a pyramid and on a motionless copy of it.
3. **A missing step.** Any description of how depth is measured and not chosen.
4. **The King's Chamber recipe** passing, unchanged, on a new long scan. That scan would probably have to be bought.

## Questions for the authors

1. Which settings made the 2022 figures: number of looks, spacing, window, oversampling, taper?
2. Is 12.5 kHz a vibration of the stone or a sampling rate? If a vibration, how does it survive looks lasting seconds?
3. What fixes the depth scale, and has it been checked against a void at a known depth?
4. What does the program return for open desert, for noise, and for a scene with the pyramid's brightness and no motion?
5. In the Vesuvius paper, how were spectra up to about 1 kHz compared with seismometers that record 100 samples a second?
6. Would you take part in a blind test as described above?

Any reply will be added here.
