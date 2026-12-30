# What a void would have to do

**Corrected on 28 December 2026, see [back-to-basics.md](back-to-basics.md).** The void figures here are too low: a term was left out, and thin roofs can ring far more than the cap of 3 allows. The conclusion stands. [wave-simulation.md](wave-simulation.md) replaces the scaling law with a 3-D wave simulation.

Phase 1 of the void-detection plan (bead bp-qiv.2). X-band radar does not return from
inside rock, so a buried void can only show through motion of the surface above it. This
note estimates that motion for each class of site in the plan and compares it with the
smallest motion a single spotlight pass can register. No image was opened.

Code: `biondi/forward.py`, `experiments/forward_model.py`. Numbers:
`experiments/out/forward_model.json`.

![forward model](../experiments/out/forward_model.png)

## Result

| Site class | Surface motion, low / typical / high (µm) | Typical over best-case floor | Signal-to-clutter needed for typical |
|---|---|---|---|
| Bridge deck under traffic (no void) | 100 / 1,000 / 10,000 | 290 | 20 dB |
| Shallow rail tunnel, trains running | 0.24 / 0.54 / 2.4 | 0.16 | 86 dB |
| Road tunnel, heavy traffic | 0.15 / 0.48 / 1.5 | 0.14 | 87 dB |
| Hoover tunnels, 90 to 260 m down | 1e-7 / 0.001 / 0.02 | 0.0003 | 141 dB |
| Shallow cave or mine room, 20 m down | 4e-7 / 0.008 / 0.6 | 0.002 | 123 dB |
| Khufu, King's Chamber | 8e-9 / 0.00006 / 0.0009 | 0.00002 | 164 dB |
| Khufu, Grand Gallery | 6e-8 / 0.0005 / 0.006 | 0.0001 | 147 dB |

The best-case floor is 3.4 µm: 300 scatterers of 45 dB each, all moving together. The
floors measured so far in this repo are 1,000 µm (patch tracking) and 400 µm (phase).

**No void in the plan reaches the best-case floor.** A tunnel with trains in it comes
closest, at about a sixth of that floor for typical levels and seven tenths for the
highest. A passive void is three to five orders of magnitude below it. The chambers in
Khufu need about 145 to 165 dB of signal-to-clutter, and the brightest man-made reflectors give
about 50.

**The Hoover null was the expected outcome.** At a thousandth of a micrometre, the motion
over those tunnels was a million times below what the tracker could see.

**The phase floor measured on Khufu is what the formula predicts.** One point at 28 dB
gives 0.4 mm. So the earlier phase test was limited by scatterer brightness, and better
processing cannot recover the missing factor. Published spaceborne work agrees: the
smallest amplitude reported on calibration targets is about 0.1 mm.

## What this means for the plan

The plan's gate reads: if Phase 1 puts the signal below any reachable floor on every
candidate site, stop and write the negative result. Passive voids, which is rungs 2 and 3
and Giza, meet that condition by a wide margin. Rung 1 with a source inside the tunnel
misses the best-case floor by a factor of 1.4 to 14, and that floor assumes hundreds of
very bright points over the tunnel that all move in step.

What remains possible in one pass:

- A bridge or other structure moving by a tenth of a millimetre or more. This checks the
  detector. It does not involve a void.
- A shallow rail tunnel under a street lined with bright metal structures, at the top of
  the vibration range, on a 30 s dwell. This would show that trains shake the street. The
  tunnel is inferred from where the shaking is.

A method that does detect known voids from orbit exists and is routine: repeat-pass
interferometry measures millimetres per year of subsidence over mines, tunnels and karst.
It needs tens of passes and it sees the ground settling, so it is a different measurement
from the one this repo set out to test.

## How the numbers were made

**Ambient ground motion.** Peterson's low and high noise models (USGS Open-File Report
93-322, 1993), converted from acceleration to displacement: 0.12 and 35 nm/√Hz at 1 Hz,
0.001 and 6.7 nm/√Hz at 10 Hz, joined by a power law. The high case for each site is ten
times the high model, for ground beside a large city. Integrated over 1 to 50 Hz.

**Sources inside a tunnel.** Surface vibration over rail tunnels is taken as 65, 72 and
85 VdB re 1 micro-inch per second at 30 Hz. The first two are the perception and annoyance
thresholds in the FTA Transit Noise and Vibration Impact Assessment Manual (Report 0123,
2018), and its typical rapid-transit levels at 50 ft are 70 to 80 VdB. Road tunnels are
set 10 dB lower at 15 Hz, which is an assumption.

**Void response.** A wave much longer than the void strains the rock by wavenumber times
displacement. The void relieves that strain, which moves rock at distance r by about
strain × a²/r for a tunnel of radius a and strain × a³/r² for a chamber. With a factor of
two for the free surface, the extra motion over the void is a fraction
min(2ka, cap) × (a/depth) or (a/depth)² of the motion beside it. The cap covers resonance,
where the wavelength is a few void radii; it is set to 0.5, 1 and 3. Sica et al. (15th
WCEE, 2012) put the fundamental wavelength near six radii.

**Detection floor.** A point with signal-to-clutter ratio S, followed through the
aperture, fixes a sinusoid in its phase to √(2/S) radians, and one radian is λ/4π =
2.5 mm. N points moving together count as N × S. A factor of three covers a 5 percent
false-alarm rate with the frequency unknown. The paired echoes of a vibrating point give
the same figure: they stand 2πA/λ below it, which is 74 dB down for 1 µm.

## Limits

- The void response is a scaling law. A full wave simulation could move a passive case by
  a factor of ten. The gaps here are factors of a thousand to a million.
- The Peterson values were entered from the published piecewise fit and the FTA levels
  from the manual's summary table. Neither was re-read line by line for this note.
- Motion is treated as along the line of sight. Projection loses up to a factor of two.
- A roof thin enough to act as a plate (cover much less than the span) would resonate and
  move more than this model says. None of the sites in the plan is of that kind.
- Sources not considered: blasting, which is brief, and machinery bolted to a tunnel wall.
