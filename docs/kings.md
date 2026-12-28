# The King's Chamber result

Test 28 in `PREREG.md`, frozen in 7cc318e before anything was measured with our program.

**By the rule set beforehand the result is not reproduced: measured together with 38 other places,
the King's Chamber position gets a different recipe on the training scan and then ranks 3 and 1
of 32. With Kravtsov's own recipe held fixed it still ranks 31 and 30, and no place in solid
masonry comes close on both scans. That second finding was worked out afterwards. It is the only
result in this project that leans towards the claim, and it does not show a chamber.**

## What was being checked

Daniel Kravtsov ([giza-radar-check](https://github.com/kravtsovd/giza-radar-check), commit 5db21f0)
tried 36 recipes on the Capella scan of 16 September 2024 and kept the one that ranked the King's
Chamber position, labelled +43 m above the pavement, highest among 32 positions 8 to 32 m away.
On the Capella scan of 4 October 2024 and the ICEYE scan of 2 June 2025 that recipe ranked it 32
and 31 of 32. The Queen's Chamber and the Subterranean Chamber failed, and so did three shorter
Umbra scans. A search over all heights put the King's strongest response at +1 m, not +43 m.
He does not claim a detection. No other group reports a result that held on scans it was not
chosen on, so it was worth rebuilding.

## Our program gives his numbers

`experiments/kings.py` is our own program for the recipe in his `protocol.json`. None of his
code is run. At his 131 stations its shifts agree with the arrays he published to a
hundred-millionth of a pixel (correlation 0.999997 or better on every scan and pairing), and it
returns every rank he reports: King 31, 32 and 31; Queen 27, 15 and 11; Subterranean 8, 9 and 24
(`experiments/out/kings_check.json`).

## The test

Every place on a 27 m grid inside Khufu that lies 48 m or more from all three known chamber
positions got the King's whole treatment: of the 36 recipes, the one that ranks that place highest
on September at a label of +43 m, then his gate on October and June. There are 38 such places.
No chamber is known at any of them. The King's position counted as specific if it passed both
scans in this run and no other place did.

| | Recipe chosen on September | September | October | June | Passes both |
|---|---|---|---|---|---|
| King, measured with his 131 stations | adjacent looks, along-track, 0.48 m, whitened | 31 | 32 | 31 | yes |
| King, measured with the 38 places | looks 8 apart, along-track, 0.30 m, whitened | 32 | 3 | 1 | no |
| 38 places in solid masonry | each its own | 27 to 32 | 0 to 32 | 0 to 32 | none |

**Verdict by the frozen rule: not reproduced.** The King's position failed in our run, so the
count of other places decides nothing.

The pixels, the patches and the scoring are the same in both rows for the King. The only change
is that the image is cut out over a larger area before the looks are formed, because the
stations cover more ground. That moves the measured shifts between adjacent looks by a fifth to
a quarter of their size (correlation 0.96 to 0.98 with the narrow run). Those shifts are about
0.0006 pixel, or 30 micrometres on the ground. The September rank under his recipe drops from
31 to 26, another recipe now ranks first, and that one does not carry over.

Choosing a recipe on one scan is easy to satisfy and says little. Of the 38 places, 30 reach 31
or 32 of 32 on September with some recipe. On the other two scans they then reach that rank at
about the rate of chance: 9 percent of place-scans, against 6 percent expected.

## Afterwards: his recipe held fixed

These were chosen after seeing the result above and are in `experiments/out/kings_after.json`.

| His recipe, wide measurement | September | October | June |
|---|---|---|---|
| King | 26 | 31 | 30 |
| Queen | 26 | 12 | 22 |
| Subterranean | 16 | 15 | 25 |
| Best of the 38 places on both of October and June | | 26 | 26 |

With the recipe fixed, the King's position stays near the top on both transfer scans, one rank
short of his gate on June. None of the 38 places reaches 30 on both; the best reaches 26. That
would be 1 in 39, p = 0.026, but the cut-off of 30 was picked after seeing the King's 30, and
this is one of several things looked at.

On his published arrays, the King's position beats 31 neighbours at 15 of 176 height labels
(8.5 percent) on each Capella scan and 14 on ICEYE. Chance is 6 percent. On both transfer scans
the labels that pass include +43 and +43.5 m. The others are scattered from -40 to +44 m
(`experiments/out/kings_heights.json`).

## What this does and does not show

- The positive part: one position, one label and one recipe give a high rank on two scans from
  different satellites, and 38 places in solid masonry do not.
- It is fragile. A wider cut-out of the same image costs it its training rank and one rank on
  June. A different choice among the 36 recipes takes it to the bottom.
- It is one of three chambers. The other two fail under every version.
- The label is not a measured height. Depth comes from an assumed wavelength of 0.48 m, and the
  free search over heights does not return +43 m.
- The score is the share of a shift series explained by one oscillation across the looks. Still
  scatterers produce such oscillations ([osiris.md](osiris.md)). The King's position, drawn at
  pavement height, lands on a particular patch of the pyramid's face in each image, and nothing
  here separates a property of that patch from a chamber 43 m up.
- Kravtsov's own words apply: the comparison "cannot distinguish a cavity from stable surface
  scattering".

A fair next test needs a long scan of Giza that nobody has yet processed, with his recipe and the
38 places fixed as they are here. The open archives held none on 28 December 2026.

## Limits

- The 38 places are 27 m apart and their rings of neighbours overlap, so they are fewer than 38
  independent trials.
- All are at least 48 m from the pyramid's axis, lower on the faces than the patch the King's
  position lands on.
- Three scans, two of them from one satellite and geometry.
- Unknown chambers could lie under a control place. That would make the test harder to pass.

## Running it

```
python -m experiments.kings measure 20240916        # and 20241004, 20250602; 5 to 15 minutes each
python -m experiments.kings measure 20240916 his    # his 131 stations, for the check
KRAVTSOV=<his repository>/tools/replay python -m experiments.kings check
python -m experiments.kings score
KRAVTSOV=<his repository>/tools/replay python -m experiments.kings heights
```
