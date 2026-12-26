# Longwall test: does ground over a mapped, active void stand out?

Frozen on 2026-12-24, before any radar product over this site was ordered or opened.
Test 10 in `PREREG.md`. Settings are in `experiments/longwall/narrabri.json`, the
statistic in `biondi/longwall.py`, the run script in `experiments/longwall_narrabri.py`.

## What this test is and is not

The single-scan chain cannot see a void (`docs/negative-result.md`). This test uses a
different measurement: two radar passes 12 days apart, compared pixel by pixel. It can
only find a void that is moving the ground above it. A longwall coal panel does that. The
face removes a strip of coal about 400 m wide, the roof falls in behind it, and the
surface drops by metres within weeks.

A pass here would show that repeat-pass radar separates ground over a mapped void from
ground beside it. It would say nothing about sealed, stable chambers such as those in
Khufu, and nothing in favour of the published single-scan method.

## Site

Narrabri Mine, New South Wales, longwall 204. Everything below comes from the mine's
public filings. No satellite image was used to choose the site or place the areas.

- Longwall 204 began on 14 June 2025 at its southern end and retreats north (2025 Annual
  Review, sections 4.1 and 6). It was still being mined at the end of 2025.
- The void is 3,230 m long, 402.8 m wide and 4.3 m high, under 185 to 330 m of cover
  (Extraction Plan LW 203 to 206, section 3.1, and Plan 1 in its Appendix H).
- The panel before it, longwall 203, dropped the surface by 2.275 m on the mine's survey
  line (2025 Annual Review, table 17). It took 22 months to mine 2,891 m, about 130 m a
  month.
- The ground over the southern ends of 203 and 204 is cleared grazing land with stock
  fenced out (Extraction Plan, figure 1-2). Longwalls 205 and 206 to the west are partly
  under woodland.

Panel corners were read off Plan 1, which carries a 500 m map grid (GDA94, zone 55). The
grid labels are small in the scan. I read them as eastings 773,000 to 776,000 and
northings 6,616,500 to 6,620,500, and checked that against two other figures in the same
filing: the 775,000 easting tick on figure 1-2 and the lease outline on figure 1-1. The
three agree to about 40 m. The printed void sizes match the measured ones to within 5 m.

| Corner | Easting | Northing |
|---|---|---|
| 204 south-west | 774,329 | 6,616,643 |
| 204 south-east | 774,731 | 6,616,643 |
| 204 north-east | 774,928 | 6,619,870 |
| 204 north-west | 774,527 | 6,619,870 |

The panel runs 3.5 degrees east of grid north.

## Data

Sentinel-1A, ascending track 9, burst `009_019142_IW2`, VV. Interferograms come from the
Alaska Satellite Facility's on-demand service (job type `INSAR_ISCE_BURST`, 10 by 2
looks, about 40 m pixels). Only the coherence map of each pair is used.

- Mining window: the 14 consecutive 12-day pairs from 22 June 2025 to 7 December 2025.
- Baseline window: the 14 consecutive 12-day pairs from 27 June 2024 to 12 December 2024,
  the same season one year earlier, before longwall 204 began.

The catalogue lists a pass on every one of those 30 dates. I checked dates only.

## Areas

- Target: a rectangle on longwall 204 from 60 m to 500 m north of its southern end and
  141 m either side of its centre line. That keeps 60 m inside the void on every side, to
  cover the 40 m uncertainty in the map reading. At 130 m a month the face passes the far
  end of this rectangle about four months into the window.
- Controls: rectangles of the same size and direction, centred on a 500 m grid within
  12 km of the target. Any whose centre falls inside the mining lease plus a 500 m margin
  (eastings 771,500 to 780,500, northings 6,615,800 to 6,625,500) are dropped. So are any
  with less than 90% valid pixels in either window.
- Matching: a control counts only if its mean coherence in the baseline window is within
  0.05 of the target's. If fewer than 30 controls match, the tolerance is 0.10. If fewer
  than 30 still match, the test has no result.
- Placebo: the same rectangle on longwall 205, which was not mined in the window.

## Statistic and threshold

For each rectangle, the drop is its mean coherence over the mining window minus its mean
over the baseline window. The p-value is the share of matched controls whose drop is at
least as large as the target's, counting the target.

The test passes if the target's drop is negative with p at or below 0.05, and the
placebo does not also pass. If the placebo passes too, the effect is not specific to the
mined strip and the test fails.

## Rules

- One scoring run. The script refuses to run again once its output file exists.
- The code is tested on simulated maps only (`tests/test_longwall.py`): a planted drop
  passes, no drop fails, and the false-alarm rate is near 5%.
- If the download or file reading needs debugging, it is done on a pair from descending
  track 45 in May 2024, and no rectangle statistics are computed on it.
- Any look at displacement, other dates or other areas after scoring is post hoc.
- A pass has to repeat at a second mine before it counts toward the project goal.

## What could make this wrong

- Work on the surface. The mine fences stock out of the active area, repairs cracks and
  ran a trial of cut slots above longwall 204 in 2025. Those change the ground without
  any subsidence. A pass would show that ground over the active void changed. It would
  not by itself show the change was sinking.
- The map reading. A shift larger than 60 m would put part of the target over a pillar.
- Weather. The rank against controls allows for a wet or dry year, as long as it affects
  matched land the same way.

## Sources

- Whitehaven Coal, Narrabri Mine 2025 Annual Review.
- Whitehaven Coal, Extraction Plan LW 203 to LW 206 (24 January 2025), with Appendix H,
  Plans 1 to 8.
- Both from the mine's document page: https://whitehavencoal.com.au/our-business/our-assets/narrabri-mine/

## Outcome, 26 December 2026: pass

Frozen at 2a174ad, scored once. The text above is as frozen. The 28 radar pairs were ordered on 24 December, after the freeze, and first opened for the score.

| | Longwall 204, being mined | Longwall 205, not yet mined |
|---|---|---|
| Coherence, 2024 then 2025 | 0.81, then 0.64 | 0.59, then 0.65 |
| Change | -0.16 | +0.06 |
| Matched places, median change | 0.00 | +0.06 |
| p | **0.007**, lowest of all 150 matched places | 0.55, of 132 |

p is the smallest that 150 places can give.

![narrabri](../experiments/out/longwall_narrabri.png)

### Looked at afterwards

`experiments/longwall_after.py`. None of this was preset.

- **The change came and went.** The strip was much less coherent than the matched places in the five pairs from 21 August to 20 October, by 0.28 to 0.57. From 20 October on it was ordinary again.
  Mining began on 14 June, and at the pace of the panel before it the face would pass the far end of the target about mid October. The actual position of the face was not checked.
- **It has the shape of the panel.** On the map the loss fills the width of the panel over its first 700 m or so and is absent further north, where the face had not arrived at that pace.
- **An area beside it did the opposite.** A block just east of longwall 204, about 2 km north of its southern end, was more coherent in 2025 than in 2024. Ground that settled in 2024 and then stopped would do that. It may be
  longwall 203, but its outline was not drawn, so this is a guess.

### What it means

- Radar scans from orbit, taken 12 days apart, can pick out ground over a panel while it is being mined, from ground beside it that looks the same.
- **It is one mine at a known place.** The plan asks for a second mine before this counts. The second, Ulan West, passed later the same day: `docs/longwall-test-2.md`.
- It shows that the ground surface changed, not by itself that it sank. Fencing, crack repair and the slot trial above longwall 204 are not ruled out as part of it.
- It works only while the ground moves. An old or stable void would not show, and neither would one in woodland, where coherence is low to begin with.
- It is not the single-scan method of the paper.
