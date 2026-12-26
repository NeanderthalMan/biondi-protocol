# Longwall test at a second mine: Ulan West longwall 8A

Frozen on 2026-12-26, before any radar product over this site was ordered or opened. Test 22 in `PREREG.md`.
Settings are in `experiments/longwall/ulan.json`. `experiments/longwall_site.py` runs the Narrabri scoring code on them unchanged.

`docs/longwall-test.md` passed at Narrabri and said a pass had to repeat at a second mine. This is that repeat.

## How the site was chosen

An agent searched mine filings, state mapping data, a land-cover map and the radar catalogue's dates. It opened no radar product. The conditions were set first: a mapped panel with a known start date,
a 440 m strip at its start on mostly open ground, an unmined panel beside it, and all 30 radar passes. Panels that met them were to be ranked by the quality of their coordinates, then by void width.

Only longwall 8A met every condition. The search covered New South Wales and Pennsylvania properly, and few other places. The two best Pennsylvania panels, Enlow Fork E-31 and H-1, lack one or two of the passes.

## Site

- Longwall 8A began on 22 May 2024 at its north end and retreated south. It finished in early January 2025.
- By 13 August the face was 615 m from the start. It should have passed the far end of the strip, at 500 m, in late July.
- The void is 411 m wide and about 3 m high, under 160 to 220 m of cover.
- The survey line across it, 615 m from the start, had sunk by 1.2 m on 2 September 2024.
- The strip is 89% grass and 11% trees in the 2021 ESA land-cover map. That map is made from radar and optical images. Only its classes were used.

Corners were read from the vector drawing in the filing, which carries a 1,000 m grid (GDA2020, zone 55).

| Corner | Easting | Northing |
|---|---|---|
| North-west | 753,515 | 6,439,405 |
| North-east | 753,926 | 6,439,397 |
| South-east | 753,880 | 6,436,763 |
| South-west | 753,469 | 6,436,770 |

The estimated error is 10 m. The filing's table gives the length as 2,979 m, but the drawn void is 2,635 m, which agrees with the subsidence review. The start of the panel does not depend on which is right.

## What is the same as Narrabri

The radar product, the strip from 60 to 500 m, the 60 m margin inside each side of the void, 14 pairs against 14 a year earlier, the 500 m grid of comparison places within 12 km, the matching,
the 30-place minimum, the threshold, the placebo rule and the single run.

## What differs

- **Window.** Mining: 22 May to 6 November 2024. Baseline: 28 May to 12 November 2023. The mining window opens on the day mining began. At Narrabri it opened eight days after.
- **Strip.** 145 m either side of the centre line instead of 141, because the void is wider.
- **Radar strip.** Sentinel-1A, ascending track 9, burst `009_019133_IW1`, VV.
- **Excluded ground.** Eastings 751,500 to 766,000, northings 6,427,000 to 6,442,000. This covers the mapped workings of both Ulan mines and the nearby Moolarben mine. It leaves 1,062 comparison places, 1,061 of them inside the radar strip.
- **Placebo.** The same strip on longwall 9A, the next panel west, which had not been mined.

## Rules

The test passes if the strip's coherence fell with p at or below 0.05 and the placebo does not also pass. The scoring script runs once and refuses a second run. Anything looked at afterwards is post hoc.
Both mines get reported whichever way this one goes. A failure here would stand beside the Narrabri pass; a third mine would not erase it.

## What could make this wrong

- **The placebo is close.** It is 93 m from the void. The mine measured sinking of 20 mm or more out to an angle of 47 degrees beside the previous panel, which would reach about 200 m here.
  Slight sinking there could make the placebo pass and so fail the test. The rule stays as it was at Narrabri.
- **The panel before.** Longwall 7 is 91 m east of the strip. It passed this ground in 2022 and was well south by the baseline window. Ground still settling in 2023 would lower the baseline and hide part of a drop.
- **Surface work.** A long crack on the panel's east side was repaired soon after it opened, and some tracks and fences were mended. A pad, road and power line were built about 300 m north of the strip.
  A pass shows the ground changed over the void. It does not by itself show sinking.

## Sources

All from Glencore's Ulan document pages: https://www.glencore.com.au/operations-and-projects/coal/current-operations/ulan-coal

- Ulan West Extraction Plan, LW1 to LW10, version 6: table 3-4 (dates), table 3-3 (sizes), Appendix H sheet 2 (plan).
- SCT, 2024 Annual Review of Subsidence Monitoring at Ulan West and Ulan Underground Mines, 28 March 2025 (face position, sinking, angle of draw).
- Ulan Coal Annual Reviews for 2023 and 2024, figure 4-1 (workings of both mines).

## Outcome, 26 December 2026: pass

Frozen at 63ed7aa, scored once. The text above is as frozen.

| | Longwall 8A, being mined | Longwall 9A, not yet mined |
|---|---|---|
| Coherence, 2023 then 2024 | 0.97, then 0.76 | 0.95, then 0.87 |
| Change | -0.22 | -0.09 |
| Matched places, median change | -0.02 | -0.02 |
| p | **0.006**: 3 of 676 matched places fell as far | 0.077, of 737 |

The placebo did not pass, but it was close to the 0.05 limit.

![ulan](../experiments/out/longwall_ulan.png)

### Looked at afterwards

`experiments/longwall_after.py ulan`. None of this was preset.

- **The loss moves along the panel as the coal face does.** In the right-hand plot each column is one 12-day pair and each row 100 m of panel. The dark band starts at the north end in late May and reaches about 2,100 m by early November.
  It passes through both face positions the mine reported in the window: 615 m on 13 August and 970 m at a meeting on 12 September. The ground behind the band becomes coherent again within one to two months.
- **It stops for a month.** From 27 June to 21 July nothing on the panel changed. A halt in mining would do that. The filings searched mention none.
- **Narrabri shows the same movement,** more faintly: from the south end in late August to about 800 m in late October.
- **The placebo's drop is probably the edge of the same sinking.** The loss is strongest over the void and fades to the background about 250 to 300 m outside its edge. The placebo lies 93 to 383 m from that edge, and its three worst pairs are among the panel's worst.
- **Three matched places fell further than the panel.** Two are the same oval patch 4 km to the north-west, about 1 km across, and the third is 10 km away. All three got worse steadily toward November and show no moving band. What they are was not checked.
- **The previous panel shows in reverse.** The blue patch at the south is where longwall 7 was being mined during the baseline.

### What it means

- **The method has now worked at both mines tried,** with the rule fixed in advance each time. That was the condition set in the first plan.
- Surface work is no longer a good explanation for most of the loss. Fence and crack repairs would not sweep down the panel at the pace of the face.
- **What it finds is ground moving above a void while it is being dug.** The band is gone within about two months. An old mine, a stable cave or a sealed chamber would not show.
- Both mines were known places. Three of 676 ordinary places also fell as far, so a search without a map needs a stricter sign than the drop alone. The moving band is the obvious candidate. It was found afterwards and has not been tested as a rule.
- It uses many scans over months, and it is not the single-scan method of the paper.
