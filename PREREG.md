# Register of preset tests

Every test whose areas, statistic and threshold were fixed before it was scored. A new
test gets its entry in the commit that freezes its plan, and its outcome in the commit
that scores it. Follow-ups chosen after seeing a result are listed as post hoc.

The goal these tests serve: on a site with mapped voids, a test frozen beforehand
separates ground over a void from ground beside it, and repeats on a second date or site.

| # | Test | Plan frozen | Statistic and threshold | Scored | Outcome |
|---|---|---|---|---|---|
| 1 | Hoover Dam tunnels, published chain. `experiments/hoover_plan.py`, `hoover_lines.json` | 27e0726 | D = mean over void points minus mean over clear points, for tomogram energy E and peak over median C, on 12 lines with 12 controls. Sign-flip p < 0.05. | 966f615 | Fail. E: p = 0.37 against controls. C: p = 0.45. |
| 2 | Hoover Dam tunnels, Seyfzadeh's settings | 27e0726 (same lines) | Best adjusted R² over tunnels minus beside, against controls. | 33a6908 | Fail. Paired p = 0.55. |
| 3 | Injection: smallest planted vibration found. `experiments/injection.py` | 8f30b5a (plan and score in one commit) | Detection rate over 24 desert sites at a 5 percent false-alarm threshold. | 8f30b5a | 1 mm and below: not found on the 5 s image. 3 mm: found by our chain. |
| 4 | Repeatability, two Capella scans. `experiments/repeat.py` | c08235b | Correlation of depth profiles between dates at 96 positions in 4 areas. p < 0.0125. | 6a8c091 | Fail on both pyramids. Khufu closest, p = 0.050. Planted 3 mm passes. |
| 5 | Third scan of Khufu on ICEYE. `experiments/repeat_third.py` | ba5298f | Same statistic on Khufu only, against both Capella dates. | 8640cc7 | Fail. r = -0.01, p = 0.52. |
| 6 | Blind height test of `scan.heights` on two new sites (bp-ng9). `experiments/blind_height.py`, `blind_height_candidates.csv` | a1ffbd7 | Response to terrain p < 0.05 against displaced elevation models; 0.75 to 1.25 metres per metre; held-out error below the better of two guesses made without the scan. All three at a site in Syria (A) and one in Morocco (B). | the commit after a1ffbd7 | Fail: both sites had to pass. A: 13 usable cells, 100 needed. B: pass, 1.05 metres per metre, p = 0.012, error 9.7 m against 11.4 m. `docs/blind-height.md` |
| 7 | Forward model: expected motion over a void against the detection floor. `docs/forward-model.md` | 9b5ef1c | Gate from the plan: stop if the signal is below any reachable floor on every candidate site. | 9b5ef1c | Passive voids: below the best-case floor by 1,000 to 100,000. Tunnels with traffic: below it by 1.4 to 14. |
| 8 | Phase detector (bp-qiv.3) | 9b5ef1c | Planted 30 µm motion at 1 to 50 Hz found at 80% of sites with 5% false alarms, on two scenes. | | Not run. The plan stopped at the gate of test 7 on 2026-12-23; see `docs/negative-result.md`. Test 7 says 30 µm needs a point of about 51 dB. |
| 11 | Motion of known size, Kilauea episode 31 (bp-qiv.12). Two scans compared; no void. `docs/kilauea.md`, `experiments/kilauea.py` | f3b197b; GPS prediction 98a033d | Scale of the GPS motion between 0.5 and 1.5, and more variance explained than by any of 36 misplaced sources. Tests 9 and 10 are in open pull requests. | the commit after f3b197b | Fail on both pairs. 19 to 25 August: scale 0.15, 16 of 36 better. 20 to 23 August: scale 0.73, 1 of 36 better, none allowed. |
| 12 | Salt caverns in Germany (bp-qiv.15). Published multi-date ground motion, not the single-scan chain. `docs/caverns.md`, `experiments/caverns.py` | 0727cdb | Sinking within 1.5 km against a ring, ranked among 500 random places per site. Fisher p < 0.01 in each half of 17 cavern sites, and lower than 10 porous-rock stores at p < 0.05. | the commit after 0727cdb | **Pass.** p = 6e-6 and 5e-6 in the halves, 0.030 against the decoys. 9 of 16 cavern sites found at 5 percent, 2 of 10 decoys. Finds sinking ground, not still voids. |
| 13 | Blind search of the rest of Germany (bp-qiv.16). `docs/blind.md`, `experiments/blind.py` | 2870ef0; picks 742dade | The 20 strongest sinking places, picked before any mine map is opened. Hits (mapped mine within 5 km) above local random places at p < 0.01, and at least 10 of 20. | the commit after 742dade | Fail. 5 of 20, 4.15 expected, p = 0.40. 14 of the picks lie on or beside lignite fields. |
| 14 | Second blind search, prompted by the failure of test 13. `docs/blind.md`, `experiments/blind_ruled.py` | 667bb60; picks b5c3bfb | As test 13, on places not yet checked, with lignite, peat, oil and gas fields, large pits and the marsh coast ruled out first. Same thresholds. | the commit after b5c3bfb | Fail. 10 of 20, enough hits, but 6.79 expected and p = 0.068. |
| 15 | Mapped potash workings at Carlsbad, New Mexico (bp-qiv.18). `docs/carlsbad.md`, `experiments/carlsbad.py` | 8aab139 | Velocity inside the 2007 workings minus a ring 300 m to 2 km outside, in 4 km blocks. Lower than at 2,000 wrong places, p < 0.01, and best fit within 1 km of the true position. Both from ascending and from descending passes. | the commit after 8aab139 | **Pass.** Workings sink 2.1 mm per year more than the ring from ascending passes and 2.0 from descending. None of 2,000 wrong places comes near (lowest -1.1 and -1.0), p = 0.0005 each. Best fit at the true position, no shift. Multi-date radar on a mine known to sink, not the single-scan chain. |
| 16 | Height drops between two lidar surveys, on a sealed region chosen by the referee (bp-qiv.25). `docs/height-drop.md`, `experiments/height_drop.py`, `experiments/height_score.py` | d320c41. Earlier versions 7b339ef and ec9a39e were changed after two looks at Indiana and an independent review; no sealed region had been opened | Up to 20 places from a bounding box alone that fell by 0.9 m or more, committed before scoring. Hit: within 1 km of an outline worked by a collapsing method, or within 250 m of any underground outline if the map gives no method; counted once per mine, by the map's mine number if it has one. Pass: 3 or more mines hit, at least half of the separate places hit, and p < 0.01 divided by the number of sealed attempts against control places 2 to 15 km away. Not scored if fewer than 5 counted mines are in reach or over 20 percent of the ground is near one. | picks 68c55f7, score 34cfb89 | **Pass, with a flaw.** Southwest Pennsylvania, 2007 against 2019 and 2020. 14 places, all on or near counted longwall panels; 8 of 8 separate mines hit, 1.23 expected, p = 1.3e-7. The coordinating session had read this region's mine map before the exam and could guess the region, so it is not a clean sealed test. Finds ground that fell in between two surveys, not standing voids. |

## Post hoc

- Hoover, test 1: E is higher over the tunnel on 10 of 12 lines (sign test p = 0.04). The
  controls show a larger effect of the same kind, and it follows radar brightness
  (r = -0.60). Marked `post_hoc` in `experiments/out/hoover_results.json`.
- 5,000 looks and `scan.heights` (13b4386): the height method was changed after
  seeing Giza data, so nothing in that work is a preset test. Test 6 is its fair trial.
- Test 3 has no separate plan commit. The README says the scores and threshold were fixed
  first; the history cannot show it.
- Test 6, site A: at a correlation threshold of 0.12 instead of 0.22 it has 140 cells and follows
  the terrain (0.85 metres per metre, p = 0.011).
- Test 11: 16 to 25 August, which leaves out the scan shared by the quiet pair and the failed one,
  gives a scale of 0.76 with none of 36 better. It was chosen after the failure.
- Tests 13 and 14: the first 10 picks of test 14 give 8 hits, 4.55 expected, p = 0.014. At 3 or 7 km instead of 5 the 20 picks show
  no lead over the controls (p = 0.37 and 0.51). Chosen afterwards, `experiments/out/blind_after.json`.
- Test 16: place 8 is 660 m from a counted panel and lies on one completed in 2006, before the period that counts. As a miss it leaves 7 of 8 mines, p about 8e-6.
