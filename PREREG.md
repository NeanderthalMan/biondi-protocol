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
| 5 | Third scan of Khufu on ICEYE. `experiments/repeat_third.py` | ba5298f | Same statistic on Khufu only, against both Capella dates. | 8640cc7 | Fail. r = -0.01, p = 0.52. Both commits are on `worktree-capella-repeat-c4e`, not yet on main. |
| 6 | Blind height test on a new site (bp-ng9) | in progress | Set by that session before the image is opened. | | |
| 7 | Forward model: expected motion over a void against the detection floor. `docs/forward-model.md` | this commit | Gate from the plan: stop if the signal is below any reachable floor on every candidate site. | this commit | Passive voids: below the best-case floor by 1,000 to 100,000. Tunnels with traffic: below it by 1.4 to 14. |
| 8 | Phase detector (bp-qiv.3) | this commit | Planted 30 µm motion at 1 to 50 Hz found at 80% of sites with 5% false alarms, on two scenes. | | Not run. Test 7 says 30 µm needs a point of about 51 dB. |

## Post hoc

- Hoover, test 1: E is higher over the tunnel on 10 of 12 lines (sign test p = 0.04). The
  controls show a larger effect of the same kind, and it follows radar brightness
  (r = -0.60). Marked `post_hoc` in `experiments/out/hoover_results.json`.
- 5,000 looks and `scan.heights` (pull request 1): the height method was changed after
  seeing Giza data, so nothing in that work is a preset test. Test 6 is its fair trial.
- Test 3 has no separate plan commit. The README says the scores and threshold were fixed
  first; the history cannot show it.
