# A muon finder that knows shafts and tunnels

26 December 2026, bead bp-qiv.41. Simulated maps, and a look back at maps whose answers were already open. No new measured data and no preset test.

The first finder found only shafts (`muon-test.md`). It fitted flat patches of missing rock, and a shaft used up most of them. The second, `biondi/muon3d.py`, fits each void as one solid shaft, tunnel or chamber, all together.
It lists faint voids only on a map that already shows one clear void. The first finder is unchanged.

The agent that wrote it worked on simulations and reports it opened no measured map or answer. I told it in general terms that a strong shaft hid fainter long voids. I knew that from test 23.

## On held-out simulated maps

240 maps per row, the same maps for both, run once after the finder was fixed. `experiments/muon3d_compare.py`.

| Scene | Measure | First | Second | Difference |
|---|---|---|---|---|
| Shaft with tunnels | tunnels found | 17.5% | 31.0% | +13.4 ± 2.5 points |
| | shafts found | 77% | 70% | -7.1 ± 2.1 |
| | maps with a false alarm | 0.4% | 5.4% | +5.0 ± 1.5 |
| Scenes of the first simulator | tunnels found | 41% | 40% | -0.7 ± 3.8 |
| | maps with a false alarm | 0.4% | 6.7% | +6.2 ± 1.7 |
| No voids | maps with a false alarm | 0.4% | 0.4% | 0 ± 0.6 |
| No voids, ground twice as rough | maps with a false alarm | 12% | 3.3% | -8.7 ± 2.1 |
| Weak rock, no voids | maps with a false alarm | 15% | 7.1% | -8.3 ± 2.1 |

**It is a trade, not a plain gain.** It finds nearly twice as many tunnels beside a shaft and is fooled less often on ground without voids. In return it misses a few more shafts, and maps that do hold voids carry more false candidates.
It still misses about 70% of tunnels beside a shaft. The first simulator's scenes show no gain in tunnels.

It met the rule set beforehand: a clear rise in tunnels found beside a shaft, and false alarms on void-free maps within 5%, or 10% on rough ground. It did not meet the wider aim of no added false alarms anywhere.

## On the four Budapest maps, answers already known

`experiments/muon3d_after.py`. **This is not a blind result.** The weakness it fixes was learned from these maps.

- 12 candidates and no false alarm: 9 hits, 2 repeats on a void already found in the same map, 1 neutral. Test 23's rule does not count repeats. The first finder gave 5 hits.
- It finds the horizontal tunnel 2B in three maps, A, C and D. The first finder found no tunnel.
- The 9 hits are three separate voids: the main shaft, the service shaft and tunnel 2B. Tunnels 1A and 2A are still missed, though one repeat in map B lies where 1A meets the shaft.

## Weaknesses

- Heights are rough. The stated range held the true height for 69% of shafts and 81% of tunnels, and best values run about 30% low.
- A lone faint tunnel, with no clear void on the same map, is not listed.
- Weak rock can still pass for a tunnel.

It needs a sealed test on maps nobody here has seen before any of this counts.

## A second site was looked at and turned down

The other open muon data over confirmed voids is from the [Esztramos mine](https://hdl.handle.net/21.15109/ARP/8T3GWW), Hungary (bp-qiv.42). A referee agent stopped before any map was downloaded. No finder was run.

- **The four maps share one answer.** The detectors stand within about 45 m of each other. Turned together, even perfect candidates reach only p = 0.013. Turned separately, naming the biggest void alone would pass.
- **The compass direction of the maps cannot be checked** from any published source.
- **About 100 to 130 m of rock** lies above the detectors, by the referee's estimate. The finder was built for 15 to 80 m.

A fair test needs maps from several separate places with different voids, a stated way of finding north, and an error for each direction. No open data found so far has that.
