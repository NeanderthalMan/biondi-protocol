# Sealed test: can stable tunnels be found from muon maps?

Frozen on 26 December 2026, before the finder or its author opened any measured map. Test 23 in [PREREG.md](../PREREG.md), bead bp-qiv.40.

Every void this repository has found so far was moving the ground. This test asks for voids that do nothing. Muons from the sky lose energy in rock, so a detector underground counts more of them from the direction of a void.
It needs a detector below the void. It is not a satellite method and says nothing for or against the paper's.

## Who knows what

- **Data:** open muon maps from the [Jánossy Underground Laboratory](https://hdl.handle.net/21.15109/ARP/WUX1TB) in Budapest, by Stefán, Balázs, Hamar, Surányi, Varga and Oláh, CC BY-NC 4.0. Its tunnels were surveyed by laser and are on drawings.
- **Referee,** an agent. Downloaded the data, wrote four maps with neutral codes, each turned by a secret multiple of 90 degrees and perhaps mirrored, and sealed the answer key.
- **Builder,** another agent. Read only the packet's description, had no web access by instruction, and wrote the finder on simulated maps. It reports that it never opened a measured map and did not recognise the site.
- **I,** who dispatched both, know the site's name and that it has tunnels. I have not seen the maps, the key or the paper's figures.

SHA-256 of the sealed key: `4a2f8f59c750f0a93fc4e411b81aeb94642d5c153cd6a7e433916be449fcf0a3`.
Scorer: `59c021777e7d617ed79a14effe4e4bf9fdb02df9d33f68acb61681ec945ba7ab`.
Finder, `biondi/muon.py`: `c59e008baeedf668eb8500f9e09ca1dcc5413105863c16e91dff2f775b63f766`.

| Map | SHA-256 |
|---|---|
| A | `f51cf804320f6048475a66928392181b00bbace471836d69771b1aa3edca30ab` |
| B | `69b0702c19cb37393d1ef4ca61e0cb7059b54dd8e2132c80e034363478ffc84a` |
| C | `1eea17a7e06501b998aba360a4db8970c94a2a562d9a7067d1c6ab88a84f36f1` |
| D | `127a680ada7f3d2def0e26e34a5772fd9f6ba4e6be10db083d99f3b87586e833` |

## Rule

`experiments/muon_blind.py find` runs once and names at most five directions per map.

- **Hit:** within 3 degrees of a confirmed void, or 6 degrees for one whose position is less certain. Further candidates on the same void do not count.
- **Neutral:** in a buffer, an uncertain area or outside the view.
- **False alarm:** anything else.
- **Chance:** each map's candidates are turned together by a random angle and mirrored at random, 20,000 times, and scored the same way.

**The test passes if p is at or below 0.01 and hits are at least as many as false alarms.** The candidates are committed before the key is opened.

Reported beside it, without deciding: p without the strongest void in each map, the share of confirmed voids found, and the count per map.

## What to expect

On 240 simulated maps with voids the finder made 1.18 hits and 0.004 false alarms per map, and found 44% of the visible voids. With ground, buildings and errors twice as rough, a fifth of maps without voids gave a false candidate.
The referee checked the pass mark with made-up candidates: a perfect finder always passes, one that is right half the time passes in 15% of trials, and random points never did in 300.

## Limits known beforehand

- **A pass can come from easy voids.** Finding only the strongest in each map would pass 93% of the time. That is why p without them is reported.
- **Direction only.** No model of the ground above is public, so depth and size are not tested.
- **The key is partly the referee's reconstruction.** Voids come from the authors' drawings and laser-scan model, projected to each detector with a geometry the referee fitted. It used the measured maps to match one plotted detector marker to each run, and had seen the maps when it set the tolerances.
- **Four maps, three rooms, one site, one research group.** A pass would be a demonstration, not a success rate.
- One map is rock height that the authors computed from their flux. The packet's errors are the referee's estimates.
- The data is public, so "blind" rests on the agents having followed their instructions.

## Outcome, 26 December 2026: pass by the rule, on two vertical shafts

Frozen at 5b79102. Candidates committed at 5636057, then the key was opened and scored once. The text above is as frozen.

| | Result | Needed |
|---|---|---|
| Hits | 5 of 5 candidates | at least as many as false alarms |
| False alarms | 0 | |
| p | **0.0021**; 1.6 hits expected by chance | 0.01 or below |
| p without the strongest void in each map | 0.39 | reported only |
| Share of confirmed voids found, over the four maps | 5 of 16 | reported only |

![maps](../experiments/out/muon_maps.png)

Red means less rock. Black circles are the finder's candidates.

**What it found.** Four of the five hits are one object, the laboratory's main shaft, seen from four detector positions. The fifth is a narrow service shaft in map A. Neither moves the ground.

**What it missed: every horizontal tunnel,** which were the voids the plan's title asks about, including one in map B that the referee expected to be strong. With the strongest void removed the score is no better than chance.

So a stable, empty shaft can be found from the sky's own radiation by a program that was never told it was there. Tunnels were not found, and the pass should not be quoted as if they were.

### Reasons for doubt

- **It was an easy target.** The main shaft runs from the detector's level to the surface and is plain to the eye in all four maps.
- **The key leans toward the shaft.** The referee placed the detectors partly by how well the predicted voids, the shaft above all, matched the measured maps. The small offsets, 0 to 1.5 degrees, are therefore not a measure of accuracy.
- **p treats the maps as independent, and they are not.** They share one laboratory and one shaft. Turning all four together by one angle gives **p = 0.065**, not 0.0021 (`experiments/muon_joint_chance.py`, worked out afterwards).
  Every turn that scores as well lies within about 23 degrees of the true direction, so the finder did point the right way. But one wide shaft cannot give better odds than that.
  By the frozen rule the test passed. By this fairer count it would not have, and the 0.0021 should not be quoted alone.
- The freeze and the candidates are seconds apart in git. That the builder had not opened the maps rests on its own report.

### Looked at afterwards

- **Two tunnels were seen and then discarded.** The faint band in map B scored 5.9 and the one in map D 5.7, against the frozen cut-off of 6.5. Grey circles mark them.
- **The shaft got in the way.** The finder knows only flat patches of missing rock. It needed most of its 12 steps to build up the shaft, whose missing rock changes with angle, so little was left for anything else.
- Lowering the cut-off on these maps would prove nothing now. A finder that models a shaft properly needs maps it has not seen.

The full key stays out of the repository because it holds approximate laboratory dimensions, which the source says are restricted.

Data: "Jurlab Precision Muography 2026", Stefán and others, https://hdl.handle.net/21.15109/ARP/WUX1TB, CC BY-NC 4.0. Changes: four maps selected, turned or mirrored, and error estimates added. The maps in the picture come from that data and carry the same licence.
