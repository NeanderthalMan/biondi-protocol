# Sealed test: can stable tunnels be found from muon maps?

Frozen on 26 December 2026, before the finder or its author opened any measured map. Test 23 in [PREREG.md](../PREREG.md), bead bp-qiv.40.

Every void this repository has found so far was moving the ground. This test asks for voids that do nothing. Muons from the sky lose energy in rock, so a detector underground counts more of them from the direction of a void.
It needs a detector below the void. It is not a satellite method and says nothing for or against the paper's.

## Who knows what

- **Data:** open muon maps from the [Jánossy Underground Laboratory](https://hdl.handle.net/21.15109/ARP/WUX1TB) in Budapest, by Stefán and others, CC BY-NC 4.0. Its tunnels were surveyed by laser and are on drawings.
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
