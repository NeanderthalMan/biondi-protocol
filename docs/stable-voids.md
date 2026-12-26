# Can a stable, sealed void be found? What to try and what data exists

26 December 2026. Beads bp-qiv.38 and bp-qiv.39. No radar was opened and nothing here is a preset test.

The methods that have worked in this repository need the ground to move: while a mine is dug (`longwall-test.md`), or as salt caverns close (`caverns.md`). A stable void does not move the ground.
Two ways around that were checked: voids that something pushes on, seen from orbit, and surveys on the ground that sense the missing rock.

**Answers**

- From orbit, only large fields of gas caverns look reachable. Nothing here brings an unpushed chamber such as Khufu's within reach.
- Open ground data does not support a fair train-and-test design with any one method.
- One open muon data set, from tunnels under Budapest, looks good enough for a small blind test.

## Pushed voids, from orbit

`experiments/pushed_voids.py`. The figures are half of the full swing at the surface. With 300 passes and known timing, the smallest swing found at three sigma is 0.24 mm if each date is good to 1 mm, and 1.0 mm if it is good to 4 mm.
Those two noise levels are assumptions.

| Void | Push | Surface motion | Reachable? |
|---|---|---|---|
| Khufu, King's Chamber | weather, 2 kPa | 0.01 µm | no |
| Khufu, Grand Gallery | weather, 2 kPa | 0.03 µm | no |
| Cave of 5 m radius, 20 m down | weather, 2 kPa | 0.1 µm | no |
| Hoover tunnel, 90 m down | reservoir level, 100 kPa passed on | 4 µm | no |
| Roof 10 m wide and 2 m thick | 10 degrees between its faces | at most 600 µm | perhaps, if the roof is loosely held |
| Gas cavern field, 76 caverns | stored gas, 5.3 MPa swing | 0.5 mm elastic, 3 to 6 mm reported | yes |
| Gas cavern field, 9 caverns | the same | 0.1 mm elastic, 0.6 to 1.3 mm scaled from Epe | borderline |
| One gas cavern | the same | 0.01 mm elastic, 0.1 to 0.2 mm scaled | no |

- **Large cavern fields have already been seen this way.** [Even and others (2020)](https://www.mdpi.com/2072-4292/12/20/3348) report ground at Epe following the gas level about 100 days late. They used public fill levels because they had no cavern pressures.
  [A 2025 study](https://doaj.org/article/bc4cc65c3b58477090510e5e0397f9c4) reports a strong match at two sites in Lower Saxony.
- **The swing at Epe is uncertain.** "Up to 6 mm" was read in an automatic summary of the paper, not in its text, and it may be the half swing or the full one. The 5.3 MPa comes from the same summary.
- **Elastic rock gives 6 to 12 times less than reported.** Salt also creeps with the pressure. The scaled figures assume every field behaves like Epe, with caverns of 400,000 m³ at 1,200 m, 300 m apart. Those sizes are round guesses.
- **It would find the pressure, not prove a cavity.** Gas stored in porous rock moves the ground in step too. The delay from creeping salt is the only thing that might tell them apart.
- **These caverns are not really stable.** Most of the motion comes from salt creeping. Success would not carry over to a chamber in hard rock.

**Decision: do not build it for this goal.** It would repeat published work and leaves the stable void unsolved. The thin roof is a lead only: the figure is an upper limit, and a roof gripped at its edges would bow far less.

## Ground surveys that are public

Two searches read repository listings and landing pages. "Listed" means the files were seen in the listing. No data set was downloaded or tested, and positions of voids are left out of this page on purpose.

| Site | Method | Truth | State |
|---|---|---|---|
| [Jánossy laboratory, Budapest](https://hdl.handle.net/21.15109/ARP/WUX1TB) | muons, 8 runs | laser scans and drawings of tunnels | listed, non-commercial licence; run positions only described in words |
| [Esztramos mine, Hungary](https://hdl.handle.net/21.15109/ARP/8T3GWW) | muons, 4 maps | mine maps over 60 years old | listed, non-commercial licence; maps already corrected |
| [Ape Cave, Washington](https://zenodo.org/records/15136992) | gravity, 49 stations | [separate cave model](https://zenodo.org/records/14189358) | listed; corrected values only |
| Lava Beds, California ([magnetics](https://doi.org/10.13016/ovqx-j09w), [radar](https://doi.org/10.5066/P14EAPJS)) | magnetics, ground radar | laser scans in separate files | listed; several caves in one lava field |
| [A99 tunnel, Bavaria](https://doi.org/10.6084/m9.figshare.19354334) | seismic, 4 lines | operator estimates | listed |
| [Birmingham tunnel](https://doi.org/10.25500/edata.bham.00000740) | gravity gradient, one 8.5 m line | building plans | listed; too short for more than a check |
| [Rilland tunnel, Netherlands](https://doi.org/10.18144/ab8620dd-9e2e-4058-9cf3-975eaddec488) | gravity, gradient, radar | [separate 3D scan](https://doi.org/10.18144/f7f97272-f9ab-4035-bff5-cd789d4c0162) | the best design; host site shut for the holidays, files not seen |

- **One to three independent sites per method.** That allows single demonstrations. It cannot give a detection rate or a false-alarm rate.
- **No matched ground known to be free of voids** was found for any of them.
- **No open data for any pyramid.** The Khufu corridor and large-void muon data are on request, and the corridor data also needs permission from the Egyptian ministry.
- Several archives failed or were not searched, including HEPData, ScienceBase, Dryad and Japanese and Chinese archives, so others may exist.

## What a fair test could look like

**Muons at the Jánossy laboratory.** Muons lose energy in rock, so a detector below a void counts more of them from that direction. Nothing has to move. This is the method that found the new spaces in Khufu.

1. A separate agent takes only the measured count maps, strips the names, gives the detector positions and ground surface, and seals the tunnels.
2. A second agent, which has not read the paper, writes the finder and tests it on simulated tunnels only.
3. The rule is frozen, the finder runs once, and the seal is opened.

What could stop it: detector positions or the ground surface may be too vague in the open files. That should be settled first. The published answers also mean "blind" rests on the procedure.
A pass would be one site from one group, and the detector has to be put under the void. It is not a satellite method.
