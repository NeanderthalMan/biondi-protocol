# Open scan pairs over underground workings

Route A, step 1 (bead bp-qiv.10). Two scans from nearly the same orbit position measure how
far the ground moved between them. A void that is being mined, or is collapsing, lowers the
surface, so this is a way to detect it. The question here: which open scan pairs lie over
mapped underground workings that were moving the surface at the time?

Only catalogues, maps and published reports were used. No image was opened.

## Result

Capella's open archive has 614 long spotlight scans. Twelve places have at least one pair that
passes the limits for interferometry (perpendicular baseline under 0.3 of critical, viewing
angles within 0.5 degrees, same look direction). The list is `experiments/out/pair_sites.txt`.

**None of the twelve is known to sit over workings that were subsiding between its scans.**
Two might, and neither is confirmed.

| Place | Pairs, shortest gap | What is there | Void in frame? | Surface motion expected |
|---|---|---|---|---|
| Curragh, Queensland (-23.49, 148.85) | 6, 14.8 d | Open-cut coal. The Mammoth underground mine cut first coal on 19 December 2024; scans are 19 March to 3 May 2025. | Unconfirmed. Mammoth enters through the S-Pit highwall at the south end of Curragh North; its position against the frame was not found. | Small. Bord-and-pillar is designed to leave the roof standing: millimetres to centimetres, and only headings existed by May 2025. |
| Olympic Dam, South Australia (-30.43, 136.83) | 7, 14.7 d | Underground copper and uranium mine, long-hole open stoping with cemented fill. | Probably not. The mine's listed position (-30.440, 136.873) is 3.7 km east of the frame centre and the frame is about 5 km wide. The frame looks centred on the tailings dams. | Small. Filled stopes at 350 m and deeper. |
| Ranger, Northern Territory (-12.68, 132.91) | 6, 3.9 d | Closed uranium mine under rehabilitation. Pit 3 is being capped. | An exploration decline exists; its state in 2024 was not found. | Tailings settling in the pit, which is not a void. |
| West Angelas, Western Australia (-23.18, 118.77) | 57, 3.0 d | Open-pit iron ore. | No. | Pit and dump movement. A NASA study has made interferograms from these scans. |
| Kilauea summit, Hawaii (19.40, -155.29) | 53, 3.0 d | Volcano, erupting in episodes from December 2024. | A magma reservoir 1 to 2 km down. It is not a mapped void. | Large: centimetres to decimetres per cycle. |
| Oroville, California (39.53, -121.52) | 79, 1.0 d | Dam, with an underground powerhouse and tunnels 2 to 3 km east of the frame centre. | Possibly at the frame edge. | None. The cavern is stable. |
| Katherine, Northern Territory (-14.51, 132.38) | 2, 72.7 d | Limestone country with sinkholes and caves. | Unmapped under the frame. | Unknown. |
| Los Angeles (34.07, -118.24), Rochester NY (43.14, -77.50), Cape Hatteras (35.27, -75.52 and 36.2, -75.7), Kilauea east (19.4, -155.2) | 1 to 3 each | City, suburb, barrier island, lava field. | None known. | None expected. |

## What this means for Route A

- **The pair processor can be built and checked on open data.** West Angelas has a published
  precedent and 3-day pairs. Kilauea has real motion of known size, measured by ground GPS
  and by other satellites, so it can show that the processor sees motion that is really there.
  The bridge test could not show that for the single-pass detector.
- **A void test on Capella open data would be weak.** Curragh is the only candidate with new
  underground workings during the scans, and the expected motion there is small and its
  position unconfirmed.
- **The strong test needs Sentinel-1.** Longwall coal and trona mines drop the surface by
  decimetres to metres within weeks of the face passing, and panel maps are published by
  regulators. Sentinel-1 covers them every 6 to 12 days and published studies measure this
  routinely (264 mm per year at Maliantai and 415 mm in a year at Haishiwan in China; a trona
  longwall in the United States). The data is free but the download needs a NASA Earthdata or
  Copernicus login, and none is set up on this machine.
- **None of this images a stable chamber.** A sealed void that does not move the surface gives
  no signal in a pair either. Oroville's powerhouse could serve as a check on that: a mapped
  void where nothing should show.

## Proposed next steps

1. Build the pair processor on the West Angelas 3-day pair and report coherence on bare ground.
2. Run it on a Kilauea pair spanning an eruption episode, with the expected motion taken from
   published GPS before the pair is processed.
3. Preset void test on Sentinel-1 over one active longwall with a public panel map, once a
   login exists. Panels against matched ground beside them, statistic and threshold committed
   before the scoring pair is processed. Repeat on a second mine.
4. Curragh as a second, weaker test if the Mammoth workings can be placed inside the frame
   from Queensland's mine maps.

## Limits

- Frame positions are scene centres from the catalogue with a width of about 5 km. Corners
  were not computed.
- The Olympic Dam and Curragh positions come from Wikipedia and trade press. Mine plans were
  not found. The mining method at Olympic Dam is from Mining Weekly.
- Whether bare ground stays coherent between Capella scans is not known for any of these
  places until a pair is processed. The NASA study reports coherence falling quickly with
  baseline at West Angelas.
- The subsidence figures are from search summaries of the cited studies.

## Reproducing the list

`experiments/catalog/list.py`, `meta.py` and `geo.py` read the Capella open-data bucket listing
and each scan's metadata file into a local cache. `pairs.py <cache>` prints the table. They were
written in an earlier session and are kept as they were run.

## Sources

- Curragh and Mammoth: Queensland Government statement, 19 December 2024
  (<https://statements.qld.gov.au/statements/101771>); Mining Monthly
  (<https://www.miningmonthly.com/underground/news-analysis/4390299/mammoth-coronado-cuts-underground-coal-curragh>).
- Olympic Dam: <https://en.wikipedia.org/wiki/Olympic_Dam_mine>;
  <https://www.miningweekly.com/print-version/olympic-dam-mine-australia-2016-05-27>.
- Ranger: 2024 Mine Closure Plan (<https://www.energyres.com.au/uploads/2024-RMCP-Executive-Summary.pdf>).
- West Angelas interferograms from Capella scans:
  <https://ntrs.nasa.gov/api/citations/20240014321/downloads/IG24_SDC_CommercialSAR_Final_Upload.pdf>.
- Longwall subsidence by Sentinel-1: <https://www.frontiersin.org/articles/10.3389/feart.2023.1132890/full>;
  <https://link.springer.com/article/10.1007/s40789-022-00559-0>;
  <https://doaj.org/article/5358320a93eb4436acae4af64713581c>.
