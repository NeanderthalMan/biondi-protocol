# Test 26: does the ground sink before it collapses?

One of six known collapses had a warning in free radar data (`docs/collapse-warning.md`): the 126 m hole at Zacatepec, Mexico.
That was found by looking. This test asks the same question of collapses that have not been looked at, with everything fixed first.

## The sealed list

A separate agent collected 36 dated collapses from public records and split them by a hash of the group name.
15 events in 10 groups were sealed (SHA-256 `1c2648ccc41b0290274ea6135759df346961cdca2b62286ea5e456e432fc5aee`). The session that wrote this plan has not opened them.
A second agent ran the program in counting mode and passed on one line:

> 3 groups eligible; 2 with passes, of them 2 with large holes; 2 seen from both sides; 76 pairs

So **two** sites can be tested. Both have holes of 60 m or more, and both can be seen from two directions.

## The rule

All of it is in `experiments/collapse_sealed.py`. Nothing is chosen by hand.

1. **Events.** Position good to 150 m, date good to 7 days, hole at least 30 m wide. One event a group: the largest, then the earliest.
2. **Passes.** From each viewing direction, the Sentinel-1 burst with the most pairs of 12 to 24 days, up to 18, all before the earliest possible date of the collapse.
   At least 8 pairs, the last pass no more than 30 days before, and the site at least 1 km inside the burst.
3. **Measure.** Sinking of a disc 60 m across against the ring 100 to 300 m around it, added up over the pairs. With two directions a place scores the smaller of the two sums, so both must sink. Within the position error the largest score counts, at the site and at the comparison places alike.
4. **Comparison.** Every third pixel within a 20 km square, at least 600 m beyond the position error, with coherence within 0.08 of the site's. p is the share that sank at least as much. Rising ground does not count.
5. **Not measured.** A direction with coherence below 0.35 at the site is dropped. A site with no direction left, or fewer than 1,000 comparison places, is left out.
6. **Failed pairs** are ordered once more, then left out of the sum.

**Pass:** the best p, corrected for the number of sites measured, is at or below 0.05. With two sites that needs p at or below 0.025 at one of them.
If neither site can be measured, the test is not scored. One run.

For any site at p ≤ 0.05, the same months a year earlier are measured with the same program. That does not change the verdict. It tells a new movement from ground that always sinks.

## Tried on known cases first

The same program, on the open half:

| Site | Hole | Directions | Sank, against its ring | p | Smallest sinking it could find |
|---|---|---|---|---|---|
| Pinzan Morado, Coyuca de Catalan | 40 m | 2 | 9.7 mm | 0.6349 | 32.7 mm |
| Kerdabad | 40 m | 2 | -3.7 mm | 0.9926 | 21.6 mm |
| Santa Maria Zacatepec | 126 m | 2 | 15.1 mm | 0.0025 | 17.5 mm |
| Boleslaw near Olkusz | 65 m | 2 | 27.0 mm | 0.3405 | 83.3 mm |
| Alcaparrosa mine, Tierra Amarilla | 36 m | 1 | 1.8 mm | 0.2678 | 7.6 mm |
| Gordon Moore Park, Alton | 30 m | 1 | 7.7 mm | 0.8519 | 53.8 mm |

Corrected for six sites the best gives 0.015, so the known half passes, as it should: the rule was written knowing it. The last column shows the weakness. In forest or on farmland the program
would miss anything under 50 to 80 mm. Two flaws were fixed on the way: a track whose last pass was seven months early was accepted, and the catalogue once returned nothing for a site without an error.

## What each result would mean

- **Pass:** a second collapse had a warning that free radar could see, this time predicted. It would still not be a way to find unknown voids, because the place was given.
- **Fail:** with two sites this is weak evidence. It would mean warnings of this size are not the rule. It would not show they never happen.
  The smallest sinking the program could have found at each site is reported (`findable_mm`: found four times in five at p = 0.01).
