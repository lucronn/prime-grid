# A table-free four-mark rule for fourth-power screening

## Protocol before selecting progressions · December 24, 2026

Use the [64-seed insertion model](gfn_family_four_mask_bound.md).
For class c split the six bits into x and y of three bits
each, and form z by bitwise XOR. Always mark position zero.
Mark three other positions by indexing disjoint eight-term
arithmetic progressions modulo 32 with x, y and z. Exclude
zero from each progression. Use positive steps through 15,
keeping the smallest step and then start for repeated sets.
Order progressions by that same key. Minimize squared cyclic
pair multiplicities, breaking ties by the progression list.
Require 2,048 different rotated masks.

Score the selected rule once in the uniform bucket model.
Retain for a later tag replay if its summed maxima fall at
least 20% below the current three-mark rule and at most 4%
above the 64-word insertion design. Require exact coverage
at every cell boundary and agreement with a direct count
at occupancy two. The search uses no tag captures, candidate
labels or device trials. Use one low-priority CPU thread.

## Formula and pair count

The [checker](gfn_family_four_mask_formula_bound.py) found
291 distinct progressions and 4,417 disjoint triples.
The first triple with 2,048 different rotations ranked
18th in the ordering above. Its three progressions are
24 through 31, the odd positions 1 through 15, and the
even positions 2 through 16. The seed uses no loads.

~~~c
unsigned x = c & 7u;
unsigned y = c >> 3;
unsigned seed = 1u | (0x01000000u << x) |
                (2u << (2*y)) | (4u << (2*(x ^ y)));
~~~

For an unsigned tag v use the six-bit class
`c = (v >> 16) & 63u`. Rotate the seed left by
`(v >> 11) & 31u`. When the lowest 11 bits are at
least 2,036 insert its next rotation in the same OR.
On queries with the lowest 16 bits below 12 admit both
applicable lists. All other queries require coverage of
the current rotated seed. The earlier inclusion argument
applies since a hit across cells in the same class must
come from the last 12 positions of the preceding cell.

For a uniform class, any two indices from x, y and z form
all 64 ordered pairs exactly once. Each ordered pair of
positions in different progressions therefore occurs once
across the seeds. Each chosen position pairs with the
fixed bit zero eight times. Let U be the union of the three
sets. To count ordered pairs at displacement j, count
positions in U whose shift by j lies in U, subtract the
three counts internal to each set, then add eight for each
of j and −j in U, with repetitions. This equals the number
of rotated masks containing positions zero and j. The
checker independently enumerates all unordered bit pairs
from all 2,048 masks and recovers the same squared norm.
The multiplicities by distance one through sixteen were

~~~text
31 17 31 19 31 21 31 24 25 19 25 21 25 23 25 32
~~~

## Model result and resource use

| Rule | Expected links | Independent sum of maxima | Shared lower bound |
| --- | ---: | ---: | ---: |
| Three marks | .1089563052 | 2.6266163980 | 2.5738406877 |
| 64-word insertion | .07599797 | 2.020694 | 1.983883 |
| Formula insertion | .0782752507 | 2.0682657703 | 2.0303511957 |

Under the [same assumptions and numerical bounds](gfn_family_four_mask_bound.md#results-and-shared-table-bounds)
the formula lowers the independent estimate by 21.2574%
and increases it by 2.3542% relative to the stored bank.
Using the shared-table lower bound for the three-mark
control and the upper bound for the formula guarantees
at least 19.64% lower expected maxima under shared uniform
tables. Both prespecified independent-model gates pass.
All 88,064 boundary cases passed. Dropping edge handling
lost 30,720. The count of ordered pairs at occupancy two
matched inclusion–exclusion for every target seed.

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_family_four_mask_formula_bound.py`.
One low-priority M4 thread used .21 user and .01 system
seconds, .24 elapsed seconds and 20,922,368 peak resident
bytes. The deterministic search optimized pair counts
without using observations from a target panel. The next
test is a paired lookup replay on actual tags, charging
shifts and rotations against the bank load and checking
all exact results. At fixed depth the rule preserves all
primality tests and proofs. Assign zero time credit to the
93,490.705158 conditional T4-year estimate.
