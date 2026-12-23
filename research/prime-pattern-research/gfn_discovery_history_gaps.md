# Can gaps between surviving bases save primality tests?

## Design before measuring singleton outcomes · December 21, 2026

The [historical grouping](gfn_discovery_history.md#a-test-at-approximately-even-odds)
used 3,639 complete groups and identified 1,814 with at least one
report in consecutive order. A selector that drops the only reported
prime in a group loses that discovery. Test the hypothesis that
isolated survivors are unusually likely to be prime. A competing
explanation is that the observed gaps encode only the screen already
applied. The aggregate outcomes and source are known. This is a new
retrospective test on the same reports, with the n=18 interval reserved.

* Rebuild the same two levels, all 27-bit survivors, groups and
  original ranks. In each block of 2²² consecutive B values, order
  the S survivors by B and set \(B_{i+S}=B_i+2^{22}\). Score row
  i by \(B_{i+8}-B_{i-8}\), largest first. Use the entire block,
  including its short unused tail, when looking up neighbors.
  Keep the same score at every depth. The rule fits no parameters.
* Use the original consecutive groups of c jobs. Assign
  \(t=c-\lfloor c/10\rfloor\) slots per group. Break ties by the
  smaller unsigned 64-bit priority P(B) below, using this same
  priority alone as a uniform control. Define x=B+20261222600+n
  with n=16 or 17, then apply the following bijection using logical
  right shifts and multiplication modulo \(2^{64}\).

~~~text
x = (x xor (x >> 30)) * 0xbf58476d1ce4e5b9
x = (x xor (x >> 27)) * 0x94d049bb133111eb
P = x xor (x >> 31)
~~~

* Compare uniform and scored choices after the 27-bit and 29-bit
  screens. Use uniform priorities on 30-bit survivors as the deeper
  comparison in all cases. Apply the same exact historical screens
  to all candidates in the block before forming the selections,
  with only the corresponding depth available to each rule. Idle
  any unfilled slots. Count the cost of creating the full list.
  Recheck each reported base directly on the added progression
  primes. Preserve the distinction between mathematical eliminations
  and dropping unresolved rows for a ranking experiment.
* Primary endpoint is the number of occupied groups. Separately
  count losses on singleton and multiple-report groups, retained
  reports, misses, recall and lift. Compare with the exact conditional
  mean and upper tail at the same quota under uniform shuffles within
  groups after the corresponding screen. Use 8,191 paired bootstraps
  of entire 2²² blocks with NumPy PCG64 seed 20261222700+10n+d for
  the occupancy difference from the uniform mean at depth d.
  Require one-sided p < .0125 and a positive lower 95% endpoint at
  both levels for either scored policy to advance. Also require at
  least the deeper control's occupied groups and reports at both
  levels. Record any smaller gain and the lost groups. The 10% goal
  is to preserve all original occupied groups with the lower quota.
* As an exact alternative, test every 29-bit or every 30-bit
  survivor of the complete groups. Measure all tests saved and
  the time needed for the screen. Compare that cost with using a
  ranking to replace a band. Check the historical counts and
  selections independently. Quantify the physical cost and
  candidate supply required for a comparable cut at n=23. Use one
  low-priority CPU thread per invocation and no cloud compute.

## Results on historical reports

At 27 bits the gap rule dropped **236 of the 2,533 eligible reports**
and left **111 of 1,814 previously occupied groups** empty. At 29
bits the same rule dropped 67 reports and lost 31 groups. All
four comparisons failed the advance criterion. The 30-bit screen
fit every surviving candidate into the combined budget at each
level, including every eligible report.

The [source and eligibility rules](gfn_discovery_history.md#reported-primes-and-coverage)
give 1,903 reports at n=16 and 630 at n=17. The 3,639 complete groups
omit 1,764 unused positions with zero reports. Among the 2,770
groups at n=16, 949 contain a single report and 429 contain more.
The corresponding counts for the 869 groups at n=17 are 284 and
152. These are historical publication records. Unreported survivors
remain unresolved.

| n | Bits | Rule under local caps | Kept | Missed | Recall | Lift over shuffle | Occupied | Lost single / multiple |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 27 | Priority | 1,724 | 179 | 90.59% | 1.0066 | 1,281 | 93 / 4 |
| 16 | 27 | Gap | 1,721 | 182 | 90.44% | 1.0048 | 1,292 | 85 / 1 |
| 17 | 27 | Priority | 568 | 62 | 90.16% | 1.0018 | 409 | 26 / 1 |
| 17 | 27 | Gap | 576 | 54 | 91.43% | 1.0159 | 411 | 25 / 0 |
| 16 | 29 | Priority | 1,844 | 59 | 96.90% | 1.0015 | 1,346 | 32 / 0 |
| 16 | 29 | Gap | 1,847 | 56 | 97.06% | 1.0031 | 1,355 | 23 / 0 |
| 17 | 29 | Priority | 605 | 25 | 96.03% | .9933 | 427 | 9 / 0 |
| 17 | 29 | Gap | 619 | 11 | 98.25% | 1.0163 | 428 | 8 / 0 |
| 16 | 30 | Priority | 1,902 | 1 | 99.95% | 1.0002 | 1,377 | 1 / 0 |
| 17 | 30 | Priority | 630 | 0 | 100% | 1.0000 | 436 | 0 / 0 |

For h reported positions among v live rows with s selected, the
uniform miss probability is \(\binom{v-s}h/\binom vh\).
Sum the hit probabilities for the mean. Convolve the independent
group indicators for the inclusive upper tail under this shuffle
law. Lift divides retained reports by \(\sum hs/v\). The gain and
block intervals below are in percentage points of all groups.
The nested depths share reports. The p-values quantify a comparison
with random selection conditional on each group's live and reported
counts.

| n | Bits | Mean occupied | Scored occupied | Upper p | Gain | 95% block interval |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 27 | 1,279.596 | 1,292 | .101690 | .448 | [−.112, .997] |
| 17 | 27 | 406.395 | 411 | .216484 | .530 | [−.579, 1.553] |
| 16 | 29 | 1,346.909 | 1,355 | .078566 | .292 | [−.079, .630] |
| 17 | 29 | 426.435 | 428 | .380729 | .180 | [−.498, .762] |

## Where pooling matters

| n | Full at 27 | Quota | Live at 29 | Live at 30 | Selected at 30 under caps | Idle at 30 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 75,144,977 | 67,631,871 | 69,895,895 | 67,615,038 | 67,567,710 | 64,161 |
| 17 | 44,393,280 | 39,954,396 | 41,330,445 | 39,874,561 | 39,872,344 | 82,052 |

The 29-bit screen removed 8,311,917 of 119,538,257 rows (6.9534%).
The 30-bit screen removed **12,048,658 (10.0793%)**. The latter
left 107,489,599 positions. Local caps omitted 47,328 and 2,217
additional live positions, losing a sole report at n=16. Pooling
within each level leaves 16,833 and 79,835 spare slots after keeping
every 30-bit survivor. This comparison uses job counts. It credits
zero target-size elapsed savings. The [target cost calculation](gfn_discovery_history_gaps_price.md)
prices a comparable reduction at 100 million digits.

## A limitation of periodic gap scores

For \(B^L+1\), \(L=2^n\), form a periodic list of even bases coprime
to 3 surviving a fixed set of progression primes. A period is
\(W=6\prod q\) over the old primes. Any class defined by neighbor
distances on that infinite list is W-periodic. For any finite set
of fresh progression primes r coprime to W, take a full joint
period. Each member modulo W then appears once for every tuple of
fresh residues by the Chinese remainder theorem. Since \(2L\mid r-1\),
exactly L residues solve \(B^L=-1\bmod r\). Every nonempty gap class
has the same surviving fraction \(\prod_r(1-L/r)\).

Finite intervals, block wraparound and exclusions for perfect
powers change the argument. For fixed W the latter remove
\(O(\sqrt X)\) rows through X by summing the counts of squares
and higher powers over powers of two. Deleting E rows changes at
most 16E other radius-eight scores. Periodic wraparound affects
up to 16 edge scores per block. The full-period identity gives
no guarantee about primality on an individual finite window.

A small check uses L=4, old q=17, fresh r=41 and the actual eight
neighbors outside each window. On [102,4284) without perfect-power
exclusions there are 1,066 survivors and 104 new strikes. All
seven gap classes have strike rate 4/41. In [204,306) one of the
two largest-gap bases is struck against 5/26 overall. In [510,612)
neither is struck against 2/26. With the odd-part exclusions, the
largest gap in [306,408) is \(442-368=74\) at B=404, yielding
26,639,462,657 composite. At B=364 the gap is \(398-340=58\)
and 17,555,190,017 is prime. In [102,204) the maximum at B=106
also gives a prime, 126,247,697. Direct integer checks through
the square root verified the three classifications.

## Reproduction

Use the [offline Python prefix](gfn_direct_sass.md#reproduction)
with [gfn_discovery_history_gaps.py](gfn_discovery_history_gaps.py)
in this directory. The NumPy implementation selects every position.
The [independent C++ implementation](gfn_discovery_history_gaps_check.cpp)
counts the number of eligible rows preceding each reported position.
Both agreed on all 10,917 group and depth records. A separate
40-digit Decimal recurrence for the number of lost groups used
product-form miss probabilities and reproduced all four upper
tails to nine decimal places.

~~~sh
history_dir=$(mktemp -d)
rtk proxy nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra -pedantic gfn_discovery_history_gaps_check.cpp -o "$history_dir/gaps"
rtk proxy nice -n 19 "$history_dir/gaps" > "$history_dir/groups"
rtk proxy shasum -a 256 "$history_dir/groups"
~~~

~~~text
Groups  2e71d5a62e72a4305ba4df4b7d115fe37695ce332828e1188b979ed1659f8c06
Ranks   54d82e6703ada280469c8482ea9f103a61bd2989eed1ab86cb8fdf2304725a0e
~~~

| M4, one low-priority CPU thread | CPU s | Wall s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Final NumPy census and comparisons | 7.70 | 7.74 | 244,826,112 |
| Independent C++ replay | 1.67 | 1.72 | 69,271,552 |

In the final Python run the 27-bit band took .918 CPU seconds,
the extension to 29 took .567 and the last band .495. Direct checks
of the reports took .819. Block reconstruction took .314, priorities
.244 and gaps .102. Including the priority tie break, applying the
gap rule took .946 at 27 or .977 at 29 beyond feature construction.
The priority selections took .672, .671 and .653 respectively.
These costs describe the two historical windows together. The n=18
confirmation interval remains available. No new GPU or cloud runs.
