# Does a faster square survive both checks on a real Euler prefix?

## Protocol before timing · December 23, 2026

The [resident comparison](gfn_family_four_sign_fused.md)
found 5.757% lower CPU time on matched single squares.
Test three paths on actual exponent bits of the
[signed prime candidates](gfn_family_four_sign_units.md).

* Base is the [four-lane vector](gfn_family_four_sign_vector.md).
  Fold is the complete previous All path, including direct wrap
  and single centering. Pair adds [two layers at a time](gfn_family_four_sign_radix4.md)
  and absorbs normalization and forward canonicalization. Keep
  the same carry, draws, eleven moduli, scales and products.
* Take the weight-one case from the [matched inputs](gfn_family_four_sign_match.py).
  Use its actual Euler exponent $(P-1)/2$ from the signed
  norm. Extract 103 leading bits with certified interval arithmetic
  twice. Check them against an independent leading-power estimate
  and validate the method at reduced size by exact arithmetic.
  Start at the leading three. Warm up with 30 Base steps, then
  follow the next 72 bits separately on all three paths. Keep
  three states resident, switching their buffers without copying
  between visits. Require parity and all eleven planes to match
  every six steps, including at every published sample.
* Time 12 blocks of six consecutive updates per arm. Cycle all
  six permutations twice, reversing the cycle in the second
  half. Print every CPU and elapsed pair. Retain Pair as an
  improvement on Fold only if it wins at least 9 of 12 blocks
  on both clocks, saves time in both relative execution orders
  and lowers the sum including common checks and recovery.
  Also measure both paths against Base. Use the weight-two
  case with reversed arm orders as a separate confirmation on
  success. Keep failed outcomes. One low-priority M4 thread.
* Use the [two independent direct equations](gfn_family_four_sign_rows.md)
  in [resident form](gfn_family_four_sign_schedule.md) from the
  first bit, with three interiors after 12, 42 and 72 steps.
  Final width 30 meets the local nilpotent bound at full size.
  Refresh the primary draw table by transition. Give the two
  vector verifiers separate state. Execute the common checks
  once on identical samples and charge the full cost to every
  path. Include the trusted endpoint nonzero test, both exact
  comparisons and a protected in-memory restore after step 42.
  Test damage separately. Report preparation, decode, checks,
  restore and warmup apart from the measured square blocks.
  Comparisons between arms and synthetic fault trials are
  experiment overhead.
* Test all three signed weights on 64 words against independent
  integer powering. Check new arithmetic against the canonical
  transform, the exact convolution and the previous square path,
  including opposite orientations, scalar controls, zero radix
  projections and an undefined-behavior sanitizer build.
  Run the original million-step reduced test after sharing
  its verifier. The checks protect this small number of
  transitions. They do not price a full search on a GPU.

## What the trial measures

Write $m=2n$, $S^2=2$, $X=(x+yS)^m$ and let s be the
orientation stored by the arithmetic engine. For the tested
orientation the candidate is

$$
P=\operatorname{Norm}(X^2-s S X+1).
$$

The [driver](gfn_family_four_sign_connected.py) evaluates
the two real embeddings separately at 256 and 384 bits of
Arb precision. The signs of both S terms change together.
With $r=\lfloor\log_2((P-1)/2)\rfloor$, require unambiguous
integer bounds for r and the floor after multiplying by
$2^{102-r}$. Also demand the same leading integer from
$\exp(2m\log|x^2-2y^2|-(r-101)\log2)$, retaining just the
dominant product. Only the full interval calculation decides
the exponent bits. At n = 64 direct integer arithmetic on P
checks the prefix. Independent GMP powering followed by an
[exact projection](gfn_family_four_paired_power.py) in the
quadratic quotient checks the final value.

The [C++ run](gfn_family_four_sign_connected.cpp) starts
with the rotated representation of 3. Each bit squares the
current value and optionally multiplies by three. All paths
use the [same eleven fields](gfn_family_four_sign_host.py).
They share one machine and swap the eleven data buffers
and parity vector on entry and exit, with no data copy.
Each arm uses its own preceding result. Slotwise equality
is required before checking either row on a common sample.
The short cases also check the scalar specialization.

The [shared verifier](gfn_family_four_sign_interval.h) consumes
the three samples in order. Each row has its own unmodified
Base arithmetic and temporaries. The [program generator](gfn_family_four_sign_interval.py)
uses the decorated correction schedule. The endpoint must
be nonzero in the quotient and agree exactly with both
outputs. The [original interval](gfn_family_four_sign_interval.cpp)
still uses the same check rows and the same randomized bits.
The repeated reduced replay agreed with independent integer
powers for three 4,144-step cases and one 1,048,576-step case.
The latter used 3,850 squares and 1,382 products in the
decorated checks. All 18 small damage controls passed.

After step 42 each primary captures the seven protected planes,
discards the live state and resumes from reconstructed planes
and parity. On the Pair copy we also require rejection of a
changed payload and of a two-word change. The immutable
program, plan, index, draw generation and live verifier state
remain trusted. The restart models an in-memory interruption
of the primary calculation. These timings omit durable
storage and do not establish independent failure rates for
a long run. Shared code and a shared machine can produce
common errors.

At each size from 64 through 32,768 by doubling, the
[paired transform](gfn_family_four_sign_radix4.h) was
compared against ordinary modular transforms, direct
octets, the original filter and inverse. The six orientation
and weight cases each have eleven ordinary field comparisons
and five synthetic tests with zero radix in two quarters.
The separate schoolbook tests used four connected bits per
size on three lengths through 256. Each build passed 960
field comparisons including 300 zero-projection controls,
108 exact square checks, three integer endpoints and tests
of altered and zero endpoints.

The charged visit for arm A sums common setup, the 30
Base steps, four draw tables, both live checks, endpoint
decoding and verdict, plus A's 72 timed squares and own
checkpoint and recovery. Fold and Pair each pay the full
extra table preparation. Separate timing deliberately
charges the same verification work to all three alternatives.
Benchmark copies, input construction, status printing,
fault injection, the final comparison between arms and
deallocation are outside that bill. The very short spacing
makes the verification share much larger here than on a
million-step interval.

## First comparison and decision before confirmation

Against Base, Pair won 9 of 12 blocks on each clock, with
8.081% lower CPU and 7.692% lower elapsed square time and
positive savings in both arm orders. Against Fold, Pair
also won 9 of 12 but the CPU advantage changed from +14.571%
with Fold first to −1.062% with Pair first. Thus the
incremental comparison failed its order criterion. The
full-size run had substantial variability, with six Base
steps taking 1.972 to 3.088 CPU seconds.

Run the planned weight-two confirmation for the successful
Base-to-Pair comparison. Retain all three arms and reverse
each order. Require the same nine wins, positive results
in both order groups and lower charged cost on each clock.
Report the second Fold comparison separately. A second
result cannot reverse the failed first comparison against
Fold. No new warmup exclusion or choice of a best subset.

## Results · December 24, 2026

Pair beat Base on **19 of 24** six-step blocks on each
clock, meeting the rule on each input separately. Pooling
by seconds across the two prefixes, the measured squares
used 57.249632 versus 51.275184 CPU seconds, a **10.436%**
saving (1.117×). With setup, warmup, checks and restart the
charge fell from 164.937567 to 158.964730 CPU seconds, a
**3.621%** saving (1.038×). Elapsed time fell by 10.289%
and 3.555% respectively. The second run alone passed
against Fold too. The first missed the relative-order
requirement, so the comparison against Fold remains open.
These are two timetables on one machine. Temperature,
scheduling and correlated blocks limit the precision.

Both runs used 2,097,152 words per plane. All entries in
the first plane were nonzero after warmup. Both rows agreed
on each endpoint and all three paths agreed after each
block, including the protected restart.

| k | x | y | s | Exponent bits | First 103 bits as integer | Ones in timed bits | Checker squares | Checker products |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 916592 | 57287 | −1 | 332,193,281 | 5129603176814677234532094278628 | 34 | 61 | 23 |
| 2 | 922270 | 92227 | +1 | 332,193,179 | 8121355099966939866356095467919 | 30 | 60 | 22 |

### Timings

All times are seconds. The first three values time 72
connected squares. The last three apply the full short
visit charge defined above.

| k | Clock | Base | Fold | Pair | Base visit | Fold visit | Pair visit |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | 31.208047 | 30.814978 | 28.686088 | 88.954761 | 88.559970 | 86.430387 |
| 1 | wall | 31.641327 | 31.429807 | 29.207578 | 90.091384 | 89.882059 | 87.658842 |
| 2 | CPU | 26.041585 | 25.656424 | 22.589096 | 75.982806 | 75.604468 | 72.534343 |
| 2 | wall | 26.213285 | 25.953202 | 22.694587 | 77.178827 | 76.925578 | 73.664130 |

Wins count the second method taking less time out of
twelve blocks. Savings are percentages against the first.
The two order columns give square savings in the six blocks
with the first method earlier and the other six respectively.

| k | Clock | Change | Wins | Squares | First earlier | Second earlier | Visit |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | Base to Fold | 7 | 1.260 | -1.189 | 3.501 | 0.444 |
| 1 | CPU | Base to Pair | 9 | 8.081 | 7.246 | 8.847 | 2.838 |
| 1 | CPU | Fold to Pair | 9 | 6.909 | 14.571 | -1.062 | 2.405 |
| 1 | wall | Base to Fold | 7 | 0.668 | -2.518 | 3.568 | 0.232 |
| 1 | wall | Base to Pair | 9 | 7.692 | 7.125 | 8.213 | 2.700 |
| 1 | wall | Fold to Pair | 9 | 7.070 | 15.356 | -1.527 | 2.473 |
| 2 | CPU | Base to Fold | 7 | 1.479 | -1.623 | 4.329 | 0.498 |
| 2 | CPU | Base to Pair | 10 | 13.258 | 15.979 | 10.425 | 4.538 |
| 2 | CPU | Fold to Pair | 11 | 11.955 | 14.381 | 9.372 | 4.061 |
| 2 | wall | Base to Fold | 7 | 0.992 | -1.950 | 3.688 | 0.328 |
| 2 | wall | Base to Pair | 10 | 13.423 | 16.258 | 10.466 | 4.554 |
| 2 | wall | Fold to Pair | 11 | 12.556 | 15.176 | 9.748 | 4.240 |

The measurement includes snapshot capture and recovery,
with allocation of the checkpoint object outside timing.
Pair alone attempts two damaged restores between capture
and recovery. These untimed controls could warm its cache.
Replacing Pair's restart cost with Base's changes the
Base-to-Pair CPU visit savings to **2.824% and 4.539%**
and elapsed savings to **2.687% and 4.555%**. This
sensitivity leaves both decisions intact.

<details>
<summary>Charges and all 24 blocks</summary>

Plan is the extra table cost for Fold and Pair. Prefix
covers the common 30 steps. Each restart column includes
the corresponding capture.

| k | Clock | Setup | Plan | Prefix | Draws | Checks | Decode | Verdict | Base restart | Fold restart | Pair restart |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | 0.303846 | 0.009622 | 13.811525 | 0.024300 | 41.366290 | 0.211001 | 1.954300 | 0.075452 | 0.064108 | 0.063415 |
| 1 | wall | 0.312633 | 0.013357 | 13.946283 | 0.025003 | 41.899825 | 0.211929 | 1.978665 | 0.075719 | 0.064557 | 0.063570 |
| 2 | CPU | 0.163526 | 0.003391 | 12.017522 | 0.015768 | 35.707253 | 0.252009 | 1.736494 | 0.048649 | 0.052081 | 0.049284 |
| 2 | wall | 0.164256 | 0.003390 | 12.169995 | 0.015823 | 36.568058 | 0.253838 | 1.744802 | 0.048771 | 0.052213 | 0.049380 |

The order columns encode Base = 0, Fold = 1 and Pair = 2.
Each timing pair is CPU microseconds and elapsed nanoseconds
in fixed method order. A separate calculation summed these
rows and reconstructed each visit from the printed components.

~~~text
k block order0 order1 order2 Base_us Base_ns Fold_us Fold_ns Pair_us Pair_ns
1 0 0 1 2 2684442 2698360583 2779794 2843249250 2562405 2607942083
1 1 0 2 1 3019107 3114986708 2478874 2492426584 2750340 2827924458
1 2 1 0 2 3048588 3133030625 2806005 2859575542 2336656 2351749416
1 3 1 2 0 2647574 2672381417 2423363 2438043000 2314694 2327602625
1 4 2 0 1 2472060 2485471875 2885530 2974567375 2662548 2749825750
1 5 2 1 0 2923825 2989102750 2417406 2431770000 2619066 2746099916
1 6 2 1 0 3088436 3159833000 2360340 2374152500 2323745 2339504041
1 7 2 0 1 2529292 2543904875 3110712 3293223542 2274391 2285363791
1 8 1 2 0 2613570 2629391500 3401353 3545804333 2640437 2678161250
1 9 1 0 2 1971828 1982955542 2314963 2326184958 1734437 1741368084
1 10 0 2 1 2153420 2162415625 1851628 1858595375 2634750 2711490791
1 11 0 1 2 2055905 2069492167 1985010 1992214375 1832619 1840545584
2 0 2 1 0 2120623 2131232167 1875670 1883672958 1850570 1857471208
2 1 1 2 0 2040338 2047456375 2417111 2516378208 2114293 2134344208
2 2 2 0 1 2166581 2177446125 2005729 2014185458 1761465 1767429000
2 3 0 2 1 2202249 2220702667 1959069 1970619875 1983368 1992452250
2 4 1 0 2 2288657 2299267667 2138543 2159709792 1722098 1728286667
2 5 0 1 2 2019468 2027122541 2069359 2080288125 1848817 1855723042
2 6 0 1 2 2130274 2140620667 1981250 1990211416 1846897 1853860500
2 7 1 0 2 2636873 2682569209 2435340 2474767291 2006090 2018032500
2 8 0 2 1 2005350 2013572542 2563551 2616567541 1753177 1759507291
2 9 2 0 1 1945553 1954461209 2092914 2106437125 2001441 2010684875
2 10 1 2 0 2059842 2069226291 2189558 2203399958 1790177 1797189542
2 11 2 1 0 2425777 2449607084 1928330 1936964583 1910703 1919606125
~~~

</details>

## Implications for the search

Pair removes 3,520 MiB of [logical array visits](gfn_family_four_sign_radix4.md#array-accounting)
per full-size square plus smaller scale passes, and saves
14,417,920 nominal four-lane arithmetic operations in the
last join. Actual memory traffic depends on the cache.
A prefix exercises the intended operand sizes. Each test
covered only 102 updates of a roughly 332-million-bit
exponent. The candidate primalities remain unresolved.

The [priced T4 implementation](gfn_family_four_sign_device_delta.md#which-work-the-t4-bill-already-includes)
already groups four stages in registers in the
[archived kernel](gfn_family_packet_stream.py) and carries
normalization in the [field scales](gfn_discovery_parity_transform.py).
The host reduction in passes therefore earns no additional
device credit. Retain the [existing estimate](gfn_family_intervals.md)
of 93,490.705158 conditional T4-years at .500089126765061
modeled discovery and proof. The next useful comparison
would count native instructions for a cheaper signed
butterfly inside the existing four-stage groups, then
measure a complete checked interval if the count falls.
The [previous quartet experiment](gfn_family_quartet_native.md)
shows the cost of adding wide products.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
on an Apple silicon Mac.

~~~sh
probe gfn_family_four_sign_connected.py --check-only
probe gfn_family_four_sign_connected.py
probe gfn_family_four_sign_connected.py --reverse
probe gfn_family_four_sign_interval.py
~~~

| M4 process including builds | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Reduced controls | 10.18 | 11.53 | 270,499,840 |
| Weight one | 158.58 | 161.21 | 1,534,066,688 |
| Weight two, reversed | 130.21 | 132.34 | 1,549,631,488 |
| Original reduced interval replay | 24.97 | 30.38 | 234,045,440 |

One low-priority CPU thread, with development and repeat
checks extra. No accelerator or cloud expenditure.
