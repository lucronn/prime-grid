# Matched retiming on the original worker

## Protocol · December 21, 2026

The [separator-exchange optimum](gfn_carry_mid_exchange.md)
beats the original lane-negative control by 267,360
modeled units in isolated regions. Both methods implement
the same generalized Fermat square. A pilot trying the
same unconstrained optimizer on the control found over
five million potential units in the pipeline alone,
including one capped search. A branch enters an arithmetic
stretch of the original middle. Skip any stretch with
such an entry. Measure a much smaller class of constructive
changes on **both** arms. Can even this class erase the
isolated advantage of optimizing just the centered arm?

* Allow one adjacent exchange per region. Keep multiply
  order and every explicit register conflict. Protect the
  first and last three instructions. Require identical
  previous waits for both exchanged sites, with no
  intervening wait mask or new dependency barrier.
  Keep the first three and last three issue times fixed
  relative to entry and exit respectively. Keep the
  physical issue times of every other instruction fixed
  on its side of the exchange, shifting the suffix by
  the claimed net saving. Require all new distances in
  [1,15], minimum spacing on multiply pairs, and four
  units on every internal producer edge. Verify the
  actual neighboring operations, including both read
  operands of register-pair addends. Hold all other
  word fields and costs outside this model fixed.
* Cap the saving at the minimum change in earliest
  finish for **every** register margin of zero through
  three, using the previous endpoint theorem on the
  whole region. Verify timing independently by
  enumerating small integer issue assignments and
  check a mutation violating a live producer, an
  adjacency charge and a wait. For multiple choices
  maximize the certified gain, breaking ties by earliest
  position. Do not count favorable retiming with no
  reorder. Check both shifts, pipeline multipliers and
  all 352 placements. Compare against both actual
  unmodified distance totals, and also allow the
  centered arm the isolated optimum as an optimistic
  sensitivity. Report all failed controls.
* If this simple control saves at most 267,360, test
  widening the local movement. Otherwise examine the
  upper bound with the wait boundaries respected and
  the cause of any mismatch between isolated and
  realizable schedules. Treat new control words as a
  mathematical model only. No binary edits, new
  compilation or hardware use.

For each candidate exchange, compare to the best retiming
of the very same two original sites to prevent attributing
existing slack to the exchange. Cap credit at the difference
of these two physical maxima as well as the full-region
earliest-issue guarantee. Construct a schedule at the
credited amount, including all unaltered distances except
the three gaps touching the pair. Use the same policy on
each arm. Reject any candidate that needs an intervening
wait to move. Price aggregate and placed totals at 0, 4,
16 and 64 per nonempty wait.

### Multiple sites and the fixed-wait ceiling

The first pass gives 1,531,200 control units, already more
than the one-sided advantage. For each run collect all
individually passing exchanges. Use weighted interval
scheduling with exchange starts at least five sites apart.
Take the best passing single as fallback. Require the
full combined witness to pass every timing, register and
wait test again, including a joint earliest-issue
guarantee. Explicitly test whether a four-site separation
can break the timing implication. On the physical
timetables also price a no-exchange retiming at exactly
the same selected windows. Gate the matched control at
0.5% aggregate distance saving and no peak loss at all
four wait prices before any proposed timing work.

For a different upper bound, keep the position of every
nonempty dependency mask by preserving the set of sites
that precede it. Allow any separator exchanges within
the resulting intervals, including the first and last
sites. Keep multiply order. Use the same four-unit
recurrence and recheck short examples by brute force.
Cap each search at 35,000 expansions and 500,000 in
aggregate per arm. Use the adjacency bound if capped.
Ask whether even this centered optimum can clear the
original control penalty and the matched control cost.
Compare both shifts and both multipliers. A ceiling on
isolated savings is also a ceiling on savings guaranteed
over all boundary margins, since zero margins are allowed.

### Packed comparison before the weight sweep

The local control now clears the half-percent and placement
tests. Compare the same rule on the archived packed worker,
lane-negative and the other three passing compiled alternatives
in the [original exact sweep](gfn_skip_compact.md#exact-check-across-weights).
Require source matches and recover all prior minimum savings
before adjusting distances. Check every nonnegative weighting
of visits, encoded distances and wait masks on the aggregate
and on every placement, once against packed and once against
the same rule applied to packed. A win requires positive
minimum savings on both. Check the physical four-shift
replicate where the archive includes it. Keep all comparison
counts with unmeasured timings. Do not choose an implementation
based on a synthetic placement frequency.

## Matched result

An independent [nearest-neighbor check](gfn_carry_mid_edge_bound.md#result)
constrains the previous [isolated optimizer](gfn_carry_mid_exchange.md#exact-free-separator-result)
by reading the three real exterior instructions on each
side, including multi-register operands and possible
neighboring order changes. It allows full uncertainty at
branches. The conservative saving rises to 13,859,520,
only **40,960** above the premium against an untouched
lane-negative schedule. This result concerns external
registers. It still allows exchanges across wait positions.

The [local policy](gfn_carry_mid_matched.py) also improves
lane-negative. Even one swap per qualifying region saves
**1,531,200** control units. This exceeds the whole
267,360-unit advantage when only the centered kernel can
change and it has free boundaries. Combining separated
swaps raises the two modeled savings to **2,025,408**
and **2,357,536**. Neither result is a measured reduction
in elapsed time.

### Local timing constraints

Skip every region with an interior branch target, including
the control middle's entry at instruction 878. Keep the
first and last three instructions fixed. Inside a region
all sites have one general-register destination and no
assigned read or write dependency barrier in the encoded
words. A site carrying a wait mask cannot be the second
of the two swapped operations. This leaves exactly the
same set of preceding operations at each wait. Reject
any pair of multiplies and any read-after-write,
write-after-read or write-after-write conflict. Verify
the register-pair addends, latest writers of all inputs
and final write identities on the resulting order.

Let i be the first position of a proposed exchange.
The positions \(i-1,i,i+1,i+2\) have three gaps a,b,c.
Keep all other gaps at the original encoded values.
For any producer edge with endpoints at least four
positions apart, the unit minimum suffices. For shorter
edges intersecting a variable gap subtract all its fixed
distances from four. The remaining requirement lower-bounds
one of \(a,b,c,a+b,b+c,a+b+c\). Add the ordinary adjacency
constraints to the three individual bounds. Denote the
six lower bounds by \(A,B,C,U,V,Z\) in that order.

For each \(B\le b\le15\), take
\(a_0=\max(A,U-b)\) and \(c_0=\max(C,V-b)\).
The attainable integer widths range from
\(\max(Z,a_0+b+c_0)\) through \(30+b\), inclusive
when the interval is nonempty. The two individual minima
are at most four. Construct any such width D by using
\(a=\max(a_0,D-b-15)\) and \(c=D-b-a\). Searching
these 15 or fewer possibilities gives the exact minimum
width in either order. A separate exhaustive check over
81,000 triples on 24 short cases agreed, including the
failure one unit below the minimum.

Call the original and exchanged minimum widths P and Q,
the encoded width W, and the worst saving on the whole
region over all [input releases and exit margins](gfn_carry_mid_exchange.md#what-crosses-an-arithmetic-boundary)
G. Accept a positive \(s=\min(P-Q,G)\). Build the new
triple at W−s, and separately compare unchanged order
at P with the new order at P−s. Thus \(W-P\) is
pre-existing slack and receives no exchange credit.
The first three instructions keep their original issue
times relative to entry and the last three relative
to exit. Because the minimum issue distance is one,
no changed site can lose a required four-unit gap
to an external register operand. The explicit-register
guarantee also prices all margins in a hypothetical
earliest-issue comparison. Longer memory and hardware
resource delays require separate validation.

### Several swaps in one region

For starts separated by at least five, no run of three
consecutive gaps touches two changed triples. No
four-unit producer requirement can therefore be lost
by combining locally feasible swaps. At separation four,
place a producer at the first site of the left swap and
its consumer at the second site of the right swap.
Their initial separation of five sites falls to four
with either change and three with both. Unit gaps at
the new locations make the joint schedule invalid. The
checker constructs this case using a high product and a
low product and tests all four combinations.

Take a maximum-weight separated subset by comparing the
best previous prefix to a choice of the current swap
plus the best prefix ending at least five earlier.
Verify every joint order and all three timetables,
then check G again on the full joint order. Retain a
best single if the joint guarantee misses the sum.
No fallback was necessary. The [independent calculation](gfn_carry_mid_matched_check.md)
simulated next readable register times, enumerated
64 gap triples per minimum and every separated subset,
including 38 and 82 nonempty subsets across the two
arms. The proposed gap encoding changed only the four
distance bits in the scheduling fields. The two
implementations agree on all gains and slack.

| Arm | Role | Single | Separated | Existing slack |
| --- | --- | ---: | ---: | ---: |
| Lane-negative | Carry | 0 | 0 | 0 |
| | Forward | 362,208 | 452,320 | 271,040 |
| | Inverse | 312,928 | 491,744 | 134,112 |
| | Middle | 856,064 | 1,081,344 | 360,448 |
| | **Total** | **1,531,200** | **2,025,408** | **765,600** |
| Centered | Carry | 196,608 | 196,608 | 65,536 |
| | Forward | 498,080 | 498,080 | 225,984 |
| | Inverse | 312,928 | 536,448 | 134,112 |
| | Middle | 675,840 | 1,126,400 | 225,280 |
| | **Total** | **1,683,456** | **2,357,536** | **650,912** |

There were 652 and 474 legal single candidates, 53 and
40 with earlier isolated finishes, 31 and 34 passing
the direct comparison with local retiming alone. All of
the latter gave positive certified savings. The selected
pipeline and middle counts were 16 and 14 on the control,
17 and 13 on centered. Both native shifts and multiplier
orders agreed. Register, short-gap and wait mutations
were rejected.

### Costs and ceilings

Starting at 307,902,952 and 321,721,512 distance units
gives 305,877,544 and 319,363,976 after the separated
changes. The centered excess remains 13,486,432.
The whole-step fractional reductions are .6578073%
and .7327878%, equivalent to 1.0066216× and 1.0073820×
in this distance price. At wait costs 0, 4, 16 and 64
both arms individually improve on all 352 fixed placements.

| Wait cost | Control minimum peak saving % | Centered minimum peak saving % | Centered excess vs revised control | Best isolated centered excess vs revised control |
| ---: | ---: | ---: | ---: | ---: |
| 0 | .3381332 | .6847319 | 13,486,432 | 1,758,048 |
| 4 | .3132119 | .6347234 | 13,485,024 | 1,756,640 |
| 16 | .2564981 | .5206487 | 13,480,800 | 1,752,416 |
| 64 | .2597834 | .3028976 | 13,463,904 | 1,735,520 |

Even granting centered the original 14,085,920 isolated
savings loses to this constructive control at all 352
placements and all four wait prices. To bound the effect
of fixed wait positions, add the entire previous prefix
at each nonempty mask as prerequisites for all following
sites including the site at the mask. This is equivalent
to preserving the original prefix set there. Of 60 small
enumerations 12 had strictly higher costs under these
constraints. Every optimum agreed. The [exact solver](gfn_carry_mid_exchange.py)
used 141,878 control and 62,474 centered expansions,
capping two and one regions respectively. Giving capped
regions zero savings or the optimistic adjacency bound
brackets the isolated fixed-wait optima at
8,881,280–12,350,592 and 9,079,648–11,377,504.
The upper centered value misses the original premium
by **2,441,056** even against the untouched control.
This retires that comparison in the stated model.

## Common-weight sweep

The [weight checker](gfn_carry_mid_matched_weights.py)
verified the archived sources and native profiles with
two counters and independently evaluated the exchange
plans. It reproduced all five previous [compiled
ratios](gfn_skip_compact.md#exact-check-across-weights)
before adjusting any price. The following figures are
minimum savings over every nonnegative common weighting
of visits, distance and nonempty wait count with at
least one positive component. The peak includes all
352 fixed placements. Each candidate uses the separated
changes. The last two columns give the matched comparison.

| Schedule | Aggregate % vs packed | Peak % vs packed | Aggregate % vs revised packed | Peak % vs revised packed |
| --- | ---: | ---: | ---: | ---: |
| Lane-negative | .8519103 | .3221523 | .3367230 | −.1272801 |
| Grouped-lane | .5084279 | .2629075 | .5084279 | .2629075 |
| Lane | .6934542 | .3963614 | .6934542 | −.0524449 |
| Wide | .5636744 | .4440859 | .5636744 | .0006554 |

Packed itself saves 1,594,752 distance units. The gain
on the other three variants is 1,862,464, 1,888,832 and
1,907,072 respectively. Both shifts were available on
packed and lane-negative. The three other builds use
shift one here. The two carry blocks with weights
(0,919,4552) limit lane-negative against revised packed.
Grouped-lane keeps the best matched peak minimum,
limited by two inverse blocks with (3796,0,80921).
The worst weighting for this latter pair ignores
distance, so optimizing distance alone cannot improve
that particular guarantee.

A new source-level schedule must actually produce a
suitable compiled order. Check the generated instructions,
reuse hints, barriers, registers, spills, access patterns,
arithmetic replay, restart and conversion behavior before
paired device timing. No kernel was modified or timed
here. Credit zero elapsed saving and 1× for the
[current full campaign](gfn_skip_weave.md#campaign-sensitivity).

## Reproduction

Use the [two middle trees](gfn_carry_mid.md#reproduction)
and [packed, joined and single directories](gfn_skip_compact.md#reproduction).
For the first and third commands use the single-thread
offline Python prefix of the middle study. The independent
check uses standard Python.

~~~sh
gfn_carry_mid_matched.py "$one_root" "$four_root"
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_matched_check.py "$one_root" "$four_root"
gfn_carry_mid_matched_weights.py "$bank" "$joined" "$single"
~~~

The final two parent checks took 5.20 CPU / 5.33 wall
and 2.24 CPU / 2.34 wall seconds on the M4. Including
the pilots and role probes, 16.34 CPU / 17.05 wall
seconds, peak 106,283,008 bytes. This includes a
preliminary import without the pinned dependencies
and the initial branch-target failure. Independent
boundary work used 2.68 CPU / 2.76 wall seconds and
the second exchange implementation used .49 CPU /
.56 wall seconds, peak 49,102,848 bytes across both.
No accelerator, compilation or cloud work.
