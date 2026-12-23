# One transfer for two inverse outputs

**Two staged inverse outputs require at least six signed sums
in the packed layout (1, 256, W, 256W).** This holds across all
28 row pairs in each of the six mandatory fields. Each row can
choose its own arbitrary field weight. The result covers literal
sharing of signed sums at the physical output scales, ordinary
input bytes, integer coefficients from −128 to 128 and arbitrary
constant biases. The [forward bound](gfn_discovery_byte_projection.md)
already requires six sums for two outputs with any linear decoder.

[Main search](gfn_discovery_byte_five.cpp) ·
[Driver](gfn_discovery_byte_five.py) ·
[Independent weight replay](gfn_discovery_byte_five_replay.py)

## The short vectors and the two unknown weights

Put B = 256. The [no-repeat result](gfn_discovery_byte_repeat.md)
requires four distinct signed sums within each output and the
[four-sum exclusion](gfn_discovery_byte_shared.md) rules out
using just four across the pair. Five therefore requires three
shared slots. Give row A the first four slots in order. Choose
three slots with independent signs and private slot +5 for row
B. This gives 4 × 4 × 6 × 8 = 768 layouts. Negating either
entire high pair can be absorbed into its weight, with free
choice of the private slot's sign. The 224 representatives have
64, 128 and 32 cases with respectively h = 0, 1 and 2 common
high slots. Here high means a slot weighted by W or BW in A,
and V or BV in B.

For a rank-two decoder on five sums, the integer lifts of
its row space modulo q form a lattice of index q³ in the
integer five-space. The unit ball for the sum of absolute
values has volume 2⁵/120. Minkowski's second theorem gives
successive minima with product at most 120 q³. The first
two norms n and m therefore satisfy

    n ≤ R = floor((120 q³)^(1/5))
    n ≤ m,    n m⁴ ≤ 120 q³.

If x and y are the field multipliers of a vector of length
at most U, the centered coefficients of

    256^j (x A_i + y B_i) mod q     (0 ≤ i < 8, 0 ≤ j < 4)

each have magnitude at most 128 U. At these caps 128 U is
below q/2, so the true integer dot products agree with those
centered values. Enumerate the necessary projections up to
U = floor(1.10 R) for the two- and four-direction cases. For
eight directions the first-vector test at R excludes all
cases. Normalize simultaneous sign. A single zero multiplier
leaves both low coordinates of the other row fixed. None of
these projections meets their combined norm bound.

For [two directions](gfn_discovery_byte_other_directions.hpp),
choose two independent input words, enforce the bounds on all
their multiples separately, and invert the two-word matrix.
For [four directions](gfn_discovery_byte_four_directions.hpp),
write the two other word values as linear forms on the two
anchors. Each of the four shifts of each form gives a circular
interval constraint. With b bins and 2b × 128 U < q, an interval
centered in a bin meets at most that bin and the neighbor toward
the closer boundary. Visit every combination and check exact
residues. For eight directions the adjacent input columns yield
a sum and a difference up to sign. Their sum and difference in
turn give twice each row contribution without wrap. The two
doubled values need equal parity and combined absolute value
at most twice the cap. Check these conditions at every shift.

At least h+1 slots have no high terms. Sum their exact absolute
costs. With disjoint high pairs, each translated pair of lifted
coordinates u and v satisfies v−256u = d as integers, where d
is the centered residue of the same combination of their low
offsets. This follows from 257 U < q/2. The minimum of
|u|+|256u+d| occurs at one of the integers bracketing −d/256.
Each pair's remaining budget bounds its own high weight by a
modular interval after accounting for the other pair's minimum.
For h = 1 each high pair has a separate slot bounding its own
weight. For h = 2 the low slots alone exclude the first vector.

Take L to be the larger of the coordinate bound and the peak
projected coefficient divided by 128 rounded up. For each
possible first vector the second has length at most

    N = floor((120 q³/L)^(1/4)).

For N ≤ U, try every possible second vector in the same layout.
Intersect its weight intervals with the first vector's intervals,
independently for W and V. Recompute both exact norms, the peak
bounds, their order and the product inequality. For N > U use
the first vector alone and enumerate both weight lists. At
one input position join the lists by their three shared signed
digits. Every case finally requires a compatible expansion at
all 32 input positions with the same weights and layout.

Rationally proportional projected coefficient lists cannot
belong to two independent lifts. Indeed, if the five raw rows
of digits had field rank at most four, a basis subset of them
would permit arbitrary decoding on at most four signed sums.
The earlier four-sum result excludes this. A nonzero minor over
the field is nonzero over the rationals, so multiplication by
the raw matrix is injective on rational row vectors. The lifted
targets are its exact integer outputs. Checking dependence
before intersecting weights removes eight ordered projection
pairs. This avoided millions of redundant norm checks in a pilot.

## Census

The initial scan at R and the expanded scan agree on all 168
first-projection records. Counts in the first projections column
identify a multiplier pair with its simultaneous negative.
The h columns count projection and layout combinations after
lower bounds. The last column counts visits, including repeated
weights when several digit expansions at the pivot work.

| q | First projections | h = 0 | h = 1 | N > U | Ordered pairs tested | Exact digit checks |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 1,347,408 | 10,006 | 184 | 18 | 896,316 | 1,089 |
| 1,102,053,377 | 1,345,668 | 10,680 | 216 | 34 | 1,067,122 | 3,318 |
| 1,099,431,937 | 1,454,756 | 11,636 | 192 | 26 | 1,245,230 | 2,246 |
| 1,095,761,921 | 1,395,016 | 10,766 | 176 | 10 | 1,059,278 | 448 |
| 1,092,616,193 | 1,370,008 | 10,614 | 120 | 24 | 1,119,008 | 1,273 |
| 1,091,043,329 | 1,319,520 | 9,990 | 296 | 42 | 1,001,462 | 2,602 |
| Total | 8,232,376 | 63,692 | 1,184 | 154 | 6,388,416 | 10,976 |

There were 56 projections with a zero multiplier at R. The
pure low coordinates left 662,960 cases at h = 0 before
translated cost bounds, 1,184 at h = 1 and zero at h = 2.
All 154 direct fallbacks had h = 0. Of the ordered pairs,
1,734 admitted both weight lists, giving 2,746 weight
combinations meeting the two basic norm caps. Six survived
the peak and ordered minimum checks. The fallback supplied
another 10,970 digit checks. **Zero passed.**

## Replays and costs

The [direction controls](gfn_discovery_byte_direction_test.cpp)
agree with direct enumeration on 420 reduced cases over 17,
97 and 257. They also exercise eight-direction parity and
all three bin sizes at 65,537. The main controls cover 20
anchor pools, 256 intersections, five signed inputs for each
of 224 layouts, tight bounds for h = 0 and 1, and a planted
32-input fallback that recovers the intended weights. Three
pivot expansions recover the same planted pair. The control
checks distinct weights. The [shared expansion code](gfn_discovery_byte_expansion.hpp)
also passed the earlier 92,751 interval checks.

Python planted 32 inputs on all 224 layouts, independently
checked the 424 reported weight and layout examples, and
replayed the first field's (0,1) and (0,4) projection lists.
It uses explicit arrays of weights and exhaustive high chunks.
The two lists contained 8,343 and 8,596 nonzero multiplier
pairs after the initial low-slot filter at U. The respective
69,048 and 77,782 ordered tests matched the C++ counts,
including 16 and 13 basic norm hits and direct fallbacks
with 3 and 120 digit checks. It tested every distinct
weight pair from these hits per layout, even before the
tighter minima checks, with no success.

Each lane holding four raw sums and delivering two results
requires at least two incoming raw sums in **both** directions.
One more inverse shuffle costs 0.5 per result at the prior
rates. The [optimistic price](gfn_discovery_byte_offset.md#conditional-prices)
becomes 20.5 or 22.5 units. The comparison with K at 21.4375
or 24.4375 leaves 0.9375 or 1.9375 units. A compatible six-sum
layout and a way to deliver it within that price remain open.
The bounds give zero campaign time credit.

Run in the [same pinned environment](gfn_discovery_trits.md#validation-and-resources)
with one numerical thread, C++17 and assertions enabled.

~~~sh
nice -n 19 python -B gfn_discovery_byte_five.py
nice -n 19 clang++ -O3 -std=c++17 gfn_discovery_byte_direction_test.cpp -o /tmp/directions
nice -n 19 /tmp/directions
nice -n 19 clang++ -O3 -std=c++17 gfn_discovery_byte_chunks.cpp -o /tmp/chunks
nice -n 19 /tmp/chunks < /dev/null
~~~

The driver builds the scanner and runs its planted controls.
Use its --saved option with the projection-only, full, (0,1)
and (0,4) logs to verify existing runs. The M4 scans took 9.02
and 43.64 CPU seconds. The saved-log replay took 5.92 CPU
seconds. The direction, scanner and expansion controls took
0.19, 0.03 and 0.02 CPU seconds. Peak resident memory in
these runs was 169,377,792 bytes. Earlier pilots include
a 27.33 CPU-second run stopped during excessive diagnostic
output. Compilation, gathering the individual projection
files and developmental checks add work. Offline only, zero
GPU or Colab use and no new candidate outcomes.

## Protocol · December 23, 2026

The [finite-weight study](gfn_discovery_byte_chunks.md) leaves
a question about unrestricted weights. Can a pair of outputs
of the staged inverse use five signed byte sums? Each output
uses the four field weights \(1,B,W,BW\), with \(B=256\).
Allow independent arbitrary field values W and V. Previous
[repeat](gfn_discovery_byte_repeat.md) and [four-sum](gfn_discovery_byte_shared.md)
bounds force three shared positions. Permit any assignment,
including independent sign flips and arbitrary constant biases.
Retain physical output scales. Test every pair of actual inverse
rows. An obstruction for all partners of even one row suffices
to rule out the one-shuffle schedule for the field.

Start with q = 1,103,626,241. If the first scan remains
affordable, expand to all six mandatory primes. Use the
[short projection](gfn_discovery_byte_projection.md) for
two rows and five sums. Enumerate all nonzero row multiplier
pairs admitting the 32 necessary small shifted coefficients.
The inverse row pairs have two, four or eight distinct
directions among their input words. Use separate exact
reductions and compare with direct reduced-field enumeration.

For each assignment, at least one of the five projected slots
contains only low terms and is determined before W,V are chosen.
If the two high pairs use disjoint slots, each pair satisfies
a translated relation between its two coordinates. Use the
projection norm and these relations to restrict W,V, then
intersect sets of raw signed coefficients exactly. If the high
pairs have common positions, test all purely low constraints
and exploit any aligned packed pairs. Preserve positive controls
and cross-check the result using a second method. Report the
surviving layouts and what they imply for the operation budget.
No claim of device or campaign savings from a support test.

Run offline with one low-priority numerical thread, no GPU,
Colab or new prime candidates. Keep the reserved outcomes sealed.

### After the first projection counts

Across the six fields the eight-direction pairs left no
projections passing the pure-low test. For all pairs the
two-overlapping-high layouts also failed it. Try Minkowski's
second theorem before the full digit join. If the first norm
is at least L, the second has fourth power at most
120 q³ / L. Use the largest centered target divided by 128
and the minimum coordinate costs to lower-bound L. The
slots where each high pair appears alone put each unknown
weight in a modular interval. Intersect the two projections'
intervals individually before testing any weight pairs.
For residual one-high-overlap cases, check the two remaining
affine constraints before testing digit compatibility. Require
a direct fallback or a larger cap on the second projection
whenever the first bound permits a longer second vector.
Use reduced controls for the templates, intersections and
digit tests, including constructed positive cases. An exact
first projection enumeration and a separate replay under
other constraints should agree before exclusion.
