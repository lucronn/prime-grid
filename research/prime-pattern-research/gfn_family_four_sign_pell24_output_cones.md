# Thirteen settings use the same two pivots

In the five-row output stage, no pair of pivots gets the product
count down from 30 to 22. There are **632** settings with three
four-product rows where two of those rows share a pivot. Of these,
13 reach 23 products using just two pivots. All 13 need the same
pair, 2105 and 2102. The count includes multiples of nine primitive
settings. [Explore all 195 combinations](https://lucronn.github.io/prime-grid/pell/#pivots)

We count wide multiplications in one conversion. Each setting
assigns six positive integer multipliers at offsets
$(2105,2102,2097,2090,2084,2081)$. Each of the five destination
rows can use one of the selected pivots. The row cost includes
its weighted head and weighted tail words. We charge for preparing
the pivots and the words separately in the operation bound below.
The [uniform guard](gfn_family_four_sign_pell24_output_global.md#full-envelope)
allows at most 2,615 for the sum of the six multipliers. Grant
this full budget even when an actual input would leave less.

| Choice within the 632 | 23 products | 24 | 25 | 26 |
| --- | ---: | ---: | ---: | ---: |
| One pivot | 0 | 0 | 159 | 473 |
| Best pair of pivots | 13 | 619 | 0 | 0 |
| Independent pivot for each row | 33 | 599 | 0 | 0 |

In the first setting $(285,348,729,60,68,33)$ the five rows cost
$(4,4,6,4,5)$. Replace 2105 by 2097. Only row 2015 changes, from
four to five. Across all 13 settings and their 14 alternative
pairs this is the **only** total of 24. Seven swaps bring the
total all the way back to 30. [Reproduce the one-product change](https://lucronn.github.io/prime-grid/pell/#pivots-1-2102-2097)

## Protocol before counting projected points · December 24, 2026

Use the [earlier signed model](gfn_family_four_sign_pell24_output_join.md) and grant the full
output sum of 2,615. To save nine products without any rows of length
three, four of the five fields must each admit a four-product row.
Ten cuts require all five. With the input stage's new bound and a
materialized weighted level these are the remaining cases for the
fixed-transform elapsed comparison. Allow all pivots, arbitrary field
weights and overlapping short words. Retain the earlier exact
exclusion for at least two disjoint four-product rows. Use a single
low-priority local thread for short experiments.

Investigate rational lifts of the two tail relations with fixed head.
If rational, an axis in the three-space allows its slot and the pivot
to vary freely. Enumerate the projected four-slot cone by its two
nonnegative boundary rays. Join two different rows by their common
slot values and check any remaining fields by an independent full rank
test. For no-axis rows require the private parts of the normalized
tail denominators to divide the corresponding scales up to the small
coefficients of the projected normal. Bound every shifted-head or
nonrational exception separately before excluding a class. Require
a replay from original field cofactors for every candidate improvement
and charge preparation, rounding and arithmetic controls before
attributing a campaign saving.

## No four destinations pass simultaneously

No positive scale setting of sum at most 2,615 has four output
destinations admitting four or fewer products each. Combine this
with the [three-product row exclusion](gfn_family_four_sign_pell24_output_join.md#a-three-product-row-anywhere).
With no three-product row, at most three destinations save two
and the others save at most one. Thus even with all overlaps the
output needs at least **22 products**, one away from the demonstrated
23. The proof below does not need to omit settings selected by the
earlier disjoint-row test.

The [four-product rank test](gfn_family_four_sign_pell24_output_join.md#two-simultaneous-equations)
extends two-word tails to three by adding coordinate units. Thus it
suffices to take one witnessing three-space per required destination.
Write the two rational equations after clearing denominators and
saturating the lattice of normals. Use the following letters only in
this enumeration.

* X has nonzero integer right sides, including pure wraps and signed
  leading shifts. Count the case if at least one right side is nonzero.
* A has zero right sides and its rational three-space contains an axis.
* N has zero right sides and its rational three-space contains no axis.

A shift at an axis contributes nothing in the equations, so assign it
to A. A row can have several different witnesses. Choose one witness
independently for each of four rows. Of the $5\cdot3^4=405$ ordered
assignments by field, the following five cases partition all of them.

| Case, in order | Assignments | Result |
| --- | ---: | --- |
| At least two X | 165 | 44 distinct settings, none with a third row |
| One X and at least two N | 80 | No compatible pair of N |
| Four N | 5 | Zero |
| One A and three N | 20 | Zero |
| Remaining cases, at least two A | 135 | Zero |

### Exceptional rows

The [saturated equation table](gfn_family_four_sign_pell24_output_rational.md)
handles every nonzero intercept and lists the exact signs, bounds
and wrap controls. The [exception join](gfn_family_four_sign_pell24_output_exception.cpp)
works on 47,947,526 distinct projections labeled by field and pivot.
For two exceptional rows compare all slots retained by both. Distinct
pivots share four known slots, equal pivots share five. A hash on
three common slots reduces work, with a full exact check after each
hit. A second implementation uses the raw signed stream, a different
hash on the known coordinates and an unfiltered normal table.
Both find the same 44 settings. Each specifies every slot. The
original-cofactor rank replay at all pivots gives 37 costing 26, six
costing 25 and one costing 24. Every setting has exactly two
destinations costing at most four.

For each X row the pivot multiplier remains free. At least two other
destinations must permit the N divisibility conditions for 883,658
projections to need further testing. Solve the two normal equations
for the unknown multiplier in each remaining N destination and
require a common completion. This also tests cases where a row uses
the same pivot and therefore permits every completion. None passes.

### Rational rows without an axis

For one fixed pivot, reduce $(t_i-t_h)/(t_i-P)$ to lowest terms with
denominator $d_i$. Take $d_h=1$. Put
$D_i=d_i/\gcd(d_i,\operatorname{lcm}_{j\ne i} d_j)$.
Since the three-space lacks axes, each coordinate occurs in some
nonzero row of the matrix of complementary minors. After primitive
reduction each such normal has entries of magnitude at most four,
as checked over all four-slot projections. Hence $D_i$ divides the
product of a coefficient of magnitude 1 through 4 and $\lambda_i$.
A necessary step on that coordinate is $D_i/\gcd(D_i,12)$.

[Merge the steps](gfn_family_four_sign_pell24_output_pressure.py) by coordinatewise lcm,
retaining divisibility-minimal vectors. All original pivot assignments
are checked for coverage. For four N there are 82 masks covering
78,558,185 completions with multiplicity. The [exact intersection](gfn_family_four_sign_pell24_output_pressure.cpp)
uses 2,340,951 projections with one unspecified multiplier and checks
the 26,080 axis-free spaces. It finds zero. A test with all five
unscaled tail weights equal to $-24$ exercises all six omitted slots.

### Rational rows with an axis

Drop an axis and the pivot. The four remaining coordinates lie on
a plane spanned by two projected words. Conversely the plane extends
by inserting zeroes at the omitted tail slot and adjoining its unit.
Reflecting coordinates independently preserves allowed words. Thus
work on positive vectors of the absolute weights. Each ray on the
boundary of the positive cone has a zero coordinate, so all boundary
rays are obtained by cancelling one column of the two words.
The [plane generator](gfn_family_four_sign_pell24_output_cones.py) finds 145 distinct positive
planes. When another axis is present omit only the lower-index
free tail. The other is one of the four coordinates and ranges over
all allowable positive values.

Scale each ray coordinate by $(t_i-P)/|t_i-t_h|$ and make the ray
primitive. For resulting rays u,v and gcd g of two-column minors,
the positive integer points are $(xu+yv)/g$ with positive x,y and
$y=cx\bmod g$, since $u=-cv\bmod g$. Reserve one unit for each
free coordinate. [Enumerating the cones](gfn_family_four_sign_pell24_output_cones.cpp) gives
10,609,321 projections and 10,512,317 after merging identical known
values with the same free slots and collecting their field labels.
With one A intersect the 211 triple masks of the other three N rows,
vary the larger step of the two missing slots first, and apply the
projected rank test for all completions of the last. This check
permits modular hits in the other rows too, which is conservative.
There are 30,966 passing projections, 114,947 intervals and
2,302,170 potential completions with multiplicity. No setting
survives all three remaining destinations.

For two A rows join the projections on every shared coordinate
and enforce the sum guard. The counts below include multiplicity.

| Free slots after joining | Joined pairs | Completions |
| ---: | ---: | ---: |
| 2 | 64 | 56,560,978 |
| 1 | 115,061 | 95,687,413 |
| 0 | 35,625,435 | 35,625,435 |

If any two chosen A omission pairs intersect, restore all but one
unknown value directly and use the [projected join](gfn_family_four_sign_pell24_output_join.cpp)
to check all other destinations at all pivots for every completion.
If all pairs are disjoint, consider the first two. A further N must
pass a marked pivot test. If there is no further N, the earlier
two-X case leaves at least a third A. Three pairwise disjoint
omission pairs partition six positions, so the only possible third
pair is their complement. A bit filter marks every key in that
bucket and a positive hit requires the complete key by binary search.
Across the zero-free-slot joins there are six complementary hits,
5,475,169 marked pivot probes, 326 passing probes and 372 full
replays including cases already carrying at least three field labels.
No four-field setting survives.

## Protocol for the tighter CPU budget

The input bridge has [credit at most 96](gfn_family_four_sign_pell24_output_bridge_triple.md#cost-implication)
and the output saves at most eight products. This caps elapsed credit
at 306/2,475.990955 = 12.358688%, below the fixed-transform threshold
of 12.414%. The 11.952% CPU threshold can still be reached at eight
cuts only if the narrow count is at most twelve. Since the explicit
level and taps require at least eight joins and the final extraction
requires two shifts, at most two different pivots are affordable.

Eight cuts require three rows of length four and two of length five.
Two of the four-product rows must therefore have a common pivot.
Before testing those pairs, require a complete census of X with
any homogeneous row, A with A or N, and two N at that same pivot.
Keep the common pivot multiplier free. Check any third four-product
destination on the entire interval. Require both other rows to save
at least one product while sharing the same two pivots. Recheck all
positive results using the independent rank implementation and
the original cofactors, then count preparation.

## All pairs sharing a pivot

For a fixed pivot $h$, keep $\lambda_h$ unspecified. The other five
coordinates completely determine the cost of any row at that pivot.
In each row choose one four-product witness as above. Two X with
the same pivot were excluded by the exceptional-row join. This
leaves X with a homogeneous witness, A with a homogeneous witness,
and N with N.

For the first two tests write $C_i$ for column $i$ of the two
homogeneous equations after clearing denominators. Let $g$ be the
positive gcd of all two-column minors and $g_i$ the gcd when
column $i$ is omitted. Taking determinants of $\sum_k C_k\lambda_k=0$
against all $C_j$ with $j\ne i$ gives $g_i\mid g\lambda_i$.
If $g_i=0$, a nonzero minor through $i$ forces $\lambda_i=0$.
Otherwise the necessary step is $g_i/g$. Drop steps whose sum is
already too large, and delete any step vector divisible componentwise
by a retained vector. The [divisibility table](gfn_family_four_sign_pell24_output_demands.hpp)
leaves between eight and 31 masks per field and pivot. An unspecified
slot passes every divisibility check. A possible match still needs
the exact modular equations.

* [X with a homogeneous row](gfn_family_four_sign_pell24_output_same_x.cpp)
  tested 191,790,104 other fields. Of 196,343 passing the marks,
  77 matched. Reverse-slot direct checks covered all matches and
  all five fields on 9,583 sampled projections.
* [A with a homogeneous row](gfn_family_four_sign_pell24_output_cones.cpp)
  tested the 10,609,321 projections before merging, preserving the
  identities of the pivot and the free axis. The marks left
  2,482,087 field checks. Solve for the axis while reserving one
  unit for the pivot. This yielded 72 whole intervals and 154,911
  matches including repetitions, with 90,787 distinct projections.
  The modular replay can also pick up an X that passes the marks.
* [N with N](gfn_family_four_sign_pell24_output_same_n.cpp) takes the
  coordinatewise lcm of the necessary steps for two N at fixed
  pivots. Reserve one slot for restoration, fix two others and
  solve the first normal equation in the last two by a linear
  congruence. For each common point intersect all positive integral
  choices allowed by the two sets of second equations. The 69,683
  slices cover 423,736,967 projected tuples and give 8,356 matches.
  Exchanging the restored slot and reversing the fields covers
  1,861,678,907 projections and returns the same sorted rows.

Merging the three files by the five values and position of the
missing pivot leaves 98,734 distinct partial settings from 99,220
records. Recheck both claimed fields directly. These partial
settings cover 80,378,219 positive completions counted with pivot
labels. For each remaining field try each of the six pivots.
Use both normal equations with a common head, solving directly
for the missing multiplier when it occurs. If the multiplier is
absent, propagate any success to its entire interval. There were
no whole intervals in this last join.

Two implementations of the completion step give identical sorted
files of 632 settings. One generates the normal table in C++ with
a fixed-point rejection filter. The other uses the Python table,
reordered slots, original field cofactors and explicit shifts.
They share the partial settings. The [independent rank code](gfn_family_four_sign_pell24_output_shared.cpp)
then recovers all 18,960 row costs at fixed pivots. It solves for
the weights of every chosen representation and substitutes them in
the original cofactor equations.

The [panel check](gfn_family_four_sign_pell24_output_pivots.py) verifies
1,900 fours, 3,967 fives and 13,093 sixes. Every setting has just
one pair that covers all three four-product destinations. In 464
cases that pair is 2105 and 2102. The 13 totals of 23 occur in
that subset. As a positive control, the earlier 336 settings with
two disjoint four-product rows include 254 with a shared pivot.
The intersection is exactly those 254 with identical row tables.
The 44 settings from the exceptional pair test have two four-product
rows each and zero intersection.

## The input profile with one two-product row

The [input census](gfn_family_four_sign_pell24_output_bridge_triple.md#the-input-optimum-is-22-or-23)
left two possible profiles at cost 22. The
[single-row test](gfn_family_four_sign_pell24_output_bridge_single.cpp)
rules out $(2,4,4,4,4,4)$. It visits 1,058,794 occurrences on
the positive two-word planes and keeps 709,074 primitive occurrences.
It tests each remaining row against the full signed normal catalog
for four products. Clear denominators in $\kappa_i/(t-P_i)$ and
divide by the gcd. The common divisor is invertible in the field.
A normal's dot product must be an integer multiple of the field
modulus. Include every nonnegative multiple within the coordinate
bounds since negation covers negative multiples. At each slot
the gcd of the remaining weights gives a congruence for its normal
entry. Test the complete signed normal for catalog membership up to
coordinate signs.

The setting $(192,595,265,435,460)$ with the short row at 2102
reached the 2097 test and failed there. For a modular control
$(969,23,41,75,80)$ at 2084 has weight gcd three. Before dividing
the gcd, $(15,-6,12,30,2)$ gives three times the modulus while
no zero sum works. Sampling before rejection gave 846 direct
cofactor comparisons, all agreeing, with 229 positives. The only
remaining input profile at 22 is $(3,3,4,4,4,4)$ up to permutation.

## Operation bound

Let $B$ count input products, $E$ count output cuts from 30, $u$
count distinct explicitly materialized pivot choices, and $N$
count output narrow operations. The two shortest input lengths
$r,s$ require at least $10-r-s$ input joins. At $B=22$ the
sorted lengths give $r+s\le6$, at 23 at most seven and at 24
or above at most $B/3$. Thus the credit $16(30-B)-8(10-r-s)$
is at most 96. For $6\le E\le8$ some row saves two products,
so the [joint preparation bound](gfn_family_four_sign_pell24_output_join.md#joint-preparation-and-operation-price)
charges at least eight joins in addition to $u$ pivots and two
signed extraction shifts. In the signed model with an explicit
level, a separate bridge and fixed transform cost the credit is at
most

$$
96+15(7+E)-7.5(N-9)
$$

out of 2,475.990955 wide product equivalents per 16 updates.
For $E=8$, a schedule at $N\le12$ could use at most two pivots.
The repeated-pivot census excludes it. Thus $N\ge13$ there.
For $E=7$ use $N\ge11$. Both give the same ceiling, **291**
equivalents or **11.752870%**. Lower scores give smaller ceilings.
This falls below both the 11.952% CPU and the 12.414% elapsed
diagnostics. The maximum is an upper bound under the stated prices.
The unrestricted three-or-more-pivot question at 22 products
remains open.

Retire further searches over the multipliers alone for beating
these two diagnostics. A different implementation would need to
change the preparation or transform cost. A useful next test is
to derive the cost of computing the level inside an existing
transform with a matched scalar implementation and both signed
extractions accounted for. Credit **0%** additional discovery
savings and **1×** until a matched end-to-end test succeeds.

## Reproduction

Use Python 3.12 or later, a C++17 compiler with 128-bit integers
and assertions enabled. Run from this research directory. The
[prior join](gfn_family_four_sign_pell24_output_join.md#reproduction-and-implications)
has separate checks for the earlier three-product exclusion.

~~~sh
set -eu
stem=gfn_family_four_sign_pell24_output
work=$(mktemp -d)
for part in bridge_single cones exception global join pressure same_n same_x shared
do
  nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra "${stem}_$part.cpp" -o "$work/$part"
done
nice -n 19 clang++ -O3 -std=c++17 -DPELL_EXCEPTION_REPLAY "${stem}_exception.cpp" -o "$work/replay"
nice -n 19 python3.12 -B "${stem}_spaces.py" --table > "$work/table"
nice -n 19 python3.12 -B "${stem}_pressure.py" > "$work/quad"
nice -n 19 python3.12 -B "${stem}_cones.py" > "$work/cones.in"
nice -n 19 python3.12 -B "${stem}_rational.py" --table > "$work/classes"
nice -n 19 "$work/bridge_single" > "$work/input"
test ! -s "$work/input"
nice -n 19 "$work/exception" --both "$work/table" < "$work/classes" > "$work/xx"
nice -n 19 "$work/replay" --both "$work/table" < "$work/classes" > "$work/xx2"
cmp "$work/xx" "$work/xx2"
nice -n 19 "$work/cones" --finish < "$work/xx" > "$work/four"
nice -n 19 "$work/pressure" "$work/table" < "$work/quad" >> "$work/four"
nice -n 19 "$work/cones" < "$work/cones.in" >> "$work/four"
test ! -s "$work/four"
nice -n 19 "$work/same_x" < "$work/classes" > "$work/x"
nice -n 19 "$work/same_n" "$work/table" > "$work/n"
nice -n 19 "$work/same_n" "$work/table" --control > "$work/n2"
cmp "$work/n" "$work/n2"
nice -n 19 "$work/cones" --same < "$work/cones.in" > "$work/a"
cat "$work/x" "$work/n" "$work/a" > "$work/seeds"
nice -n 19 "$work/cones" --third < "$work/seeds" > "$work/third"
nice -n 19 "$work/cones" --third "$work/table" < "$work/seeds" > "$work/third2"
cmp "$work/third" "$work/third2"
nice -n 19 "$work/global" --pairs > "$work/components"
nice -n 19 "$work/join" --pairs < "$work/components" > "$work/disjoint"
cut -d ' ' -f 1-6 "$work/xx" > "$work/two"
for part in third disjoint two
do
  nice -n 19 "$work/shared" --pivots < "$work/$part" > "$work/$part.costs"
done
nice -n 19 python3.12 -B "${stem}_pivots.py" "$work/third.costs" --controls "$work/disjoint.costs" "$work/two.costs"
~~~

Selected runs on a low-priority M4 thread are below. The times
are for the computations and builds specified in each row. They
exclude earlier exploration, other stages and browser checks.

| Run | CPU seconds | Elapsed seconds |
| --- | ---: | ---: |
| Exceptional join and independent replay, prebuilt | 36.30 | 37.43 |
| N pairs, including alternate slot, sanitizer and builds | 11.45 | 11.92 |
| X pairs and both third-field solvers, including builds | 14.75 | 15.27 |
| All three cofactor panels including build | 6.67 | 6.95 |
| Regenerate cones, run four-field checks for A and XX, A pair scan, panel checker and input single-row build and run | 17.89 | 20.25 |

Peak resident memory was about 242 MB in the exceptional join.
No GPU, Colab or candidate primality tests were needed.
