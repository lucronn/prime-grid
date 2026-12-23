# Repartitioning the shared bases in the 100-million-digit search

## Protocol before testing the certificates · December 23, 2026

A [13-row score](prime_thirteen_geometry.md) is sometimes
identical for several candidates because their bases dS differ
only by d. Check whether this repetition can save direct
screening work on exactly the same test list. Compare with
the [native comparisons](gfn_family_key_reflection.md), which
use one label for a pair of fields and its multiplier d, and one
for a triple. The existing proof fixes the menu of labels.

Use the ordered list of 3,603,715 survivors at 42 bits and
its first 3,418,894 entries, the nominal campaign prefix. Keep
the original d and five distinct field indices at every rank.
No deeper results or new prize tests. Compare these layouts.

* Materialize S once and match all applicable d. Count the
  unique products, reused positions, and the work of giving
  each occurrence its result. Check whether one answer can be
  copied without knowing d.
* Allow every partition of the five fields into a pair and a
  triple. Attach d to the pair. Each candidate is free to use
  any of ten presentations, including labels absent from the
  original menu. Bound the cost by a dual packing and compare
  with the known upper bounds of 5,328 and 5,350. Include
  alternative presentations using one old and one new label.
  Aim for exact minima, or bound the remaining gap.
* Test the sensitivity to more general splits, including four
  fields on one side, repeating the entire S, and splitting
  the small multiplier between the two labels. Retain the fixed
  program of two labels per comparison. Price any residual
  gains at the linear lookup tariff and bound the best possible
  saving from a change to this stage alone.
* Start with unit loads spread equally over private occurrences
  of each existing label. Test the compulsory charges, then
  route the remaining charges preferentially to new pair labels
  with available capacity. If necessary, redistribute charges
  and verify the final assignments with integers. Cross-check
  counts on independently indexed records, test small cases
  with both redundant and compulsory labels, and require every
  capacity inequality before claiming an optimum. Use one
  low-priority host thread, no GPU or cloud. No device credit
  from counts alone.

## Result

The **exact minimum is 5,328 labels** for the planned prefix
and **5,350** for the full public list. This holds even if
each candidate can split its base into any two positive
integers and every label can be reused freely. At either
minimum there are exactly two sets of labels. The second
moves a common factor of two from every row to every column.
Both give the same comparisons up to scaling.

| List | Candidates | Distinct S | Largest group | Active rows | Active columns |
| --- | ---: | ---: | ---: | ---: | ---: |
| Prefix | 3,418,894 | 812,599 | 21 | 2,653 | 2,675 |
| Full | 3,603,715 | 815,023 | 27 | 2,675 | 2,675 |

Both lists use 61 multipliers d. Using one entry per S and one
per d needs 812,660 or 815,084 entries. The S entries are used
again at 2,606,295 and 2,788,692 additional positions respectively.
The [mixed outcomes at fixed S](prime_thirteen_predict.md#repeated-patterns-at-100-million-digits)
show why giving a single answer to every d fails. A comparison of
S against all d can dispatch a hit by multiplier. The lower bound
allows that dispatch, the comparisons and their confirmation free.

At [linear price per entry](gfn_family_key_reflection.md),
the late kernel costs 1,542.271733424 conditional T4-years,
about 1.65% of the [93,490.705158 T4-year model](gfn_family_intervals.md).
The known 22 empty rows in the prefix account for the entire
possible 6.342052 T4-year reduction (0.006784%) in this model.
Repartitioning saves zero additional entries. Timing gains from
the empty rows require device measurements. Retain the original
estimate. This bound concerns two positive integer labels whose
product equals the base as an integer. Methods with a different
computational model or a different candidate list need their own
analysis.

## What the certificate proves

A candidate has base D = dS, with S a product of five distinct
primes chosen from 58 primes larger than 810 million. The
multiplier d is even, between 458 and 638, and coprime to 3.
The [original lookup](gfn_family_key_reflection.md#which-comparisons-could-be-shared)
tests D^(2²¹) + 1. Its row and column labels are dP and T,
where P comprises two fields and T the other three. Call these
original labels native. A private record has exactly one native
presentation, even though all ten partitions are available.

| List | One native presentation | Two | Three | Four | Presentations in all |
| --- | ---: | ---: | ---: | ---: | ---: |
| Prefix | 3,112,028 | 298,210 | 8,570 | 86 | 3,734,502 |
| Full | 3,288,344 | 306,584 | 8,701 | 86 | 3,927,959 |

Every active native label occurs on a private record. The 22
empty rows occur in zero presentations of the prefix. Connecting
the two endpoints of each private record gives one connected
graph on the active labels in either case.

### Charging each possible presentation

Allow even fractional purchases xᵤ ≥ 0, with cost Σᵤ xᵤ.
For each D require Σ_{uv=D} min(xᵤ,xᵥ) ≥ 1 over unordered
positive factorizations. Every integral cover satisfies this.

Give private record e with native endpoints u,v a positive
integer hₑ. Write Hᵤ = Σ_{e incident to u} hₑ. Set

~~~text
wₑ = hₑ/Hᵤ + hₑ/Hᵥ
~~~

and give all other records weight zero. Then Σₑ wₑ is exactly
the number of active native labels. For **each** presentation
of each e, distribute wₑ between its two endpoints. If the sum
of charges on every label is at most one, the cost of any
fractional cover is at least Σₑ wₑ. Indeed, each weighted
minimum is at most the two endpoint charges times their
respective x values. Sum this inequality over all presentations
and apply the coverage requirements. The native presentation
pays the two exact summands, saturating each active endpoint.

Use B = 2⁴⁰ units per label. For private records let
W = ceil(B hₑ/Hᵤ) + ceil(B hₑ/Hᵥ). On the other nine
presentations (dP,T), use nonnegative integer preferences p,q,
zero exactly on native labels. At least one is positive.
Assign floor(Wp/(p+q)) units to the pair and the remaining
units to the triple. These integer bounds suffice for actual
charges totaling Bwₑ by scaling both down by Bwₑ/W. Use
the exact shares on the native presentation, with the separate
ceilings serving as bounds.

| List | ΣW | Peak new pair | Peak new triple | Capacity B |
| --- | ---: | ---: | ---: | ---: |
| Prefix | 5,858,197,955,902,411 | 1,093,465,475,098 | 1,033,791,363,549 | 1,099,511,627,776 |
| Full | 5,882,387,211,890,461 | 1,092,455,413,133 | 1,040,794,737,295 | 1,099,511,627,776 |

### Where the weights came from

With equal weights at each native vertex, compulsory charges
alone overloaded 16 new pairs on the prefix. Sending all
flexible charges to pairs overloaded 18,415 and 18,354 pairs
respectively. Sending the excess proportionally to triples
left about 2,004 and 2,135 units of capacity short on that
side, in units of whole labels.

The [generator](gfn_family_repartition.cpp) assigns each
nonnative label a price at least one and preference equal to
its reciprocal. For each private record take the fourth root
of the product of the nine sums of endpoint preferences.
This downweights records with expensive alternative endpoints.
Normalize the weights at each native label before computing
loads. Adjust log prices by .42 log(max(.001,load)/.88) plus
.72 of the previous adjustment, resetting momentum at the
minimum price. The first peak below .997 came at steps 13
and 15, counting from zero. Round weights and preferences
after multiplying by 2²⁴. Positive values have a floor of one.
Only the integer replay certifies feasibility.

### Every positive integer split

Unique factorization distinguishes the field set on a label
from its small multiplier. The smaller field count on one
side is zero, one or two.

* For zero or one, assign the entire charge to the side with
  five or four fields. Each such label can appear at most once
  per record. Sum W over every private record containing that
  field set, ignoring its multiplier. The peaks below are
  strictly less than B.
* For two, write each presentation as (aP,bT), ab = d. For b = 1
  use the original certificate. For b = 2 copy it, since every
  d is even. These pair multipliers lie in disjoint intervals
  [458,638] and [229,319]. There is no b = 3. For b ≥ 4 we have
  a ≤ 159, so these labels are disjoint from both copies.

For each remaining a choose the least b ≥ 4 with ab in the
multiplier list. For this preferred b send 15/16 of the exact
old pair charge to (a,P), otherwise zero. Each pair begins
with at most 15B/16 since only one d contributes initially.
Give the rest to the triple.

For fixed d,T let A sum W over the records containing T with
multiplier d. Let C sum the original upper charges to T over
the corresponding splits, including its native ceiling where
applicable. If σ was an exact old triple charge in units, a
preferred split's residual is (Bwₑ + 15σ)/16. Thus an integer
upper bound R for each new triple (b,T) is the sum over d
divisible by b of

~~~text
A − floor(15(A−C)/16)    if b is preferred for d/b
A                         otherwise.
~~~

Whenever R exceeds K = B − B/1024, return the fraction
(R−K)/R of every actual residual at this triple to its own
pair. This leaves the total triple charge at most K. Each
return is bounded by ceil(W(R−K)/R). Adding those upper
bounds separately at each (a,P) costs less than B/16.

| Quantity | Prefix | Full |
| --- | ---: | ---: |
| Largest four-field sum | 770,488,202,455 | 714,751,158,376 |
| Largest five-field sum | 92,406,699,563 | 54,219,206,316 |
| Largest R | 1,379,679,381,197 | 1,388,525,527,093 |
| Triples over K before returns | 330 | 414 |
| Returned terms | 349,996 | 464,354 |
| Largest extra pair sum | 14,188,733,287 | 14,459,851,954 |
| Available B/16 | 68,719,476,736 | 68,719,476,736 |

The [independent replay](gfn_family_repartition_check.py)
also added every return to 15/16 of the rounded upper pair
total for that same label. The largest resulting fractions
of capacity were .939467 and .939795. It checked all 215
remaining triple scales and 95 small pair scales.

### Exactly two minimizing label sets

Every label outside the two active native copies has strict
slack. At equality such labels must have x = 0. A private
edge then has just its two copies available. Hence each
vertex must satisfy xᵥ₁ + xᵥ₂ ≥ 1, with equality everywhere
by the total cost. If two adjacent vertices have first-copy
weights s and t, their shared coverage is

~~~text
min(s,t) + min(1−s,1−t) = 1 − |s−t|.
~~~

Thus s = t. Connectivity forces a single common value on
the graph. Any such mixture covers the multiply presented
records too. The integral endpoints choose all first copies
or all second copies. Assignments to records with several
presentations can still vary.

As a small check, enumerate all subsets of the union of the
positive divisors up to the first size for which pair products
cover the targets. The sets {6,10,15}, {30030,39270} and
{30,42,66} have minima 3, 3 and 4 with 1, 32 and 4 minimizing
sets respectively. In the first case the three native products
with common label 1 can be replaced by {2,3,5}. Counting
private presentations alone would give the wrong answer.

## Reproduction

Use the [run13 function](prime_thirteen_survival.md#reproduction)
with an empty temporary directory. Each [ordered record](gfn_family_repartition_inputs.py)
contains d followed by the five increasing field indices as
little-endian uint16. Each certificate stores uint32 preferences
in colex order for the 61 pair blocks then the triples, followed
by one uint32 weight per record. C++ uses 128-bit products before
division. Python uses different indexing, split integer quotients
and arbitrary precision for the returns. It reconstructs first
owners from the ten presentations, checks the record and owner
hashes and verifies connectivity by traversing the bipartite grid.

~~~sh
my_tmp=$(mktemp -d)
run13 gfn_family_repartition_inputs.py "$my_tmp/rows.bin"
rtk proxy nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra -Werror gfn_family_repartition.cpp -o "$my_tmp/check"
rtk proxy /usr/bin/time -l nice -n 19 "$my_tmp/check" "$my_tmp/rows.axes" "$my_tmp/rows.bin" "$my_tmp"
run13 gfn_family_repartition_check.py "$my_tmp/rows.bin" --certificates "$my_tmp"
~~~

Omit `--certificates` for the equal-weight diagnostic.
SHA-256 values from this run follow. Floating-point proposal
differences can change a certificate. The replay checks the
actual inequalities.

* Prefix records `1caa66d8d5b3ec2727d1d38b290efcb8a1863df25da0f91231cfcf1a6975084c`
* Full records `7c6f842d7df90e9a85b52c13fb00b14f83c5429354f71f489bda2cff817a309f`
* Full owners `549197ac2cb4168e067531d3a58cd11f990bc6b5581ecf2963b9418248ca378b`
* Prefix certificate `abefb8dbc71baa061215a9dbff9cfe2b4dc5e1b5eb714c39a7eab3848af7ce30`
* Full certificate `d19cb235fdf9b3fd449fed2c2947d97dda345bd60104c6230d400e9763acf636`

The combined export reproduced the original files byte for
byte in 9.00 M4 CPU seconds (9.33 elapsed). The final generator and
independent verifier took 7.70 and 7.33 CPU seconds, 7.79 and
7.70 elapsed, with peak resident memory 306,577,408 and
475,480,064 bytes. These are low-priority host measurements.
No GPU, Colab or screening past the published 42-bit list.
