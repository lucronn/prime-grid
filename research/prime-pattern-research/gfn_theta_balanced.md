# A balanced rectangular query tree at the position budget

## Protocol before the visit optimization · December 21, 2026

For the [unweighted rectangle](gfn_theta_rectangle_arms.md)
take uniform subsets of **exactly 1,383** elements on each
axis. Use the three arms \(A\times Y,\ A^c\times B,\
A^c\times B^c\) with the third implicit. The [capacity
calculation](gfn_theta_compact_tree.md) allows 22 calls to
locate a mark in an odd \(1383\times2766\) rectangle and
21 in each odd \(1383\times1383\). Check if one can also
bound the *sum* of the sizes of every actual query including
root probes by \(2766^2-1\) in 23 calls. This counts
revisits in full. A path may visit individual cells more
than once. The stronger no-repetition requirement conflicts
with locating a single positive inside a large first reply.
Test this conflict explicitly.

* Check the exact hypergeometric parity law for uniform
  half subsets. For odd half-size m predict minimal probability
  \((1-1/(2m-1))/2\) for \(m\ge3\) on nonzero inputs.
  Check all subsets at m = 1,3,5,7 and all support weights
  at m = 1,383. Include even m failures. For pairs of
  half subsets check every 4 by 4 Boolean matrix and
  the rectangular lower bound over all three by six
  matrices or an equivalent exhaustive rank calculation.
  Test the actual equal arms on a 6 by 6 grid through
  four marked positions and include the full support.
  Require a failure of treating balanced bits as independent.
* Seek an explicit three-way descent, verified by a
  separate walk over the schedule. Optimize excess work
  over the number of positions less one. Test the exact
  lower bound by an all-zero path with one possible hidden
  mark. Check the adaptive cost recurrence by exhaustive
  singleton positions on every small subrectangle through
  dimensions eight. Use a bounded search to find a witness
  on the physical square, stopping once the lower bound is
  attained. Keep the calculation small by reusing the two
  balanced shorter arms. Report the exact maximum cost
  separately if optimal work cannot be attained.
* Reprice the .99 and nominal scores with exactly balanced
  masks, independent of all labels. Charge both random
  permutations at bounded attempts, full false-mark risk,
  the earlier two proof and replay schedules and all
  setup costs. Require the .99 score above .500087571661
  with the earlier expected-count interval. Compare with
  ordinary axis splitting and the known first-strike count.
  No speedup credit without a way to obtain each rectangle
  reply. No new labels, GPU or cloud jobs.

### Additional controls before pricing

Also draw a uniform transpose and compute separately the
worst detection probability for a pair of marks on one
axis and on different axes. Use the [third moment
bound](gfn_theta_compact_mass.md#charging-the-missing-mass)
to price the weaker uniform guarantee from four upwards.
If the optimized schedule exceeds the visit target by
at most 1,383, remove the last column of the first
arm only, in permuted coordinates, and count every
prime in the removed strip as a failure. Predict the
.99 net still clears the target even with the simple
uniform guarantee. Check by exact fractions. Independently
walk the resulting restricted schedule, counting repeated
touches but no zero padding. Check if the omitted strip
can be shortened for the same budget. The original
7,650,756 positions define the comparison, including
known early zeros. A probabilistic omission must never
be classified as a proved exclusion.

### Independent interleaving check

A [four-piece construction](gfn_theta_nonstrip.md) proposed
during the computation changes the allowed partition.
Cross-check it separately using the original strip solver
below its first split. Also count ordered pair separations
on its complete all-even path with the same fair transpose.
Require the 23-reply and area-minus-one bounds on the full
set and a strict improvement in the pair term. Keep the
earlier strip class optimum and deletion sensitivity as
controls. The measurements of visits count outputs only
through the assumed rectangle access model.

## Half subsets and detection

Write \(n=2m=2766\). For a fixed support of weight k
and a uniform m-subset of its n coordinates, let \(C_k\)
denote the expectation of minus one raised to the
intersection size. By exchanging the roles of the two
sets the signed numerator is the coefficient of \(z^k\)
in \((1-z)^m(1+z)^m=(1-z^2)^m\). Thus
\[
 C_{2j+1}=0,\qquad C_{2j}=(-1)^j\binom mj/\binom{2m}{2j}.
\]
The ratio of successive absolute even terms is
\((2j+1)/(2m-2j-1)\). For odd m at least three, the last
bias is minus one, and the greatest positive bias among
nonzero weights is \(1/(n-1)\), attained at \(n-2\).
At even m, weight n always gives even intersection.
At m equal to one the least odd probability is one half.

For a nonzero Boolean matrix take a fixed nonzero row.
A uniform half of its columns has odd intersection with
probability at least \((m-1)/(n-1)\). Whenever the vector
of row parities is nonzero, an independent uniform half
of the rows sees an odd count with at least that same
probability. This proves
\[
 c=((m-1)/(n-1))^2=.249819200873747\ldots
\]
for the last arm, with no upper support cutoff. The
three arms together recover every odd total. For two
marks the chance of separating different indices on
one axis is \(d=m/(n-1)\). On a shared axis one
orientation succeeds with probability d and the other
with \(d/2\) since the common coordinate must miss the
first arm. On distinct axes the first cut alone gives
d. Therefore with a fair transpose the two-mark floor
is \(a=3d/4=.375135623869801\ldots\).

## Exact cost for the original cuts

If a policy must recover every singleton in an \(x\times y\)
rectangle, at most one possible position can escape all
probes on the all-even path. This forces at least \(xy-1\)
position visits including multiplicity. A policy never
revisiting any cell could ask only singletons on that
path. An odd response to a larger query would leave at
least two singletons producing identical future replies.
The direct check on eight positions considered every
nonempty first set and all disjoint follow-ups. In the
full rectangle 23 such queries would be insufficient.
These bounds refer to arbitrary singleton positions.
The measured early zeros restrict the physical support.

In the original two- or three-piece grammar, achieving
the visit lower bound requires at least
\(\lceil\log_2 x\rceil+\lceil\log_2 y\rceil\) calls.
Indeed, a first queried piece of area s can itself
require \(s-1\) further visits, so \(2s\le xy\).
After that piece is removed the next query can use
at most half the remainder by the same argument. The
unqueried last strip has the full height and at least
half the original width for two pieces or one quarter
for three. This last child inherits zero excess. Along
these last choices the sum of the two rounded logarithms
can drop by at most the number of paid replies. At a
singleton it is zero. Conversely ordinary smaller-half
axis splits achieve the bound at that depth.

Allow e excess visits and d replies on area \(uv\).
Check feasibility using the [exact depth tables](gfn_theta_compact_tree.md).
In either orientation a binary cut leaving width r
allows child excesses \(e+u(2r-v),e\). A three-way
cut of the first strip of width b at height a has
child excess allowances
\[
 e+uv-2ab,\qquad e+u(v-b)-(u-a)b,\qquad e.
\]
These follow by charging every query through the
retained piece and its own minimum visits. All must
be nonnegative. In particular \(4ub\le3(uv+e)\).
Intersect the resulting bounds with the appropriate
capacities at depth \(d-1\) or \(d-2\). Every split
that survives is checked recursively. If \(uv+e\ge2^d\)
any feasible depth certificate fits, since the next
query has size at most \(2^{d-1}\) and the successive
capacities sum to at most \(2^d-1\). The
[checker](gfn_theta_balanced.py) memoizes these decisions
and verifies the chosen rectangles in a separate walk.

At \(1383^2\) with depth 21, **654 fails and 655 succeeds**.
The first arm at depth 22 can be split in two equal squares.
The other two arms are already squares with depth 21.
The last arm forces the 655 penalty under these fixed
outer cuts and this grammar. Omitting one column from the
first arm alone saves 1,383 visits on every path before
any further reduction by restriction. This is the smallest
positive deletion of a full line of that arm. The last
square of the first arm then has one padded column, all
absent labels read as zero. The total is compared to
the original position budget.

| Schedule | Calls | Included | Maximum visits |
| --- | ---: | ---: | ---: |
| Ordinary binary splitting | 24 | 7,650,756 | 7,650,755 |
| Two or three pieces | 23 | 7,650,756 | 7,651,410 |
| Same cuts, one omitted column | 23 | 7,649,373 | 7,650,027 |
| Interleaved four pieces | 23 | 7,650,756 | 7,650,755 |

## Complete interleaved schedule

The [independent construction](gfn_theta_nonstrip.md#all-cells-retained-at-both-lower-bounds)
cuts columns into 871 and 512 and queries the two tops
before the wide bottom. The narrow bottom is inferred.
With widths and heights \((871,1097),(512,871),(871,286),
(512,512)\), the four child depths are 20, 19, 18, 18.
Using the strip solver inside each block, the four
branch maxima including the paid probes are 1,912,686,
1,847,390, 1,899,660 and **1,912,688** visits.
The separate explicit cuts in the other implementation
also attain the lower bound. Their 512-square fallback
bisects width down to one before height. Use that
order for the following pair counts.

On the all-even path, count the 23 disjoint queries and
the last singleton as a partition. A pair in distinct
pieces always gives a successful descent at its first
odd reply. A pair in one piece fails. For a pair in a
common row sum \(wh(w-1)\) over the pieces and divide
by \(n^2(n-1)\) for collision. Reverse the axes for a
common column. With both coordinates distinct use
\(wh(w-1)(h-1)\) and denominator \(n^2(n-1)^2\).
The [independent enumeration](gfn_theta_nonstrip.md)
and direct size sums agree on the three separation
probabilities
\[
 141714011/251837385,\quad 524488829/1762861695,\quad
 9756796147526/14622937760025.
\]
With transpose the minimum becomes
\(a_*=758243453/1762861695=.430120783241591\ldots\).

## Conditional price and checks

Use the [same 32-bit mean, signed gates and independent
terminals](gfn_theta_rectangle_arms.md#matched-thresholds)
with expected count also at most 1.2. The lower bounds
for any and odd prime count are G and P there. With
the [third factorial moment](gfn_theta_compact_mass.md#charging-the-missing-mass)
\(H_3=1.2^3/(1-4U)\), \(U=.000154190\), charge every
count at least four at most \(H_3/24\) in probability.
The net floor at pair coefficient b is
\[
 P+b(G-P)-(b-c)H_3/24-B,
 \quad B=.0040042001+6664809\cdot1.919270195\,10^{-11}
           +(n(n+1)-2)2^{-128}.
\]
Here \(b=c,a,a_*\) in order of increasing use of pair
information. B covers execution, all possible square
false marks and two bounded Fisher–Yates permutations.
Each draw rejects above the last complete multiple of
its range in one 128-bit word. The transpose uses one
independent bit. Even under arbitrary dependence between
prime labels, the prescribed random deletion costs at
most \(1.2m/n^2=.000216919739697\) rounded up by symmetry
and a union bound. A lost prime earns zero credit.

| Detection used | Nominal | .99 density |
| --- | ---: | ---: |
| Uniform bound c | .502112166001 | .500311394213 |
| Uniform with deletion | .501895246261 | .500094474473 |
| Three-arm pair bound | .522090759369 | .519978274657 |
| Three-arm pair bound with deletion | .521873839630 | .519761354917 |
| Full path, all cells | .530856778333 | .528607523160 |

Floors round down using rational exponential enclosures.
The two fixed charges including setup, masks, retries,
base-three proof and separate replay round up to
5,193,105.156 and 5,482,862.615 seconds. Denote other
setup by S, the fixed part of a reply by Q and its
marginal price per queried cell by V. The slower scenario
requires \(S+23Q+7650755V\le26074737.385\) seconds for
one year. The two scenarios permit 1,146,282.384 /
1,133,684.234 seconds per reply at zero other costs,
or 3.445999 / 3.408126 seconds per visit at entirely
linear pricing. The interleaving saves .00856% of
visits versus the fixed strip plan and one of 24 calls
versus ordinary splitting. No physical evaluator meets
a measured budget. Credit 0% saved, 1.0000× against
the [matched rectangle baseline](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years.

The 4 by 4 and 3 by 6 controls covered 65,535 and
262,143 nonempty supports, with last-query minima
zero and \(2/15\). On 6 by 6 the minima for one through
four marks and full support were \(1,9/20,1,3/10,1\)
across 66,712 supports. The exact cost search matched
448 brute-force decisions and 2,419 literal singleton
paths through side eight. No training or physical labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_balanced.py
~~~

The two full runs used .42 M4 CPU / .45 elapsed seconds,
peak 24,969,216 bytes. Earlier prototypes added .39 CPU
and .49 elapsed seconds, peak 19,873,792 bytes.
No accelerator or cloud. The [reply limit](gfn_theta_reply_limit.md)
investigates fewer replies and structured axis masks.
