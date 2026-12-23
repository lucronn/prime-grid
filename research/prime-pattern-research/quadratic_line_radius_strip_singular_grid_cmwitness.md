# How much can positive sibling witnesses certify?

## Protocol · 2026-12-19

The [26-answer diagnostic](quadratic_line_radius_strip_singular_grid_cmshape.md)
leaves .00603277659 of weighted loss for groups 3–6. Try
the degree-20 factorial method used for [27 answers](quadratic_line_radius_strip_singular_grid_cmbulk.md),
now allowing arbitrary nonnegative products of distinct
survival indicators. This includes joint binomial moments
over sibling occupancies. Require a pointwise majorant for
each bin with child weight sum above the allotted power of two.
Charge the weighted sum of these bounds as in the whole-bin
union bound. A candidate after the transfer to actual starts
must clear the threshold including all multiplicative and additive
corrections.

First check a necessary condition on the complete wheel. At TF40
and gap seven, use a stress law which keeps the exact local
restrictions through 1024 then increases independent retention
to obtain test marginals .12, .14, .16, .18. Compare its
overflow probability with a lower bound on the expectation of
*every* nonnegative witness through degree 20. Use the independent
model with the same stressed marginals as a pilot. If this rules
out certification in that model, compare the wheel law by a small
sample with simultaneous one-sided error at most .001. The test
uses the exact dyadic cost and the same admitted shapes throughout.
Check the argument with direct subset sums on a tiny wheel.
Reject the method at this degree if even the lower bound on its
whole-bin charge exceeds the threshold. Distinguish failure of
a method of proof from failure of a search. No prime labels,
model fitting, production powers or accelerator.

### Refinement after the independent pilot

The four stress marginals gave lower charges .00279126,
.00286327, .00131072 and .00037756 on the common 866-slot
core with independent TF40 marginal .07490. None clears the
threshold. A separate construction tried guaranteeing a fixed
count in subtrees after small-prime translations and merging
these guarantees. In 64 exploratory masks the guaranteed
weight never exceeded 240. Stop both routes here.

Restrict the witness to nonnegative mixed binomial moments
of surviving counts in the eight residues modulo eight.
Allow a different witness for every initial admitted shape.
Test all orders through 20 together by duality, using hard
supports requiring 89 leaves and the exact local mass of
the wheel through 1024. Require a charge above .00603277659
using the third group alone. Verify feasibility of every
hard quota by a recursive embedding on the common core.
Verify the moment comparison on a tiny direct wheel and
use exact rational inequalities for the main result. This
refinement tests an analytic bound without randomized data.

## Scope of the obstruction

At gap seven the terminal bin has an eight-question
budget. Label its eight low-bit cells \(i\bmod8\) and
write \(R_i\) for their final survivor counts. Consider
a separate bound for each admitted shape, of the form
\[
 B(R)=\sum_{\sum r_i\le20} c_r\prod_i {R_i\choose r_i},
 \qquad c_r\ge0 .
\]
Require \(B\ge1\) for any complete-wheel configuration
with [dyadic weight](quadratic_line_radius_strip_singular_grid_cmwheel.md)
above 256. Products of positive factorial moments on the
first three levels have this form. Expand a coarser count
with Vandermonde's identity. For overlapping factors,
classify tuples of selected subsets by their union in each
cell, which again gives nonnegative coefficients.

For **each shape**, the complete-wheel expectation of
any such bound is greater than \(1.91989\cdot10^{-6}\)
at TF40. Even at TF45 it exceeds \(2.02601\cdot10^{-7}\).
This limits the procedure that first upper bounds the
complete-wheel expectation, then transfers with a multiplier
at least one and a nonnegative error. It allows different
coefficients by initial bin. It does not cover adaptation
to observed local masks, finer cells, signed coefficients,
or a direct proof restricted to the finite starts.

### A hard profile in every shape

All initial shapes at lags 20–22 contain a translation
of the 866 offsets \(0\le j<1444,\ j\bmod5\in\{0,1,4\}\).
On these offsets choose the two excluded classes \(0,\rho_p\)
for each active prime \(p\le178\), where
\(\rho_p^2=2^{21}\bmod p\). This leaves 326 positions.

A rank-one tree is a singleton, rank two a pair, and a
rank-\(k\) tree joins trees of ranks \(k-1,k-2\).
A tree of a given rank contains every lower rank. To
certify an embedding in a list, split by the next low
bit. If the child ranks are \(x\le y\), one can skip
to rank \(y\) in the larger child or attain
\(\min(y+1,x+2)\) if \(x>0\). Applied to the eight
cells after the chosen exclusions, the ranks are
\(7,8,7,7,7,7,7,7\). Thus **any orientation** of
the top three levels of a rank-ten tree can be embedded.
The leaves number 89 and their cell quotas, in decreasing
order, are
\[
                   b=(21,13,13,13,8,8,8,5).
\]
The exact weights at ranks one through ten are
\(1,2,3,6,11,22,43,86,171,342\). At the root
\(86+171=257\), so the eight questions fail.

For each remaining active prime there are at most 178
forbidden translations for these 89 leaves. We can make
their support exact by choosing a distinct active prime
in \((2^{21},2^{26}]\) for each unwanted slot, forcing
the prime to remove that slot. There are 1,978,665 active
primes through \(2^{26}\), with at most \(2^{19}\)
through \(2^{21}\) by residue classes. For two positions
in a bin the nonzero distance satisfies
\(h^2\le1448^2<2^{21}\), so neither \(h\) nor
\(2^{21}-h^2\) vanishes modulo the chosen prime. A
strike cannot hit another position. CRT realizes every
such selection on the complete wheel. It need not occur
on the 2,037-bit interval of starts.

### A mixed moment lower bound

Stop the complete wheel at 1024 and let \(N_i\) be its
cell counts. Write \(P_0=\prod_{p\le1024}(1-2/p)\)
over active primes. There are six cell shapes up to
translation. Compute their means \(\mu_i\) and variances
using the pair survival probability at separation \(h\),
\[
 \prod_{p\le1024}\left(1-
      \frac{|\{0,\rho_p,h,h+\rho_p\}\bmod p|}{p}\right).
\]
Exact arithmetic gives \(\mu_i>32.18774\) and
\(\operatorname{Var}N_i<12.37901\).

Here is a lower bound requiring no independence between
cells. For \(r=1,2,\ge3\) respectively use
\(a_r=6.1,2.5,1.3\). Set \(x_{ij}=(N_i-\mu_i)/(\mu_i-j)\)
for \(0\le j<r_i\). Then
\[
 \prod_{i,j}(1+x_{ij})\ \ge\
       1+\sum_{i,j}(x_{ij}-a_{r_i}x_{ij}^2).
\]
When every \(x\ge-.8\) this follows from
\(\log(1+x)\ge x-1.3x^2\), summation and
\(\exp(t)\ge1+t\). The scalar inequality follows by
differentiation, with \(\log5<1.632\) at the left
endpoint. If any \(x\) in a cell of order \(r\) is
below \(-.8\), all in that cell are at most
\(-v_r=-.8(33-r)/32\). The replay checks
\[
 r(v_r+a_rv_r^2)\ \ge\ 1+\frac{20-r}{4\cdot1.3}
\]
for all twenty orders. This makes the right side
nonpositive since \(x-ax^2\le1/(4a)\). The left side
is a product of normalized binomial coefficients, hence
nonnegative even when some count is below its order.

Taking expectations now gives
\[
 \mathbb E\prod_i{N_i\choose r_i}
 \ \ge\ \left(1-\sum_{i:r_i>0} a_{r_i}\,12.4
                  \sum_{j<r_i}\frac1{(32-j)^2}\right)
                \prod_i {32\choose r_i}.
\]
The parenthesis is positive for all partitions considered.

For \(s=\sum r_i\) specified distinct positions, each
remaining prime permits at least \(1-2s/p\) of its
translations. The local ratio to independent thinning is
at least \(1-2s(s-1)/(p^2(1-40/1024))\), by the
second-order binomial upper bound for \((1-2/p)^s\).
Using the two residue classes, the sum of \(1/p^2\)
in this tail is at most \(2(1024^{-2}+1/(8\cdot1024))\).
The product of local ratios is thus greater than .8.
Expand the mixed binomial moment as a sum over distinct
sets to conclude
\[
 \mathbb E\prod_i{R_i\choose r_i}\ \ge\
 .8(P/P_0)^s\,\mathbb E\prod_i{N_i\choose r_i}.
\]
The [prefix and partial summation bounds](quadratic_line_radius_strip_singular_grid_shortscan.md)
give \(P>.07491484>P_0/4\) at TF40, using the first
error term through exponent 40 and
\(2/(2^{26}-2)\) for the logarithmic remainder.
At TF45 use \(P>.0665848\).

### Comparing with the hard profiles

Average the required \(B\ge1\) over eight orientations
obtained by swapping the top three child bits by XOR.
Each cell receives the unique 21 once. Sort the orders
in decreasing order and pad with zeros. The averaged
hard-profile value of a single monomial is at most
\[
 \frac{1+7(13/21)^{r_1-r_2}}8\prod_i {b_i\choose r_i}.
\]
The sorted pairing maximizes the product since
\(\binom{u}{j}/\binom{v}{j}\) increases in \(j\)
for \(u\ge v\), wherever the denominator is positive.
When 21 is away from the first coordinate, swapping
it to the first improves a nonzero product by a factor
at least \((21/13)^{r_1-r_2}\). Zero products satisfy
the bound immediately.

Dividing the wheel lower bound by this upper bound
and minimizing over all 2,098 nonempty partitions of
orders through twenty into at most eight cells gives
\(1.91989269888\cdot10^{-6}\) at TF40. The minimizing
partition is \((17,1,1,1)\). The constant term has
ratio one. Nonnegative linear combinations preserve
the bound, and the averaged hard-profile value of \(B\)
is at least one. At TF45 multiplying the lower bound by
\((4\cdot.0665848/P_0)^{20}\) gives
\(2.02601323052\cdot10^{-7}\).

The preceding base success floors in [Plan B](quadratic_line_radius_strip_singular_grid_cmshape.md)
are each below .22. At TF40 the 32,768 bins of group
three alone therefore force a weighted whole-bin
charge above **.03827507**. At TF45, summing the four
groups with counts \(32768,16384,8192,8192\) and
continuation weights bounded below by \(.78^i\),
\(i=2,3,4,5\), gives **.00670783**. Both exceed the
available **.00603277659** after the original TF32
second-group debit and before finite-start inflation.
The [larger starts](quadratic_line_radius_strip_singular_grid_cmdeep.md)
and smaller second-group charge restore almost .01262
of slack. Only the TF40 obstruction exceeds that figure.
These are lower bounds on the cost of the specified
majorants. The probability of actual failure may be
much smaller.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmwitness.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmwitness.py)
also compared 25 mixed moments against direct enumeration
over all 2,737 translations through prime 23. All agreed.
For the exploratory independent check the lower charge
was \(\Pr_q(W>256)(.07490/q)^{20}\) times the weighted
bin count, using the earlier independent distribution on
the common core. It follows by testing each positive
monomial at the inflated marginal \(q\). That argument
alone did not exclude unrestricted positive witnesses.
The mask pilot used seed 444125 and sixteen translations
per cutoff 511, 1024, 2048 and 4096. At each node of
size \(n\) it took the larger of the child merge and
\(\lfloor n(2.10\cdot.07490/P_{\rm cutoff})\rfloor\).
Its maximum in the pilot was 240.

Twelve exploratory runs and two rational replays used
**.74 M4 CPU seconds**, .96 summed wall, peak RSS
23,691,264 bytes. Inline arithmetic was untimed.
There were no prime tests, fits, accelerators or
production-size powers. This exclusion leaves the
proof, independent replay and query prices unchanged.
An independent implementation constructed all eight
hard supports and checked the quotas, the local phases
through 1024, all 2,098 partitions and the numerical
minima. This added .11 M4 CPU and .13 wall seconds,
peak RSS 17,645,568 bytes. The distinguished-prime
bound uses additional information beyond these counts.
