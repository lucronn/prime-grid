# One fewer terminal question with a random choice of branch

## Protocol · 2026-12-19

Take the [primitive query](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
and the [six-question decoder](quadratic_line_radius_strip_singular_grid_cmbulk.md).
Test whether **five** questions can give enough worst-case recovery
probability on individual survivors to reach a 24-question plan. Use
only the singleton event and the existing 5% genuine-prime moments.
The first lag-22 group can already run at full probability with
23 questions after its root. Keep its original lag-22 TF39 omission
bound. On subsequent lags 22,21,20,20 use at most five questions in
the reached bin. Compare to taking the 24-question suffix without
randomized recovery. Charge .002 once.

At a centroid of the unrooted survivor trie, compare a fixed first
branch with a randomized choice among all three incident branches.
After a negative answer either recurse on the whole complement or
use a second question to separate its two arms. Compute guaranteed
per-leaf recovery by minimizing over all centroid size triples and
optimizing mixtures. Require a certificate valid with arbitrary
prime placement. Compare with the information bound from three
equal arms. Try survivor caps from 21 through 33, with the original
gap-five order-17 estimate rescaled for the smaller caps. Test
physical sieve depths 39–43 and larger theoretical cutoffs only if
the potential gain justifies them. Charge both operations of the
proof, independent replay and the sieve. Keep candidate height and
selection unchanged. Report if the approach fails. Use only tiny
rational recursions and the previously checked sieve moments.

### Refinement after the numerical pilot

The six-action pilot gave .798206 at 33 leaves and .816327 at 31,
suggesting a loss estimate that charges only the decrease below
the 31-leaf guarantee. Price that decrease at every possible bin count
by a single order-17 majorant. Add explicit asymmetric allocations
of the guaranteed four leaves after one question at depth three.
Check the effect of also using the guaranteed seven and twelve
at depths four and five. Use exact rational mixtures through 34 leaves
and random thinning above. Check the original width at TF42 and a
wider start with \(\delta=672\) at TF40. Compare to the same rules
with uniform thinning of 20 survivors and to a three-arm upper bound.

## A certificate on every survivor trie

Condition on one marked survivor in the group. Each dyadic residue
asks for membership in one subtree, so every edge of the unrooted
binary trie gives a permissible split, using complementation if
necessary. Delete unneeded leaves and suppress degree-two vertices.
A remaining edge still comes from an original edge. If the mark
was discarded the strategy can fail. All probabilities below are
lower bounds for **each fixed marked position**, over decoder
randomness alone. They do not average over its location.

Write \(f_q(r)\) for a guaranteed rate with \(q\) questions on \(r\)
leaves. At \(q=0,1,2\) use \(\min(1,2^q/r)\), retaining uniformly
at most \(2^q\) leaves. The [four-leaf argument](quadratic_line_radius_strip_singular_grid_cmfour.md)
handles the last case. With \(q\ge3\) take a centroid with three
positive arm sizes \(s_1,s_2,s_3\), each at most \(r/2\).
For every choice \(i\) first test the edge of arm \(i\).
On that arm the success guarantee is \(f_{q-1}(s_i)\).
On the other two arms compare the following choices.

* Keep the complement together and recurse, giving
  \(f_{q-1}(r-s_i)\) on both.
* Ask which of the two other arms contains the mark and recurse,
  giving \(f_{q-2}(s_j)\) on each remaining arm \(j\).
* At \(q=3\) one can choose how the four retained leaves in the
  complement are divided between its two arms. Take the extremes
  of the feasible allocation and sample uniformly within each.
  If \(h_j\) leaves are retained from arm \(j\) this gives
  \(h_j/s_j\) on that arm. The same construction with seven and
  twelve retained leaves is available at \(q=4,5\).

For each triple of sizes, mix the available actions to maximize
the least of the three expected success rates. The resulting
linear program has an optimal vertex mixing at most three actions.
For a support of size \(j\), normalization and \(j\) tight arm
constraints determine the weights and the common value at a
nondegenerate vertex. Degeneracies still admit such a subset
of tight constraints, or a smaller support. The [code](quadratic_line_radius_strip_singular_grid_cmspinbudget.py)
uses equal rates on two arms for a two-action mixture, and the
cross product of two rate differences for three. It evaluates
the resulting mixtures with integer numerators. A mixture
whose weights have different signs is infeasible.

Take the least value over all centroid triples and the better
of this bound and \((r-1)f_q(r-1)/r\), from deleting a uniform
leaf before starting. This recursion gives the following exact
lower bounds. The middle row suffices for the price.

| Extra allocations | 30 | 31 | 32 | 33 | 34 |
|---|---:|---:|---:|---:|---:|
| None | 99/119 | 40/49 | 38/47 | 178/223 | 56/71 |
| At three questions | 5/6 | 40/49 | 224/277 | 4/5 | 34/43 |
| At three, four and five | 5/6 | 40/49 | 252/311 | 4/5 | 34/43 |

For example with three questions at sizes \(4,3,3\), with
probability \(9/13\) test the large arm first, keeping four
of the small six on the complement. Otherwise isolate one
small arm first, then keep the other three small leaves
and one of the large four on the complement. Every position
is recovered with probability \(10/13\). For \(5,3,3\)
use weight \(6/7\) and a uniform four if the large arm is
selected. The corresponding guarantee is \(5/7\).

### An upper bound for arbitrary tries

With three arms of eleven leaves, the first question can cut off
at most eleven on its smaller side, and only sixteen can be
recognized on the larger side in four further questions. This
gives an upper bound \(27/33\) by averaging a uniform singleton.

For a sharper bound let \(A=(3,(3,3)), C=(2,(2,2))\)
and \(B=((2,2),C)\), where each integer denotes one leaf
of that weight and pairs are binary junctions. Use three arms
\((A,(A,A)),(B,(A,A)),(B,(C,B))\), of sizes 9, 11, 13.
Total mass is 81. For each deterministic interrogation strategy,
the leaves it recovers are a subset searchable in five questions.
Use the [external weight merge](quadratic_line_radius_strip_singular_grid_cmwheel.md)
to maximize their total mass. A leaf has the choices
\((0,0),(1,\text{mass})\) of external weight and recovered
mass. At an internal vertex combine every pair of choices with
the merge on weights and addition on masses, keeping the
maximum mass per resulting weight. At weight at most 32
the exact maximum is **65**. This upper bound holds after
mixing strategies. Thus the optimal uniform five-question
guarantee over all 33-leaf binary tries lies in
\([4/5,65/81]\). The adverse shape is an abstract trie.
Additional constraints on the actual sieve could improve the bound.

## From a per-leaf guarantee to a loss debit

Keep \(f=40/49\) as a reference on the five-question groups.
For \(r>34\) first keep 34 uniformly, giving
\(f_5(r)=34 f_5(34)/r\) as a lower bound. For \(1\le r\le219\)
compare to the [distinguished-position bound](quadratic_line_radius_strip_singular_grid_cmdeep.md)
at order 17. Put
\[
 c_0=\max_{34\le r\le219}\frac{r-33}{\binom r{17}},
 \qquad
 c_1=\max_{32\le r\le219}
             \frac{r(f-f_5(r))_+}{\binom r{17}} .
\]
For smaller \(r\) the loss is zero. Exact evaluation gives
\(c_1/c_0=22/21\), attained at \(r=33\) for \(c_1\).
The factor without the extra allocations is \(1815/1561\).
For a given surviving prime in the bin the loss from \(f\)
is bounded by \((c_1/17)\binom{r-1}{16}\) by the binomial
identity. The same distinguished-prime Selberg calculation
therefore applies, with its coefficient replaced by \(c_1\).
All positions are charged, though only the reached bin is sieved.

Use the [alternate height](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(H=332981295,\ K=166490646\), with \(W=4096\delta+1024,\ d=K-W\).
The same signed starts are \(1+(27+90v)2^{d-1}\) with
\(0\le v<2^{W-75}\). Sample independently with replacement.
Use lags \(22,22,21,20,20\) and take the last root by default.
After the root decisions descend \(a-5\) levels in group of lag
\(a\). In the first group use six terminal questions and uniform
retention to 33. In the other four use five with the middle row.
All paths fit **24 questions**. Even on the default group the
strategy only needs to work when there is a singleton. With at
most 363 consecutive raw offsets in the reached bin, nine more
low offset bits suffice to specify every necessary edge. The
largest signed modulus has \(K+3\) bits of precision, requiring
the group exponent through \(K+2\), hence at most \(W+4\)
multiplier bits in the earlier log-coordinate calculation.

For a physical cutoff \(2^B\), the upper density \(2.998/B\)
enters the complete-wheel estimate to power 17. The
distinguished-prime transfer contributes \(B/(2048\delta)\)
times the same constant as before. Rescale the old gap-five
debits \((.008604727,.008604727,.004302362,.002151178,.002151178)\)
by
\[
                  (39/B)^{16}(288/\delta)
\]
and additionally by \(22/21\) except on the first group.
Charge \(2^{-490}\) extra per group for finite-start rounding.
The old proof covers \(128\le\delta\le1024,\ 36\le B\le43\).
The same \(d>2W+7\), endpoints, slope invertibility, selection
at five and exclusion of proper powers hold in both populations.

Let \(Z\) count true primes, \(p\) be the earlier adverse lower
bound on \(\mathbb E[Z(2-Z)]\), and \(V\) the continuation floor.
With \(f=1\) on the first group and \(40/49\) otherwise,
\[
 f[Z=1]+V[Z\text{ even}]\ \ge\ V+(f-V)Z(2-Z)
                     \qquad(4V\le3f).
\]
There is equality through two and the right side is nonpositive
from three on. The recursion checks this inequality on \(V\)
before every use and deducts the above singleton loss at each
step. Subtract .002 for answer errors once. The only population
moment hypotheses here are the earlier 5% bounds on genuine
primes, required on the actual starts for each width. The
[primitive bit](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
makes the false-mark debit zero.

## Conditional cost

The following probabilities are rounded down. The last column
uses the conservative pair hypothesis. The adjusted column
uses the size-normalized upper pair bound. The uniform control
retains 20 of 33 with no arm-dependent choices on groups two to five.

| \(B\) | \(W\) | Uniform control | Six actions | Adjusted, extra allocations | Conservative, extra allocations |
|---:|---:|---:|---:|---:|---:|
| 39 | 1,180,672 | .41529573 | .48489124 | .48750800 | .48622043 |
| 40 | 2,753,536 | .42643958 | .50062617 | .50227695 | **.50100608** |
| 42 | 1,180,672 | .42613218 | .50019211 | .50186954 | **.50059821** |

The TF40 model has \(2^{2753461}\) available starts per lag,
the TF42 model \(2^{1180597}\). Both have 28,471,879, 14,235,939
or 7,117,969 admitted positions per group and the same digit
range 100,237,351–100,237,358. TF40 has the larger allowance
per query. TF42 uses the previous width.

Use the linear size multiplier \(332981295/332192847\)
on the [proof and independent replay](quadratic_line_radius_strip_singular_grid_cmlength.md),
one minute total for the address and decoder setup and
75 reserve days in a 365-day year. Sieve one reached bin
at most, serialized. These are projections at the earlier
rates, including the two independent proof chains.

| \(B\) | Serialized M4 sieve days | Proof pair, T4-days | T4-days available for each of 24 answers |
|---:|---:|---:|---:|
| 40 | 1.54662 | 54.67960–63.61973 | 9.36804–9.74055 |
| 42 | 5.95391 | 52.97054–61.21726 | 9.28450–9.62812 |

The larger setup width has no measured end-to-end timing.
The data required to obtain one primitive parity answer at
these prices remain the central obstacle. These conditional
values include no publication time.

## Independent checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinbudget.py
~~~

Each of three recursions checked 1,173 centroid size triples.
A separate exact rational implementation through 36 leaves
reproduced the six-action row and its loss ratio. A third check
minimized the maximum action score on the dual probability
simplex by intersecting equality lines. This reproduced the
six-action values in floating point and the improved 33-leaf
rate after refining the three-question step. The weighted
upper bound was first found by that independent investigator
and then recomputed using the external weight merge here.

A separate price calculation verified all five path lengths,
the TF40 scaling .2858229293, the Selberg tail bound above .54,
finite rounding below \(2^{-758}\) before summing and the
six-action conservative floor .5006261734. Even rounding its
loss ratio up to 1.17 gives .5006021310. The first two local
replays checked the rates and replaced a linear diagnostic
with the full uniform control. The third added the weighted
upper bound. Including the independent timed checks they used
**1.13 M4 CPU seconds**, 1.22 summed wall, peak RSS 19,054,592
bytes. Inline arithmetic explorations and the dual review were
untimed. No production sieve, large powers, training or accelerator.
