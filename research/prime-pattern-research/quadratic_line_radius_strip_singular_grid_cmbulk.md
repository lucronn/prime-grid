# Removing the missed-prime assumption by bounding whole-bin failures

## Protocol · 2026-12-19

Use [Plan B](quadratic_line_radius_strip_singular_grid_cmcapacity.md)
with lags 22,22,22,21,20,20. Keep the prime moments, both
false-mark caps and the combined .002 answer error. Charge
as failure any group with even one bin outside the guaranteed
decoder capacity, without assuming anything about the position
of primes among survivors. Require both floors above .50
at 27 or 26 full-residue answers. Try merged bins with gaps
3 and 4, and extend if the theoretical guarantee improves.
Use only the sieve on one reached bin. Start with TF45.

* Check the universal leaf capacity from orienting edges
  of a binary trie towards a hard component. Test the
  Fibonacci recurrence with exhaustive small tree controls,
  including a counterexample to the first larger capacity.
* Use factorial orders through 20, comparing with an
  equally dense independent-slot diagnostic. For the
  complete wheel use exact small masks, a worst-case
  convex transition for medium primes and a uniform
  edge bound for larger primes. For finite starts try
  a Selberg square with its denominator estimated from
  the random divisor distribution. Check small periods
  exactly and preserve failed estimates. No production
  powers, large sieve, fitted predictor or cloud.
* Use the first three lag-22 groups as the initial check.
  Report the weighted union bound for all six groups
  separately, the largest bin and the serialized price
  of the terminal sieve, proof and independent replay.
  These are analytic bounds. There are no prime labels
  or training examples.

## Six questions for 33 survivors

Contract the binary trie on the current surviving positions,
suppressing vertices of degree two in the unrooted tree.
Each edge cuts off a dyadic residue or its complement on the
current positions. With exactly one mark in the group this
makes either side searchable by a single full-residue question,
even after earlier complementary selections. Define
\(t_0=2,t_1=3,t_q=t_{q-1}+t_{q-2}\). Every set of fewer
than \(t_q\) leaves is searchable in at most \(q\) questions.

For the induction choose a leaf-weight centroid, so no
incident branch exceeds half the leaves. Such a vertex exists
by moving into a branch with more than half while possible.
For at least three leaves it has three branches. Let their
sizes be \(x\ge y\ge z\). If \(y+z<t_{q-1}\), split off
\(x\). It too is below \(t_{q-1}\). Otherwise
\(x<t_q-t_{q-1}=t_{q-2}\), so any of the three branches
can be isolated in at most two questions before recursing.
Pairs and singletons are immediate. Equivalently, a tree
that defeats the search needs at least \(t_q\) leaves.
The capacities for \(q=0,\ldots,6\) are therefore at least
1, 2, 4, 7, 12, 20, 33. Exhaustive enumeration through
13 leaves gives equality through four questions.

Take the original signed progression, \(H=332192847\),
start \(w=1+(9+18(u_0+5v))2^{d-1}=0\bmod5\) with
\(v\) uniform on \([0,2^{2037})\), and positions
\(x_j=w+j2^{K-a-1}\) admitted by the
[five-witness parity](quadratic_line_radius_strip_singular_grid_cmfour.md).
The first two lag-22 groups need at most one and two
root questions respectively followed by 23 ordinary
splits and two questions for at most four admitted slots.
For each later group of lag \(a\) descend \(b=a-4\)
ordinary splits, sieve the one reached bin through
\(2^{32}\), then use six questions. The root charges
are 3, 4, 5, 5 including the last group by default.
All branches fit **27 answers**. At most 182 consecutive
raw slots and 110 admitted slots enter the terminal sieve.

In the probability bound charge any group with even one
bin of at least 34 survivors, whether or not a prime
occurs there. This event concerns sieving alone. Root
groups whose true prime count is even still continue on a
clean answer. The [singleton inequality](quadratic_line_radius_strip_singular_grid_cmcapacity.md)
already pays for every odd count above one. Only clean
singleton recovery is needed here.

## A complete-wheel upper bound

Use the twentieth factorial moment in binomial normalization.
For a bin of \(R\) survivors the overflow indicator is at
most \(\binom R{20}/\binom{34}{20}\). The normalized
offsets \(i\) in a bin are spaced by \(2^{K-5}\) in
\(x\). At an active prime \(p=\pm1\bmod8\) the two
forbidden translations differ by \(\rho_p\) in offset
units, with \(\rho_p^2=2^{15}\bmod p\). The slope in
\(v\) is invertible at these primes. The marginal survival
product \(P\) through TF32 satisfies
\[
 P < .115274\frac{26}{32}
       \exp\!\left(\frac{12\cdot2.072}{8192\cdot26\log2}\right)
 < .0938.
\]
This uses the [prefix census](quadratic_line_radius_strip_singular_grid_shortscan.md)
and [split-class partial summation](quadratic_line_triple_sum.md)
between \(2^{26}\) and \(2^{32}\).

Start with the full set \(B\) of admitted offsets in a given
shape. Compute the complete histogram of the number surviving
7, 17, 23 and 31 with bit masks over their 84,847 translations.
For each remaining active prime through 503 let
\[
 D_p=\max_u\#\{i\in B:i=u\ \text{or}\ u+\rho_p\bmod p\}.
\]
Among any \(n\) survivors the next independent translation
removes \(X\in[0,D_p]\) with mean \(2n/p\). For a convex
continuation bound \(f\), linear interpolation at the two
endpoints bounds \(\mathbb E f(n-X)\) from above by
\[
 \frac{(pD_p-2n)f(n)+2nf(n-D_p)}{pD_p}.
\]
Run this backwards from \(f(n)=\binom n{20}\). Set values
below 20 to zero directly. Each needed convexity inequality
is checked with integers before each step for all reachable
sizes in all eight shapes. Average the result against the
initial histogram.

For a particular twenty-subset each prime above 503 has
40 excluded translations before collisions. The spacing
between two offsets is \(0<d\le181\). A collision at such
a prime is possible only if \(p\mid 2^{15}-d^2\), a
positive integer below \(503^2\). Each pair can therefore
collide at most once across the entire remaining sieve.
Two orientations cannot coincide at this prime. The
union size is at least 40 minus the number \(c_p\) of
colliding pairs, even for higher-order overlaps. Thus
\[
 1-\nu_p/p\le(1-40/p)\left(1+\frac{1}{p-40}\right)^{c_p}
 \le (1-2/p)^{20}\left(1+\frac1{503-40}\right)^{c_p}.
\]
Write \(P_0=\prod_{p\le503}(1-2/p)\) over active primes.
Multiply the preceding average by
\((.0938/P_0)^{20}(1+1/463)^{190}\) for an upper bound on
the whole-wheel expectation. All local steps and normalized
moment bounds in the replay are rational.

## A finite-start upper sieve

For a fixed twenty-subset let \(g_p=\nu_p/p\) and
\(F=\prod_p(1-g_p)\). If any \(g_p=1\), survival is
impossible. Otherwise take a Selberg square supported on
squarefree products of the active primes with \(d\le Y=2^{870}\).
Extend \(g\) and \(h(p)=g_p/(1-g_p)\) multiplicatively
on squarefree products, and write \(G=\sum_{d\le Y}h(d)\)
on this support. The weights
\[
 \lambda_d=\frac{\mu(d)}G\prod_{p\mid d}(1+h(p))
       \sum_{\substack{e\le Y/d\\(e,d)=1}}h(e)
\]
satisfy \(\lambda_1=1,\ |\lambda_d|\le1\), since adjoining
any subset of the primes in \(d\) to the inner sum still
gives terms of \(G\). For the indicator \(I_d\) of hitting
a forbidden residue at **every** prime dividing \(d\),
\((\sum_d\lambda_d I_d)^2\) majorizes survival. Its full
period mean equals \(1/G\). Indeed
\(g([d,e])=g(d)g(e)\sum_{r\mid(d,e)}1/h(r)\), and
\(\sum_{d:r\mid d}\lambda_d g(d)=\mu(r)h(r)/G\)
by summing over divisors of each squarefree product.

To estimate \(G\), form a random squarefree integer \(D\)
by independently choosing each active prime with probability
\(g_p\). Then \(\Pr(D\le Y)=FG\). For \(L=\log_2 D\),
\[
 \mathbb E L\le20\sum_{p\le2^{32}}\frac{2\log_2 p}{p}
 <580,\qquad \operatorname{Var} L\le32\,\mathbb E L.
\]
For the sum through \(2^{16}\) use the upper quarter-bit
rounding \(\operatorname{bitlength}(p^4)/4\) followed by
upward rounding of each summand to a multiple of \(2^{-40}\),
giving less than 12.7. For the rest, apply the same
per-class theta error \(2.072\sqrt{x}\) to partial
summation with \(1/x\). The contribution is at most
\(16+12\cdot2.072/(256\log2)<16.141\).
Cantelli's one-sided inequality now yields
\[
 1/G\ \le\ F\left(1+\frac{32\cdot580}{(870-580)^2}\right)
          =\frac{177}{145}F.
\]

Every pair of divisors in the square counts at most
\(\nu([d,e])\le\nu(d)\nu(e)\) CRT classes. At finite
starts the absolute discrepancy of each class is at most
\(2^{-2037}\). The sum of the discrepancies is at most
\[
 2^{-2037}\left(\sum_{d\le Y}\nu(d)\right)^2
 \le 2^{-2037} Y^2\prod_p(1+g_p)^2
 \le 2^{-297}e^{40\cdot2.77}<2^{-137},
\]
using the [active mass bound](quadratic_line_radius_strip_singular_grid_shortscan.md).
Consequently finite joint survival is at most
\((177/145)F+2^{-137}\). The accumulated additive error
after summing twenty-subsets across all bins and dividing
by \(\binom{34}{20}\) is below \(2^{-70}\) for each lag.
No assumption on independence of the finite-start sieve
flags or of the bins enters this bound.

## Whole-group bounds and price

The [replay](quadratic_line_radius_strip_singular_grid_cmbulk.py) uses
the exact shape frequencies of the signed progression.
The following union bounds round up and already include
every possible bin of the group.

| Lag | Ordinary splits | Complete wheel | Uniform finite start |
| ---: | ---: | ---: | ---: |
| 22 | 18 | .006875808 | .008393228 |
| 21 | 17 | .003437903 | .004196612 |
| 20 | 16 | .001718949 | .002098303 |

With the [previous prime moments and false-mark charges](quadratic_line_radius_strip_singular_grid_cmfour.md),
a fresh start at every group and continuation weights
\(w_i=\prod_{h<i}(1-p_h)\), the weighted loss for the
last four groups is at most .008827342. After the .002
answer reliability debit, the previous no-omission floors
.5194821066 fixed and .5126231338 scaled become at least
**.51065476 fixed and .50379579 scaled**. This removes
the prime concentration assumption at 27 answers. The
prime moment and false-mark bounds remain hypotheses,
and there is no measured production parity evaluator.

At most one TF32 sieve is executed. There are fewer than
150 million active primes, since at most \(2^{25}\) are
through \(2^{27}\) by the residue classes, and the rest
number at most
\((2^{31}+4.144\cdot2^{16})/(27\log 2)\) by the two theta
bounds. At the earlier projected 2 microseconds per active
prime for both roots, 10 ns per odd integer for generation,
50 ns per strike on at most \(300000000+182\cdot2.77\)
strikes, and one second of list work, this costs under
340 M4 seconds. With an additional 75 reserve days and
51.45–59.14 T4-days for proof and independent replay, a
365-day budget allows **8.5502–8.8350 T4-days per answer**
including acquisition and decoding. Precomputing every
bin is unnecessary. No full-scale timing was measured.

### Boundary at 26 answers

The first group fits 26. The second would need a change
from 23 ordinary splits and two final questions to
18 splits and six final questions with the same TF32
overflow bound as group three in the 27-call plan.
The third group would have only \(q=g+1\) terminal questions at
gap \(g\). As an optimistic diagnostic for further work,
give each slot independent survival .0666197, the deeper
TF45 wheel upper density. The exact shape counts then give
the following expected numbers of bins past the universal
guarantee in the third group alone.

| Gap | First size above capacity | Expected count under independence |
| ---: | ---: | ---: |
| 2 | 8 | 299.66 |
| 3 | 13 | 23.56 |
| 4 | 21 | 2.403 |
| 5 | 34 | .431 |
| 6 | 55 | .292 |
| 7 | 89 | 1.564 |

Even this diagnostic gives no certificate from the union
bound and universal size alone. It is not a lower bound
on true failure. A larger trie can still be searchable.
A sharper test would bound the probability of hard branch
configurations, charging only those trees that lack a
permitted split.

## Controls and resources

Across all 1,833 unordered rooted binary shapes with
1–13 leaves the worst optimal question counts were
0,1,2,2,3,3,3,4,4,4,4,4,5. For each of gaps 2–4
and every translation through 7, 17, 23, direct
enumeration at 31 checked the convex upper transition
at orders two and four. All 16,422 comparisons passed
and all differed from independent thinning. The toy
Selberg forms at four cutoffs matched the random divisor
normalization, exact quadratic mean and 3,804 pointwise
majorizations.

The first TF45 pilot with gap 3, order 17 showed a
full-wheel bound .000227 at lag 22. Exploratory TF32
orders through 25 extended the initial range of 20.
With the mask through 23 and the convex step only
through 251, order 20 at gap 4 gave .01583 before
the finite-start allowance. Extending the mask through
31 and the convex step through 503 gave the reported
certificate at the original order 20. These are upper
bounds on the same finite set. No prime labels entered
the choice. An independent replay used squared-coordinate
masks, forward occupancy distributions and backwards
continuation. It reproduced all three whole-bin bounds,
the multiplier \(177/145\) and the weighted loss
.008827341878611. The largest aggregate rounding error
was below \(2^{-77.87}\). The two resulting probability
floors were .510654764726167 and .503795791994448.
The independent price calculation gave 337.475 seconds
for the terminal sieve using 150 million active primes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmbulk.py
~~~

Three exploratory pilots used .05, .10 and .18 M4 CPU
seconds. The full replay and simplified tree replay used
.16 and .14 CPU seconds, total **.63 CPU seconds**,
.70 summed wall, peak RSS 24,969,216 bytes. No GPU,
cloud, production powers or model training. The audit
added .10 CPU and .11 wall, peak RSS 16,695,296 bytes.
Combined cost **.73 M4 CPU seconds**, .81 summed wall.
