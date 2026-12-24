# Can both sides of a block check share random buckets?

## Protocol · December 23, 2026

The [scalar lift check](gfn_discovery_lift_probe.md) costs
too much to run at every square. Test the probability law
for a single weighted check of many block transitions.
Use independent uniform colors on a sliding window. Give
each shift its own independent integer weight for every
nonzero color. Keep one final transition at weight one.
Require a miss bound below $10^{-11}$ with 37-bit weights
for 4 colors at 20 shifts and 8 colors at 13 shifts.

* Prove the bound for a fixed sequence of errors in a finite
  abelian group. Include noncyclic groups, mixed orders and
  small prime powers. Bound the failure of the color stage
  and the worst conditional probability after a good color
  outcome. Allow an arbitrary fixed offset in the equality.
* Exhaust small error vectors, color strings and weights
  directly. Compare the most common sum over all possible
  offsets to the bound. Include order two, odd orders and
  noncyclic examples. Check when the bound is attained and
  when an order composed of several small prime powers
  falls outside the guarantee.
* Test the simpler sliding binary digits as a negative
  control, with a wrong endpoint that stays wrong after
  the low-order correction. Use exact counts on one
  low-priority CPU thread. No candidate data or device
  timing credit.

## Result

With 8 colors and 13 shifts, the probability of missing
a fixed error sequence with a sufficiently large primary
component is at most $9.095\cdot10^{-12}$. Each interior
sample can contribute to both sides of a weighted check
with at most 14 bucket updates. This count covers the
streaming updates. Evaluating the bucket powers, checking
the equation, guarding low orders and protecting the
inputs require additional work.

## Weight law

Suppose the intended transition at position i is

$$
Y_{i+1}=Y_i^{2^B}3^{b_i}.
$$

For unit samples, write $e_i$ for the ratio of actual to
intended output, using the observed input at i. Use additive
notation for the finite abelian group of these ratios.
A weighted equality tests $\sum_i r_i e_i=0$. All observed
states, the intended schedule, the choice of where to check,
and all faults in the sequence must be independent of the
randomness used for this check. Assume correct evaluation
of the equality. In particular the error-producing path
gets no access to any partial check result or bucket choice.
After a failure any changed sequence needs a new bound.

Randomize positions $0\le i<L$ and give the last position
$L$ weight one. Sample independent uniform colors $c_j$ from
$0,\ldots,m-1$ for $0\le j<L+k-1$. For color zero, use
either $v_{h,0}=0$ throughout or $v_{h,0}=K-1$ for even
h and zero for odd h. Independently draw all $v_{h,a}$
for $0\le h<k$ and $1\le a<m$ uniformly from
$0,\ldots,K-1$. Form integer sums

$$
u_i=\sum_{h=0}^{k-1} v_{h,c_{i+h}},\qquad r_i=1+u_i.
$$

Keep all carries. At a shared interior sample $Y_j$,
the weights on the two sides depend on $c_{j+h}$ and
$c_{j-1+h}$. Group samples by shift and color over shifts
$-1,\ldots,k-1$. Both sides can reuse those products.
Handle boundaries explicitly. Suppressing the zero color
works for the random portion of a positive exponent.
For an implementation using complementary powers a
shared bucket at $0\le h<k-1$ can have both coefficients
zero when h is odd. Then $v_{h,0}=0$ and
$K-1-v_{h+1,0}=0$.

## Why a noncyclic group suffices

Suppose some randomized error has a p-primary component
of order at least K for some prime p. In a decomposition of
the group into cyclic prime-power factors, choose a coordinate
$\mathbb Z/p^b$ on which the largest randomized order is
$p^a\ge K$. Such a coordinate exists because the order on
the p-part is the largest coordinate order. Every projected
randomized error is divisible by $p^{b-a}$. Divide that
coordinate by $p^{b-a}$ and reduce modulo p to get a
nonzero vector $(x_i)$. Only the randomized errors need
this normalization.

Write $i_*$ for the last index with $x_{i_*}\ne0$. For a
fixed shift h form the vector over the nonzero colors with
entries $\sum_{i:c_{i+h}=t}x_i$ in $\mathbb F_p$. Expose
the tape in increasing order. After exposing all colors
before $i_*+h$, this vector is determined up to one of m
distinct additions, zero and $x_{i_*}$ times each of
the $m-1$ coordinate vectors. Later colors contribute
zero. Thus at most one choice of the fresh color makes the
vector zero, even conditional on all previous zero vectors.
The probability that all k vectors vanish is at most
$m^{-k}$. This argument also works at $p=2$.

Fix any remaining color outcome. A nonzero coordinate
of one vector identifies a bucket whose group error
$\sum_{i:c_{i+h}=t} e_i$ has order at least $p^a$.
Condition on every weight except its $v_{h,t}$. The K
values of this last weight give K distinct sums because
the order is at least K. At most one sum meets any fixed
target, including all deterministic offsets and the last
transition. For each fixed tape the alternating color-zero
coefficients also give a fixed offset, regardless of the
nonzero-color weights. They may vary across tapes since
the conditional bound already maximizes over all offsets
for each tape. Thus the total miss probability is bounded by

$$
m^{-k}+(1-m^{-k})/K.
$$

If only the final transition has a p-component of order
at least K, its fixed coefficient one prevents cancellation.
All earlier p-components belong to the subgroup killed by
the largest power of p below K. The bound also holds with
a random weight on every transition by putting them all
in the randomized list. Any fixed additive offset to the
weights is harmless in this latter formulation.

| K | m | k | Upper bound |
| ---: | ---: | ---: | ---: |
| $2^{37}$ | 3 | 25 | $8.456194\cdot10^{-12}$ |
| $2^{37}$ | 4 | 20 | $8.185453\cdot10^{-12}$ |
| $2^{37}$ | 5 | 17 | $8.586678\cdot10^{-12}$ |
| $2^{37}$ | 6 | 15 | $9.402781\cdot10^{-12}$ |
| $2^{37}$ | 7 | 14 | $8.750399\cdot10^{-12}$ |
| $2^{37}$ | 8 | 13 | $9.094948\cdot10^{-12}$ |

A large total order alone is insufficient for this proof.
An element of order six has primary orders two and three.
A separate argument must dispose of the small primary
orders relevant to the terminal sign and every side test.
This group argument also presupposes unit samples. Over
a composite modulus two products can both vanish despite
each factor being nonzero.

## Why sliding bits alone fail

Take errors $(-1,2,-1)$ in $\mathbb Z/(2K)$, with
$K=2^b$. For a uniform $(b+1)$-bit integer t take
$u_0=t\bmod K$, $u_1=\lfloor t/2\rfloor$. At weights
$(1+u_0,1+u_1,1)$ the error sum is

$$
2u_1-u_0=K\lfloor t/K\rfloor-(t\bmod2).
$$

The sum vanishes with probability $1/4$ for both $b=3$
and $b=37$. At any positive block width B the actual
endpoint discrepancy is $-(2^B-1)^2$, odd. Multiplying
by K still leaves the nonzero element K modulo $2K$.

## Exact replay

The [independent enumeration](gfn_discovery_lift_colors.py)
visits every small color tape and every table of random
weights. It computes the most frequent error sum by direct
addition in all coordinates. This maximizes over every
fixed offset. The first peak uses the random part alone.
The second includes the added one and the alternating
color-zero rule. For each tape the multiplicities agree
up to permutation. The replay separately checks whether
the projected color vectors vanish and verifies the
conditional bound on every good tape.

| Cyclic factors | L | m | k | K | Error vectors tested | Peak | Alternating | Bound |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, 2 | 3 | 3 | 2 | 2 | 63 | 5/9 | 5/9 | 5/9 |
| 5 | 3 | 2 | 2 | 4 | 124 | 7/16 | 7/16 | 7/16 |
| 8 | 3 | 2 | 2 | 4 | 504 | 7/16 | 7/16 | 7/16 |
| 9 | 2 | 2 | 3 | 4 | 72 | 85/256 | 79/256 | 11/32 |
| 8, 6 | 2 | 2 | 2 | 4 | 2,160 | 7/16 | 7/16 | 7/16 |

All 2,923 eligible error vectors passed the bound. The
last group had another 108 vectors with some total order
above four and no primary order reaching four. The sliding
control exhausted the small tape and used the two boundary
bits at full width.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_lift_colors.py
~~~

One low-priority M4 thread used 0.41 CPU seconds, 0.42
elapsed seconds and 18,857,984 peak resident bytes in the
final replay. The two earlier runs were additional.
