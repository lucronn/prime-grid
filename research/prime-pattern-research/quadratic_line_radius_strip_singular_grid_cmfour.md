# Four terminal candidates with two restricted parity queries

## Protocol · 2026-12-19

Use only the [five-witness parity](quadratic_line_radius_strip_singular_grid_cmappell.md)
over the full dyadic progression. Take \(K=166096422\),
\(W=2112,\ d=K-W,\ H=2K+3\), and \(w=1+(9+18u)2^{d-1}\)
with \(u=u_0+5v,\ 0\le v<2^{2037}\) uniform and \(u_0\)
chosen in \([0,5)\) to give \(w=0\bmod5\).
Each root includes all
\(x_j=w+j2^{K-a-1}\) in the positive-label range with
\(N_j=2^H-x_j^2\) nonsquare at five. The root and every
subsequent parity query have this same selection rule.
Try lags \(a=18,\ldots,22\).

An exploratory calculation treating the sieve as independent
suggested 26 questions might suffice if two are reserved
for a terminal group of up to four survivors. Test the
claim with correlated local factors, charging every event
with a false mark in an encountered group. Use the previous
5% adverse prime moment assumptions, the fixed and scaled
.04 false caps and .002 total answer error. State the
additional assumption on omitted primes explicitly.
Use TF26 only at the single terminal bin actually visited.
If more than four survivors remain, sample four uniformly
without replacement. Check the guarantee using two
possibly nonconsecutive binary residue queries. Compare
the same query cap with raw splitting.

* For a selected bin at depth \(b\), first use
  \(-3\le a-b\le2\), corresponding to at most 46
  consecutive raw positions. Use the first three
  factorial moments of the exact complete TF26 wheel
  and the earlier density bound. Compare the pair and
  triple bounds on \((r-4)_+\) with the deterministic
  capacity. Require at least one error from treating
  the sieve as independent. Check local factors by
  complete enumeration for small prime periods.
* Check every selected list of up to four indices among
  16 consecutive indices, including sparse and negative
  offsets. Require exact decoding for each singleton.
  Test complete miniature searches at odd heights with
  both square classes of the center, using a small wheel
  and every admissible singleton branch. Check the base
  three proof and the independent negative-trace replay
  on fresh sparse labels. Report capacities, residual
  charges and costs. If TF26 fails at the target cap,
  examine a larger finite sieve or a higher moment before
  revising the schedule. No new full-size sieve or powers.

## One numerator and one proof base

Here \(H=332192847\), so \(2^H=3\bmod5\). Retain
\(x=0,\pm1\bmod5\), equivalent to \(N=2,3\bmod5\).
These are three arithmetic progressions in \(j\).
For any signed dyadic residue as in the protocol the
parity of ordinary marks on the retained positions is
exactly
\[
 [t^{2^{2K}}]\frac{\Delta(t^5)}{L(t)}
     \sum_{x\ {\rm in\ the\ full\ signed\ residue}} t^{(x^2-1)/8},
 \qquad L=\sum_{\ell\ge0}t^{\ell(\ell+1)/2}.
\]
The numerator implements the selection automatically
by the [norm identity](quadratic_line_radius_strip_singular_grid_cmappell.md).
All starts in the protocol are below the earlier bound
on \(u\). The endpoint and short-proof inequalities of
[allproof](quadratic_line_radius_strip_singular_grid_allproof.md) apply.
Every retained candidate has the fixed initial Lucas
trace three from \(t=1,\ t^2+4=5\) in that proof.
The two independent long chains remain necessary for
a successful candidate. There is no base-menu miss here.

The endpoints are \(j=\pm\lfloor 2^{a+1}\sqrt8\rfloor\).
The smallest digit surplus across the tested heights
exceeds 16 bits. Starts at the same lag are disjoint:
their possible differences in \(x\) are smaller than
the stride, and \(1\bmod4\) already fixes the sign.
There are \(2^{2037}\) starts, each sampled independently
with replacement. The exact counts are

| Lag | All positions | Admitted | Ordinary splits | Lower bound \(p\) |
| ---: | ---: | ---: | ---: | ---: |
| 18 | 2,965,821 | 1,779,493 | 22 | .02630503 |
| 19 | 5,931,641 | 3,558,985 | 23 | .05089272 |
| 20 | 11,863,283 | 7,117,969 | 24 | .09491610 |
| 21 | 23,726,567 | 14,235,939 | 25 | .16235492 |
| 22 | 47,453,133 | 28,471,879 | 26 | .21480064 |

For each split count the exact bin histogram still has
some doubletons one level earlier. A quicker decoder
can inspect a deeper residue without asking all of its
ancestors first.

## Two questions resolve any four survivors

On a clean odd group descend \(b\) times by the usual
low bits of \(j\), asking the parity of one child and
keeping an odd child. A query anywhere below that bin
is another single full dyadic residue. In the chosen
bin apply trial division through \(2^{26}\) only to
the admitted slots. For \(r>4\) surviving slots keep
a uniformly random four, otherwise keep all. Charge
as failure any group with an omitted prime or a composite
mark, even if the decoder would still succeed. A bin
with no retained slot may declare failure.

For a retained list of four, a deepest branching vertex
of its binary trie has exactly two descendants on the
list. Query that residue first. Its parity or that of
the complementary pair is odd. Now query an individual
leaf of the odd pair at sufficient depth to isolate it
among **all** original slots in the bin. For three
retained slots first isolate one and then, if necessary,
distinguish the other two. A pair needs only one answer,
a singleton none. Every retained odd pattern is covered,
including triples. An arbitrary first bit split could
leave three survivors on one side.

At \(b=a+1\) every bin has at most six consecutive
raw indices in the normalized progression. In any five
of them three are admitted, so at most four survive
the residue restriction alone. Thus \(a+3\) questions
always suffice after an odd root, saving one without
a sieve, random retention or any omission assumption.
The stronger version uses \(a-b=0,1,2\) as well.

## Pricing the omission event without independent sieve flags

For the model, assign independent random choices in
advance to every bin, revealing only the one actually
visited. At a given \(a,b\), let \(R_B\) be the surviving
count in bin \(B\) under a **uniform translation over
the complete TF26 wheel**. Write \(P_{26}\) for its
one-position survival probability. The [previous integer
census](quadratic_line_radius_strip_singular_grid_shortscan.md) gives
\(P_{26}<.115274\), since adding its 1,978,665 downward
roundings to the computed numerator suffices for an
upper bound with denominator \(2^{61}\).

Set \(g=a-b\), \(-3\le g\le2\). Two offsets in a bin
are separated by \(2^{K-g-1}\) times their difference.
At an active prime \(p=\pm1\bmod8\) the two forbidden
translations for each slot are separated, in normalized
index units, by a square root of \(2^{2g+7}\) modulo
\(p\). Indeed the square of the difference of the two
roots in the \(x\) coordinate is \(4\cdot2^H\).
For a set \(S\) of \(s=2,3\) normalized offsets, let
\(\nu_p\) count the distinct residues in \(S\cup(S+\rho_p)\)
where \(\rho_p^2=2^{2g+7}\bmod p\).
Changing the root sign translates the union.
The product law on the wheel is exact by CRT.

Every offset difference has square below \(2^{2g+7}\)
by the endpoint formula. Its square cannot equal this
odd power of two. Thus for larger primes there can
be no collision. Their local survival factors satisfy
\(1-2s/p\le(1-2/p)^s\). Consequently
\[
 \frac{\Pr(S\ {\rm survives})}{P_{26}}\le
 (.115274)^{s-1}\prod_{\substack{p\ {\rm active}\\p\le2^{2g+7}}}
       \frac{1-\nu_p/p}{(1-2/p)^s}.
\]
The right side needs primes only through 2048, even
for a terminal bin of 28 admitted slots. At a fixed
depth all shapes are determined by the first position
modulo five and the bin length, which takes at most
two values. The implementation counts every shape
by integer division and sums the pair and triple bounds
over offsets, caching relative tuples. Products receive
a relative \(10^{-12}\) cushion for binary64 arithmetic.

For every nonnegative integer \(r\),
\[
            (r-4)_+\le\min\{\tbinom r2/7,\tbinom r3/10\}.
\]
The first follows from \((r-7)(r-8)\ge0\) at integers,
the second from equality at five and six and increasing
first differences thereafter. For \(r\le4\) use zero
directly. Take the smaller of the two expectation bounds
in each bin. For a bin of size \(n\ge4\) also use
\((R_B-4)_+\le R_B(n-4)/n\). Since \(\mathbb E R_B=nP_{26}\),
the resulting normalized cap is \(n-4\).
Write \(J\) for the resulting upper bound on
\(\sum_B\mathbb E(R_B-4)_+/P_{26}\).

## Conditional probability and verification costs

Let \(T\) be the admitted count and \(Z\) the actual
number of primes. Start with the [earlier moment
model](quadratic_line_radius_strip_singular_grid_plainblock.md) on these **new**
populations. Conditioning \(w=0\bmod5\) preserves
the local factor because five never divides \(N\).
The translation slope remains invertible at every
active prime. The three arithmetic progressions of
admitted indices give the wheel term \(3T/.0665848^2\).
The upper tail collision argument is identical on
the raw interval. The fixed-square cofactor ratio
also retains its local weights since all contributing
primes are coprime to five. These are motivations for
the following hypotheses, which remain unverified.
Put \(A_-=3.6999/(H\log2)\) and
\(A_+=3.7003/(99999999\log10)\).

* Assume \(\mathbb E Z\ge .95 A_- T\) and
  \(\mathbb E Z(Z-1)\le1.05 A_+^2
   (T^2+3T/.0665848^2)(1+3\cdot10^{-12})\).
  Their right-side difference \(p\) lower-bounds the
  probability of an odd count, since it lower-bounds
  the probability of exactly one.
* Charge a mean at most \(f=.04\) composite marks
  per group, or separately \(f=.04T/21090281\).
* **Additional hypothesis for bins above capacity.**
  The mean number of genuine primes omitted across
  all bins is at most \(\eta=1.05 A_+ J\).
  This transfers the complete wheel calculation to
  the actual finite starts and the prime distribution
  among their survivors. The assumption is about the
  number of missed primes, without independence of
  companion flags. Small controls are given [separately](quadratic_line_radius_strip_singular_grid_cmreserve.md).
  When every bin has at most four slots, \(\eta=0\)
  deterministically.

Draw a new start for each attempted group. If the
next group's continuation floor is \(V\), a root
answer gives at least \(p-f-\eta+(1-p)V\).
Indeed in the ideal process an odd prime count wins
and an even count continues. Deduct the probabilities
of any false mark or omission by their means. With
no root query on the last group use \(p-f-\eta\).
Debit .002 once for any query error over the entire
adaptive path. All projected costs include queries at
shifted origins and full leaf isolation.

| Scheme | Calls | Scaled cap | Fixed cap |
| --- | ---: | ---: | ---: |
| Ordinary splitting | 28 | .45126992 | .44867944 |
| Ordinary splitting | 29 | .51470789 | .52667385 |
| Four-slot decoder without sieve | 28 | .51470789 | .52667385 |
| Terminal TF26 | 25 | .46254314 | .45325480 |
| Terminal TF26 | 26 | .52355962 | .53026642 |
| Terminal TF26 | 27 | .57358735 | .59073589 |

These are optimized over the tested actions for each
cap separately, rounded down. One shared 26-call plan
uses the following actions with the last group by default.

| Group | Lag | Ordinary splits | Max terminal slots | Omission charge, rounded up |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 22 | 23 | 4 | 0 |
| 2 | 22 | 22 | 8 | .00261721 |
| 3 | 22 | 21 | 15 | .01363842 |
| 4 | 21 | 20 | 15 | .00681921 |
| 5 | 21 | 19 | 28 | .03247958 |
| 6 | 21 | 19 | 28 | .03247958 |

On each branch the root questions, ordinary splits
and two final queries total at most 26. The shared
plan gives **.53026642 fixed or .51262281 scaled**
with unrounded charges. A second researcher independently
recomputed the local unions and all six probabilities.
The result concerns the number of answers needed,
conditional on the assumptions above and acquisition
at the specified price.

At most one terminal sieve is run. Streaming the
1,978,665 active primes through \(2^{26}\) needs at
most 55,402,620 individual modular checks. Reduce
the center, sparse shift and stride modulo each small
prime, and form the residues by addition. An assumed
5 microseconds per check, 10 microseconds per active
prime for setup, 10 ns per odd integer scanned and
one second for list operations cost less than **300 s**.
This projected allowance is separate from the 75 reserve
days and 51.45–59.14 T4-days for the complete proof
and independent replay. A 365-day deadline then permits
**8.879–9.175 T4-days per answer** on average, including
all acquisition and decoding. The full-scale sieve
throughput and the price of any parity answer are
unmeasured. No discovery probability at a measured
one-year cost is available.

## Replay and controls

The [replay](quadratic_line_radius_strip_singular_grid_cmfour.py)
checked 9,216 singleton choices and 7,840 triples
on all lists of up to four among 16 signed positions.
A first split at the lowest bit was unbalanced on
1,036 four-element lists. The second query uses a
full leaf to exclude the other branch in the triple
case. All 292 two- and three-position tests over
the complete period of 7, 17 and 23 passed, and all
292 differed from independent survival.

The four sparse windows had 976 admitted positions,
48 primes and five composite marks. Both proof paths
agreed with FLINT primality throughout. All 2,268
bin counts agreed. The small sieve through 31 left
231 retained singleton tests including 58 in bins
with more than four survivors. Those checks explicitly
kept the marked position to test recovery conditional
on retention. The [omission census](quadratic_line_radius_strip_singular_grid_cmreserve.md)
tests the cost of losing it separately.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmfour.py
~~~

A schedule pilot took .15 M4 CPU seconds and .18 wall,
the combined test 1.81 CPU and 1.87 wall, and the final
triple and shared-schedule extension .17 CPU and .22
wall. The independent audit took .08 CPU and .09 wall.
The first version required only singleton recovery.
The extension explicitly isolates the second leaf
from all branches and checks odd triples as well.
Total 2.21 M4 CPU seconds, 2.36 summed wall, peak RSS
42,500,096 bytes. No accelerator, production powers,
full-size TF26 scan or cloud.
