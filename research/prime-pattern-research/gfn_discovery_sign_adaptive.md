# How much can free quadratic signs save on adaptive primary lists?

## Protocol before pricing · December 21, 2026

The [previous key ceiling](gfn_discovery_rational_information.md#using-the-degree-spreads-and-norm-together)
charged each tested product at every layer. Permit a free bypass
at every position of the high screen with incompatible quadratic
sign. Retain the assumptions on prescribed signs, higher columns,
thinning, binary feedback and the hard budget. Allow selection
of a different slate after seeing all signs and screen outcomes.
Use either a uniform price per true prime position or a uniform
price per position surviving the small-prime and inverse Euler
gates at \(2^{48}\le k<13\cdot2^{56}\).

Reconstruct the [4,096-position panel](gfn_discovery_sign_price.md)
with a different gate implementation. Its root counts and prime
status have already been observed. Before evaluating any sign
vectors, require at least .40 compatibility for every one of
the \(2400^2\) products. Use the minimum empirical fraction
and the one-sided error at \(10^{-9}\) on a fixed worst row
per population. Preserve a weaker endpoint if the gate fails.
Use the [deterministic fourth moment](gfn_discovery_sign_moment.md)
for keys with many tested neighbors, in the full interval
and with no sign samples there. Test a charge of at least
\(.992\min(1,d/320)\) per key with d tested private neighbors.
Check the linear minorant directly and compare to a sensitivity
with just the analytic moment, even at small d.

Use the [private graph statistics](gfn_discovery_sign_rows.md#private-graph-moments)
and charge only uniquely presented products. Give all repeated
ones free entry. For every k dense keys use the 40-bit curved
rectangle estimate, padded up to 430,000 rows if needed, with
the product moment at fixed log tilt .085. Use all 4,801
cardinalities and \(10^{-12}\) total upper tail. Predict
more than 3,300 keys on average under a hard budget supporting
gross half odds, a saving ceiling below .55% of either full
campaign when the entire screen price is made linear. Test
the reduction on small complete enumerations with duplicate
presentations and varying signs, including failure of the
old cheapest-layer cover. Require agreement with an independent
price implementation before using a bound. No device, full
46-bit census, target powers, model training or prime labels.

## Refinement after the initial price

The primary two cuts passed. The [fixed-key refinement](gfn_discovery_sign_moment.md#results-for-raw-partners)
subsequently reduced the exceptions for 64, 128, 256 and
512 partners. Use one stronger minorant with threshold 513,
multiplier .99927 and free allowance zero or 63. Require
it to fit all pivot intervals and retain a saving ceiling
below .4% with sampling and .45% without it. Check all
integer degrees and reproduce both prices independently.
Use no further sampled positions.

### Second refinement after the 513 cut failed

All four 513 minima occur at zero dense keys. Charging
a sparse–sparse edge just once loses half its degree sum.
Use both facts simultaneously. Retain the 320 cover
term and allocate a second payment of .00000317 per
incident edge above the free allowance. Fund this by
reducing the first coefficient from .995558 by
\(.00000317(511-b)\), with \(b=0,63\). The largest
possible private degree is 1,683. Check degrees through
that endpoint and compare with the first two cuts
independently, retaining the same two percentage targets.

## Fixed signs and a moving list

For the [shift-four panel](gfn_shift_four.md#inventory-and-the-shared-calculation)
put \(B=16xy,\ L=2^{23}\). A divisor \(q=1+2^{24}j\) of
\(B^L+1\) requires \((xy/q)=(-1)^j\), including for composite
q by the [prime-factor argument](gfn_discovery_sign_rows.md#what-a-sign-can-certify).
Allow any product to bypass a layer for free whenever this
condition fails. For a compatible product require both native
keys of some presentation. Grant free presentations to all
256,382 nonunique products of the 40-bit census, including
those removed before 46 bits. The 3,343,618 unique products
define the private edges. No other kind of bypass enters the
price. In the toy case \(L=8\), the two diagonal products
\(2\cdot5\) and \(3\cdot11\) have opposite compatibility at
17 and 97. Each layer can pay just two keys and the two layers
need four distinct keys together. The cheapest layer no longer
describes the tested slate.

Use a uniform charge per key over high progression primes,
or over all high positions passing both the small-prime mask
and the base-two Euler gate. For any fixed slate let d be the
number of incident private edges at a key, and p the fraction
of charged positions requiring it. The slate can depend on
the entire screen. Count visits for that same slate across
the whole range \(2^{48}\le j<13\cdot2^{56}\).

* The [partner counts](gfn_discovery_sign_moment.md#results-for-raw-partners)
  bound the number of positions with no compatible partner
  for **every** fixed neighbor set. Their raw domain contains
  the high range and all three lower-bound prime bands are
  inside it. Every such prime passes the gate. Consequently
  the same upper count divided by 16,542,480,790,559,372
  works in either population on the archived mass events.
  For d at least 64, 128, 256 and 512 the respective payment
  floors are .753362, .963880, .995558 and .999274. They
  require no new sign sample. The initial coarser calculation
  used .21, .82 and .992 at the first three thresholds.
* For the optional singleton floor replay the [uniform
  panel](gfn_discovery_sign_price.md#measurements) using positive
  powers of two and a separate mask. The same 4,096 accepted
  positions, last negative levels and prime statuses were
  recovered. XOR the packed negative-symbol sets of each
  factorization, accounting for j parity on the left. Check
  the worst pair by direct Jacobi evaluation, plus a cycling
  pair on each position. Over all 5,760,000 pairs the minimum
  count was **1,891** at x = 244972 and y = 223114. The SHA-256
  of the row-major little-endian uint16 mismatch counts was
  883c99c87d124f87438e53839a1f9ecdb3c63a118738331fda2a23a714c1bbd4.

For each population fix an actual least-compatible pair
before any sampling. Its empirical mean is at least the
sample minimum. Hoeffding therefore gives a lower endpoint
for the true minimum of
\[
 1891/4096-\sqrt{\log(10^9)/(2\cdot4096)}>.4113738431 .
\]
Use only .40. This is a one-sided bound on a minimum, so a
union over the 5.76 million pairs is unnecessary. For the
prime population condition on the count of primes among the
gate passes and apply the same argument to those draws. All
4,096 were prime here. The two risks sum to at most
\(2\cdot10^{-9}\) under independent uniform sampling with
replacement. The sample was already used for root recovery
before these sign vectors were examined. Retain a separate
calculation without this assumption.

## Simultaneous bounds for all dense sets

Keep the [higher-column law and exact-floor thinning](gfn_discovery_rational_information.md#which-information-counts).
For a policy observing only binary success feedback, run the
synthetic all-miss path. Let s count distinct final survivors
in its primary slate. Gross half odds require \(E s>n\) for
n = 1,545,474 / 1,561,099 at nominal / .99 density by the
[joint oracle](gfn_discovery_oracle_cap.md#matched-score-limits).
The all-miss path has positive conditional probability under
the [residual product bound](gfn_discovery_rational_information.md#using-the-degree-spreads-and-norm-together),
so it must obey a hard campaign cap.

Call a key dense at \(d\ge t\). From the k dense keys decode
the set W of 46-bit survivors that are either nonunique in
the 40-bit graph or have both private endpoints dense. Put
\(N=2400,\ U=3343618,\ z=k/2,\ \delta=U/N^2\), and
\[
 \Lambda=\sqrt{440156}/2,\qquad h=U/N-N/2,\qquad
 R=\sqrt{4717009530/N-(U/N)^2}.
\]
These come from the [private incidence matrix](gfn_discovery_sign_rows.md#private-graph-moments).
For \(A-\mathbf1\mathbf1^T/2\) the [two-dimensional compression](gfn_discovery_rational_information.md#using-the-degree-spreads-and-norm-together)
has entries \(h,v,u,w\) in row order. Here \(|u|,|v|\le R\)
and \(w\le\Lambda-(u+v)^2/[4(\Lambda-h)]\).
Use the tangent
\[
 w\le\Lambda+(\Lambda-h)\ell^2-\ell(u+v),\qquad
 \ell=\min\!\left(\sqrt{\frac{(k-N)_+}{2N-k}},\frac{R}{\Lambda-h}\right).
\]
Take the second argument at \(k=2N\). For a split x and y
the ratios of the u and v coefficients to the w coefficient
are \(\sqrt{y/(N-y)}\) and \(\sqrt{x/(N-x)}\), both at least
\(\ell\). Thus setting \(u=v=R\) is safe after substitution.
Full or empty axes follow directly by dropping vanishing
centered terms. With
\(\Lambda'=\Lambda+(\Lambda-h)\ell^2-2R\ell>0\),
the [balanced envelope](gfn_discovery_star_rectangles.md#rectangle-occupancy)
gives
\[
 |W|\le T_k=\min\left(3129803,\ 256382+\left\lfloor
 \delta z^2+2Rz\sqrt{(z/N)(1-z/N)}+\Lambda' z(1-z/N)
 \right\rfloor\right).
\]
Setting \(\ell=0\) gives the uncompressed control.

Let \(L_T\) be the [fixed-list log moment](gfn_discovery_rational_information.md#a-product-over-live-rows)
at tilt .085, using \(T=\max(430000,T_k)\) by padding. Of
the rows in W, at most
\[
 B_k=\min\left(T_k,\left\lfloor
 \frac{\log\binom{4800}k+\log(4801\cdot10^{12})+L_T}{.085}
 \right\rfloor\right)
\]
survive simultaneously for every set except on an event of
probability at most \(10^{-12}\). Apply exponential Markov
to each set and sum over cardinalities. The exceptional event
contributes at most .000003129803 to \(E s\). Hence some
good history has \(s\ge n-.000004\). Use that history for
the hard price even when the slate depends on the screen.

## Charging both ends

For a free allowance b below t define
\(F(d)=(\min(d,t)-b)_+/(t-b)\). At least \(s-B_k\) private
edges touch a sparse endpoint. The \(4800-k\) sparse keys
cover at most b each before their charge starts. Thus
\[
 \sum F(d)\ge k+\frac{(s-B_k-b(4800-k))_+}{t-b}.
\]
Exhausting the 64 slates of a small graph with four private
edges and two double presentations, three thresholds and all
their allowances gave 384 checks. Also
\(\sum d\ge 2(s-256382)\), since every selected private
product has exactly two endpoints.

With \(t=320\), the coarse payments imply \(p\ge .992F(d)\)
at \(b=0\) with sampling and \(b=80\) without it. The
uncompressed savings ceilings were .412481% / .398169% and
.481297% / .464438%. Compression lowered them to .385243% /
.371855% and .445936% / .429940%. The proposed
\(.99927F(d)\) at \(t=513\) is valid but **failed** both
price gates. All minima occurred at \(k=0,\ B_0=250309\).
The resulting ceilings were .824392% / .805376% at b zero
and .939629% / .917953% at b 63.

Instead set \(t=320,\ \lambda=.00000317\) and
\(\alpha=.995558-\lambda(511-b)\). For every actual degree
through 1,683 the refined rates imply
\[
 p\ge\alpha F(d)+\lambda(d-b).
\]
Both lines are tight against the rounded floor at 511, with
.00000076 slack at 1,683. Every integer degree was checked.
For a hard budget C expressed in average keys, minimize
\[
 C\ \ge\ \min_{0\le k\le4800}
 \alpha\left(k+\frac{(s-B_k-b(4800-k))_+}{320-b}\right)
 +\lambda\big[2(s-256382)-4800b\big]
\]
at \(s=n-.000004\). This one inequality charges spare
incidences at **both** ends even when no key is dense.

| b | Density | k | \(B_k\) | C at least | Years at most | Percent at most | Speedup at most |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 3,766 | 1,545,689 | 3751.343840 | 427.190628 | .379642% | 1.003811× |
| 0 | .99 | 3,793 | 1,561,354 | 3778.279232 | 416.217969 | .366254% | 1.003676× |
| 63 | 1 | 3,638 | 1,472,345 | 3623.887697 | 479.112385 | .425785% | 1.004277× |
| 63 | .99 | 3,669 | 1,489,931 | 3654.805032 | 466.517603 | .410516% | 1.004123× |

This sensitivity gives all 1,955.374023634318 T4-years of
screening a linear price of C/4800 of the base amount,
including early work and setup. It gives away sign generation,
selection, inference and any reorganization of the surviving
joins. The result limits the scope for omitting native keys
using signs alone at this price. A new arithmetic graph or
unequal per-position prices need separate measurements.
No campaign saving or candidate exclusion follows.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_adaptive.py
~~~

The [three runs](gfn_discovery_sign_adaptive.py) used 5.01
M4 CPU / 5.14 summed elapsed seconds, peak 327,729,152 bytes.
Independent decimal calculations reproduced all compressed
minima, including the failed cut and final two-price bounds,
in 2.06 CPU / 2.12 elapsed seconds, peak 22,904,832 bytes.
These include a replay after correcting a floating division
on the zero branch. All runs used one low-priority thread
per process offline. No additional candidate census or
target tests were needed. The [conditional funded budgets](gfn_discovery_survival.md#joint-support-and-revised-50-price)
remain 112,524.691365 / 113,642.000729 T4-years, including
primaries, retries, recovery, deterministic proof, independent
replay and audit. The [arithmetic experiment](gfn_discovery_sign_tag.md)
tests a way to reduce work on every key that remains.
