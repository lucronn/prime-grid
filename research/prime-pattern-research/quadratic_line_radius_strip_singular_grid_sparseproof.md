# A large supply of short opposite-trace proofs

## Protocol · 2026-12-19

Extend the [seven addresses](quadratic_line_radius_strip_singular_grid_deeppath.md)
to odd \(b<2^W\), \(d=k-W\), \(w=b2^{d-1}+1\), and
\(N=2^{2k+3}-w^2\), keeping \(3\nmid w\).
Predict an exact opposite-trace primality test for \(d\ge2W+7\)
and a proof plus independent replay costing \(2(2k+O(W))\)
square equivalents. Count all products and linear operations in
the short stages. Compare with a full binary trace on the same
labels. Include a subtraction in place of addition as an adverse
control. Require no discrepancy with proved primality. Compare
both methods after the same trial screen through 31.

* Use widths 2 through 6 and \(k=3W+7,\ldots,3W+10\). Reserve
  widths 7, 8 at \(k=3W+10,\ldots,3W+13\) for new exponent
  ranges. Compare a binary pair recurrence, a squares-only
  recurrence using polarization, and the single long index
  criterion. Check each eligible tag modulo 36, the size bound,
  and the counts used in the pricing formula. This is a test
  of deterministic certificates on identical pools. No fitting
  or ranking is involved.
* At \(W=1024\) require more than \(2^{1010}\) distinct survivors
  per signed tag with all prime divisors above \(2^{45}\), proved
  by a truncated inclusion-exclusion bound. Check the minimum
  decimal threshold exactly by logarithmic bounds. Include the
  32-bit proof-compatible class on all twenty heights from the
  [folded construction](quadratic_line_radius_strip_singular_grid_fold.md).
  No positive descent is assumed. Price both a direct median
  and a one-year schedule under the stated wheel and hardware
  model. Reject the latter as a discovery route if it needs
  unmeasured enrichment. Use only small integers or certified
  logarithm bounds, one low-priority local thread.

## A general certificate

Let \(D=2^d,\ d\ge3\), \(N=cD-1=7\bmod24\), and suppose
\[
 c=A2^r\pm b>0,\qquad A,b>0,\quad b\text{ odd},\quad r\ge1.
\]
Require \(c<D\), or else
\[
 \operatorname{dist}(c,D\mathbb Z)\ge
            \left\lfloor\frac{c-1}{D-1}\right\rfloor .
\]
Put \(u=2+\sqrt3\), \(V_i=u^i+u^{-i}\). The following single
congruence is necessary and sufficient for primality:
\[
 V_{A2^{r+d-1}}+V_{b2^{d-1}}=0\bmod N.
\]
For prime \(N\), \(u^{(N+1)/2}=-1\) by the quadratic characters
of two and three and \(u=(1+\sqrt3)^2/2\). The sum or difference
of the two displayed indices \(h,l\) is \((N+1)/2\). Conversely
the identity
\[
 u^h(V_h+V_l)=(u^{h+l}+1)(u^{h-l}+1)
\]
shows at every prime divisor \(p\) that the order of \(u\) in
\(\mathbb F_{p^2}^*\) has exact two-part \(D\), whichever factor
vanishes. Indeed \(v_2(h+l)=v_2(h-l)=d-1\). This order divides
\(p\pm1\) by Frobenius. Since \(N=-1\bmod D\), a composite
would split as \((Df-1)(Dg+1)\) for positive \(f,g\), with
\(c=Dfg+f-g\). Thus \(c\ge D\), and
\[
 \max(f,g)\le\left\lfloor(c-1)/(D-1)\right\rfloor,\qquad
 \operatorname{dist}(c,D\mathbb Z)\le |f-g|<\max(f,g).
\]
This proves sufficiency. A prime cannot pass the subtracted-trace
control. Both equalities would give \(V_l=0\), hence
\(u^{2l}=-1\) despite \(v_2(2l)=d\).

### Applying the test to complete labels

Set \(H=2k+3,\ d=k-W\), \(W\ge2,\ d\ge2W+7\). For any odd
\(0<b<2^W\) take
\[
 w=b2^{d-1}+1,\quad 3\nmid w,\qquad
 N=2^H-w^2=(2^{2W+5}-b^2)2^{2d-2}-b2^d-1 .
\]
Here \(A=2^{2W+5}-b^2,\ r=d-2\), and \(N=7\bmod24\).
Since \(A=3\bmod4\) and \(b<D/4\), the distance above is
\(D/4+b\). Also \(c<2^{2W+3}D\), so the upper bound for
\(\max(f,g)\) is at most \(2^{2W+3}\), strictly smaller.

Each \(x\in\{1,5,13,17,25,29\}\) selects the unique odd
residue \(b=(x-1)2^{1-d}\bmod9\) modulo 18. Then
\(w=x\bmod36,\ w^2=1\bmod2^d\). Distinct \(b\)'s give distinct
labels. Since \(w<2^{k-1}\), we have
\[
                    (31/32)2^H<N<2^H .
\]
At \(H=332192807,\ k=166096402\), the lower endpoint exceeds
\(10^{99999999}\) by more than .78738 binary digits on the
logarithmic scale. The true threshold has binary logarithm
332192806.166808 to six decimal places, so \(H-1\) cannot
reach it. Every label here has exactly 100 million digits.

At the twenty heights \(n=61q,67q,61q+2^{27},67q+2^{27}\)
from the [32-bit construction](quadratic_line_radius_strip_singular_grid_fold.md)
take \(H=n+2\). These labels are in the index-zero cell,
present at the base heights for orientation zero and shifted
heights for orientation one. They have \(d>n/3+1\). Thus
the [missing deep class](quadratic_line_radius_strip_singular_grid_order.md)
excludes every proper trace lift. Each tag and height gives a
separate supply. Whether the odd parity of a larger collection
leaves even one mark in these more restrictive lists is open.
The [empty quartets](quadratic_line_radius_strip_singular_grid_quartet.md)
show the danger of inferring such a descent.

## Proved sieve supply

Use \(W=1024\), fixed throughout the target calculations. For one
tag there are at least \(J=\lfloor 2^W/18\rfloor\) consecutive
indices \(i\) with \(b=b_0+18i\). For each \(p\ge5\), the
linear map to \(w\bmod p\) is invertible. There are two
forbidden classes at \(p=1,7\bmod8\), none otherwise, since
\(H\) is odd. No label is divisible by two or three.

Set \(Y=2^{45},\ V=\prod_{p\le Y}(1-1/p)\). The
[Rosser–Schoenfeld product bounds, Theorem 8](https://doi.org/10.1215/ijm/1255631807)
give \(V>(1-1/\log^2 Y)e^{-\gamma}/\log Y>.0175\). Even
charging two roots at every prime \(5\le p\le Y\) gives
\[
 \prod(1-2/p)\ \ge\ (3V)^2\prod_{j\ge4}(1-1/j^2)
     =\tfrac34(3V)^2,\qquad
 \sum 2/p\le -2\log(3V)<6 .
\]
Use the order-21 Bonferroni lower polynomial for the actual
active primes. Its deficit from the complete product is at
most \(6^{22}/22!\) by the next even polynomial. An intersection
at order \(j\) consists of at most \(2^j\) classes modulo the
product of those primes by CRT. Thus the total rounding loss
is at most \(\sum_{j=0}^{21}2^{46j}<2^{967}\).
There are at least
\[
 J\left[\tfrac34(3\cdot .0175)^2-\frac{6^{22}}{22!}\right]-2^{967}
               > 2^{1010}
\]
screened positions **per tag**. This is a global supply bound.
The short local scan prices below use a separate density model.

## Paid operations

Compute \(B=V_{2^{d-1}}\) by \(d-1\) squares minus two.
From \(B\), compute \(P_A(B),P_b(B)\) where
\(P_i(V_j)=V_{ij}\). Share \(P_2(B)=B^2-2\). For each
remaining index bit, the pair \(P_i,P_{i+1}\) requires
the product \(P_iP_{i+1}-B\) and one of the two squares
minus two. Finish with \(d-2\) doublings of \(P_A\) and a
single addition of \(P_b\). The replay uses \(-V\) with
doubling \(x\mapsto2-x^2\). Both short indices are odd,
so both short polynomials preserve this sign. For each pair
the replay forms the middle product by
\(2xy=x^2+y^2-(x-y)^2\) and modular halving.

Let \(m=\operatorname{bits}(A)+\operatorname{bits}(b)-2\le3W+3\).
The conservative counts are

| Path | Squares | Products | Linear operations |
| --- | ---: | ---: | ---: |
| First | \(2d-2+m\) | \(m\) | \(2d-1+2m\) |
| Replay | \(2d-2+3m\) | 0 | \(2d-1+7m\) |

The replay counts two operations for conditional addition and
halving. At two square times per product both paths take at
most \(H+7W+4\) square equivalents. Evaluating the generic
polynomial \(P_h(X)+P_l(X)\) by a division-free circuit requires
multiplicative depth at least \(\lceil\log_2 h\rceil=H-1\) by
degree doubling. This bound concerns that polynomial in a free
variable. It allows different primality criteria and specialized
computations at \(X=4\bmod N\).

The [single-index half-trace ladder](quadratic_line_radius_strip_riesel.md)
on the same input uses two squares per leading bit of \(c\),
then one per tail step. Write \(p=H-d-1,\ z=d-2\).
It charges \(2p+z\) squares and \(4p+2z\) linear operations.
At the minimum height it costs 38.58–50.12 T4-days per primary
test. The opposite traces use one long doubling chain with
two short index calculations at the shared checkpoint.

### Proof prices

At the unmeasured extrapolation of 6.6899224 ms per modular
square and 0–1 ms per linear operation the projected days are

| \(H\) | First test | Successful proof plus replay |
| ---: | ---: | ---: |
| 332192807 | 25.72–29.57 | 51.44–59.13 |
| 664935565 | 51.49–59.18 | 102.97–118.36 |
| 730701265 | 56.58–65.04 | 113.16–130.07 |
| 799153293 | 61.88–71.13 | 123.76–142.26 |
| 864918993 | 66.97–76.98 | 133.94–153.96 |

The last four rows delimit the original and shifted ranges.
Holding the square cost fixed across this size increase is
optimistic. Merely doubling that charge at the largest height
would put proof and replay at 267.88–287.91 days before any
screening or the 75-day reserve.

## Direct search model

For the quadratic sequence on any fixed tag let
\(\chi(p)=(2/p)\). The heuristic singular constant is
\[
 C=3\prod_{p\ge5}\left(1-\frac{\chi(p)}{p-1}\right)
   =\frac9{4L(1,\chi)}
     \prod_{p\ge5}\left(1-\frac{\chi(p)}{(p-1)(p-\chi(p))}\right).
\]
Here \(L(1,\chi)=\log(1+\sqrt2)/\sqrt2\), also obtained by
integrating the generating function of the periodic character.
The second product through 65,536 gives \(C\simeq3.70011\).
The remaining absolute log correction is below \(2/65534\)
by comparison with the full inverse-square tail.

At \(B=2^j\), model the raw prime rate as \(C/\log N\)
and the survival fraction as \(C e^{-\gamma}/\log B\).
This replaces the finite Mertens product by its leading term
and sets the remaining quadratic character product to one.
The conditional probability is therefore
\(p_B=e^\gamma j/H\) using \(H\log2\) for \(\log N\). The
divisibility bias has already been credited in the screen.
The prime density model in this short range and independence
between surviving labels are unverified. In particular the
proof-speed gain and an assumed ranking gain have no empirical
joint estimate.

Use \(\lceil\log(.5)/\log(1-p_B)\rceil\) primary tests and one
separate replay. Allow 75 days for construction, retries,
validation and other overhead. TF25 and TF36 budget ten
additional days for sieve setup and application plus 1 ms
per raw slot. TF45 below uses 10 microseconds per active prime
and separately priced generation, application and slot visits.
Take a power-of-two scan giving at least 1.25 times the modeled
required survivor count in expectation. At the minimum height
this is \(2^{26}\) raw slots. Prices assume that the scan
actually fills the planned list. They include no fitting,
inference or candidate ranking.

| Sieve | Modeled survival | Prime probability | Tests | T4-years, 365.25 days each |
| --- | ---: | ---: | ---: | ---: |
| TF25 | .11989 | \(1.34039\cdot10^{-7}\) | 5,171,233 | 364,176–418,612 |
| TF36 | .08325 | \(1.93016\cdot10^{-7}\) | 3,591,134 | 252,900–290,703 |
| TF45 | .06660 | \(2.41270\cdot10^{-7}\) | 2,872,907 | 202,320–232,562 |

Through TF36 the one-year plan allows nine primary tests at
the fused price or eight with the linear charge, plus one replay.
Half odds would require 7.4125% or 8.2996% per independent
test. With TF45 priced at 10 microseconds per active prime the
capacities are seven and six, requiring 9.4276% or 10.9101%.
At \(H=864918993\) TF45 projects to 7,480,090 tests and
1,371,523–1,576,536 T4-years, even at the fixed square cost.

### TF45 sensitivity

Approximate the active prime count \(P\) by half of the first
four terms of the logarithmic integral expansion at \(B\).
This gives \(5.83356\cdot10^{11}\) active primes. Storing one
64-bit prime and both root positions takes roughly 13,039 GiB.
Streaming batches of \(2^{20}\) such records takes 24 MiB
plus the 8 MiB scan bitmap, the segmented prime sieve and
workspace. The larger endpoint uses a 32 MiB scan bitmap.

For an illustrative serialized price, charge 10 ns per odd
integer for segmented prime generation, 50 ns per possible
strike with at most \(6S+2P\) strikes on \(S\) raw slots by
the reciprocal bound, and 1 ms per raw slot. At the minimum
height these total 2.0361, .6754 and .7767 days respectively.
The remaining cost per active prime must cover generation of
both translated roots, including the modular powers.

| Total sieve allowance | Available per active prime | Affordable tests at the two prices |
| ---: | ---: | ---: |
| 10 days | .96444 µs | 9, 8 |
| 30 days | 3.92661 µs | 9, 7 |
| 71.006 days | 10 µs | 7, 6 |
| 678.669 days | 100 µs | 0, 0 |

These are resource scenarios. A full-size throughput measurement,
the number of actual survivors in a short scan and a selection
method reaching the required prime probability are outstanding.
Even the favorable TF45 estimate saves only about a fifth of the
[earlier direct projection](quadratic_line_deep.md) at fused cost.

## Controls and reproduction

The [small replay](quadratic_line_radius_strip_singular_grid_sparseproof.py)
found 19 primes among 166 initial labels and 38 among 512
fresh labels. The common screen left 87 and 278 respectively
and retained every prime. Both opposite-trace paths and the
single-index control agreed with FLINT primality on every input.
The subtracted comparison missed all 57 primes. The first run
used a direct adjacent-trace pair for the single index. The
second used the priced half-trace control and negative-trace
replay. The two local M4 runs took .09 and .11 CPU seconds,
.12 and .13 wall seconds, peak RSS 30,785,536 bytes. No target
powers, full sieves, GPU, cloud or model training.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_sparseproof.py
~~~
