# A perfect screen for divisors shared across balanced labels

In the measured 16–32 million trial interval, a screen for shared
prime divisors alone would have eliminated **272,998 of 7,450,408**
positions. That is **3.66% of the pool** and 91.05% of the exclusions
actually found in the interval. A simulation respecting the shared
exponent congruences gave 271,956. The actual pass reproduced the
[32-million mask](grid_parallel_sqlines.md).

For the **7,146,230** current survivors, consider an ideal screen
which finds every remaining prime divisor shared by two or more
labels at no cost. In the model below, even counting arbitrarily
large divisors, expected eliminations are below **49.742%**. At
least 3,591,553 labels remain in expectation. The probability of
cutting the required exhaustive tests by a factor of 2.5 or more
is below 0.00029 **within the model**. Unknown correlations across
real primes are the main limitation. [Replay](grid_parallel_sqallhits.py)
· [Native measurement driver](grid_parallel_sqallhits.cpp)

## Measured control

Freeze the 7,450,408 candidates remaining at 16 million. At each
of the 235,583 primes \(p=1\bmod12\) from 16 to 32 million, gather
all hits in that frozen set. This counts even a later hit on a
label already eliminated in the interval. A shared hit requires
two distinct members of the frozen set at the same prime.

| Measure | Actual bases | Simulated bases |
|---|---:|---:|
| Primes with one hit | 27,981 | 28,064 |
| Primes with multiple hits | 61,179 | 61,009 |
| Total incidences | 305,979 | 305,092 |
| Distinct labels hit | 299,844 | 298,969 |
| Distinct labels hit by a shared prime | 272,998 | 271,956 |
| Maximum hits at one prime | 484 | 418 |

For the synthetic control, at each p use \(2s^2,t^2\) as bases in
place of 2 and 3 with fresh uniform nonzero s and t in the field.
One pair of bases serves the whole grid at that prime. These choices
give exactly the two quadratic-character constraints below. The
model predicts 304,853.92 incidences and 298,701.19 distinct hits
from its one-label marginals. The simulation uses seed 576183. This
single comparison tests an interval already covered by the actual
trial sieve. It gives limited information about larger divisors.

The replay builds a temporary variant of the existing line sieve.
It validates all hits in the frozen set by direct substitution,
preserves its starting membership throughout the interval, then
folds the real hits back into the mask to check the SHA-256.

## What sharing implies

Use \(N_i=1+(3^{a_i}2^{b_i})^2\) with
\(a_i=2r_i+1,\ b_i=2v_i+1\) and the [balanced construction](grid_parallel_sqprimitive.md).
The exponent pairs are primitive, odd, and satisfy
\(a_i+b_i=0\bmod4\). Distinct labels cannot divide each other.
Indeed each is 1 modulo 2916 and their largest to smallest ratio
is below 256. A nontrivial integral quotient would be at least
2917. Every shared prime therefore certifies both labels composite.

Write \(p=4h+1=1\bmod12\). At p let X and Y represent the exponents
of 3 and 2 in a generator of the multiplicative group. Model X and
Y as independent uniforms modulo \(4h\) with the forced parities
\(X=0\bmod2,\ Y=h\bmod2\). These parities follow from quadratic
reciprocity. The hit condition is
\[
                    a_iX+b_iY=\pm h\bmod4h .
\]
For a primitive pair choose integers c,d with \(a_i d-b_i c=1\).
The change to \(U=a_iX+b_iY,\ V=cX+dY\) is invertible. U and V
are independent uniforms on their parity classes h and dh. Thus
the chance i is hit is \(1/h\).

For another label j put \(\Delta=a_i b_j-a_j b_i\). It is nonzero
since the pairs are primitive and distinct. It is divisible by four
since \(a+b=0\bmod4\) at both positions. We have
\(a_jX+b_jY=tU+\Delta V\) for odd t. Given a hit at i, a hit at j
requires and suffices that \(2h\mid\Delta V\). Writing
\(V=dh+2u\) with u uniform modulo \(2h\), this means \(h\mid\Delta u\).
Consequently
\[
 \Pr(i,j\text{ both hit at }p)=\frac{\gcd(h,\Delta)}{h^2}.
\]
The replay checked 2,925 pair instances by exhausting both parity
classes at small primes.

For the forward estimate fix the current list and draw fresh
independent fields at each \(p>32\,000\,000\) with \(p=1\bmod12\).
Drop any simulated hits whose affine congruence has index at most
16,384, since those short periods were already screened. Indeed
the congruence in the coordinates r,k of the balanced strip is
\[
        (X-Y)r-2Y k=(h-X-(2H+1)Y)/2\bmod h.
\]
Its lattice index is \(h/\gcd(h,X-Y,2Y)\). By the
[geometry bound](grid_parallel_sqlines.md#a-limit-on-any-single-repeated-factor)
each retained set has at most 6,397 hits. Keep the entire set if it
has two or more hits, otherwise keep the empty set. The calculations
below may include previously tried primes again when taking upper
bounds. The model treats the fixed grid as input and randomizes
unknown local arithmetic. It supplies no deterministic bound on the
actual combined incidence count.

## Bounding all remaining incidences

Let \(B=32000000,\ T=80000000000000,\ n=7146230\).
For one fixed label i, bound the probability of a shared hit in
each field before summing. Up to T, charge every hit, even a single.
For larger p take the union bound over partners using the pair
formula. This gives a bound \(\mu\) on the sum per label.

### Above T

Every determinant has magnitude at most
\((2H+1)(2R+1)=17406100377472155\). The largest divisor count in
this interval is 46,080, attained at 17328426347232000. To verify
the maximum it suffices to enumerate weakly decreasing exponents
on consecutive primes, since sorting the exponents this way
minimizes the integer for its exponent multiset.

Put \(L=\lfloor(T-1)/4\rfloor\). Extend the sum to all integers
\(h>L\). For each partner j,
\[
 \sum_{h>L}\frac{\gcd(h,\Delta)}{h^2}
   =\sum_{d\mid|\Delta|}\frac{\varphi(d)}{d^2}
                       \sum_{m>L/d}\frac1{m^2}
   \le\frac{2\tau(|\Delta|)}{L}.
\]
The last step uses \(\sum_{m>x}m^{-2}\le2/x\), by integration
for \(x\ge1\) and the full sum for \(0<x<1\).
Across all partners this contributes below **0.033**.

### Between B and T

An explicit positive majorant avoids enumerating primes through
80 trillion. For \(s>1\), multiply the four Dirichlet L-functions
modulo twelve. Taking logs and using character orthogonality gives
\[
 F(s)=\sum_{\chi\bmod12}\log L(s,\chi)
     =\sum_{\substack{p^j=1\bmod12\\j\ge1}}\frac4{j p^{js}}.
\]
Each L-value uses four Hurwitz zeta values via
\(12^{-s}\sum_{a=1,5,7,11}\chi(a)\zeta(s,a/12)\).

Choose 29 distinct increasing rational nodes in \((0,1/2)\)
by rounding \(4096(1-\cos(\pi j/60))\) to integers and dividing
by 8192. Reflect them across \(1/2\) for the other 29 nodes. Form
the polynomial P of degree at most 118 taking value zero at 0 and
the left nodes, one at the midpoint, the right nodes and 1, with
derivative zero at the 58 noncentral interior nodes. The replay
checks the ordering and exact polynomial congruences.

On \([0,1]\), P majorizes the indicator of \([1/2,1]\).
Its derivative has 58 prescribed roots and a root inside each of
59 gaps with equal endpoint values by Rolle's theorem. This fills
its degree of 117. Every root is simple, and on the transition gap
the derivative is positive. Its sign alternates at each root,
so every prescribed left node is a local minimum at zero and
every prescribed right node a local minimum at one.

With \(u=\log 2/\log T\), write \(P(x)=\sum_{k=1}^{118}c_k x^k\).
Weighting each term by \(P(p^{-ju})\) and subtracting the exact
low prime-power sum gives
\[
 \sum_{\substack{B<p\le T\\p=1\bmod12}}\frac4{p-1}
 \le \left(1+\frac1B\right)
 \left(\sum_k c_k F(1+ku)-
       \sum_{\substack{p^j\le B\\p^j=1\bmod12}}\frac4{jp^j}\right)
 <0.655.
\]
At 512-bit interval precision the two contributions together
are below **0.688** per label. This first-moment bound requires the
individual field model and permits arbitrary dependence across
different primes.

## From incidences to distinct eliminations

With independence across fields, the probability of no shared hit
for label i is the product of the individual avoidance probabilities.
Each hit probability is at most \(4/B\). Using
\(\log(1-x)\ge-x/(1-x)\) gives
\[
 \mathbb E Z/n\le \rho=1-\exp[-0.688/(1-4/B)]<0.49742
\]
for the number Z of distinct eliminations.

To bound a large improvement, expose the independent hit sets one
at a time. Let \(K=6397\). Given the previous sets, the increase Y
in conditional expected union size from using the next set S
instead of an empty set is between 0 and \(|S|\le K\). The change
in conditional expectation on revelation is Y minus its conditional
mean. By convexity, for \(t>0\) the conditional exponential moment
of this centered change scaled by \(t/K\) is at most
\(\exp((e^t-1-t)\mathbb E|S|/K)\).
Multiplying the bounds uses
\(\sum\mathbb E|S|\le n\mu\) with \(\mu=0.688\).
Apply exponential Markov with \(t=\log(1+\delta/\mu)\).
For any \(\delta>0\),
\[
 \Pr(Z\ge n(\rho+\delta))
   \le \exp\left[-\frac nK\left((\mu+\delta)
                     \log(1+\delta/\mu)-\delta\right)\right].
\]
The same inequalities hold for any finite cutoff and pass to the
union by monotone convergence. Substituting \(1-1/g\) for
\(\rho+\delta\) gives the model probability of reducing exhaustive
tests by at least g. It is below 0.00029 at \(g=2.5\) and below
\(1.2\cdot10^{-73}\) at \(g=110000\). These values describe
uncertainty inside the random-field calculation. One finite
calibration does not establish its accuracy in the far tail.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqallhits.py
~~~
