# Checking many Fourier return times at once

The [common chirp period](proth_cm58wrapchirp.md) gave 14 new
divisors. Extending its group-order search to 49 multiples found
**119 further composites** in the prize-size pool. The current
counts are **55,921,555 excluded** and **11,187,309 unresolved**.
An independent search recovered exactly the same 119 pairs.

A convolution tests a whole interval of multiples with roughly
square-root work in the interval length. At 263,425 multiples it
ran 7.38 to 23.23 times as fast as a direct recurrence in the two
benchmarks. On a separate set of 515 small inputs, adding the
49-multiple filter before Proth cost about twelve times as much
as Proth alone. Even granting all the divisors from \(2^{40}\)
multiples at zero cost gives less than a 13-fold gain in prime odds in
the independent sieve model below. [Replay and mask](proth_cm58wraprange.py)

## What the interval detects

Let \(M=332192807,\ s_i=3073+6i,\ 0\le i<2^{26}\),
\(n_i=1+29s_i^2 2^M\), and \(w=58s_i2^{(M-1)/2}\bmod n_i\).
Then \(w^2=-58\bmod n_i\). Write
\[
 \lambda+\lambda^{-1}=w,\qquad
 T=\operatorname{lcm}(1,\ldots,41)=219060189739591200,\qquad
 z=\lambda^T.
\]
Use the quadratic algebra if the roots are outside the base ring.
Define \(V_j(x)=v^j+v^{-j}\) when \(x=v+v^{-1}\), so
\(V_0=2,V_1=x,V_{j+1}=xV_j-V_{j-1}\). The common trace is
\(A=z+z^{-1}=V_{T/2}(-60)\bmod n_i\). For all labels use one
integer
\[
 H_D=\prod_{j=1}^D (V_{jT/2}(-60)-2).
\]
The individual factors are the cyclic determinants at times
\(jT\) modulo each label. For every prime \(p\) dividing a live
label, \(p>947918838\) and the quadratic has distinct roots modulo
\(p\). Thus \(p\mid H_D\) exactly when the order of \(z\) there
is at most \(D\). At an individual time this detects the primes
in the [singular trace](proth_cm58wrapchirp.md). The determinant
can carry higher multiplicities than the trace.

The test needs only the residues of the product. A proper GCD
certifies a composite. If a product GCD equals the candidate, one
can subdivide the range and check individual factors. Only a
verified proper divisor permits removal. In particular a full GCD
can occur on a prime.

## Full-size projection without computing the full product

For an odd prime with \((-58/p)=1\), set \(c=(-62/p)\).
The two roots for \(\lambda\) are exchanged by Frobenius when
\(c=-1\) and fixed when \(c=1\). Hence \(\lambda^{p-c}=1\).
For \(d=p-c\) set \(r=d/\gcd(d,T)\). The order of \(z\)
divides \(r\). The previous search covered \(r=1\).

Take each even \(e\mid T\), every \(2\le r\le49\) with
\(\gcd(r,T/e)=1\) and both signs. Test \(p=er+c>947918838\)
for primality and the two required symbols. This generates the
specified group orders once each, since necessarily \(e=\gcd(d,T)\).
It can miss factors with larger \(r\) and smaller actual order.
For a surviving \(p\), compute both roots of
\(s^2=-(29\cdot2^M)^{-1}\bmod p\). Each gives at most one
index in the list because \(p\) exceeds the largest multiplier.

| Measurement | Count |
|---|---:|
| Signed candidates above the cutoff | 1,155,592 |
| Primes | 192,378 |
| Primes matching both characters | 61,781 |
| Roots giving an original index | 673 |
| Previously unresolved indices with a factor | 119 |
| Of these, actual order one for \(z\) | 7 |
| Of these, actual order 2 to 49 for \(z\) | 112 |

The largest new divisor is 85,299,097,801. All 119 are distinct
and divide their candidates exactly once, checked modulo \(p^2\).
The search used FLINT primality and modular square roots. A second
calculation used deterministic seven-base Miller–Rabin in the
64-bit range, reciprocity and Tonelli–Shanks for \(\sqrt{-58}\)
followed by scaling. The replay verifies the first return of
each pair using the \(V_j\) recurrence and a second-kind Lucas
calculation. It also checks the three-convolution algorithm below
on the 7,464-bit product of the squares of all 119 primes, after
discovery. The actual search enumerated possible divisors. It
did not evaluate the grid on millions of full-size moduli.

For index \(39{,}649{,}455\), the actual order of \(z\) is seven.
At the shorter time \(t=2{,}089{,}164\), the second-kind Lucas
number \(|v_{522291}(-60)|\) has 3,084,901 bits. Reducing the
sparse candidate modulo that integer and taking a GCD gives
\(3{,}760{,}495{,}201\). The exact normalized Fourier trace at
that time is **−3,760,495,201**. The index and time were chosen
using the known witness.

## Three polynomial products for a range

This extends the [geometric second stage](chirp.md) to reciprocal
pairs in a quadratic algebra. It uses scaled coefficients to retain
factors at noninvertible denominators. Let \(L\ge1,\ h\ge1\),
\(b=2L+1,\ D=bh+L\), and abbreviate \(V_j=V_j(A)\). Set
\[
 P(Y)=\prod_{j=-L}^L(Y-z^j),\qquad
 Q(Y)=Y^{-L}(1-Y^{-1})P(Y),\qquad
 C=\prod_{j=1}^L(2-V_j).
\]
At a center \(a=bi\) we have
\[
 Q(z^a)=(V_a-2)\prod_{j=1}^L(V_a-V_j),\qquad
 (V_a-V_j)^2=(V_{a+j}-2)(V_{a-j}-2).
\]
The blocks \([bi-L,bi+L]\) partition \([L+1,D]\).
Multiplying the squared rows therefore gives
\[
 R^2=\left(\prod_{i=1}^h C Q(z^{bi})\right)^2
     = C^{2h}\prod_{j=L+1}^D(V_j-2)
             \prod_{i=1}^h(V_{bi}-2).
\]
The product has the same prime support modulo the candidate as
\(H_D\). Taking \(L=4,h=5\) covers the 49 multiples.

### Coefficients without division

Write \(P(Y)=\sum c_jY^j\). Since the roots are reciprocal pairs
and one, \(c_0=-1,\ c_{b-j}=-c_j\). Comparing coefficients in
\[
 (Y-z^L)P(zY)=z^b(Y-z^{-L-1})P(Y)
\]
and multiplying by the conjugate of \(z^j-1\) gives
\[
 (2-V_j)c_j=(V_{L+1}-V_{L+1-j})c_{j-1}.
\]
Compute \(C c_j\) for \(0\le j\le L\) as minus the product of
the first \(j\) numerators and the last \(L-j\) denominators.
This is a Laurent polynomial identity before specializing \(z\),
so even a zero denominator is allowed. Fill the other half by
antisymmetry. Differencing adjacent coefficients and shifting
gives \(C Q(Y)=\sum_{t=-L-1}^{L+1} q_t Y^t\).

### Geometric evaluation

Define \(K_j=(z^b)^{j(j-1)/2}\). Then \(K_{-j}=K_{j+1}\) and
\[
 C Q(z^{bi})=K_i^{-1}\sum_t q_t K_t^{-1} K_{i+t}.
\]
Reverse the first list for convolution. Conjugation supplies the
inverses. With \(z^2=Az-1\), a product of lists with entries
\(a+bz,c+dz\) uses three base-ring convolutions, computing
\(ac,bd,(a+b)(c+d)\). The final imaginary coordinate must vanish
and is checked on every row. With \(L,h\) of order \(\sqrt D\)
this takes \(O(L+h)\) modular operations plus three polynomial
products of length \(O(L+h)\), after computing \(A\). The width
of each residue still grows with the candidate.

## Checks and timings

All 320 direct grid comparisons passed, including 151 nonunit
scales. Separate companion-matrix calculations checked 790 rows
in 160 cases, 122 with nonunit scales. The benchmark below uses
\(n=1+29\cdot2^m\), \(h=2L+1\), and medians of three CPU runs
in milliseconds. Both start from \(A\). The direct loop uses FLINT
integers and also computes the repeated center and scale factors
for exact equality of the outputs.

| \(m\) | Multiples \(D\) | Grid ms | Direct ms | Direct / grid |
|---:|---:|---:|---:|---:|
| 127 | 85 | 0.075 | 0.032 | 0.43 |
| 127 | 16,705 | 0.808 | 5.032 | 6.23 |
| 127 | 263,425 | 3.450 | 80.137 | 23.23 |
| 511 | 85 | 0.449 | 0.073 | 0.16 |
| 511 | 16,705 | 6.363 | 9.555 | 1.50 |
| 511 | 263,425 | 18.149 | 133.871 | 7.38 |

For a complete small screen use indices 0 to 255 at each exponent
and discard numbers divisible by a prime through 1,024. First
try the GCD at \(T\), then the 49-multiple grid if needed.
Direct base-three Proth, Python modular powering and FLINT primality
tests agreed on every input.

| \(m\) | Prime | Factor at \(T\) | Additional factor | Missed composite | Direct Proth ms | Filter plus remaining Proth ms |
|---:|---:|---:|---:|---:|---:|---:|
| 55 | 18 | 18 | 8 | 83 | 0.266 | 5.587 |
| 111 | 20 | 14 | 7 | 86 | 0.476 | 7.549 |
| 223 | 10 | 9 | 7 | 102 | 0.900 | 13.586 |
| 447 | 5 | 11 | 3 | 114 | 3.351 | 33.975 |

The combined time adds the timed filter to the measured FLINT
Proth cost on the survivors. All 53 primes survived and 77 of
462 composites were removed. These measurements are specific to
the implementations and small inputs.

## How much can any fixed shared integer remove?

Suppose a shared nonzero integer \(H\), independent of the label
selection, satisfies \(\log_2|H|\le X=2^y,\ y\ge70\). Give the
screen every prime in its support for free. Use the independent
trial-prime model in which a prime \(p>B=947918838\) with
\(\chi(p)=(-232/p)=1\) removes fraction \(2/p\) of the remaining
composites. The two roots for \(s\) give the two residue classes.
The model treats each composite's \(s\) as uniform at each prime
and retains all primes. The resulting multiplier on prime odds is
\[
  G(H)=\prod_{\substack{p\mid H,\ p>B\\\chi(p)=1}}(1-2/p)^{-1}.
\]
The bounds on this product are mathematical. Their interpretation
as gains assumes independent uniform residues, which the actual
finite pool need not have. In particular the model cannot justify
a limit for an integer chosen after inspecting the factors of the
pool.

The common integer \(H_D\) is nonzero because the roots of
\(x+x^{-1}=-60\) have magnitudes \(\rho=30+\sqrt{899}\) and
\(1/\rho\). Since \(T/2\) is even, each positive factor is
below \(\rho^{jT/2}<2^{3jT}\). Use the bit length of
\(3TD(D+1)/2\) for \(y\).

| Multiples \(D\) | \(y\) | Upper bound on \(G(H_D)\) |
|---:|---:|---:|
| 49 | 70 | 8.764 |
| \(2^{40}\) | 139 | 12.432 |
| \(2^{4096}\) | 8,251 | 448.410 |
| \(2^{1{,}000{,}000}\) | 2,000,059 | 105,457 |
| \(2^{3{,}500{,}000}\) | 7,000,059 | 369,056 |

The same last two bounds apply to a wider class of fixed screens.
Start with numbers \(a+b\sqrt{-58}\) with both coefficients of
magnitude at most \(2^{64}\). Compute at most \(r\) gate outputs
by binary addition, subtraction and multiplication, and expose
prime divisors of their nonzero norms. An output vanishing modulo
\(p\) after specializing \(\sqrt{-58}\) to \(w\) forces that norm
to vanish modulo \(p\). Initial complex magnitudes are below
\(2^{68}\). An upper bound on all magnitudes starting above two
can be squared at each gate. Therefore the product of at most
\(r\) nonzero output norms has binary logarithm at most
\(136r2^r\). For \(r=2{,}000{,}000\) and \(7{,}000{,}000\)
use \(y=r+59\). This argument covers fixed screens whose success
comes from shared divisors. Candidate-dependent calculations or a
different signal have other possibilities.

### Explicit bound for the split primes

There are at most \(X/y\) prime factors above \(X\). Their
contribution to \(\log G\) is at most \(2.001/y\). Below \(X\),
use \(-\log(1-2/p)\le 2/(p-2)\). It suffices to bound
\[
  W=\sum_{B<p\le X}\frac{1+\chi(p)}p,\qquad
  \log G\le\frac{B}{B-2}W+\frac{2.001}y .
\]
Write \(a(m)=\sum_{d\mid m}\chi(d)\ge0\),
\(A(u)=\sum_{m\le u}a(m)\), and \(L_1=L(1,\chi)\). Partial
sums of this period-232 character lie between −4 and 8 and
vanish at period endpoints. Direct summation through 2,320
with tail at most \(8/2320\) gives \(L_1>0.4\).
For \(r=\lfloor5\sqrt u\rfloor\), expand
\(A(u)=\sum_d\chi(d)\lfloor u/d\rfloor\) and compare with
\(uL_1\) through \(r\). The floors cost at most \(r\), and
each tail at most \(12u/(r+1)\) by decreasing weights. Hence
\[
              |A(u)-uL_1|<10\sqrt u .
\]

Let \(\Lambda_a(p^j)=(1+\chi(p)^j)\log p\), zero elsewhere.
Logarithmic differentiation of \(\zeta(s)L(s,\chi)\), or
coefficient comparison, gives
\[
  \sum_{m\le Y}\Lambda_a(m)A(Y/m)
       =\sum_{n\le Y}a(n)\log n\le A(Y)\log Y .
\]
For \(Y=2^{40}e^v\), \(m\le e^v\), the relative error in
\(A(Y/m)\) from \(L_1Y/m\) is below \(25/2^{20}<1/32768\).
All terms are nonnegative. Thus
\[
 U(v)=\sum_{m\le e^v}\Lambda_a(m)/m
       \le\frac{32769}{32767}(v+40\log2).
\]

Set \(t=\log X\), \(\delta=\min(0.011,6/t)\), \(z=\delta t\)
in this bound only. The Euler logarithm at \(1+\delta\) counts
nonnegative contributions from every prime power. At exponent one,
the powers \(p^j\le2^{70},\ p\le10^6,\ j\le5\) contribute at
least 2.31, by rounding each term down to a multiple of \(10^{-12}\).
These terms are disjoint from \(W\). The total loss on both sets
when passing to \(1+\delta\) is bounded by the loss over all
prime powers up to \(X\). Integrate the decreasing weight
\(g(v)=(1-e^{-\delta v})/v,\ g(0)=\delta\) against \(dU(v)\)
and integrate by parts. This gives at most
\[
 E=\frac{32769}{32767}
       \left(40z/y+\int_0^z (1-e^{-u})\,du/u\right).
\]
The replay bounds the integral from above by the degree-35 Taylor
sum \(\sum_{j=1}^{35}(-1)^{j+1}z^j/(j\cdot j!)\), using the
sign of the exponential remainder.

Finally \(\zeta(1+\delta)\le1+1/\delta\) and
\(L(1+\delta,\chi)<0.43\). For the latter sum the partial
character sums at \(j\) times \(j^{-s}-(j+1)^{-s}\) through
\(j=2319\), adding at most \(8/2320\) for the tail. For
\(j\ge3\), \(s x^{-s-1}\) decreases with \(s\ge1\) on
\([j,j+1]\), so the endpoint \(s=1\) bounds a positive term
and \(s=1.011\) bounds a negative one. The first two terms
use \(1.011/(j(j+1))\) as a weight bound. Ball arithmetic gives
an upper bound below 0.428088. Collecting terms proves
\[
              W\le \log((1+1/\delta)\,0.43)-2.31+E .
\]

## Effect on the goal and reproduction

With the [existing planning assumptions](proth_cm58wraploglift.md)
the mean is 1.78825 primes across the remaining 11,187,309 labels,
or \(p=1.78825/11187309\) per trial. The ceiling of
\(-\log 2/\log(1-p)\) is **4,336,336**. At 2,300,000 seconds per
test with one replay and 1,000 seconds setup that is about
**316,260 T4-years**, down from 316,264 before these two searches.
A budget of twelve new tests at equal independent quality requires
\(q=1-2^{-1/12}\) per test for 50%. The corresponding ratio
\(q(1-p)/(p(1-q))\) exceeds 372,001. This is the odds gain
required on this family under those assumptions. Even a free
filter spanning the last row of the table falls short in this
model. Enlarging the Fourier period range is therefore a poor
route to the one-year target.

SHA-256 for sorted pairs of little-endian 32-bit index and 64-bit
divisor, followed by the byte-per-index mask, is

~~~text
f676eaaa2e35b56b21e8b47e49807e862178848b71d517d915c0b41f98bf47c5
0cef95ebddb4af240ece15e05e0173b3690c0bfad6b6bea0de9b681c13b1ab34
~~~

The replay took 2.435 internal CPU seconds, 2.79 seconds elapsed
and 225,607,680 peak resident bytes on one low-priority thread.
Development runs and independent checks were additional. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraprange.py
~~~
