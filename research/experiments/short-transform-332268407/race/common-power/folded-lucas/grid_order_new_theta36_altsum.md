# One shared cube-root sweep for the weighted mark sum

The [two weighted lines](grid_order_new_theta36_circle.md) admit an
exact streaming calculation with polynomial storage. Both lines
together need one sweep to the cube root of the largest label, up to
polynomial factors in its bit length. This removes the two coordinate
lists and the per-label long sums of the [summatory method](grid_reciprocal_divisor.md).
The loop still extends past \(2^{110730944}\).

A polynomial-time truncation misses any mark with probability below
**\(3.52\times10^{-8}\)** over a fresh draw for each fixed eligible q.
It takes **8,972,518 primality decisions on average**, 1.0374% more
than simply testing the prime candidates after the same screen.
Both estimates assume exact individual primality decisions. The
small experiments check the arithmetic. [Replay](grid_order_new_theta36_altsum.py)

## Streaming the full word

Write \(n_{j,i}=a_j+iH\) for the two progressions of length
\(L=22500000\), with \(a_j=1+2Wq+SA_j,\ S=4Wq,\ H=SB\).
Use \(N=332192810,\ X=2^N,\ W=9699690,\ K=\lceil X/S\rceil\).
The field tag for this position is \(u^{jL+i}\).
Let \(T=\max n_{j,i}\) and \(D=\lfloor T^{1/3}\rfloor\).
The [binary Euler coefficient](grid_order_new_theta36_line.md#which-coefficient-to-read)
marks exactly the labels
\[
                  n_{j,i}=p m^2,\quad p\ \text{prime},
                  \quad v_p(m)\ \text{even}.
\]
The representation is unique because the exponent of p is odd
and all other exponents are even. Every label is 13 modulo 24, so
\(m\) is coprime to six and \(p=13\bmod24\).

For any positive modulus b, set \(g=(H,b)\). On line j, skip the
modulus unless \(g\mid a_j\). Otherwise the qualifying positions are
\[
 i\equiv -(a_j/g)(H/g)^{-1}\pmod{b/g},\qquad 0\le i<L.
\]
When \(b/g=1\) all positions qualify. Each modulus uses a common
step and inverse for the two lines.

* Walk \(c=13\bmod24\) up to D. Use \(b=c\) and visit the qualifying
  positions. When \(n_{j,i}/c\) is a square \(m^2\), test c for
  primality and check the parity of \(v_c(m)\) at a prime c. Add
  the tag if both conditions pass.
* Walk \(1\le m\le\lfloor\sqrt{T/(D+1)}\rfloor\) coprime to six.
  Use \(b=m^2\) and visit the qualifying positions. Add the tag
  when the integer \(p=n_{j,i}/m^2\) exceeds D and is prime.
  Here \(m\le D<p\) since \(T<(D+1)^3\), so \(v_p(m)=0\).

The two passes partition the represented labels by prime size.
Coincident labels on the two lines receive their own tags.
The sweep needs only its current indices, arithmetic workspace and
one running field sum. The replay also keeps per-position bits to
check the answer. Using a polynomial-time primality algorithm and
integer arithmetic, its time is bounded by
\[
 \left(D+2\sum_{j,i}\tau(n_{j,i})\right)\operatorname{poly}(\log T)
\]
since each visit charges a divisor c or a square divisor \(m^2\).
The [elementary divisor bound](grid_reciprocal_series.md#coverage-and-costs)
\(\tau(n)\le 4^6 n^{1/4}\) bounds all visits by
\(2(2L)4^6T^{1/4}<2^{83048249}\). Since
\(2^{N+25}<T<2^{N+27}\), even the initial loop limit lies between
\(2^{110730945}\) and \(2^{110730946}\), counting the lower endpoint.
This sweep remains exponential in the bit length.

## A short version with an explicit probability of missing a mark

Fix \(Y=2^{24}\). Keep exactly the marks with \(m\le Y\). For these
labels \(p>Y\) since \(n>Y^3\). At each label let h be its entire
part supported on primes through Y. A retained mark occurs exactly
when h is a square at most \(Y^2\) and \(n/h\) is prime.
Sieve the two progressions through Y and accumulate h, stopping on a
label as soon as the running product exceeds \(Y^2\). This gives one
primality decision per eligible position. The truncation cannot
create a mark. The general algorithm runs in polynomial time in the
bit length when the sieve limit and count of positions are polynomial.

For every fixed allowed q, condition on any B and any fixed i,j.
Draw the start uniformly on the specified K consecutive integers.
A missing mark requires \(n=p m^2\) with \(m>Y\) coprime to S.
For \(Y<m\le2^{60}\) the possible primes p lie in one reduced
progression modulo S in an interval of length \(SK/m^2\). The
[Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
bounds the chance for this m by
\[
 \frac{2S}{\varphi(S)m^2\log(K/m^2)}
 \le\frac{2(1+2^{-492})}{v\,m^2(221243920-120)\log2},
 \qquad v=\varphi(W)/W .
\]
Here \(K>2^{221243920}\) and \(q/\varphi(q)<1+2^{-492}\)
by the [seed bounds](grid_order_new_theta36_line.md#composite-marks).
For \(m>2^{60}\), the square condition alone contributes at most
\(1/m^2+1/K\), and \(\sqrt T<2^{166096419}\).

For \(R_Y=\sum_{m>Y,(m,W)=1}m^{-2}\), inclusion-exclusion at the
256 divisors of W gives \(|R_Y-v/Y|\le256/Y^2\). Indeed
\(\sum_{h>z}h^{-2}\) differs from \(1/z\) by at most \(1/z^2\)
by integral comparison, and each divisor d uses \(z=Y/d\) with
multiplier \(1/d^2\). A union bound gives
\[
 \Pr(\text{any missed mark})\le
 2L\left(\frac{2(1+2^{-492}) R_Y}{v(221243920-120)\log2}
            +2^{-60}+2^{166096419-221243920}\right)
 <3.52\times10^{-8}.
\]
This bounds a wrong field word too. It uses no independence between
labels and no distribution assumption for q. The calculation applies
to random starts. It gives no deterministic answer on a particular
saved batch.

## What does the truncation cost?

Let \(P=\prod_{19<p\le Y}p\) and \(V=\prod_{19<p\le Y}(1-1/p)\).
For fixed \(m\le Y,\ (m,W)=1\), the event \(h=m^2\) is exactly
\(m^2\mid n,\ (n/m^2,P)=1\). Since S is invertible modulo \(m^2P\),
the density in a full start period is \(V/m^2\). The error is at
most \(m^2P/K\) on K consecutive starts. The events for different m
are disjoint. The [primorial bound](grid_order_new_theta36_dilate.md#selection-without-a-correction)
gives \(P<2^{2Y}\), so even \(2L Y^3P/K<2^{-1000}\). Up to that error
the expected number of individual decisions is
\[
 2L V\left(\zeta(2)\prod_{p\mid W}(1-p^{-2})-R_Y\right)
   = 8{,}972{,}517.86\quad\text{to two decimals}.
\]
For \(m=1\) alone the expectation is \(2L V=8{,}880{,}395.59\)
to two decimals. The replay encloses V by rounding the product
upward at a scale of \(2^{96}\), allowing one unit of error per
factor. All additional tests concern potential composite marks.
The same individual prime tests on the ordinary survivors already
identify any prime. This establishes a cost for producing the
aggregate, with no advantage over those decisions for prime search.

## Reduced comparisons

Use \(W=6,\ q=503,\ X=2^{20},\ K=87,\ L=6\), with 512 pairs of
starts and one shared stride per pair. The full sweep agreed with
dense binary Euler products on every word and every one of 6,144
position visits, including repeats. There were 1,155 prime visits
and 1,296 marks, ten from the small-prime branch and 1,286 from
the large-prime branch. Separate repeated-prime controls included
\(13^3\) and \(13^5\). The short version agreed with independent
enumeration of every square multiplier through the cutoff.

| Y | Ordinary tests | Extra tests | Missed marks | Different words out of 512 |
|---:|---:|---:|---:|---:|
| 7 | 4,234 | 249 | 62 | 59 |
| 23 | 2,983 | 215 | 21 | 20 |
| 53 | 2,461 | 204 | 11 | 11 |
| 97 | 2,174 | 173 | 10 | 10 |

The small cutoffs deliberately expose omissions. The full-size
probability uses the preceding analytical bound. The replay including
the full screen-density computation took 0.625 single-thread CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_altsum.py
~~~
