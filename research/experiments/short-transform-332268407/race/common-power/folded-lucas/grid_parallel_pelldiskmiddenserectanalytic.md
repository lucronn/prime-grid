# A shared zeta-zero formula for the two-exponent grid

The ordinary Riemann zeta function gives a finite formula for the
whole **8 MiB prime bitmap** on the
[grid](grid_parallel_pelldiskmiddenserectangle.md). The two axes
enter through geometric sums. Each zero can be used for an arbitrary
subset count or for the whole map at once.

The useful signal comes very late. Even including **every zero
through height \(2^{2048}\)**, the unweighted full-grid estimate
lies within \(2^{-2089}\) of **half a prime**. The actual count is
an integer, so the omitted contribution has magnitude at least
\(1/2-2^{-2089}\). The proof is unconditional. An upper cutoff
sufficient for a rigorous full bitmap is \(2^{332277539}\).
This gap makes direct spectral summation impractical.

The [one-thread replay](grid_parallel_pelldiskmiddenserectanalytic.py)
certified a small prime by the zero formula alone. With 640 positive
zeros it correctly rounded all 16 subset counts on four small
labels. Packing those same approximate values directly into one
word gave a wrong answer.

## One compact window per label

Write \(D=2^{166096406}3^{104795165}\),
\(n=1+D16^i81^j\), \(0\le i,j<8192\). Set
\[
 L=2^{27},\quad m=2^{28},\quad h=h_n=\frac{\log n}{Ln},\qquad
 F(z)=\frac{\sinh(z/2)}{z/2}
       \left(\frac{\sinh(z/(2m))}{z/(2m)}\right)^m .
\]
Use the value one at zero. This is the bilateral Laplace transform
of the density W of a sum of independent centered uniforms, one
of width one and m of width \(1/m\). The density is supported on
\([-1,1]\), integrates to one and has \(W(0)=1\). The narrow uniforms
together stay inside the wide interval.

Interval logarithms give \(1<\log(n)/L<1.72\). Thus
\(h<2/(n+2)\le\log(1+2/n)\). In the sum
\(\sum_{k\ge2}\Lambda(k)W(\log(n/k)/h)\) at most the three integers
\(n-1,n,n+1\) occur. Both neighbors are even with odd factors.
Also n cannot be a proper prime power. Indeed \(n=3\bmod5\) excludes
even exponents. For an odd prime exponent q and \(n=u^q\) we would
have \(u=1\bmod3\), and \(1+u+\cdots+u^{q-1}\) would be an odd
divisor greater than one of \(n-1\). It must be a power of three.
Reduction modulo three gives \(q=3\), but then this sum is three
modulo nine and greater than three. Hence dividing the window sum
by \(\log n\) gives exactly the prime bit.

The transform of \(W(x/h)\) is \(hF(hs)\). The explicit formula
for the logarithmic derivative of zeta gives
\[
 \boxed{\ [n\text{ prime}]=\frac1L\left(
 F(h)-\sum_{\rho} n^{\rho-1}F(h\rho)
      -\sum_{k\ge1}n^{-2k-1}F(-2kh)\right) .\ }
\]
Here \(\rho=\beta+i\gamma\) runs over all nontrivial zeros with
multiplicity and both signs of the ordinate. To obtain the formula,
integrate \(-(\zeta'/\zeta)(s)n^s hF(hs)\) on the line of real part
two with measure \(ds/(2\pi i)\). Absolute convergence permits
inserting the von Mangoldt series. Shifting left gives the pole at
one and the two sums of zeros. The kernel is entire, so zero adds
no residue. The standard rectangular contour for the explicit formula
uses horizontal edges avoiding zeros with logarithmic derivative
\(O(\log^2 |t|)\) in fixed strips and negative odd left edges.
Here \(F(hs)\) decays as \(|s|^{-m-1}\) in each strip. On shifting
the left edge to minus infinity, \(n^{\Re s}e^{h|\Re s|}\) decays
geometrically.

## Sharing both axes

For weights \(\alpha^i\beta^j\) define
\[
 G(s)=D^s
 \left(\sum_{i=0}^{8191}(\alpha16^s)^i\right)
 \left(\sum_{j=0}^{8191}(\beta81^s)^j\right).
\]
Use \((\alpha,\beta)=(1,1)\) for the count or
\((2,2^{8192})\) for the map. A subrectangle changes just the limits.
For any single zero \(\rho\), let \(c_r=[z^r]F(z)\). Then
\[
 \sum_{i,j}\alpha^i\beta^j n^{\rho-1}F(h_n\rho)
 =
 \sum_{r\ge0}c_r(\rho/L)^r
 \left.\partial_s^r\left(
 \sum_{k\ge0}\binom{s-1-r}{k}G(s-1-r-k)
 \right)\right|_{s=\rho}.
\]
Indeed differentiation supplies \((\log n)^r\), and the inner
binomial expansion supplies the shift from \(n-1\) to n. For each
fixed r the inner expansion converges locally uniformly in s
because all \(n-1>1\). The outer sum then converges by the entire
series of F. Odd r vanish. The same identity applies to the pole
and trivial zeros. The finite zero cutoff below may use direct
summation over addresses for a given zero. The geometric expansion
illustrates the available sharing and has no uniform small truncation
claim at very high zeros.

## Explicit local estimates for the zeros

Put \(s=\sigma+it\), \(1<\sigma\le2\) and
\(Q(s)=-\Re(\zeta'/\zeta)(s)\). The symmetric Hadamard product
of the completed zeta function gives
\[
 Q(s)=\Re(1/s+1/(s-1))-\tfrac12\log\pi
     +\tfrac12\Re\psi(s/2)-\sum_\rho\Re\frac1{s-\rho}.
\]
The digamma series gives \(\Re\psi(z)\le 2+\log(1+|z|)\) for
\(\Re z>0\). In the sum of \(z/(k(k+z))\), bound terms through
\(\lceil|z|\rceil\) by \(1/k\) and the rest by \(|z|/k^2\).
The initial \(-\gamma_{\rm Euler}-1/z\) has negative real part.
Thus
\[
 Q(s)\le \Re\frac1{s-1}+2+\tfrac12\log(1+|s|/2)
                -\sum_\rho\Re\frac1{s-\rho}.
\]
All the subtracted terms are positive. At \(\sigma=2\), \(Q(s)>-2\)
by the absolutely convergent series and
\(\sum_{n\ge2}(\log n)/n^2<2\). Every zero within one unit of t
contributes at least \(1/5\). There are therefore at most
\(5(5+\tfrac12\log(|t|+4))\) zeros in that interval.

### Why even height \(2^{2048}\) misses the count

Put \(T=2^{2048}\). Every zero through T satisfies
\[
                 \beta\le1-1/80000 .
\]
First, when \(|\gamma|\le1\) a zero with \(\beta\ge3/4\) would
imply \(|s+1|/|s-1|\le|s|/\beta\) at \(s=\beta+i\gamma\), by
\[
 \zeta(s)=\frac{s}{s-1}-\frac12
             -s\int_1^\infty(\{x\}-1/2)x^{-s-1}\,dx .
\]
The left side is at least \(7/\sqrt{17}>5/3\), and the right side
at most \(5/3\).

For \(1\le|\gamma|\le T\) take \(\sigma=1+\delta\),
\(\delta=1/12000\). The trigonometric polynomial
\(3+4\cos x+\cos(2x)\) is nonnegative. Apply it in the von Mangoldt
series and keep just the chosen zero in the middle term. This gives
\[
 0\le3Q(\sigma)+4Q(\sigma+i\gamma)+Q(\sigma+2i\gamma)
 \le3/\delta+5710-4/(\delta+1-\beta),
\]
since \(5+16+4\log(T+2)<5710\). The claimed gap follows from
\(4/41710-1/12000>1/80000\).

The local count bound over at most \(T+1\) intervals of radius one
gives fewer than \(2^{2061}\) zeros of either sign combined.
Every grid label exceeds \(2^{332192812}\), so
\(|n^{\rho-1}|<2^{-4152}\) and \(|F(h\rho)|\le e^h<2\). The total
contribution through T after scaling by \(8192^2/L=1/2\) is less
than \(2^{-2090}\). The pole differs from half by at most
\(\max_n h_n^2\) by symmetry of W. The negative even zeros contribute
at most \(4n^{-3}/L\) per position by a geometric sum. This proves
the stated half-integer estimate for any truncation through T.

## A finite upper cutoff

For integer \(T\ge989\), group ordinates in successive unit intervals.
The local bound above for both signs together is at most
\(13(\log k+1)\) in \(k\le|\gamma|<k+1\), \(k\ge T\). Integrate the
decreasing majorant from \(T-1\) to obtain
\[
 \sum_{|\gamma|>T}|\rho|^{-m-1}\le
 \frac{13(\log(T-1)+1+1/m)}{m(T-1)^m}.
\]
Since \(|\sinh z|\le e^{|\Re z|}\), the error per label is at most
\[
 \frac{e^h}{L}\frac2h
 \left(\frac{2m}{h(T-1)}\right)^m
 \frac{13(\log(T-1)+1+1/m)}m .
\]
Use \(T=2^{332277539}\), \(1/h<n<2^{332277508}\), and
\(2m=2^{29}\). Then \(2m/(hT)<1/4\), \((T/(T-1))^m<2\) and the
final factor is below 16. The individual error is below
\(2^{-204593396}\). The sum of all bitmap weights is less than
\(2^{67108864}\), leaving a packed error below \(2^{-137484532}\).
Omitting the trivial zeros as well keeps the combined error below
\(2^{-137000000}\). With numerical error kept below \(1/4\), nearest
integer rounding recovers the whole map. No prize-sized zero list
or prime check was computed.

## Reduced checks

For \(n=13,\ m=4,\ L=3\), Arb counted exactly 640 positive ordinates
through 989. The pole minus these zeros and their conjugates gave
1.0001504528. The tail bound and all negative even zeros together
contributed at most 0.06603 in absolute value, certifying the bit one.

With \(m=4,\ L=8,\ D=12\), the following partial sums include 12
negative even zeros and both signs of each indicated positive zero.

| Label | 32 | 128 | 640 | FLINT |
|---:|---:|---:|---:|---:|
| 13 | 0.708054 | 1.091986 | 1.000063 | 1 |
| 193 | 0.259089 | 0.311813 | 0.846110 | 1 |
| 973 | 0.125419 | 0.178522 | 0.056306 | 0 |
| 15,553 | 0.134268 | 0.118019 | 0.112740 | 0 |

At 640 every subset rounded correctly by comparison with FLINT.
The packed sum 3.819423 rounded to four instead of three. This is
the effect of amplifying residual errors by the address weights.
At the first zero, the two-axis expansion through \(r=16,k=36\)
agreed with direct summation within \(2.1\cdot10^{-22}\) for both
weights on 2 by 2 and 5 by 5 grids. The replay used 0.96 CPU seconds,
including 0.87 for obtaining the zeros.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectanalytic.py
~~~
