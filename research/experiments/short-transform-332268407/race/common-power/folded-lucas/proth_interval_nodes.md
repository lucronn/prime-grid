# Evaluating the factored product at a point

One full-size intermediate numerator has at least \(2^{68}\) nonzero
terms in expanded form. Keeping the factors separate gave its value
at \(x=2\) in 0.82 seconds on the Mac. I computed two more such values
after removing all 186,964,202 initial zero bits of the coefficient
index. A second implementation reproduced the three numerator and
denominator pairs.

These are evaluations of intermediate polynomials. Extracting the
target coefficient remains open. [Evaluation ambiguity](proth_interval_alias.md)
· [Replay](proth_interval_nodes.py) · [Native arithmetic](proth_interval_nodes.cpp)

## Sharing the geometric calculation

The [root-average integrand](proth_interval_mean.md) and the
[interval locator](proth_binary_interval.md) after any initial
zero bits both use a sum of the form
\[
 S=\sum_{j=0}^{K-1}\frac{(a+bj) w^j}{1-u q^j}.
\]
For \(K=2^{23}\) put \(s=4096,\ l=2048\) and write \(j=si+r\).
Build just three polynomials of degree at most \(s\):
\[
 D(v)=\prod_{r=0}^{s-1}(1-vq^r),\quad
 F(v)=D(v)\sum_{r=0}^{s-1}\frac{w^r}{1-vq^r},\quad
 G(v)=D(v)\sum_{r=0}^{s-1}\frac{r w^r}{1-vq^r}.
\]
Then at \(v_i=u q^{si}\) sum
\(w^{si}((a+bsi)F(v_i)+bG(v_i))/D(v_i)\).
Keeping the numerator and denominator of this sum separately
also gives the exact product of all \(K\) binomials.

For the tested points \(1-q^r\) for \(1\le r\le s\) are units.
The finite q-binomial identity gives
\(D_r/D_{r-1}=-q^{r-1}(1-q^{s-r+1})/(1-q^r)\).
Equivalently, compare coefficients in
\((1-v)D(qv)=(1-v q^s)D(v)\). Build \(F,G\) by multiplying \(D\)
by the first \(s\) moments of each series, truncating modulo \(v^s\).
For moment \(k\) put \(r=wq^k\). The moments are
\(H=(1-r^s)/(1-r)\) and \((rH-s r^s)/(1-r)\).
At \(r=1\) use \(s,s(s-1)/2\). All other inversions are checked
by the batch-inverse step, including over the composite ring.

Evaluate a polynomial \(\sum_j c_j v^j\) on all the block starts
by a convolution. Put \(T(j)=j(j-1)/2,\ h=q^s\). Since
\(ij=T(i)+T(j+1)-T(i-j)\), convolve \(c_j u^j h^{T(j+1)}\)
with \(h^{-T(i-j)}\) and multiply output \(i\) by \(h^{T(i)}\).
With \(s,l\) of order \(\sqrt K\), the cost is
\(O(\mathcal M(\sqrt K))\) ring operations for multiplication cost
\(\mathcal M\), plus a constant number of inversions. The storage
is \(O(\sqrt K)\) ring elements. This eliminates the linear sweep
at each compatible evaluation point.

## One node of the averaging formula

Use \(Y=2^m L^2,\ E=Y/2,\ B=3^E\) as in the interval construction.
For a root \(z^B=1/2\), take \(a=1,b=0,w=128,u=z^{Y+5},q=z^6\)
and multiply the result by \(32z^Y\). For an exact finite-field
control take \(p=35\cdot2^{55}+1=1261007895663738881\), verified prime.
The exponent \(B\) is invertible modulo \(p-1\), so the field has
one such root. Reducing \(E\) modulo \(\varphi(p-1)=24\cdot2^{54}\)
gave \(B\bmod(p-1)=180143985094819841\). I obtained
\[
 z=48023235718119297,\qquad 32z^Y S=1058280659351444122\bmod p .
\]
The Python/FLINT geometric calculation and compiled C++ linear sweep
agreed on the numerator and denominator separately. One low-priority
run took 0.01279 and 0.23751 seconds respectively, around 19 times
faster at this one node. This is a modular arithmetic benchmark.
A full average requires the other algebraic roots as well. The
[real sampling checks](proth_interval_mean.md) address their contribution.

## Actual intermediate values for the 52-bit locator

Let \(Q=50331707,\ t=1+Q\), with all results taken modulo \(Q^2\).
For \(A_j=6j+5,\ d_j=Y+A_j,\ Z=Y(B+1)\), the locator uses
\[
 [x^Z]\sum_{j=0}^{K-1}(d_j+6)\frac{t x^{d_j}}{1-t x^{d_j}}.
\]
Since \(B=1\bmod4\), the index has exactly \(m+1=186964202\)
trailing zero bits. The \(d_j\) are odd. Thus retaining the terms of
degrees divisible by \(2^a\) and dividing their degrees by \(2^a\)
for \(a\le m+1\) just replaces \(t\) by \(\beta=t^{2^a}\).
This costs a small modular power. Apply the geometric calculation at
\(x=2\) with \(w=1,\ u=\beta 2^{Y+5},q=64\), affine weights \(Y+11+6j\).
Subtract the sum of these weights to remove the constant terms.
The full \(m+1\) jump and evaluation gave the first row below.
The geometric stage took 0.014 seconds after building the parameters.

For the next \(k\) ternary digits put \(M=3^k,\ r=Z 2^{-a}\bmod M\).
At \(a=0\) use \(r=Y\bmod M\); at \(a=m+1\) use \(r=L^2/2\bmod M\).
For \(k=16,32\), retain the terms of degrees \(r+Mv\) and relabel
them by \(v\). Each factor contributes
\[
 u_j=[r/d_j]_M,\qquad b_j=(u_jd_j-r)/M,\qquad
 \frac{(d_j+6)\beta^{u_j} 2^{b_j}}{1-\beta^M 2^{d_j}} .
\]
All denominators are units because 2 is a quadratic nonresidue
modulo \(Q=3\bmod8\) and \(d_j\) is odd.
Only \(b_j\bmod Q(Q-1)\) matters at this point, and \(M\) is
invertible modulo \(Q(Q-1)\). Hence we can use \(Y\) reduced modulo
three small moduli before looping. The native loop computes the
inverse modulo \(M\) by Newton iteration from \(d_j=1\bmod3\).
It uses four tables of 8,192 entries for powers of 2. The partial
fraction updates \(R,D\leftarrow R D_j+D R_j,D D_j\) keep the
entire numerator and denominator implicit. The recovered denominator
also matched the polynomial convolution method for every row.

| Zero bits | Ternary digits | Numerator at 2 | Denominator at 2 | Native loop seconds |
|---:|---:|---:|---:|---:|
| 186,964,202 | 0 | 1,051,171,359,878,572 | 1,863,581,397,926,286 | — |
| 0 | 16 | 1,808,646,840,455,611 | 1,972,024,583,877,276 | 0.82 |
| 186,964,202 | 16 | 436,503,130,547,218 | 1,326,808,137,639,488 | 0.83 |
| 186,964,202 | 32 | 234,715,243,000,449 | 2,212,659,720,068,671 | 1.16 |

The [support bound](proth_interval_sections.md) explains the cost of
expanding these numerators. Individual point evaluation avoids it.
At the final jump, however, the unresolved quantity
\(b_j=[-Y3^{-E}]_{d_j}\) is required by this implementation.
The first 186 million zero bits are a negligible fraction of an
index with more than \(Y/2\) ternary digits.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_interval_nodes.py
~~~
