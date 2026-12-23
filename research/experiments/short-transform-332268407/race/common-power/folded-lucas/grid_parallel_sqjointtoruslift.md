# A projective checkpoint and an obstruction to its next lift

The [two-list grid](grid_parallel_sqjointtorus.md) has a signed test
one squaring earlier than Euler. A Gaussian aggregate gives both
coordinate sums in its first nonconstant digit. In 295 reduced batches
the faster implementation took 135 ms versus 332 ms for a direct Gaussian
gcd and 19 ms for individual checks. [Replay](grid_parallel_sqjointtoruslift.py)

The next earlier checkpoint would represent a primitive eighth root.
At any prime in the actual grid, **no ratio of affine functions of
\(2^b\)** supplies one for any shift from 0 through 332,192,818 if each
function has sum of absolute Gaussian coefficients at most
\(2^{12000000}\). The coefficients may depend on the address and shift.
The bound includes the 11,537,313-bit primorial factor. The proof below
also covers quadratic functions with smaller coefficients.

## One square early

Keep \(v>0,\ v^2+2j^2=L^2,\ F=2^a M,\ x=1-Fj,\ y=Fv\) from the
two-list grid. Write \(n=x^2+y^2,\ \pi=x-iy\), and
\(s\in\{1,-1\}\) for the residue of y modulo three.
Then
\[
 n\text{ prime}\quad\Longleftrightarrow\quad
 y\,3^{(n-1)/4}\equiv s x\pmod n .
\]
For prime n the Gaussian primes \(\pi,-3\) are primary. The sign in
quartic reciprocity is positive since \((9-1)/4\) is even. As
\(n=17\bmod24\) and \(3\mid j\),
\[
 (3/\pi)_4=(-3/\pi)_4=(\pi/(-3))_4
 \equiv(1-iy)^2\equiv i y\bmod3 .
\]
The four units are distinct modulo three, so the actual symbol is
\(s i\). Modulo \(\pi\), \(yi=x\), proving the displayed test since
the rational residue field has order n.
[Quartic reciprocity](https://en.wikipedia.org/wiki/Quartic_reciprocity)

For the converse let \(g=\gcd(x,y)\) and divide the congruence by g.
There exists a prime \(q\mid n/g^2\), since \(n=2\bmod3\) is nonsquare.
At this q the primitive pair \(x/g,y/g\) has both components invertible
and its ratio squares to minus one. Thus \(3^{(n-1)/2}=-1\bmod q\).
The order is divisible by \(2^a\). The [proper-divisor exclusion](grid_parallel_sqjointtorus.md#a-shared-proof-without-coprimality-assumptions)
forces \(q=n\). The test works even when the original pair has a common divisor.

## Oriented prime product on an arbitrary sample

Use any nonempty subset of distinct addresses. Form
\(\Gamma=\prod_j\pi_j,\ Q=\Gamma\bar\Gamma\) and compute
\[
 R=3^{F/2}\bmod Q,\qquad S=R^{F/2}\bmod Q,\qquad
 Z=\prod_j(S^{L^2-j^2} R^{-j}-s_j i)\bmod Q.
\]
For positive j the replay multiplies the corresponding factor by
\(R^j\) to avoid inverses. This is a unit at every divisor of Q.
In the Gaussian integers,
\[
 \gcd(\Gamma,Z)\ \sim\ \prod_{n_j\ \mathrm{prime}}\pi_j .
\]
Indeed a common Gaussian prime over q makes one of the displayed
residues a signed square root of minus one. Its square gives
\(3^{(n_j-1)/2}=-1\bmod q\), also for an inert prime since three is
rational. Hence \(q=1\bmod2^a\). Every label containing q equals q
by the same exclusion, even if the witness came from a different
address. The converse follows from the signed test. The unique
associate one modulo F gives the oriented product.

For a faster gcd, first take \(G=\gcd(Q,Z\bar Z)\) over the integers.
A prime contributing through either Z or its conjugate still has the
required order, so G is exactly the product of the prime labels.
Return one if \(G=1\). Otherwise use \(\gcd(\Gamma,G)\) to recover
the same orientation. This avoids long Gaussian Euclidean runs on
empty samples.

Writing the normalized result as H, read
\[
 (1-H)/F=\sum_{\rm prime}(j+i v)\bmod F.
\]
Even all \(3^{15}\) coordinates sum to less than \(F/2\) in absolute
value on either axis. The norm of H gives the prime count from its
bit length as in the two-list grid. With two primes, set
\(u=j_1+j_2,\ w=v_1+v_2,\ C=2u^2+w^2\). Since \(w>0\), the norm
equations imply
\[
 (j_1-j_2)^2=\frac{w^2(4L^2-C)}{2C}.
\]
Thus the first Gaussian digit gives both addresses.

## A bound for a second lift

Assume n prime and put \(z=3^{(n-1)/8}\bmod n\). Then \(z^2=s i\bmod\pi\).
The following bound works for either sign and therefore for *every*
primitive eighth root. Write \(B=j+i v\), so that
\(FB=1\bmod\pi\) and \(|B|\le L<2^{99}\).

As a first application, suppose \(z=U(F)/V(F)\bmod\pi\), with Gaussian
integer polynomials of degree at most k and coefficient sums in absolute
value at most \(2^{256}\). Require the denominator to be a unit. Reversing
both polynomials to degree k and evaluating at B gives Gaussian integers
u,r of magnitude below or equal to \(2^{256+99k}\). Then
\(u^2-s i r^2\) is divisible by \(\pi\) and nonzero, since
\(\sqrt{s i}\notin\mathbf Q(i)\). Thus
\[
 2^{332192812}<n\le4\cdot2^{4(256+99k)},
 \qquad k\ge838869 .
\]

Now let \(z=U(2^b)/V(2^b)\bmod\pi\) with degree at most k and each
absolute coefficient sum at most \(2^h\). For any coprime integers
\(m\ge0,\ d\ge1\) put
\[
 C=2^{\max(ma-db,0)}(MB)^m,\qquad D=2^{\max(db-ma,0)}.
\]
Then \(C(2^b)^d=D\bmod\pi\). The two polynomials
\[
 C X^d-D,\qquad P(X)=U(X)^2-s i V(X)^2
\]
have a common root modulo \(\pi\) but none over the complex numbers.

To prove the latter assertion, take a root t of the first polynomial.
For \(m=0\), \(d=1\) and t is rational. Otherwise use a prime above
seven in \(K=\mathbf Q(\zeta_8)\). Seven is unramified there, occurs
exactly once in M and is coprime to \(B\bar B=j^2+v^2\) since seven
is three modulo four and \(7\nmid L\). Therefore the valuation of D/C
is \(-m\). The valuation of t is \(-m/d\), forcing the ramification
index in \(K(t)/K\) to be divisible by d. Hence t has degree d over K,
and also over \(\mathbf Q(i)\). In particular \(\mathbf Q(i,t)\)
cannot contain \(\sqrt{s i}\), which would generate K. If \(P(t)=0\),
both U and V must vanish at t. Irreducibility makes V a multiple of
\(CX^d-D\) over \(\mathbf Q(i)\). Polynomial division only needs powers
of C as denominators, all invertible modulo \(\pi\). This contradicts
the required nonzero denominator at \(2^b\).

The resultant, padded to degree \(2k\) in P, is consequently a nonzero
Gaussian integer divisible by \(\pi\). By its product formula,
\[
 n \le \left|C^{2k}\prod_{t^d=D/C} P(t)\right|^2
 \le 2^{2d+4dh}\max(|C|,D)^{4k}.
\]
Since \(ML<2^{11537412}\), the proposed representation is impossible when
\[
 2d+4dh+4k\max\{11537412m+\max(ma-db,0),db-ma\}\le332192812 .
\]
Each pair \((m,d)\) covers an interval of shifts satisfying this
inequality. The replay checks the endpoints and overlap with exact
integer arithmetic, using \(a=154558997\).

| Degree k | Coefficient bits h | Excluded b, inclusive | Pairs \((m,d)\) in order |
|---:|---:|---:|---|
| 1 | 12,000,000 | 0 through 332,192,818 | (0,1), (1,2), (1,1), (3,2), (2,1) |
| 1 | 17,800,000 | 0 through 166,096,409 | (0,1), (1,2), (1,1) |
| 2 | 1,700,000 | 0 through 166,096,409 | (0,1), (1,4), (1,3), (1,2), (3,5), (2,3), (3,4), (1,1) |

These restrictions concern a single shifted power with the stated
degree and coefficient bounds. Larger representations do exist.
For a known eighth root, let \(r=\lfloor n^{1/4}\rfloor\). The
\((r+1)^4>n\) choices of two Gaussian integers u,w with four components
between 0 and r have a collision under \(u-zw\bmod\pi\).
Their difference gives a representation with
\(\sqrt n\le |u|^2+|w|^2\le4\sqrt n\), where the lower bound follows
from \(\pi\mid u^2-s i w^2\). A zero denominator modulo \(\pi\) would
make both components zero there, impossible for a nonzero difference
of this size.

## Reduced tests and costs

The replay used the first two through five generators, \(M=35,5005\)
and \(a=72,96,128\), retaining \((ML+1)^2<2^a\). All 1,917 labels
agreed with FLINT, including 52 primes, 27 with positive sign, and
18 nonprimitive pairs. Four rotated runs gave median CPU times of
17.55 ms for Euler and 17.84 ms for the signed quarter test.

* Taking addresses of alternating index first and splitting into batches
  of at most seven, then adding deliberately chosen two-prime controls,
  gave 295 batches and 1,977 visits. Exactly 155 batches shared factors
  and 20 of these contained primes. Both aggregate methods returned
  the correct oriented product. All 17 two-prime decodes agreed.
* On one low-priority run, the direct Gaussian gcd implementation took
  331.74 ms. Taking the integer norm first took 135.46 ms, a 2.45-fold
  improvement. Separate quarter tests took 18.98 ms. These timings start
  with common label inputs and include the aggregate products.
* Given each of the 52 computed checkpoints, four-dimensional lattice
  reduction found \(u/w\) with
  \(1.00028<(|u|^2+|w|^2)^2/n<1.89170\). Every
  \(u^2-s i w^2\) had norm exactly n. Another 988 checks reconstructed
  affine ratios in shifted powers, built their Gaussian Sylvester
  determinants as integer block matrices and checked nonvanishing,
  divisibility and the height upper bound.

The full replay took 1.25 CPU seconds. At prize size only the wheel
and the inequalities were evaluated. Saving one squaring leaves the
long power chain in place.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointtoruslift.py
~~~
