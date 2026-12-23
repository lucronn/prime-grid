# A signed progression in the power-of-two row

Let p be an odd prime, \(N=2^p-1\) and \(m=2^{p-1}\). Then
\[
 N\text{ is prime}
 \quad\Longleftrightarrow\quad
 \sum_{j\in\mathbb Z}(-1)^j\binom{2m}{m+6j}=0\pmod N .
\]
This is the sum at indices 4 modulo 12 minus the sum at indices
10 modulo 12. Its fast evaluation below requires the ordinary
Lucas–Lehmer chain. A separate test with only power-of-two indices
needs a lift to \(N^2\). At precision N, **every one of those
individual coefficients passes on every candidate**.

[Offline replay](grid_inspector_mersenne_sparsebinom.py) ·
[Lucas suffix cost](grid_inspector_mersenne_sharetest.md) ·
[Related signed binomial screen](proth_eta_one.md)

## Exact evaluation of the progression

For any positive integer h let
\[
 D_h=\sum_{j\in\mathbb Z}(-1)^j\binom{2h}{h+6j},
 \qquad \alpha=2+\sqrt3.
\]
Take coefficients outside the row as zero. Average
\(z^{-h}(1+z)^{2h}\) over the six roots of \(z^6=-1\).
The average of \(z^{k-h}\) vanishes unless \(6\mid k-h\), when
it is \((-1)^{(k-h)/6}\). At the same roots the expression equals
\((2+z+z^{-1})^h\), taking the three values
\(\alpha^h,2^h,\alpha^{-h}\) twice each. Therefore
\[
 3D_h=2^h+\alpha^h+\alpha^{-h}.
\]
Write \(L_0=4,\ L_{j+1}=L_j^2-2\). Since
\(L_j=\alpha^{2^j}+\alpha^{-2^j}\),
\[
 3D_{m/2}=2^{m/2}+L_{p-2},\qquad
 3D_m=2^m+L_{p-2}^2-2 .
\]
Fermat's theorem at the **exponent p** gives \(m=1\bmod p\),
so \(2^m=2\bmod N\) even for composite N. Consequently
\(3D_m=L_{p-2}^2\bmod N\).

The square entails no squarefreeness assumption. If N is prime,
then \(N=7\bmod24\), so 3 is a nonsquare and 2 a square.
In the quadratic field, \(x=\sqrt3\) has \(x^N=-x\). Thus
\[
 \alpha^m=\frac{(1+x)^{N+1}}{2^m}=\frac{-2}{2}=-1,
\]
giving \(L_{p-2}=0\). Conversely if \(D_m=0\bmod N\), take
any prime \(q\mid N\). It exceeds three and divides \(L_{p-2}\).
Over the field containing a square root of three modulo q, this
forces \(\alpha^m=-1\), hence order \(2^p\). Frobenius fixes
\(\alpha\) or inverts it, so \(2^p\) divides \(q-1\) or \(q+1\).
This requires \(q\ge N\), proving primality.

The progression contains \(2\lfloor m/6\rfloor+1\) entries.
The trace recurrence compresses the decision to \(p-2\) squares.
For the formal trace polynomial with variable starting value t,
each iteration doubles the degree and preserves monicity. Thus
computing that polynomial by additions, constants and binary
multiplication takes at least \(p-2\) multiplication layers. This
bound applies to the formal polynomial. A formula specialized to
the integer 4 and modulus N could have a different cost.

## What shorter periods test

Subtract the prime prediction from the row by forming
\[
 E(X)=(1+X)^{N+1}-(1+X)(1+X^N).
\]
Modulo N the endpoint corrections at indices \(0,1,N,N+1\)
leave just the internal binomial coefficients from 2 through
\(N-1\). Collecting indices modulo d amounts to reducing E
modulo \(X^d-1\).

For \(d=1,2,3,4\) **every class sum vanishes** modulo N.
At \(X=1\) use \(2^{N+1}=4\bmod N\), and at \(-1\) the result
is exact. At a primitive cube root u, \(1+u=-u^2\) and
\(N=1\bmod6\). At i with \(i^2=-1\), the two terms are
\((2i)^m=2\bmod N\) and \((1+i)(1-i)=2\).

At a primitive sixth root z, \((1+z)^2=3z\), \(m=4\bmod6\)
and \(N=1\bmod6\). Thus
\[
 E(z)=-3z(3^{m-1}+1).
\]
The six class sums vanish together exactly when
\(3^{(N-1)/2}=-1\bmod N\), the Euler base-three condition.
These checks at roots are polynomial reductions in the respective
cyclotomic quotients. The factors of \(X^d-1\) used here are
pairwise coprime modulo N because d is invertible there.

## A sparse exact test one precision level higher

For \(k=2^j,\ 1\le j<p\), the integer identity
\[
 k(k-1)\binom{N+1}k=N(N+1)\binom{N-1}{k-2}
\]
makes the first congruence automatic. Both k and \(k-1\) are units
modulo N, since \(\gcd(2^j-1,2^p-1)=2^{\gcd(j,p)}-1=1\).

The following **whole set** of lifted tests is equivalent to primality.
\[
 k(k-1)\binom{N+1}k=N(N+1)\pmod{N^2},
 \qquad k=2^j,\quad 1\le j\le\lceil p/2\rceil .
\]
Each asks whether \(\binom{N-1}{k-2}=1\bmod N\). A prime passes
by the product \(\prod_{i=1}^{k-2}(1-N/i)\), since \(k-2\) is
even. If N is composite, let q be any prime divisor at most
\(\sqrt N\), and let \(q^a\) exactly divide N. At the first
power of two k above q, we have \(q\le k-2<2q\), as \(q\ne k-1\).
This k lies within the stated range. In the product modulo \(q^a\)
all terms except \(i=q\) have unit denominators and equal one.
The remaining term \(1-N/q\) differs from one modulo \(q^a\).

For the inspector exponent \(p=334424399\), the largest index is
\(2^{167212200}\). Scanning the product to that index is impractical.
The signed progression instead gives 334,424,397 Lucas steps.
Only the exponent and operation counts were checked at this size.

## Why polynomial weights lose the lifted signal

Normalize the lifted residuals at all indices by
\[
 R(X)=\sum_{a=0}^{N-1}\left(\binom{N-1}a-(-1)^a\right)X^a,
 \qquad (1+X)R(X)=(1+X)^N-1-X^N.
\]
Every positive ordinary derivative of the right side is zero
modulo N. At any z where \(1+z\) is a unit, differentiation and
induction therefore give, for all \(t\ge0\),
\[
 \sum_a a^{\underline t} z^a [X^a]R
   =t!\left(\frac{-z}{1+z}\right)^t R(z)\pmod N .
\]
Here \(a^{\underline t}\) is the falling factorial. Every integer
polynomial weight is an integer combination of these weights.
At a fixed z, the one scalar \(R(z)\) supplies them all.
At \(z=1,-2,-1/2\), this scalar is always zero since
\(2^{N-1}=1\bmod N\). The result also applies to rational
polynomial weights with denominators invertible modulo N.
Selecting only the desired dyadic positions lies outside this
projection argument.

## Independent checks

* Exact binomials at all 84 lifted indices through \(p=31\)
  passed modulo N. The lifts first failed at \(j=5,6,8\) for
  \(p=11,23,29\) respectively, rejecting all three composites.
* Five complete rows through \(p=13\) verified both signed
  identities over the integers. The direct moment calculation
  matched all 150 predicted residues, including 12 nonzero ones.
* Cyclic convolution modulo \(X^{12}-1\) and N independently
  verified the signed progression for every odd prime exponent
  through 257. FLINT classified 11 primes and 43 composites.
  All periods 1 through 4 passed throughout. Period 6 rejected
  all 43 composites in this sample. Its equivalence above is
  to the Euler condition.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_sparsebinom.py
~~~
