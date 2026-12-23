# Can a near-zero angle reveal the last Lucas signs?

A seed can make the real endpoint arbitrarily close to 2 while preserving
an exact zero test for primality. The obvious short Taylor sums miss
zero on primes. Summing the formal fractional-angle series algebraically
also fails, even for the standard Pell seed 4. Every resulting branch
has the same quadratic sign on prime controls.

[Replay](grid_census_seedfast.py) · [Lucas sign reflections](grid_census_mirror.md)

## A close angle with a valid certificate

Take odd \(p\ge3,\ N=2^p,\ M=N-1,\ K=N/4\). Write
\(D_j(z+z^{-1})=z^j+z^{-j}\), so \(D_2(X)=X^2-2\).
A rational trace of a root of unity is an integer between \(-2\)
and 2 by integrality. These five choices have orders at most 6.
Instead choose
\[
 t=2^{3p-2},\qquad x=2-3/t\equiv-10\pmod M .
\]
Multiplying t by any further power of N preserves this congruence.

For prime M, \(x+2=-8\) is a nonsquare, while \(x-2=-12\)
is a square since \(M\equiv7\bmod24\). Thus \(z+z^{-1}=x\)
has \(z^M=z^{-1}\). From \((1+z)^2=z(x+2)\) and
\((1+z)^{M+1}=x+2\), we get \(z^{N/2}=-1\).
Hence z has order N and \(D_K(x)=0\).
Conversely, if \(D_K(x)=0\bmod M\), over any prime divisor r of M
we have \(z^{2K}=-1\), so the order N divides \(r-1\) or \(r+1\).
This forces \(r=M\). The same full-order argument applies to \(x=4\).

## What exact resummation loses

Let \(H=2^h\) with \(2\le h\le p\). Try to replace \(N/H\pm a\)
by \(1/H\pm a\) in the Taylor expansion at 2, for integer
\(0\le a<N/H\). This substitution is correct modulo prime M on all
coefficients of degree k with \(2k<M\), as shown below. The fractional
trace \(D_u(2-y)=2\cos(u\arccos(1-y/2))\) is interpreted as a formal
series at zero. Its coefficients at these dyadic u are integral at all
odd primes. Composition with \(D_H\) shows any algebraic branch
\(Y_\pm\) after substitution must satisfy
\[
 D_H(Y_\pm)=D_{Ha\pm1}(x).
\]
For comparison, \(D_H(D_{N/H\pm a}(x))=D_{Ha}(x)\) at a full-order
prime. The two right sides cannot agree because odd and even indices
cannot agree up to sign modulo N.

In fact **each branch polynomial is irreducible of degree H**.
For any full-order trace x at prime M, put \(Y=w+w^{-1}\). If
\(D_H(Y)=D_i(x)\) with i odd, then \(w^H=z^{\pm i}\) has order N,
so w has order HN. Its trace belongs to \(\mathbb F_{M^d}\) exactly
when \(M^d=\pm1\bmod HN\). The sign must be \((-1)^d\) modulo N.
Repeated squaring gives \(v_2((1-N)^d-1)=p+v_2(d)\), since an odd
power preserves the valuation and each squaring increases it by one.
The least d is H. This proves the claim for every root.

Two attempted observables fail directly.

* At \(H=4,\ 0<a<K/2\), the true reflected traces sum to zero.
  If \(Y_++Y_-=0\), evenness gives \(D_{4a+1}(x)=D_{4a-1}(x)\),
  requiring \(N\mid8a\), impossible in this interval.
* The quadratic sign of Y in its extension field equals the base-field
  sign of its norm. The norm is \(D_H(0)-D_i(x)=2-D_i(x)\).
  For odd positive i, the geometric sum gives
  \[
    2-D_i(x)=(2-x)\left(1+\sum_{j=1}^{(i-1)/2}D_j(x)\right)^2 .
  \]
  A full-order trace has \(x+2\) nonsquare, \(x-2\) square and
  \(2-x\) nonsquare. Thus every sign is \(-1\).
  Even at composite M the polynomial's constant term has Jacobi
  symbol \(-1\) whenever it is a unit for either \(x=4\) or \(-10\).
  A zero symbol is a separate nonunit case.

The long initial series agreement can be misleading. At prime M,
put \(X=2-y\). Frobenius gives
\[
 D_N(X)-X=\frac{-Xy^M+(y^2-4y)^{N/2}}{2}.
\]
Indeed \(2D_{M+1}(X)=X^{M+1}+(X^2-4)^{(M+1)/2}\) by expanding
the sum and difference of z and its inverse. As \(D_H'(2)=H^2\)
is a unit, the first difference between \(D_{N/H}(2-y)\)
and \(D_{1/H}(2-y)\) is **exactly** at degree \(N/2\).
The discrepancy survives at the desired field value despite agreement
on exponentially many coefficients.

## Direct Taylor truncation for the close seed

The series terms \(b_k\) of \(D_u(2-y)\) obey
\[
 b_0=2,\qquad
 b_{k+1}=b_k\frac{(k^2-u^2)y}{(2k+1)(2k+2)} .
\]
This follows from the cosine differential equation. Equivalently the
coefficient of \((-y)^k\) is
\(\binom{u+k}{2k}+\binom{u+k-1}{2k}\).
At dyadic u these have only powers of two in the denominator.
For every odd prime power the consecutive numerator factors, after
clearing the dyadic denominator, cover at least as many multiples as
in the factorial. Thus all odd denominator factors cancel.

**Real rounding.** At \(u=K,\ y=3/t\), the terms alternate in
sign and decrease in magnitude until the series terminates. The first correction
has magnitude \(3/2^{p+2}\), and successive absolute ratios are at
most \(3/2^{p+3}\). Hence
\(0<2-D_K(x)<3/2^{p+2}\).
Monicity gives reduced denominator \(t^K\). For every cutoff \(L<K\)
the absolute error scaled by this denominator is at least
\[
 \tfrac12 |b_{L+1}|t^K \ \ge\
 \tfrac12\,3^{L+1}t^{K-L-1}>1 .
\]
Here the nonzero integer binomial sum is at least one. Rounding a
truncation cannot recover the exact numerator.

**Modular truncation.** At prime M the recurrence for \(2k<M\)
gives the same term of index k as \(u=1/4,\ y=12\), since
\(K\equiv1/4,\ 3/t\equiv12\). Let \(S_L\) be the latter rational sum
through degree L. Its first correction is \(-3/4\). The term ratio
is \(3(16k^2-1)/(4(2k+1)(2k+2))\), with absolute value below 3.
For \(L\ge1\) the last term has strictly lowest 2-adic valuation,
so the sum is nonzero with reduced denominator
\[
 2^{2L+v_2((2L)!)-1}=2^{4L-s_2(L)-1},
\]
where \(s_2\) is binary digit sum. As
\(|S_L|\le 2+3(3^L-1)/8<3^L\), its absolute numerator is below
\(48^L\). Using \(48^{41}<2^{229}\), every cutoff through
\(\lfloor41(p-1)/229\rfloor\) has a nonzero numerator smaller than
M in magnitude. At \(p=332268407\) that covers degree 59,489,103.
All those cutoffs miss the prime zero. This bound concerns direct
partial sums and gives no runtime lower bound for other algorithms.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_seedfast.py
~~~

At all 127 odd exponents from 3 through 255, the seed and ordinary
Lucas–Lehmer test agreed on 11 primes and 116 composites. All 1,116
tested modular Taylor sums agreed with the fractional recurrence.
Of 16,510 norm symbols at odd indices through 129, 16,200 were
\(-1\) and 310 were zero. All 2,730 proper real truncations through
\(p=13\) failed exact rounding. FLINT confirmed irreducibility in
1,308 branch checks for \(p=3,5,7,13\) and degrees through 32.
All 164 checked reflected pairs had incompatible branch images.
