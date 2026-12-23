# Testing the final carry at just one GFN target

## Protocol · December 21, 2026

The [prefix rank bound](gfn_lambert_rank.md) leaves
single-index arithmetic open. Write \(N=X^2+1\) in base X
and try folding just the carry of the two lowest positions.
A preliminary prime-researcher derivation predicts a high-order
cancellation at one by reciprocal symmetry. Check whether
the resulting short sum contains the desired parity.

* On multiples of \(4A\), \(A=4,8,16\), up to X=384, use
  the literal binary polynomial and direct division to verify
  the coefficient, full fold, first lift at one and all
  available low Taylor coefficients. Include odd parts with
  several distinct primes, powers of two and Euler factors
  that may cancel. Require a counterexample to an automatic
  second full fold and to reading the target from the local
  Taylor data alone. Keep the formal degree bound separate
  from any claim about the GFN inputs.
* Fix independent arithmetic checks on \(X=B^{L/2}, A=2L\)
  at \(L=4,8\), B a positive multiple of four prime to three
  through 256 and 32 respectively. Remove all duplicate X,
  giving power eight priority. Keep rows with \(4A\mid X\)
  and odd part greater than one. Use folded tests with carry
  moduli \(2^j\) for \(j=0,1,2,4,8,12\). Compare to exact
  parity at the same index and record how often the first
  lift loses the bit. Use no labels or fitting. One error
  rejects equality. Reserve the next power. Price the state
  width of unrestricted alias recovery.

## Exact coefficient and the loss from folding

For \(A=2^{24}\), consider \(1\le a<X\), \(a=1\bmod A\)
and \((a,X)=1\). These restrictions preserve every small
divisor of \(N=X^2+1\). Put \(b=a^{-1}\bmod X\) between
one and \(X-1\), and \(c=(ab-1)/X\). Then \(b=1\bmod A\)
and \(0\le c<a\). Use the binary polynomial
\[
 P(z)=\sum_a z^c\sum_{j=0}^{X-1} z^{aj} .
\]
The coefficient at X asks for \(c+aj=X\), exactly the
required high carry when the complementary coordinate is
\(b+Xj\). Every small divisor above one is counted, since
its complement is below \(X^2\). The row \(a=1\) would
need \(j=X\). The [binary marker](gfn_divisor_marker.md)
is therefore \(1+[z^X]P\).

With \(R=1+z^X\), every row reduces to the same polynomial
\(1+z+\cdots+z^{X-1}\) modulo R, since a is a unit.
Write \(X=V M\) with \(V=2^{v_2(X)}\), M odd. The number
of rows is \((V/A)\varphi(M)\), even on both physical grids.
Hence \(R\mid P\). The cheapest fold always returns the
same proposed bit one. This failure holds at the single
target without extending the requested range.

## A short exact sum for local Taylor coefficients

Although the fold is zero, many coefficients near \(z=1\)
are accessible. Write \(u=1+z,\ U_a(z)=(1+z^a)/(1+z)\).
Let \(C=A\) for \(V\ge4A\) or \(C=2A\) for \(V\ge8A\).
The prime-researcher fixed-point identity is
\[
 \frac{P(z)}R =
 \sum_{\substack{1\le a<X,\ a^2=1\bmod X\\a=1\bmod V}}
      z^{c(a)-[2a>X]}\pmod {u^{C-2}},
 \qquad c(a)=(a^2-1)/X .
\]

Indeed \(uP/R=\sum_a z^c U_a(z^X)/U_a(z)\).
At the required precision \(U_a(z^X)=1\bmod u^V\).
Under \(a\leftrightarrow b\) the carry c is unchanged.
Since \(a=1\bmod A\), \(a^2=1\bmod 2A\), so
\(a=b\bmod C\). The two denominators \(U_a,U_b\) agree
modulo \(u^{C-1}\). All nonfixed pairs cancel. For the fixed
points \(a^2=1\bmod V,\ a=1\bmod A\) there are only the
residues 1 and \(1+V/2\) modulo V, by \(v_2(a+1)=1\).
Their denominators equal one to the same precision. Pair
each root in the first class with \(a'=a\pm X/2\) in
the second, taking the sign that stays in range. Then
\(c(a')-c(a)=\pm a+X/4=\pm1\bmod C\). Dividing the
two monomials by u gives the stated exponent. Only Taylor
precision \(C-2\) is claimed after the division.

The odd component M of each physical X has at most nine
distinct primes by the [support bound](gfn_symmetric_carry.md).
At each odd prime power there are two signs, so the sum
has at most **512 terms** by the Chinese remainder theorem.
This identity determines 33,554,430 binary Taylor coefficients
in a sparse shifted basis. Even a sparse evaluation must
charge the construction of the wide prime powers, CRT
representatives, comparisons and exponent residues.
At the constant coefficient the terms total \(2^{\omega(M)}\),
even for the actual \(M>1\). This proves \(uR\mid P\).
The stronger \(R^2\mid P\) fails. For example at \(B=14\),
\(X=14^8,\ A=32,\ V=256\), the two low representatives
are 1 and 749,424,129. The latter exceeds \(X/2\), so
exactly one paired exponent is odd. Thus \(P/R\) has a
simple zero at one, less than the order V required by R.

## How much information an exact lift would need

Within each row exactly one \(j=-cb\bmod X\) gives a
multiple of X. Write \(l=(c+aj)/X\). The alias polynomial
\[
 H(y)=\sum_a y^l,\qquad 0\le l<a\le X-A+1
\]
has \(H(0)=1,\ H(1)=0\) and the desired bit is
\(1+[y]H\). Folding the high carry modulo \(2^h\) sums
all coefficients with \(l=1\bmod 2^h\). This is the
same as reduction modulo \((1+y)^{2^h}\).

For arbitrary alias polynomials of degree at most \(D=X-A\)
with just these two fixed bits, Taylor precision **D** at
one is necessary and sufficient to extract \([y]H\).
For any lower precision the difference polynomial
\(y(1+y)^{D-1}\) preserves the two known values, vanishes
to order \(D-1\) at one, and flips \([y]H\). At precision D
a difference is at most a scalar multiple of \((1+y)^D\),
ruled out by its constant. Equivalently, the last odd
Taylor order \(D-1\) can still affect \([y]H\). The
required power-of-two width in this unrestricted problem
is at least D, over \(2^{166096402}\) at target scale.

This argument deliberately allows arbitrary coefficients
in the alias polynomial. The actual histogram could obey
additional constraints. The Taylor coefficients of \(P/R\)
above are also a different observable from the Taylor
coefficients of H. An exact sparse calculation for the
former does not by itself yield the latter.

## Measured checks

The [driver](gfn_carry_fold.py) formed each small P by
literal geometric sums on binary coefficient words. All
42 first folds vanished, no double fold vanished, and
all applicable 42 ordinary and 21 doubled local checks
agreed. Six consecutive comparisons at equal A, V and
local Taylor vector gave opposite target bits. A separate
prime-researcher checked 11 small cases and the reduced
\(14^8\) example.

The scaled checks evaluated 88,880 unit rows, with the
same direct count and reconstructed carry bit in every
case. Entries below count disagreements with the direct
bit, with the omitted \(a=1\) handled identically throughout.

| L | Distinct X | Ones | h=0 | 1 | 2 | 4 | 8 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 16 | 5 | 11 | 8 | 8 | 6 | 8 | 6 |
| 8 | 2 | 0 | 2 | 2 | 0 | 2 | 1 | 0 |

The small L=8 controls have no positives. Every proposed
modulus fails on at least one L=4 row. A further check
of the doubled local formula found that \(B=56,152\)
at \(L=4\) both have \(A=8,V=64\) and identical 14 low
Taylor bits of \(P/R\), packed value 14. The requested
bits are one and zero. A second implementation summed
binomials at orders 64 through 77 directly in P, reducing
exponents modulo 128 and canceling pairs of complete
periods. Both vectors again equal 14. Thus even without the auxiliary
prefix used in the earlier rank study these observables
alone do not determine the marker at reduced size.

The logarithmic number of bits in a carry is distinct
from the number of entries in a dense table indexed by
that carry. The exact reconstruction still used every
eligible a. There is no demonstrated reduction in real
proof jobs or total compute. Retain the existing 50%
estimates and the [one-year evaluation threshold](gfn_divisor_marker.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_carry_fold.py
~~~

The four low-priority M4 checks used .58 CPU / .71 wall
seconds together, peak RSS 27,115,520 bytes. The independent
check used .07 CPU seconds and an earlier orchestration
probe took 18 wall seconds, CPU unmeasured. No GPU, cloud,
target verdict or new prime claim.
