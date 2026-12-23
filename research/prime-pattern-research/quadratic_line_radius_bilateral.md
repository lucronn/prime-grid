# One bilateral product for each slope query

## Frozen test · 2026-12-18

In the [untwisted parity plan](quadratic_line_radius_moments.md),
use \(T(t)=(t^2-1)/8\). At depth \(d\) put \(M=2^d\)
and use the representative \(a\) odd in \([1,2M)\)
for each address \(T(a)\bmod M\). Predict that the two
positive progressions \(\pm a\bmod 4M\) combine into
one bilateral Jacobi product with step \(4M\) in the
variable \(x=y^M\). Its children should come from even
and odd bilateral indices, retaining or reflecting
the representative. Require equality coefficient by
coefficient and exact recovery on every odd mask.

* For \(n=1,2,4,\ldots,64\), through \(T(2n-1)\),
  compare every address at all depths through
  \(\log_2 n\) by direct filtering, two one-sided
  sums, one bilateral product and the child recurrence.
  Try omitting the reflected positive progression
  and adding both bilateral orientations as controls.
* On the [previous arithmetic inputs](quadratic_line_radius.md)
  \(k=4,5\) and \(U=1,3,5,7,9,11\), check every depth
  zero through five, including empty addresses. Compare
  direct positive-point counts with the product after
  extracting the shared low bits of the index from
  \(E(z)^{27}\). Construct this factor independently by
  Euler pentagonal sums and binary shifts. Reject on
  any disagreement.
* At full width verify all 8,192 address inversions
  and the two children of each internal node. Test
  all odd masks on eight slopes, descending by one
  parity per level. Price the terms, product factors,
  shared sections, final coefficient and verification.
  One low-priority thread, about one CPU second at
  most, no target powers or new predictive labels.

## The two signs give one product

Use the [complete radius](quadratic_line_radius.md),
\(X=2^s,\ s=166096417,\ A=X-1,\ U=Lu,\ D=XU^2\),
with \(U\) odd and \(n=8192\). In characteristic
two write \(E(z)=\prod_{i\ge1}(1+z^i)\). The ordinary
Jacobi identity \(E(y)^3=\sum_{t>0,\ t\ {\rm odd}}y^{T(t)}\)
follows by reducing the signed triangular expansion.
For each odd positive \(t\) the first two odd positive
coordinates \(x,b\) contribute when
\(x^2+8b^2=A^2-Dt^2\). Removing the initial powers
and dividing the remaining exponents by eight gives
\[
 H=(A^2-9-D)/8,\qquad
 [z^H]E(z)^{27}E(z^D)^3,
\]
since the first two factors are \(E(z)^3 E(z^8)^3\).

For odd \(t,a\), the congruence \(T(t)=T(a)\bmod M\)
means \(8M\mid(t-a)(t+a)\). One of these two factors
has exactly one factor of two and the other is then
divisible by \(4M\). The converse also holds. Thus
the address consists of precisely the two classes
\(t=\pm a\bmod 4M\). Exactly one representative lies
in \(0<a<2M\). Counting the \(M\) representatives
proves that the addresses are a permutation. At
depth zero this includes all odd \(t\).

Write \(\tau=T(a)\). The positive terms in these two
classes are exactly \(|a+4Mm|\) for \(m\in\mathbb Z\),
once each. Equality after sign reversal would require
\(2a=0\bmod 4M\), impossible. The required series is
\[
 y^\tau P_{M,a}(y^M),\qquad
 P_{M,a}(x)=\sum_{m\in\mathbb Z}x^{2Mm^2+am}
 =\prod_{j\ge1}(1+x^{4Mj})
              (1+x^{4Mj-2M+a})(1+x^{4Mj-2M-a}).
\]
The last equality is the bilateral Jacobi triple
product with base \(x^{4M}\) and parameter
\(x^{2M+a}\), with signs reduced modulo two.
At \(M=a=1\) the factors run over odd indices and
multiples of four, agreeing with \(E(x)^3\).
Thus every restricted call uses a **single** product
of three arithmetic progressions. Restricting a
positive progression alone loses one sign. Summing
both bilateral orientations cancels every term.

For comparison, the two correct one-sided sums are
\[
 P_{M,a}(x)=\sum_{j\ge0}x^{2Mj^2+aj}
 +x^{2M-a}\sum_{j\ge0}x^{2Mj^2+(4M-a)j}.
\]
The second term comes from \(m=-1-j\). For sparse
enumeration in increasing order take
\(m=0,-1,1,-2,2,\ldots\). Starting at exponent zero,
the next two gaps at step \(j\ge1\) are
\((2j-1)(2M-a)\) and \(2ja\). Both gap sequences
advance by constant increments.

## Descent and the common section

Even \(m=2j\) and odd \(m=-1-2j\) give the dissection
\[
 P_{M,a}(x)=P_{2M,a}(x^2)
       +x^{2M-a}P_{2M,4M-a}(x^2).
\]
The difference \(T(4M-a)-T(a)=M(2M-a)\) flips
exactly the next address bit modulo \(2M\).
An odd parent has exactly one odd child. Query the
reflected child, which has the smaller remaining
coefficient index, and retain it if odd. Otherwise
retain the unreflected child. At depth thirteen
\(M=n\) the representative itself is the unique
positive slope within the radius. The rule works
with any odd number of marks. A marked composite
is covered by the separate composite debit and the
recovered candidate still requires a proof.

For \(F(z)=\sum f_i z^i\) define
\(\Lambda^m_c F=\sum_{j\ge0} f_{mj+c}z^j\) for
\(0\le c<m\). Since \(U^2=1\bmod8\), **every seed**
has the same \(H\bmod X=5X/8-1\). The low bits read
in extraction order are \(s-3\) ones, then zero,
zero, one. Put
\[
 B=\Lambda^X_{5X/8-1}E^{27},\qquad
 \nu=\lfloor H/X\rfloor=(X-7-U^2)/8,\qquad w=U^2 .
\]
At each address the second factor has all its
remaining exponents divisible by \(XM\) after its
initial monomial is removed. With
\[
 V=\nu-w\tau=(X-7-(Ua)^2)/8,\quad
 c=V\bmod M=(-1-T(Ua))\bmod M,
\]
the requested bit is exactly
\[
 \boxed{\quad[z^{\lfloor V/M\rfloor}]
        (\Lambda^M_c B)(z)\ P_{M,a}(z^w).\quad}
\]
A negative index gives zero. The section identity
is just coefficient extraction from \(F(z)G(z^m)\)
in one residue class. Multiplication by odd \(U\)
permutes the sign pairs modulo \(4M\), so the \(c\)'s
also permute the \(M\) sections. Each child section
uses one additional binary section of its parent.
Either retain the current \(V\) or subtract
\(wM(2M-a)\) before taking the next bit. On an
inferred odd child its section must still be formed
if needed at the next level. A universal tree has
8,191 internal nodes and 8,192 leaves. Only one
successful descent is required. The common-prefix
identity alone gives no cheap representation of \(B\).

## Cost comparison

At depth \(d\) exactly \(n/M\) terms of the series
can contribute. For \(M<n\) the interval contains
\(n/(2M)\) complete periods of length \(4M\), and
at \(M=n\) only \(t=a\) remains. A single odd-batch
path therefore takes \(n+(n-1)=16,383\) individual
slope terms by the two one-sided sums or the signed
gap recurrence. This counts all thirteen recovery
answers separately. Storing all 8,192 original
contributions in 1 KiB would avoid further calls if
an algorithm already produced them individually.

For a literal product let \(J=\lfloor V/(Mw)\rfloor\)
be the normalized truncation. The strict upper radius
bound gives \(J<(4n^2-a^2)/(8M)\). For \(M\le n/4\)
write \(Q=n^2/(8M^2)\), an integer. Then \(J<4MQ\)
so at most \(Q-1\) multiples of \(4M\) and \(Q\) of
each offset progression occur. For \(M=n/2\) only
\(2M-a\) can occur and for \(M=n\) only the constant
term remains. This gives at most **25,165,823**
binomials at the root and **8,388,596** more on a
descent, before any polynomial multiplication costs.
The normalized root is common to all batches and can
also be generated directly as a triangular series.
The product saves a second formal series in a
restricted query. Explicit sparse generation uses
fewer terms than this literal product expansion.

Writing a dense prefix of \(B\) through
\(\nu>X/16\) once would take over \(2^{166096346}\)
years at 320 decimal GB/s and one bit per entry.
This prices a dense prefix only. The
[conditional parity budget](quadratic_line_radius_moments.md)
has 927 draws from \(2^{82292722}\) seeds, 7,593,984
raw slots and up to thirteen extra answers. It allows
19,554–21,918 seconds per answer on average including
shared setup after reserving 75 days, 1 ms per slot,
and two 25.722–38.582 day paths for deterministic
proof and independent replay. A mean of at least
\(.87n/2^{23}\) remains an assumption. The direct
radius price stays 455,418–683,154 modeled T4-years
at half odds. No ranking, training, inference or
prime-density gain is involved. The decisive remaining
test is an exact compact representation of the shared
section that supports the high-index extraction.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_bilateral.py
~~~

The [arithmetic controls](quadratic_line_radius_bilateral.py)
used Python 3.14.6 on the M4. The process took .07
user, .00 system and .09 wall seconds with 18,006,016
bytes peak RSS. Every comparison passed across 247
addresses and 16,749 normalized coefficients. Dropping
the reflected progression changed 120 series and
doubling the two orientations changed all 247.
Positive odd-point enumeration agreed with the
pentagonal product and shared sections at all 756
queries, including 518 empty and 82 odd answers.
All 8,191 internal nodes and 8,192 final inversions
checked. All 128 odd masks on eight slopes recovered
a mark in 384 total child queries. These deterministic
identity checks used no new primality labels.
