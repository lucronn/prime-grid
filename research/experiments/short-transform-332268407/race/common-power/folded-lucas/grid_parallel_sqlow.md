# Locating a balanced-grid prime in 31 bits

If a selected group contains exactly one prime, its position is
determined by the [exact prime product](grid_parallel_sqjoint.md)
modulo \(5^{13}=1,220,703,125\). A single inverse covers all
**52,397,582 positions**, including groups crossing the midpoint.
It uses twelve lifted digits and two integer divisions. A different
28-bit sum gives the exact count. With the count, the product and
up to four additional sums recover groups of up to five primes.

The [replay](grid_parallel_sqlow.py) used actual checkpoint gcds
at small heights. At full height it used supplied positions.
Producing the product and sums at that height remains open.
A lower bound below addresses computing just one digit of the
intermediate modular squares.

## What to request from the gcds

For a selected set write \(G=\prod_{i:N_i\ \mathrm{prime}}N_i\).
The [two half chains](grid_parallel_sqjoint.md) give G by multiplying
their gcd quotients. The same decoder works directly on a common
quotient for a group covered by the [joint thresholds](grid_parallel_sqcross.md).
Write \(g_{i,0},g_{i,1}\) for the two gcds restricted to label i,
obtained by taking each gcd with \(N_i\). The required property is
equality at composites and \((1,N_i)\) at primes. Every label is
2 modulo five, so all these gcds are units modulo five.

The number of primes k is the least nonnegative residue
\[
 k=\sum_i\left((2-g_{i,0})^{12}-(2-g_{i,1})^{12}\right)
      \bmod 5^{12}.
\]
Each prime gives one and each composite gives zero,
and \(5^{12}>52,397,582\). This sum uses the individual
restrictions. The aggregate product alone gives k modulo four
from \(G=2^k\bmod 5\).

When \(1\le k\le5\), request G and the \(k-1\) sums
\[
 S_j=k+\sum_i(g_{i,1}^j-g_{i,0}^j)
     =\sum_{i:N_i\ \mathrm{prime}}N_i^j,\qquad 1\le j<k,
\]
each modulo \(5^{12k+1}\). The required sizes per residue are
31, 59, 86, 114 and 142 bits, respectively. At \(k=1\) the only
location input is G. The count also identifies larger groups,
which can be split into smaller selections if further reads are
available.

## Inverting the position

Put \(H=83,048,203,\ R=52,397,582,\ \beta=(\log_2 3-1)/2\).
At \(1\le r\le R\) the grid has
\(f=\lfloor\beta r\rfloor,\ v=H-r-2f,\ N_r=1+36\cdot16^v81^r\).
Write \(M=5^{12}\), \(\lambda=143,538,428\). Since
\(16\cdot256^\lambda=81\bmod5^{13}\),
\[
 \frac{N_r-1}{36\cdot16^H}
   = (81/16)^r256^{-f}=256^z\bmod5^{13},\qquad
 z=(\lambda r-f)\bmod M .
\]
The order of 256 modulo \(5^j\) is \(5^{j-1}\) by lifting the exponent
at five, since \(256-1=255\). Starting from zero modulo one, recover
each next digit of z by trying its five lifts.

Use the integer pairs
\[
 (d_1,k_1)=(27,988,182,\,16,455,187),\qquad
 (d_2,k_2)=(91,668,257,\,53,894,830).
\]
They satisfy \(d_1k_2-d_2k_1=1\). With
\(e_j=(\lambda-\beta)d_j-Mk_j\), the replay certifies
\(0<e_1<3,\ -1<e_2<0\) by interval arithmetic.
Write \(z=\lambda r-f-Ma,\ \theta=\beta r-f\).
The integer pair \((r,a)=x(d_1,k_1)+y(d_2,k_2)\) satisfies
\[
 Mx=d_2(z-\theta)-e_2r,\qquad
 My=e_1r-d_1(z-\theta).
\]
Since \(0\le\theta<1,\ d_2+R<M,\ d_1+3R<M\), each integer lies
within distance strictly less than one above its indicated lower bound.
Consequently
\[
 \boxed{\displaystyle
 r=d_1\left\lceil\frac{d_2(z-1)}{M}\right\rceil
  +d_2\left\lceil\frac{-d_1z}{M}\right\rceil .}
\]
This proves injectivity over the entire grid. Positions 1 and
12,736,016 agree modulo \(5^{12}\) and differ modulo \(5^{13}\).
The inverse uses the same constants at the reduced odd heights
in the replay.

## Recovering several labels

For two labels use the discriminant \(S_1^2-4G=(N_i-N_j)^2\).
If \(d=v_5(N_i-N_j)\) then \(d\le12\). After dividing by
\(5^{2d}\), a square root of the unit is determined up to sign
through \(25-2d\ge13-d\) digits. Multiplying by \(5^d\) recovers
the difference up to sign through digit 13. Half the sum plus
or minus half that difference gives the two singleton residues.

For all \(1\le k\le 5\) use Newton's identities with the given
power sums and constant coefficient \((-1)^kG\) to form
\(F(X)=\prod_{i:N_i\ \mathrm{prime}}(X-N_i)\bmod 5^{12k+1}\).
Every division uses a unit since \(j\le k-1\le4\).

Starting with \(a=0,t=0\), continue each occupied prefix a modulo
\(5^t\). In \(F(a+5^tX)\), the minimum coefficient valuation is
\[
   \sum_i\min(t,v_5(a-N_i))\le kt
\]
over the prime labels. Divide each linear factor by its common
power of five and reduce modulo five to see this, since nonzero
polynomials over a field have nonzero product. Through \(t=12\)
the given precision suffices to recover the normalized polynomial
modulo five, up to a unit. Its roots are exactly the next digits
of labels with this prefix. Other factors give nonzero constants.
At \(t=13\) the prefixes are distinct and the singleton inverse
returns all positions.

## A one-pass limit on the intermediate square

Take any odd \(P\ge10^4\) equal to 1 modulo \(\ell=2\) or 3,
including the balanced-grid products. Let B be the largest power
of \(\ell\) with \(B^2\le P\), \(J=\lfloor P/B\rfloor\).
Split \(x=u+Bh\) with \(0\le u<B,\ 0\le h<J\).
Write \(e(t)=\exp(2\pi i t)\), and form the matrices
\[
 A_{hu}=e((x^2\bmod P)/\ell),\qquad
 W_{hu}=e\left(\frac{P-1}{\ell}\frac{x^2}{P}
                         +\frac1{2\ell}\right).
\]
A is an encoding of just one digit. The ordinary low digit of
\(x^2\) omits the quotient correction
\(-\lfloor x^2/P\rfloor\bmod\ell\).

The real part of \(A_{hu}\overline{W_{hu}}\) equals
\(\cos(2\pi((x^2\bmod P)/P-1/2)/\ell)\).
At three it is at least \(1/2\). At two it is
\(\sin(\pi(x^2\bmod P)/P)\), at least its square.
On all P residues the squared sine sums to at least
\((P-\sqrt P)/2\) by the quadratic Gauss sum.
Indeed the squared magnitude of \(\sum_x e(x^2/P)\) is P by
changing the two variables in the squared sum to their sum
and difference, invertibly since P is odd. The rectangle omits
fewer than B entries, so the mean real correlation exceeds 0.48.

Up to unit row and column factors W has entries
\(e(-2Bhu/(\ell P))\). The J sample points on the unit circle
are spaced by at least \(\delta=2B/(\ell P)\), including the wrap.
For \(f(t)=\sum_{u=0}^{B-1}c_u e((u-(B-1)/2)t)\), the value
of \(|f|^2\) at the center of an arc of length \(\delta\)
is at most the arc average plus half the integral of
\(|(|f|^2)'|\) there, by integration from the center.
Summing over disjoint arcs and applying Cauchy–Schwarz gives
\[
 \|Wc\|_2^2\le
   (\delta^{-1}+\pi(B-1))\|c\|_2^2 <5J\|c\|_2^2
\]
for the matrix after removing the diagonal factors.
Here \(\|f'\|_2\le\pi(B-1)\|f\|_2\) by orthogonality.

If a rank-s complex matrix C approximates A to RMS at most \(1/4\),
then
\[
 0.23BJ < |\langle C,W\rangle|
 \le \sqrt s\,\|C\|_F\|W\|_{\rm op}
 \le 1.25\sqrt{5sJ}\sqrt{BJ}.
\]
Thus \(s>B/150>\sqrt P/450\). The same lower bound holds for
an actual digit prediction with at most \(1/8\) errors on the
rectangle, since each wrong entry costs at most two in correlation
and every prediction has modulus one.

A deterministic one-pass digit reader, low to high or high to low,
has rank at most its number of possible states at the split,
because equal states imply identical continuations. Even producing
one such digit requires more than \(\tfrac12\log_2 P-9\) state bits
under this accuracy guarantee. For the [7,146,174-label product](grid_parallel_sqlcm.md)
that exceeds 148.36 decimal TB. The bound concerns a universal
one-pass update on the indicated rectangle. The prescribed powers
of five visit a special sequence of residues. An approach exploiting
that sequence, revisiting digits, or evaluating the final gcd
projection directly falls outside the result.

## Checks

The two half chains and their combinations at odd heights 7 through
83 gave 117 groups. They contained 0, 1, 2 and 3 primes in 62, 40,
13 and 2 cases respectively. Every count and decoded list matched
FLINT primality over the 1,088 distinct labels at those heights,
including 36 primes. The independent quadratic decoder agreed on
all thirteen pairs. At full height 1,003 supplied pairs and 250
supplied groups of sizes one through five passed. These checks
used their known coordinates to generate the residues.

The small square tables used both bases at 2,917, 65,545 and
746,497. The measured real correlations ranged from 0.63092 to
0.82666. At 746,497 the actual ranks needed at RMS \(1/4\) were
424 of 512 and 482 of 729 columns, respectively. One replay
took 2.22 low-priority CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqlow.py
~~~
