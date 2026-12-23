# A shared 2-adic lattice search for a Riesel block

The [shared inverse scan](../folded-square/batch.md) visits potential smaller
factors up to the square root of the largest input \(X\). The search here
uses \(X^{1/3+o(1)}\) bit operations for the entire block. It recovers
the same prime indicator at every position. At the target size the outer
loop alone has \(2^{110730946}\) rows, so the algorithm remains impractical.

## Reduction to a congruence in two small coordinates

Let \(Q=2^m\) for even \(m\ge4\), \(k_j=k_0+6j\), \(0\le j<L\),
\(k_0>0\), \(k_0\equiv5\bmod6\), and
\[
 n_j=k_jQ-1,\qquad X=n_{L-1},\qquad
 A=2^{\lceil\operatorname{bitlength}(X)/3\rceil}.
\]
Require \(A^2\mid Q\) and \(Q-1>\sqrt X\). Both inequalities hold on
the proposed block. Every input is \(7\bmod24\), hence nonsquare.
If \(n_j=p^e\) with \(e>1\), then \(e\) is odd and
\((p^e+1)/(p+1)\) is odd. This would force \(Q\mid p+1\), impossible
since \(p\le\sqrt X<Q-1\).

For an integer \(n>1\) the unordered coprime factorizations number
\(2^{\omega(n)-1}\), where \(\omega\) counts distinct prime divisors.
Each prime power is placed entirely on one side. Thus on this block
the parity is exactly the prime indicator. Start each bit at one for
the trivial split and toggle it once per solution
\[
 1<a<b,\qquad ab+1=k_j Q,\qquad \gcd(a,b)=1.
\]
Suffix parities are then obtained by a backward XOR pass on the bits.

Any solution satisfies \(ab\equiv-1\bmod A^2\). For each odd \(1\le r<A\)
put \(s=-r^{-1}\bmod A\) in \([1,A)\) and \(c=(rs+1)/A\). Write
\[
 a=r+Au,\qquad b=s+Av,\qquad u,v\ge0.
\]
Expansion gives the exact equivalence
\[
 ab\equiv-1\bmod A^2
 \quad\Longleftrightarrow\quad
 su+rv+c\equiv0\bmod A
 \quad\Longleftrightarrow\quad
 v\equiv s^2 u+sc\bmod A.
\]
The last equivalence uses \(r^{-1}\equiv-s\). Each admissible split
therefore lies in exactly one of \(A/2\) affine lattices. All multipliers
\(k_j\) share those lattices.

## Reporting the lattice points

For each row take \(u\le\lfloor(\lfloor\sqrt X\rfloor-r)/A\rfloor\).
Handle \(u=0\) separately, excluding \(r=1\) there. Cover positive \(u\)
by intervals \([2^i,2^{i+1}-1]\) truncated at the upper limit. For an
interval \([l,h]\) let \(a_0=r+Al\) and
\[
 V=\left\lfloor\frac{\lfloor X/a_0\rfloor-s}{A}\right\rfloor .
\]
All needed points are inside \([l,h]\times[0,V]\), since \(b\le X/a_0\).
Throughout the rectangle \(a<2a_0\), hence every reported point has
\(ab<2X\). At each point check \(ab+1=kQ\) exactly, the index and step
of \(k\), the strict ordering and the gcd. Disjoint rows and intervals
guarantee that every qualifying split is counted once.

Write \(v\equiv du+e\bmod A\). The number of points in a column is
\[
 \left\lfloor\frac{V-du-e}{A}\right\rfloor
 -\left\lfloor\frac{-1-du-e}{A}\right\rfloor.
\]
Two Euclidean floor sums give the total in any prefix of the rectangle.
For \(S(n,M,a,b)=\sum_{i=0}^{n-1}\lfloor(ai+b)/M\rfloor\), divide \(a,b\)
by \(M\) and collect the integral contributions, allowing negative
coefficients. With the reduced \(0\le a,b<M\), put \(an+b=tM+y\).
If \(t=0\) the residual sum vanishes. Otherwise counting the lattice
points in the opposite direction gives
\[
 S(n,M,a,b)=\sum_{j=1}^t\left(n-\left\lceil(jM-b)/a\right\rceil\right)
 =S(t,a,M,y).
\]
This is the Euclidean algorithm on the two leading parameters.
A prefix count of zero skips an empty rectangle. Otherwise binary
search locates each next occupied column, and its points form one
progression of step \(A\). There is no scan over the empty columns.

## Total cost and the width tradeoff

There are \(O(A\log X)\) rectangles. Every reported point determines
\(t=(ab+1)/A^2\) and the divisor \(a\) of \(tA^2-1\). This map is
injective because \(b\), the row, and both coordinates are recovered
from \(t,a\). Consequently the total number of points before the final
filters is bounded by
\[
 \sum_{1\le t\le(2X+1)/A^2}\tau(tA^2-1)
 \ \le\ (X/A^2)\,X^{o(1)}
\]
up to an absolute constant, by the standard divisor bound
\(\tau(n)=\exp(O(\log n/\log\log n))\).
Every rectangle and point requires only polynomially many bit operations
in \(\log X\). Also \(L=O(X/Q)=O(X/A^2)\). This proves the stated
\(X^{1/3+o(1)}\) bound, with no additional multiplier for the number of
candidates. The working state needs a packed \(L\)-bit array and a
constant number of \(O(\log X)\)-bit integers, apart from the workspace
of individual arithmetic operations.

For this specific enumeration rule the two competing costs are real.
Each odd residue consumes a row. For any power-of-two width \(A>5\),
the column \(a=5\) alone reports every positive \(t\le X/A^2\) satisfying
\(tA^2\equiv1\bmod5\), one residue class in five. These points are
reported before testing the full \(Q\). Thus merely retuning this width
leaves a lower bound of order \(A+X/A^2\) in the stated algorithm.

For \(m=332192808,\ k_0=2^{30}+1,\ L=2^{27}\), the largest input has
332,192,839 bits. The width exponent is 110,730,947, giving
\(2^{110730946}\) odd rows. Every row has at least 55,365,472 complete
positive dyadic intervals, since
\(\lfloor\sqrt X\rfloor\ge 2^{166096419}\). The bitmap would take 16 MiB.
These are symbolic costs. The replay runs only the small controls.

## Independent controls

The [checker](check.py) uses four blocks with \(k_0=2^h+1\) and
\(k_j<2^{h+1}\). It compares every output bit with the FLINT primality
predicate. Separately, it factors each small input and enumerates subsets
of whole prime powers to verify every nontrivial split and detect
duplicates. Only the checking step stores the observed pairs.

| \(m\) | \(h\) | Positions | Lattice points | Nontrivial splits | Primes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 4 | 3 | 407 | 1 | 2 |
| 22 | 6 | 11 | 2,580 | 21 | 2 |
| 24 | 10 | 171 | 12,662 | 634 | 21 |
| 26 | 8 | 43 | 12,592 | 125 | 4 |

All 228 positions and 781 splits agreed, including 21 inputs with
repeated prime factors. [Recorded results](result.json)

From the parent directory, run the following with Python 3.12 and python-flint.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B folded-lattice/check.py
