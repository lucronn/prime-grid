# How much work can adaptive midpoint bands save?

A single [sweep](grid_parallel_pelldiskmidgeo.py) recovered the ordinary
representation marks and the exact prime flags for the
[midpoint family](grid_parallel_pelldiskmid.md) at four smaller scales.
Among 920 labels, 115 had ordinary marks and 94 were prime.
Direct FLINT tests ran faster at all four scales.

At prize size the sweep has \(2^{110730945}\) rows.
Allowing a different split depth in each band still forces over
**\(2^{110730943}\) row or point visits**, even with early clipping to
the true range of norms. The [scale-zero](grid_parallel_pelldiskprune.md)
bands alone require over \(2^{110730942}\). This bound applies to
explicit affine enumeration before the final label checks. A method
summing many bands at once or incorporating more of the label
constraints into each step could have a different cost.

## The two bits

Set \(q=332192808,\ H=2^{27},\ r=55365473,\ G=2^{3r}\). The labels are
\(N=1+2^q k\), with k odd from 3 through \(4H-3\).
Here \(G^2=2^{q+30}\) and \(N<G^2/2\).
A square would have root congruent to \(1\) or \(-1\) modulo
\(2^{q-1}\), beyond the allowed range \(1<\sqrt{N}<G\).
For an odd power \(a^e=N,\ e>1\), the geometric sum in \(a^e-1\)
is odd. Thus \(a\ge 1+2^q\), again too large.

Count \(x^2+8y^2=N\) with x signed and congruent to one modulo four,
and \(y>0\). Toggling for each solution gives the
[ordinary mark](grid_parallel_pelldisklog.md#compressing-the-marks).
Toggling just for \(\gcd(x,y)=1\) gives the prime flag. Indeed in the
norm-Euclidean ring \(\mathbb Z[\sqrt{-2}]\) the element is
\(x+2y\sqrt{-2}\). Every representation of N by this norm has even
second coefficient by reduction modulo eight. An inert prime rules
out a primitive representation. Otherwise each prime power has to go
entirely to one of two conjugates for primitivity. Choosing signs and
identifying conjugate solutions gives \(2^{\omega(N)-1}\) such pairs.
Every prime label splits, and the absence of proper powers makes the
parity exact.

## One progression per band

Adapt the [Gaussian sweep](grid_octic_circle.md) by setting \(x=1+4u\).
The equation becomes
\[
 F(u,y)=2u^2+u+y^2=2^{q-3}k.
\]
Use a band \(y=y_0+BV,\ B=2^b,\ 0\le y_0<B\).
The odd derivative \(4u+1\) gives one root \(u_0\bmod B\) for
\(F(u_0,y_0)=0\bmod B\). Put \(u=u_0+BU\).
The congruence through \(2b+1\) bits is affine because
\(V^2=V\bmod2\). It reads
\[
 U=c+dV\bmod 2B,\qquad
 (c,d)=-(4u_0+1)^{-1}\left(F(u_0,y_0)/B,\,2y_0+B\right).
\]
All even slopes occur once. Indeed \(u_0-u'_0\) is divisible by the
same power of two as \(y_0-y'_0\), or a higher power, by subtracting
the two equations modulo B. Thus dividing \(y_0+B/2\) by \(4u_0+1\)
preserves the valuation of differences modulo B. Reducing the line
modulo B gives the exact congruence through \(2b\) bits, with every
even slope occurring twice. For \(b\ge2\), \(d=2y_0\bmod4\).

Take \(b=2r-1,\ L=G/(2B)=2^r\). Then \(2b+1\le q-3\) and \(L^2=2B\).
The rectangle \(-L/2\le U<L/2,\ 0\le V<L\) contains every solution.
Use [modular minima](grid_record_skip.md) to emit each line's points.
Check the full norm, the allowed k, and positivity of y at each point.

Subtract a point of least V from all other points in each occupied
band. Each difference \((a,j)\) satisfies \(0<j<L,\ |a|<L\) and
\(a=dj\bmod 2B\). At fixed j put \(g=2^{1+\nu_2(j)}\).
Each multiple of g occurs for \(g/2\) slopes, giving
\((2L/g-1)g/2=L-g/2\) incidences. The total point count is at most
\[
 B+L(L-1)-(L/2)\log_2 L<3B.
\]
The minimum routine uses at most one initial query per band and two
additional queries per emitted point. The row count is already
prohibitive.

## A bound for varying the split depth

Consider a tree of low y bits. Each leaf of depth b visits its band
and emits the points passing the affine test through \(2b+1\) bits
and the full allowed interval of norms. Empty bands can be pruned
when the same test has no hits. The work counted here includes each
visited leaf and each emitted point, even when later exact residue
or sieve checks discard it.

Use the common depth \(h=2r-2,\ D=2^h=s^2,\ s=2^{r-1}\).
Call a prefix occupied when it has a point in the allowed norm
interval with \(D^2\mid F\). Any leaf stopping above depth h keeps
such a point, since \(2b+1<2h\). Distinct occupied prefixes give
distinct points. Any split reaching h instead has to visit at least
one band for that prefix, counting a test that prunes the prefix.
Thus the number of occupied prefixes bounds work below for every
choice of depths.

The congruence modulo D for U and V defines a translate of a lattice
of determinant D. Write t for the length of its shortest nonzero vector.
One has \(t^2\le2D\) by mapping the \((s+1)^2\) points of an integral
square into D residues and subtracting two with the same residue.
A shortest vector extends to a basis in the lattice. The parallel
lines in its direction are spaced \(D/t\) apart with spacing t on
each line. When \(t^2>2D/7\), the nearest line and its nearest point
therefore give squared distance at most
\[
 \frac14(t^2+D^2/t^2)\le \frac{53}{56}D<(39s/40)^2
\]
from any center, by convexity in \(t^2\).

Choose the center corresponding to \(x=0,\ y=G/8\).
Since \(G=8Ds\), the resulting point satisfies
\[
 X^2+Z^2\le(39/40)^2,\qquad X=2x/G,\quad Z=8y/G-1.
\]
Its y is positive. The normalized norm is
\[
 \frac{x^2+8y^2}{G^2}
 =\frac{X^2}{4}+\frac{(Z+1)^2}{8}
 =\frac{X^2+Z^2+1}{4}-\frac{(Z-1)^2}{8}.
\]
It lies between \(1/12800\) and \((1+(39/40)^2)/4\), inside the
interval from \(1+3\cdot2^q\) to \(1+(4H-3)2^q\) after rescaling.

Finally, bound the exceptional prefixes separately for each y parity.
Put \(T=\sqrt{2D/7}\). Any short vector can be signed to give
\(1\le j\le T,\ |a|\le\sqrt{T^2-j^2}\).
At fixed j use \(g=2^{1+\nu_2(j)}\) again. For prescribed y parity,
a lies in one class modulo \(2g\), with g prefixes for each compatible
residue modulo D. Counting all possible vectors gives at most
\[
 \sum_{1\le j\le T}\left(\sqrt{T^2-j^2}+g\right)
 \le \frac56 T^2+rT < D/4 .
\]
The decreasing square root sums to at most its integral, bounded by
integrating \(T-j^2/(2T)\). Also \(\sum g\le(2+\lfloor\log_2 T\rfloor)T
=rT\) by counting multiples of powers of two, and \(rs<D/84\) at
the target. Hence more than D/4 prefixes of each parity are occupied.

## Reduced checks

The replay counted all prefixes of the common depth at each reduced
scale. The good columns count \(t^2>2D/7\), and the occupied columns
require the smaller disk of radius \(39s/40\). Every good prefix
passed the disk check. The replay also checked the slope permutation.

| r | Prefixes | Good even | Good odd | Occupied even | Occupied odd |
|---:|---:|---:|---:|---:|---:|
| 4 | 64 | 20 | 24 | 31 | 31 |
| 5 | 256 | 84 | 96 | 117 | 121 |
| 6 | 1,024 | 356 | 380 | 476 | 462 |
| 7 | 4,096 | 1,452 | 1,504 | 1,871 | 1,860 |
| 8 | 16,384 | 5,892 | 5,988 | 7,475 | 7,474 |

Separate sweeps used \(r=4,5,6,7\) in order. Direct circle counts
or an independent join of square residues checked every ordinary mark.
A progression sieve through the square root and FLINT both checked
every prime flag. Times are CPU milliseconds from one low-priority
thread. The sweep computes both bits, while FLINT supplies prime flags.

| q | H | Rows | Points | Marks | Primes | Sweep ms | FLINT ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | 16 | 128 | 127 | 7 | 5 | 0.366 | 0.016 |
| 22 | 64 | 512 | 508 | 16 | 13 | 1.607 | 0.017 |
| 27 | 128 | 2,048 | 2,088 | 32 | 29 | 7.542 | 0.046 |
| 32 | 256 | 8,192 | 8,190 | 60 | 47 | 31.262 | 0.071 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidgeo.py
~~~
