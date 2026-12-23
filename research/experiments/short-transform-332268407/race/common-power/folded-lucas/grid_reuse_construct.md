# A 44-bit multiplier produces the entire proposed order witness

Reusing the known prime \(P=2^{521}-1\) gives 68,622,976 distinct
candidates with 100,000,001 or 100,000,002 decimal digits. One
abscissa ladder with at most **434 modular products** prepares the
witness. At a prime candidate, a random admissible starting point
succeeds with probability greater than \(1-2^{-1041}\). There is no
large modular power in this preparation. Testing whether the proposed
witness succeeds still takes 166,096,363 elliptic doublings plus
additional work. The overall calculation misses the discovery goal.
[Offline replay](grid_reuse_construct.py)

## Family and screening

Let \(e=318803,\ F=P^e,\ k=128180j,\ L=kF,\ N=1+L^2\) with
\(68622976\le j<137245952\). The replay verifies P by Lucas–Lehmer.
Here \(2^{43}<k<2^{44}\), \(521e=166096363\), and
\((1-2^{-521})^e>1-e2^{-521}>1/2\). Thus
\(2^{332192810}<N<2^{332192814}\). Also \(4\mid k\), \(5\mid k\)
and \(F>k+4\).

A prime \(r\equiv3\bmod4\) never strikes N. For each odd
\(r\equiv1\bmod4\) through 16,381 with \(r\nmid128180P\), eliminate
both classes
\[
 j\equiv\pm\sqrt{-1}\,(128180F)^{-1}\pmod r.
\]
The 1,874 strike classes leave **26,098,836** candidates. Direct
enumeration of classes through 401 and gcds against the full primorial
at three points in each block agreed. The survivor mask in increasing
j order, one byte per position, has SHA-256
0dcf849c73faa968ce9b78dd975d52cb7590556c41886152935ef4d425087138.

## Why one small scalar is enough at a prime

Suppose N is prime. On \(E:y^2=x^3-x\) write \(I=L\bmod N\) and
\([i](x,y)=(-x,Iy)\). The endomorphism \([1+iL]\) has degree
\(1+L^2=N\) by its dual, and differential \(1+IL=0\). It factors
as Frobenius followed by an automorphism fixing the origin.
The point \((I,1-I)\) doubles to \((0,0)\), so both maps fix it
because \(4\mid L\). Only the identity among the four automorphisms
\(\{\pm1,\pm i\}\) does so. Hence Frobenius is \([1+iL]\) and
\[
 E(\mathbf F_N)=\ker[iL]=E[L]\simeq(\mathbf Z/L)^2 .
\]
This uses the same unit determination as the
[Gaussian twist calculation](construction_gaussian_twist.md#necessity-at-a-prime).

Choose an affine abscissa t with Jacobi symbol \((t^3-t\mid N)=1\).
A fixed first choice is \(t=9\), because \(9^3-9=720=12^2\cdot5\)
and \(N\equiv1\bmod5\). In the twist
\((t^3-t)y^2=x^3-x\) we have the point \(R=(t,1)\). At a prime
this twist is isomorphic to E. Return the projective abscissa of
\(Q=[k]R\). No square root is required.

If t is uniform over the accepted abscissas, this samples the
\(L^2-4\) points outside \(E[2]\) uniformly up to sign. Each
abscissa has two possible signs, which have the same order. The image
under \([k]\) lies in \(E[F]\). Its order is exactly F except when
\([L/P]R=O\), with probability
\[
 \frac{(L/P)^2-4}{L^2-4}<P^{-2}<2^{-1041}.
\]
The formula uses \(4\mid L/P\) and excludes \(E[2]\) in both counts.
This guarantee applies to random admissible abscissas. The fixed
choice has empirical results below.

## Why a supplied witness proves primality

Check over every reduction that \([P^e]Q=O\) and
\([P^{e-1}]Q\ne O\), using the projective procedure below. A proposed
abscissa x defines the unit \(d=x^3-x\) after the denominator checks.
Take the curve \(d v^2=u^3-u\) and the point
\((u,v)=(x,1)\). This changes neither order nor abscissa relative to a
supplied point on a previous twist with this abscissa.

For any prime \(q\mid N\), the automorphism \([i]\) is defined by
\(I=L\bmod q\). The reduction of Q has order F. The two points
\([P^{e-1}]Q\) and \([iP^{e-1}]Q\) are independent in \(E[P]\), since
dependence would give an eigenvalue of i in \(\mathbf F_P\), hence a
square root of minus one, impossible since \(P\equiv3\bmod4\).
Here \(q\ne P\). Dividing the coefficients of any relation by their
common P-power and multiplying up to level \(P^{e-1}\) shows Q and
\([i]Q\) generate \(F^2\) points. If N were composite, some
\(q\le\sqrt N\) would give by Hasse
\[
 F^2\le\#E(\mathbf F_q)\le(\sqrt q+1)^2\le(N^{1/4}+1)^2<F^2,
\]
where the last bound follows from \(F>k+4,\ N=1+k^2F^2\).
This argument applies on the witness twist, even without knowing
its square class at q. A failed proposed witness can be retried.

## Arithmetic and cost

For \(x=X/Z\), put \(A=(X+Z)(X-Z),\ B=2XZ\). The doubled
abscissa is
\[
 ((A+B)^2+(A-B)^2:(A+B)^2-(A-B)^2).
\]
For two abscissas \((X:Z),(U:V)\) differing by the fixed point with
abscissa t, the sum has abscissa
\[
 ((XU+ZV)^2:t(XV-ZU)^2).
\]
The two inner forms cost three products by using
\((X+Z)(V-U)+XU-ZV=XV-ZU\). These differential additions are
well-defined at a prime since \(t\ne0\) is finite and the difference
point stays fixed. The binary ladder initializes \(R,2R\), then
uses 43 iterations of one doubling and one addition for k. Including
the first doubling gives \(44\cdot4+43\cdot6=434\) products, counting
squares and even the small constant multiplication.

The verifier has e blocks. At each block normalize the current
abscissa \((X_0:Z_0)\) conceptually to \(x_0=X_0/Z_0\). Use the
twist with \(d=x_0^3-x_0\), assigning ordinate 1. For
\(x=X/Z,\ y=Y/Z^2\), start \(Y=Z_0^2\). The tangent law yields
\[
 C=X^2+Z^2,\quad U=2XZ,\quad X'=C^2,\quad Z'=2U(X^2-Z^2),
 \quad Y'=2YC(X'-2U^2).
\]
After 521 doublings subtract the starting point, realizing the
multiplier \(2^{521}-1=P\). With \(a=XZ_0,\ b=X_0Z\),
\(D=X_0(X_0^2-Z_0^2)\), the resulting abscissa is
\[
 (D(Y+Z^2)^2-Z(a+b)(a-b)^2:Z_0Z^2(a-b)^2).
\]
In the last block instead require \(a=b,\ Y=Z^2,\ \gcd(Z,N)=1\).
These equalities check equality of points with the correct sign.
Each new denominator contains the preceding denominator and the
factors required by the addition or doubling. The last gcd therefore
requires every intermediate denominator to be a unit, as well as
the initial twist coefficient in each block by the first doubling.
On a prime with exact order F the earlier subtractions never hit an
exceptional case since \(P^2\nmid 2^{521}\pm1\).

Each weighted doubling uses eight modular products. There are
**1,328,770,904** such products even before the block transitions.
This trades a very short producer for an expensive recognizer. The
[quarter-length check](grid_reuse_subset.md) has the opposite cost
distribution. These results concern different candidate families.

For a scale comparison only, the random-sieved heuristic uses
\(\prod_{r\le16381}r/(r-1)/(332192812\log2)\), over primes r.
It gives \(7.51316\cdot10^{-8}\) per survivor and 9,225,778 independent
trials for 50%. Charging the [T4 Mersenne reference](../../broad-screen/cuda/report.json)
of 6.689922 ms per product gives 0.85 T4-years for preparations alone
and over 2.60 million T4-years for the verification doublings. Neither
the prime distribution of this fixed family nor its full-size general
modular arithmetic was measured.

## Reduced checks

The fixed abscissa 9 passed for all 216 primes among 2,198 reduced
labels. Three inputs for each composite gave 5,946 rejections. A
separate affine implementation checked each prime result against
ordinary scalar multiplication. At the actual \(P=2^{521}-1\),
the examples \((e,k)=(1,1300),(2,740)\) gave 1,063- and 2,104-bit
primes, independently certified by Pocklington with base two.

Exhausting all eligible starting abscissas gave the exact predicted
failure counts, including 6,270 failures in the largest case.

| N | Eligible | Full order | Short order |
|---:|---:|---:|---:|
| 1,297 | 646 | 576 | 70 |
| 15,377 | 7,686 | 7,680 | 6 |
| 614,657 | 307,326 | 301,056 | 6,270 |

Only the parameter checks and small-divisor screen ran on the target
grid. Primality of its survivors remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reuse_construct.py
~~~
