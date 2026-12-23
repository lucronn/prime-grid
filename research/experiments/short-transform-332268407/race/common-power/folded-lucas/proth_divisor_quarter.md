# Recovering a point with close to a quarter of the input bits

For \(A^2+v^2=n,\ A\equiv1\bmod4,\ v>0,\ n\equiv1\bmod8\),
a lattice in dimension \(2k+1\) recovers all matching points from
\[
     b=\frac{k+1}{4k+2}\log_2 n+O(1)
\]
low bits of \(v\), rounded up with the explicit allowance below.
Each point with coprime coordinates contributes one term to the
[exact XOR](proth_divisor_orbit.md). This gives a smaller input
to a reconstruction algorithm, at the expense of a larger lattice.
The [previous two-dimensional method](proth_arc.md) uses roughly
one third of the bit length. Both need information about the point.

For the [full family](proth_divisor_order.md) use
\(n<2^{332196041}\). The [integer replay](proth_divisor_quarter.py)
computed these sufficient precisions. The last two rows are
mathematical projections with large matrices.

| \(k\) | Dimension | Low bits of \(v\) |
|---:|---:|---:|
| 1 | 3 | 110,732,017 |
| 2 | 5 | 99,658,815 |
| 4 | 9 | 92,276,681 |
| 8 | 17 | 87,934,249 |
| 16 | 33 | 85,565,649 |
| 32 | 65 | 84,326,690 |
| 128 | 257 | 83,372,160 |
| 1024 | 2049 | 83,089,544 |

The low two bits of \(v\) are zero. Even at \(k=1024\) exhaustive
enumeration would visit \(2^{83089542}\) residue classes per label.
The precision reduction supplies no practical discovery ETA.

## An integer relation

Put \(d=2k+1,\ R=2^r\) with \(r=\lceil\operatorname{bitlength}(n)/2\rceil\).
Given \(v_0=v\bmod 2^b,\ b\ge3\), let \(v=v_0+2t\).
Then \(D=2^{b-1}\) divides \(t\) and \(0\le t<R\).
The branch \(a\equiv1\bmod4\) of the square root of \(n-v_0^2\)
exists in the 2-adic integers since \(4\mid v_0\).
Use \(A(t)=a+2w(t)\), with zero constant coefficient for \(w\).
The circle equation reduces to
\[
       w^2+aw+v_0t+t^2=0 .
\]
The odd coefficient \(a\) gives the successive Taylor coefficients
by division by a unit. For the specified \(t\), \(A(t)\equiv1\bmod4\),
so the value agrees with the desired signed coordinate.
Only the terms of degree less than \(2k\) modulo \(D^{2k}\)
are needed.

Seek integer polynomials \(F,G\) with \(\deg F\le k,\ \deg G<k\).
For \(0\le j<2k\) require
\[
    [t^j]\big(F(t)+A(t)G(t)\big)\equiv0\pmod {D^{2k-j}}.
\]
Thus every admissible point gives \(D^{2k}\mid F(t)+AG(t)\).
The congruences have combined index at most
\(D^{k(2k+1)}\) in the lattice of coefficients. Scale a coefficient
of \(t^i\) in \(F\) by \(R^i\), and in \(G\) by \(R^{i+1}\). The
scaled determinant is at most \(D^{kd} R^{k(k+1)}\).

LLL gives a nonzero vector of Euclidean length at most
\(2^{k/2}D^k R^{k(k+1)/d}\). The absolute value at an admissible
point is bounded by \(\sqrt d\) times that length. It therefore
vanishes as an ordinary integer whenever
\[
        D^k>\sqrt d\,2^{k/2}R^{k(k+1)/d}.
\]
The code uses the sufficient bit count
\[
 b=\max\left(3,2+\left\lfloor
 \frac{d(k+\operatorname{bitlength}(d))+2rk(k+1)}{2kd}
 \right\rfloor\right).
\]
It also verifies the congruences and the strict length inequality
for each actual vector, using integers.

All candidate values of \(t\) are integer roots of
\[
   F(t)^2+\big((v_0+2t)^2-n\big)G(t)^2 .
\]
This polynomial has degree at most \(2k\) and is nonzero, as its
highest terms have positive leading coefficients. Test every
integer root against the original norm, sign and low bits. This
returns all the points in the class, including any nonprimitive
points, which must be removed for the XOR.

## Independent complex-coordinate construction

The second check used Gaussian integer coefficients. Write
\(z=A+iv\), \(z\bar z=n\) and \(L=2^b\). The residue \(z_0\bmod L\)
is determined by \(v_0\) and the branch \(A\equiv1\bmod4\).
For a direction-only calculation set \(L=1\). Form
\[
   P(Z)=\sum_{j=0}^{2k} c_j n^{\max(k-j,0)} Z^j,
   \qquad c_j\in\mathbb Z[i].
\]
Require the coefficient of \(T^a\) in \(P(z_0+T)\) to be divisible
by \(L^{2k-a}\) for \(0\le a<2k\). The triangular transform is
invertible modulo powers of two since \(n\) is odd. Then \(P(z)\)
is divisible by \(L^{2k}\) and separately by \(z^k\). These two
divisors are coprime, so any nonzero value has absolute value at
least \(n^{k/2}L^{2k}\).

Given a Gaussian integer center \(C\) and integer radius \(\rho>0\)
with \(|z-C|\le\rho\), embed the lattice by the coefficients of
\(P(C+\rho T)\). The real dimension is \(2d\) and determinant
\[
   \left(L^{kd} n^{k(k+1)/2}\rho^{kd}\right)^2 .
\]
Indeed translation has determinant one, the radius multiplies
column \(j\) by \(\rho^j\), and the original polynomial has the
displayed powers of \(n\). LLL and the evaluation bound now suffice
when
\[
 (L\sqrt n/\rho)^k>
 \sqrt d\,2^{(4k+1)/4} n^{k(k+1)/(2d)} .
\]
An approximate unit direction within chord distance \(2^{-c}\) gives
a center by rounding the direction multiplied by \(\sqrt n\) to a
Gaussian integer, with radius \(\lceil\sqrt n\,2^{-c}+1\rceil\).
This gives the same limiting quarter-bit requirement on \(b+c\)
when the radius is large. With the low bits alone one can instead
scale the Laurent basis \(z^j n^{\max(-j,0)}\), \(-k\le j\le k\),
by \(R^{|j|}\) and bound the absolute value after division by \(z^k\).

## Checks

The real implementation compared 6,888 residue classes against
direct enumeration on every \(n\equiv17\bmod24\) below 3,000 for
\(k=1,2,3\). At six Proth primes through 528 bits it recovered the
point with the correct residue and rejected the altered one for
\(k=2,4,8\), passing all 36 checks. A separate set of 80 generated
norms with coordinates up to 792 bits also returned their supplied
points. The replay took about 0.8 low-priority CPU seconds.

The Gaussian implementation independently checked 3,630 low-bit
classes, 8,400 comparisons with centers and radii and 70 Proth
controls. These were in-memory checks. The saved replay uses the
real implementation. No prize-size coordinates were supplied or
recovered.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_quarter.py
