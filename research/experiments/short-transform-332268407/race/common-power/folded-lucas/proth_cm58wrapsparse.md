# Sparse exact centers for the mirror test

On every integer in the [quadratic list](proth_cm58wrapcenter.md),
a modular square root of minus one cannot be the ratio \(A/B\)
of two signed binary sums using **at most 17 distinct shifts
in total**, if the shifts are in \([0,M)\) and both coefficients
at any shift are signed 64-bit integers. The argument permits
the positions and coefficients to depend on the individual index.
This limits one shortcut to the central power of the diffusion
walk. It gives no running-time bound on computing that power by
other methods.

## Statement

Set \(n=1+C2^M,\ C=29s^2,\ M=332192807\) with \(s=3073+6i\)
and \(0\le i<2^{26}\). In particular \(C<2^{63}\).
Suppose
\[
 A+\mathrm i B=\sum_{j=1}^d(a_j+\mathrm i b_j)2^{e_j},
 \qquad 0\le e_j<M,\quad a_j^2+b_j^2\le2^{2b}.
\]
All entries are integral. Define
\[
 \Delta=2b+63+\lceil\log_2(d^2)\rceil .
\]
If \(M>d2^{d-1}\Delta\), then
\[
         n\mid A^2+B^2\quad\Longrightarrow\quad n\mid A,\ n\mid B .
\]
In particular the denominator cannot be a unit modulo \(n\).

| \(b\) | Largest excluded \(d\) from this inequality | \(d2^{d-1}\Delta\) |
|---:|---:|---:|
| 0 | 18 | 169,869,312 |
| 32 | 18 | 320,864,256 |
| 64 | 17 | 222,822,400 |
| 128 | 16 | 171,442,176 |
| 256 | 16 | 305,659,904 |
| 1,024 | 14 | 243,023,872 |
| 65,536 | 9 | 302,151,168 |

## 1. Clusters in the square must cancel

Expand the norm over ordered pairs with coefficients
\(c_{ij}=a_i a_j+b_i b_j\). Their absolute sum is at most
\(D=d^2 2^{2b}\) by Cauchy–Schwarz. There are at most
\(d(d+1)/2\le d2^{d-1}\) distinct pair exponents modulo \(M\).
A circular gap exceeds \(\Delta\). Choose a common rotation
\(0\le t<M\) sending the first point after this gap to zero.
Write
\[
 e_i+e_j+t=Mh_{ij}+E_{ij},\qquad 0\le E_{ij}<M-\Delta,
 \quad h_{ij}\in\{0,1,2\}.
\]
Multiply the norm by \(C^2 2^t\) and reduce \(C2^M=-1\bmod n\).
The integer
\[
       F=\sum_{i,j} c_{ij}(-1)^{h_{ij}} C^{2-h_{ij}} 2^{E_{ij}}
\]
is divisible by \(n\). Since \(CD<2^\Delta\), the absolute
value is less than \(C2^M\), so \(F=0\).

Split the sorted positions \(E_{ij}\) at every gap larger than
\(\Delta\). At such a gap with endpoints \(z<z'\) the prefix
through \(z\) is divisible by \(2^{z'}\), since the suffix is.
If \(z<t\), every earlier term has \(h_{ij}\ge1\). The prefix
has magnitude at most \(CD2^z<2^{z'}\). If \(z\ge t\), every
later term has \(h_{ij}\le1\), so the suffix and prefix are
both divisible by the odd integer \(C\). Now the prefix has
magnitude at most \(C^2D2^z<C2^{z'}\). Either way the prefix
vanishes. Subtracting successive prefixes proves cancellation
on each cluster.

## 2. Making the wraps consistent

For adjacent pairs \((i,j),(k,l)\) in a cluster, impose
\[
                  x_i+x_j-x_k-x_l=h_{ij}-h_{kl}.
\]
The real vector \(e/M\) solves each equation with absolute
error at most \(\Delta/M\). In fact the system has a rational
solution. If inconsistent, choose a minimal inconsistent subset.
Its \(r+1\) rows have rank \(r\le d-1\), since every row sums
to zero. A row dependence is given by the signed maximal minors
on \(r\) independent columns. Each coefficient has magnitude at
most \(2^r\). Indeed a row is the sum of two directed incidence
rows. Expanding by multilinearity gives \(2^r\) determinants,
each zero or a unit. For an incidence minor one can inductively
expand a row with at most one nonzero entry. If all rows have two
nonzeros, the all-ones vector is in its kernel.

The same combination of right-hand sides is a nonzero integer.
The approximate solution bounds its magnitude by
\((r+1)2^r\Delta/M<1\), a contradiction. Write a rational
solution \(x_i=z_i/q\) with \(q>0\). Adding a common constant
makes all \(z_i\) nonnegative integers. On every cluster the
number \(z_i+z_j-qh_{ij}\) is constant.

## 3. Separating the real and imaginary parts

Choose \(\alpha^q=-1/(C2^M)\). Put
\(f=[\mathbb Q(\mathrm i,\alpha):\mathbb Q(\mathrm i)]\).
Taking the norm down to \(\mathbb Q(\mathrm i)\), then valuations
at \(1+\mathrm i\) and one Gaussian prime over 29, gives
\[
                    q\mid 2Mf,\qquad q\mid v_{29}(C) f .
\]
Here \(v_{29}(C)=1+2v_{29}(s)\) is odd and at most 11, while
\(M=31\cdot10715897\) with both factors prime. The two
multipliers are coprime, so \(f=q\). The polynomial
\(C2^M X^q+1\) is irreducible over \(\mathbb Q(\mathrm i)\)
and hence over \(\mathbb Q\). In particular
\(\mathrm i\notin\mathbb Q(\alpha)\) by the degree formula.

Let \(P(X)=\sum a_i2^{e_i} X^{z_i}\) and
\(Q(X)=\sum b_i2^{e_i} X^{z_i}\). Each cluster of the expansion
of \(P(\alpha)^2+Q(\alpha)^2\) is its previous sum in \(F\)
multiplied by the common factor
\(\alpha^{z_i+z_j-qh_{ij}} 2^{-t} C^{-2}\). All vanish.
Since the field lacks \(\mathrm i\), both \(P(\alpha)\) and
\(Q(\alpha)\) vanish. Gauss's lemma gives divisibility of each
polynomial in \(\mathbb Z[X]\) by \(C2^M X^q+1\). At \(X=1\)
this says exactly that \(n\) divides both \(A\) and \(B\).

## Reduced checks

[Replay](proth_cm58wrapsparse.py) computes the thresholds and
exhausts two-term Gaussian coefficients of magnitude at most
four for \(C=29\), \(1\le m\le54\). For this smaller family
replace 63 by 5. Divide out the common power of two, which is
a unit. Among 3,421,440 normalized cases, 16 nontrivial norm
zeros occurred, all below or at the bound 44. Eight gave unit
denominators. For example, \(m=3,\ n=233\) has \(13/8=89\bmod n\)
with \(89^2=-1\bmod n\). The 1,140,480 cases with \(m>44\)
had no nontrivial norm zeros.

For three unit coefficients on both axes, rotation, conjugation
and division by a common power of two reduce to
\(1\pm2^a+\mathrm i2^b\). Through \(m=120\), 1,166,440 cases
gave zero matches, including 314,932 with \(m>108\) covered
by the bound. For the determinant step, all 166,375 ordered
three-row matrices on four variables with one column deleted
had absolute determinant at most eight. Doubled incidence
rows attained \(2^r\) for every rank from one through 18.
These finite checks supplement the proof.

The replay used 0.46 internal CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapsparse.py
~~~
