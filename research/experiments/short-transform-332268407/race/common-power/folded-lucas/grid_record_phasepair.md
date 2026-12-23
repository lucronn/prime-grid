# Where two primitive norm points can share a dyadic phase

The [diagonal addition tree](grid_record_normscan.md) selects reduced
fractions \(0<|x|<y\) for the norm \(2y^2-x^2\). Each of the
**13,075,787** surviving labels has one known primitive point. They
occupy just **11 phases**. At full precision every other primitive
point has its own phase across the entire pool. Discarding one bit
allows at most **two** additional coincident pairs. This limits
cancellation by pairing points with equal phase. The prime-count
parity still requires finding which other phases occur.
[Replay](grid_record_phasepair.py)

The [reflection calculation](grid_sphere_wedge.md) subsequently ruled
out exceptions when dropping up to six bits. The [coarse cell reader](grid_sphere_bucket.md)
drops 41,524,092 bits while allowing up to two additional points
per cell and recovers either point directly from a supplied cell address.

## A phase that can be read from the ordinate

For the [translated candidates](grid_translate_family.md) write
\[
 r=166096393,\quad b=27,\quad T=2^r,\quad B=2^b,\quad Y=BT,\quad
 z_i=1+Ti,\qquad n_i=2Y^2-z_i^2 .
\]
The retained odd labels satisfy \(|i|\le J=189812531\) and passed
trial division through \(Z=536838145>2J\). In particular every prime
divisor splits in \(\mathbb Z[\sqrt2]\), since the norm equation
supplies a square root of two at every odd divisor.

Use \(\epsilon=3+2\sqrt2\). As in the
[Pell reduction](grid_record_pellstrip.md), the primitive points with
\(0<x<y\) number \(2^{\omega(n_i)-1}\), where \(\omega\) counts
distinct prime factors. This is odd precisely for a prime here.
A proper power would have odd exponent at least three since
\(n_i=7\bmod8\). Its positive base would be \(-1\bmod 2^{r+1}\)
because the complementary factor of the sum of odd powers is odd.
But \((2^{r+1}-1)^3>2Y^2\).

Allow \(x\) to take either sign, keeping \(y>0\), and choose the
unique sign with \(x\equiv1+y\bmod4\). Indeed \(x\) is odd and
\(y\) is even. For a loss of \(u\) bits set \(A=2^u,\ L=Y/A\).
There is a unique exponent \(t\bmod L/2\) with
\[
      \alpha=x+y\sqrt2\equiv z_i\epsilon^t\bmod L .
\]
Call \(t\) the phase. Equality of phases is just equality of the
even residues \(y/z_i\bmod L\).

To see this, write \(\epsilon^t=a_t+b_t\sqrt2\). Doubling gives
\(\nu_2(b_t)=1+\nu_2(t)\) for nonzero \(t\), with the odd case
following modulo four. For exponents of the same parity use
\(b_t-b_s=2a_{(t+s)/2}b_{(t-s)/2}\). For opposite parities their
difference is two modulo four. Thus \(b_t\) runs exactly once
through the even residues in one period. The first coordinate is
determined because its square is fixed modulo \(2L\) and its
residue modulo four is fixed. Indeed \(a_t\equiv1+b_t\bmod4\),
\(z_i\equiv1\bmod4\), and of the two factors of a difference of
odd squares, the sum has valuation one when the roots agree modulo
four. This also shows that \(-1\) is outside the powers of \(\epsilon\)
modulo \(L\).

## The known points

Reduce \(\gamma_i=z_i+Y\sqrt2\) by powers of \(\epsilon\) to
\(|x|<y\). Its phase is the reducing exponent. The positive boundary
ratios of successive wedges are \(a/c\) where
\(a+c\sqrt2=(1+\sqrt2)^{2l+1}\) for \(l\ge0\).
The cutoffs in \(|i|\) are the integer parts of \(Ba/c\), namely
134217728, 187904819, 189756098, 189810869, 189812482, 189812529
and 189812531. The \(1/T\) shift in \(z_i/T\) is smaller than
\(1/c\) throughout. The only integral boundary is even, outside the
label set. Negative labels use positive exponents and conversely.
Reading the saved mask gives these counts.

| Phase | Negative labels | Positive labels |
|---:|---:|---:|
| \(+5,-5\) | 2 | 2 |
| \(+4,-4\) | 59 | 57 |
| \(+3,-3\) | 1,893 | 1,860 |
| \(+2,-2\) | 63,707 | 63,800 |
| \(+1,-1\) | 1,848,953 | 1,849,527 |

Phase zero contains 9,245,927 labels across both signs. The two
outermost phases \(\pm6\) have empty bins after screening.

For \(0\le u\le12\), no further points can have a representative
exponent \(|t|\le65000000\). In fact
\(\epsilon^{-t}\alpha=X+V\sqrt2\) has \(L\mid V,\ X\equiv z_i\bmod L\).
The norm gives \(X^2\equiv z_i^2\bmod 2L^2\), hence
\(X\equiv z_i\bmod L^2\). But
\[
 |X-z_i|<6Y\epsilon^{|t|}<L^2
\]
since \(\epsilon^{65}<(29/12)^{130}<2^{166}\) and
\(r+b-2u>166000003\). Thus \(X=z_i\) and \(V=Y\), the latter sign
following from the signs of the two real embeddings.

In particular, for any subset \(S\) of the retained labels, including
each congruence class, the uniqueness proved below gives
\[
 \#\{i\in S:n_i\text{ prime}\}\equiv
 |S|+\#\{t\bmod Y/2: |t|>65000000,\ t\text{ occurs in }S\}
 \pmod2 .
\]
Here \(|t|\) is the least absolute representative. The right side
counts each occupied phase once. The full period has
\(2^{166096419}\) positions.

## Coincidences away from the known points

Suppose \(\alpha=x+y\sqrt2,\ \beta=w+v\sqrt2\) are distinct reduced
primitive points with the same phase at labels \(i,j\), allowing
\(i=j\). Define
\[
 P=2yv-xw,\qquad D=xv-yw,\qquad P_0=2Y^2-z_i z_j .
\]
Then \(P^2-2D^2=n_i n_j\), \(L\mid D\), and
\(P\equiv P_0\bmod L\) by the phase definition. Their squares
agree modulo \(2L^2\), so \(P\equiv P_0\bmod L^2\). Write
\[
 d=(P_0-P)/L^2,\qquad m=D/L,\qquad s=i+j,\quad \delta=i-j .
\]
Both \(P,P_0\) are at least \(\sqrt{n_i n_j}\), while
\(P<3\sqrt{n_i n_j}\) and \(P_0<4Y^2\). Hence \(|d|<4A^2\).
Subtracting the norm identities gives
\[
\begin{aligned}
m^2 &= A^2(z_i-z_j)^2 + d z_i z_j + d(d-4A^2)L^2/2\\
    &= d(1+Ts/2)^2
       +(4A^2-d)\left(T^2\delta^2/4-dL^2/2\right).                 \tag{1}
\end{aligned}
\]

**Zero.** If \(d=0\), then \(D=\pm Y(z_i-z_j)\). At \(i=j\)
this forces identical points. Otherwise \(\alpha/\beta\) equals
\(\gamma_i/\gamma_j\) or its conjugate, by the two coefficients of
\(\alpha\overline\beta=-P-D\sqrt2\).
The ideals of \(\gamma_i,\gamma_j\) are coprime. A common prime
ideal would divide \(T(i-j)\), excluded by the screen. The common
quotient \(\alpha/\gamma_i=\beta/\gamma_j\), or the version with
conjugated denominators, is therefore integral of norm one.
Reduction and the sign convention recover only the known points.
This argument allows the integer norms to share primes.

**Nonzero.** The following bounds also allow \(u>b\). Put
\(k=\max(0,u-b)\) and assume \(r\ge2b+7u+11+2k\). Equation (1)
gives
\[
 m^2\equiv d+dTs \pmod{2^{2r-2k-1}},\qquad |m|<4ABT .
\]
In particular \(\nu_2(d)=2a,\ 0\le a\le u\), and
\(d/4^a=1\bmod8\). An ordinary positive square \(d\) would make
\(m\) equal up to sign to \(\sqrt d(1+Ts/2)\). Indeed their
squares agree modulo \(2^{2r-2k-1}\), so one signed difference
is divisible by \(2^{2r-2k-a-2}>8ABT\), greater than either possible
difference. Then (1) gives \(\delta^2=2dB^2/A^2\), impossible.

For each remaining \(d\), at most one unordered label pair is
possible. Take another solution \(m',s',\delta'\) for that \(d\).
Since \(m^2\equiv m'^2\bmod T\), we can align signs so that
\(m-m'=hT/2^{a+1}\). Subtract the congruences, multiply by
\(2^a/T\) and use \(|h|<16\cdot2^a AB\) to obtain
\[
 hm\equiv 2^a d(s-s')\pmod {2^{r-a-2-2k}} .
\]
After squaring and dividing by \(d\), this implies
\[
 h^2\equiv 2^{2a}d(s-s')^2\pmod {2^{r-3a-2-2k}} .
\]
The absolute difference is below \(512\cdot2^{2a}A^2B^2\), using
\(|s-s'|\le4J\). The size assumption makes the congruence an
integer equality. Since \(d\) is a nonsquare, \(h=0,\ s=s'\).
Now (1) fixes \(\delta^2\) and hence the two labels.

For \(u\le12\) we have \(8A^2<Z\). This upgrades uniqueness to
the points themselves. If a prime ideal above \(q\) divided both
\(\alpha,\beta\), then \(q\mid P\) by conjugation. For \(i=j\),
this forces \(q\mid d\). For unequal labels, \(q\) divides
\((z_i-z_j)(z_i+z_j)\), and the screen forces \(q\mid z_i+z_j\).
Thus \(P\equiv(4A^2-d)L^2\bmod q\), also impossible. Coprimality
of the ideals means that a fixed ratio \(\alpha/\beta\) determines
both up to a common unit. The ratio is fixed by \(P,D\) and \(n_j\).
Changing the sign of \(D\) conjugates the ratio, and negative
conjugation of the reduced points violates the sign convention.

There are \(\sum_{a=0}^u4^{u-a}=(4^{u+1}-1)/3\) possible nonzero
\(d\) with the required 2-adic square condition. Subtract the
\(2^{u+1}-1\) positive squares. This leaves at most
\[
             (2^{u+1}-1)(2^{u+1}-2)/3
\]
exceptional unordered pairs. At losses 0 through 5 the bounds are
**0, 2, 14, 70, 310, 1,302**. For one lost bit the only exceptional
values to consider are \(-7,-15\). At \(u=11\) the bound is
5,588,310. By \(u=b\) this estimate already exceeds the number of
possible unordered label pairs in the pool.

## Checks

The replay checked the signed unit description by exhaustive
enumeration through modulus 512. On seven scaled grids, primitive
point parity agreed with FLINT primality on 407 labels. The two
smallest grids also used direct square tests. The replay checked
969 equal-phase pairs after the scaled screens. All were known
points. A separate unscreened example at \(r=14,b=6,u=5\) gives
the nonzero value \(d=2273\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_phasepair.py
~~~
