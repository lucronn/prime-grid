# A Hecke recurrence for the weighted odd-square strips

For \(i=0,2\), write
\[
 F_i(M)=\sum_{\substack{x>0\ {\rm odd}\\x^2<M}}x^i\sigma_1(M-x^2).
\]
Using both signs of \(x\) doubles all the moments below. For
\(s=3+2k\) with \(k\ge0\), let \(L=2^sP^2\) for an odd prime \(P\).
A combination of two weighted strips has a closed formula for \(P>5\).
\[
 \boxed{\displaystyle
 85F_2(9L)+39F_2(25L)=242304\cdot8^k L\left(1+P^3-(2/P)P\right).}
\]
Here \((2/P)\) is the Legendre symbol. The combination eliminates a
shared cusp coefficient. Computing an individual moment modulo the
record prime is equivalent to computing this coefficient modulo \(P\)
when the small odd prime label is supplied. [Replay](grid_record_moment.py)

## The individual moments

Put \(q=e^{2\pi iz}\). Define \(\tau_2\) by the normalized weight-eight
cusp form
\[
 \Delta_2=\eta(z)^8\eta(2z)^8
     =\sum_{n\ge1}\tau_2(n)q^n
     =q-8q^2+12q^3+64q^4-210q^5+\cdots .
\]
For any odd prime \(\ell\) put
\[
 E(\ell)=1+\ell^3-(2/\ell)\ell,\qquad
 C(\ell)=\tau_2(\ell)-(2/\ell)\ell^3 .
\]
Then for a distinct odd prime \(a\), at \(M=a^2L\),
\[
 \boxed{\begin{aligned}
 F_0(M)&=8\cdot8^k E(a)E(P),\\
 5F_2(M)-MF_0(M)&=-24(-8)^k C(a)C(P).
 \end{aligned}}
\]
Thus multiplying the second line at \(a=3,5\) by \(85,39\) cancels
the cusp term because \(C(3)=39,\ C(5)=-85\). The first line with
\(E(3)=31,\ E(5)=131\) gives the opening formula.

More generally take \(M=2^s b^2\) for any odd \(b\) and substitute
\(E(b),C(b)\) for the two products. Extend both functions
multiplicatively from prime powers, taking \(E(1)=C(1)=1\).
For \(r\ge2\),
\[
 \begin{aligned}
 E(\ell^r)&=(1+\ell^3)E(\ell^{r-1})-\ell^3 E(\ell^{r-2}),\\
 C(\ell^r)&=\tau_2(\ell)C(\ell^{r-1})-\ell^7 C(\ell^{r-2}).
 \end{aligned}
\]
This includes \(a=P\). Absorb \(a=2\) by increasing \(s\) by two.

## Four odd coordinates and the harmonic moment

Let \(\theta=\sum_{w\in\mathbf Z}q^{w^2}\),
\(A=\sum_{n>0\ {\rm odd}}\sigma_1(n)q^n\) and \(D=q\,d/dq\). Put
\[
 f(n)=[q^n]\theta A,\qquad
 h(n)=[q^n]H,\qquad H=\theta DA-4A D\theta .
\]
We first obtain
\[
        F_0(4n)=4f(n),\qquad
        5F_2(4n)-4nF_0(4n)=4h(n).                         \tag{1}
\]

Consider the representations of \(4n\) by five squares with first
coordinate odd. Jacobi's four-square formula gives \(8\sigma_1(4n-x^2)\)
for each signed odd \(x\), so the count is \(16F_0(4n)\).
The sum of first-coordinate squares is \(16F_2(4n)\).
Exactly four coordinates must be odd. Write the even one as \(2w\),
in one of four positions. The remaining odd coordinates have squared
sum \(4t\), \(t=n-w^2\). Their count is \(16\sigma_1(t)\) for positive
odd \(t\), and zero otherwise. Indeed for odd \(t\), the counts of
all four-square representations at \(4t\) and of all-even ones are
\(24\sigma_1(t)\) and \(8\sigma_1(t)\). The remaining ones are all
odd. For even \(t\), reduction modulo eight excludes four odd squares.

By symmetry the mean first-coordinate square among the four odd ones
is \(t\). Summing in \(w\) and over the four even-coordinate positions
gives \(F_0(4n)=4[q^n]\theta A,\ F_2(4n)=4[q^n]\theta DA\), proving
(1). In the series for \(f(4n)\) and \(h(4n)\), \(4n-w^2\) must be odd.
Consequently
\[
 \begin{aligned}
 f(4n)&=2F_0(4n)=8f(n),\\
 h(4n)&=2(4nF_0(4n)-5F_2(4n))=-8h(n).
 \end{aligned}                                                \tag{2}
\]
After removing \(k\) powers of four in (1), the remaining index is
\(2b^2\).

## The unweighted eigenvalue

With \(E_2(z)=1-24\sum_{n\ge1}\sigma_1(n)q^n\),
\[
 A=-(E_2(z)-3E_2(2z)+2E_2(4z))/24.
\]
This is a weight-two form of level four by subtracting two
dilations of \(E_2(z)-2E_2(2z)\). Thus \(\theta A\) has weight
\(5/2\) on \(\Gamma_0(4)\) with trivial character.
There is only one such form up to scaling with zero constant term
at infinity. Indeed cancellation of its coefficient at one would give
a form vanishing to order at least two. Its fourth power would have
weight ten and order at least eight, exceeding the valence bound
\(10\cdot6/12=5\). Since \(f(1)=1\), the Hecke operator
\(T(\ell^2)\) for each odd prime \(\ell\) gives
\[
 f(\ell^2 n)+\ell(n/\ell)f(n)+\ell^3 f(n/\ell^2)
   =\lambda_\ell f(n),                                        \tag{3}
\]
with nonintegral indices taken as zero.

To compute \(\lambda_\ell\), sum through \(n\le X\) and divide by
\(\sum_{n\le X} f(n)\). The latter counts, up to the factor \(1/16\),
vectors with \(Q=w^2+\sum_{i=1}^4 x_i^2/4\le X\), \(x_i\) odd.
Its leading term is a positive constant times \(X^{5/2}\) by
volume. Each fixed residue vector modulo \(\ell^2\) has the same
leading density, by the same volume argument for translated lattices.

Modulo \(\ell\), \(Q\) is a sum of five squares after rescaling.
The count at \(u\) is
\(\ell^4+\ell^2(u/\ell)\), by the quadratic Gauss sum. Indeed in
additive Fourier inversion the four extra factors at a nonzero
frequency multiply to \(\ell^2\), leaving the one-square count
minus its mean. At zero, each of the \(\ell^4-1\) nonzero vectors
lifts to \(\ell^4\) zeros modulo \(\ell^2\), and the origin to
\(\ell^5\). The three limiting ratios on the left of (3) give
\[
 \lambda_\ell=
 \ell^5\frac{(\ell^4-1)\ell^4+\ell^5}{\ell^{10}}
 +\ell\frac{(\ell-1)\ell^2}{\ell^5}
 +\ell^{-2}=1+\ell^3.
\]
Applying (3) to \(2b^2\), starting from \(f(2)=2\), gives
\(f(2b^2)=2E(b)\) for all odd \(b\).

## The cusp term

The Rankin–Cohen bracket of order one of \(\theta,A\) is
\(H/2\), so \(H\) is a cusp form of weight \(9/2\) and level four
with trivial character. Its first two coefficients are \(1,-6\).
The Shimura lifting theorem with the level bound of Niwa gives
a cusp form of weight eight and level two at the squarefree
parameter \(t=2\). In this case its expansion is
\[
 \operatorname{Sh}_2 H
  =\sum_{n\ge1}\left(\sum_{\substack{d\mid n\\d\ {\rm odd}}}
       (2/d)d^3 h(2(n/d)^2)\right) q^n .
\]
The eta quotient \(\Delta_2\) is in this space by the eta-quotient
criterion, with order one at both cusps. The space has dimension
one because cancelling the leading coefficient of a cusp form
would give total order at least three, exceeding \(8\cdot3/12=2\).
Thus \(\operatorname{Sh}_2H=-6\Delta_2\).

Möbius inversion gives
\[
 h(2b^2)=-6\sum_{d\mid b}\mu(d)(2/d)d^3\tau_2(b/d)
        =-6C(b)\qquad(b\ {\rm odd}).
\]
The normalized eigenform \(\Delta_2\) has the ordinary weight-eight
Hecke recurrence at odd primes, giving precisely the local recurrence
for \(C\). Equations (1) and (2) now prove both moment formulas.

## What remains at record size

For \(P=2^{136279841}-1,\ s=59633129\), one has
\(k=29816563,\ (2/P)=1\). For each odd prime \(a<2^{28}\),
\[
             5F_2(a^2 L)=-24(-8)^k C(a)\tau_2(P)\pmod P.
\]
The factor \(C(a)\) is nonzero. In characteristic two Jacobi's
triple product gives
\[
 \Delta_2\equiv q\prod_{n\ge1}(1-q^{8n})^3
             \equiv\sum_{v\ge0}q^{(2v+1)^2}\pmod2 .
\]
Hence \(\tau_2(a)\) is even and \(C(a)\) is odd. Deligne's bound
gives \(|C(a)|\le2a^{7/2}+a^3<2^{114}<P\).
Once the small coefficient is known, either modular value therefore
recovers the other by ordinary field arithmetic. For \(a=3\) the
factor is explicitly \(39\).

The recurrence moves the difficult coefficient to the prime index
\(P\). Its value there remains unknown. The two-label combination
eliminates exactly this term, so it gives no information about its
value.

## Replay

The script checked 96 consecutive Shimura coefficients by direct
convolution and the independent eta expansion. It compared both
moments with direct divisor sums in 144 cases including repeated
prime factors and verified 15 two-label cancellations.
The residues \(\tau_2(P)\bmod P\) at \(P=7,31,127,8191,131071\)
were \(1,12,110,5106,96741\), respectively.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_moment.py
~~~
