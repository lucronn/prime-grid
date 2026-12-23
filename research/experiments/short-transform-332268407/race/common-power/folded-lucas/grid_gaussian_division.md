# Can elliptic division polynomials produce the 28 bits?

Two division-polynomial gcds at indices n and 2n recovered the exact prime product
in all six [reduced bitmap batches](grid_gaussian_bitmap.md). The
weighted outputs were **0, 2, 144, 0, 1, 10**. This still requires
the product M of the selected labels. In one run the division-polynomial
calculation took 2.750 CPU seconds against 0.379 seconds for the
original elliptic recurrence. [Replay](grid_gaussian_division.py)

There is a sharp restriction on replacing M by other division terms.
Take a gcd of the common terminal with **any** division polynomial
evaluated at the starting point. Combine any number of these gcds by
multiplication, exact division, gcd and lcm. At prize size every
resulting positive integer has zero in the 28-bit window. Every one
above one exceeds the full product of all 8,388,608 labels. Allowing
division before the gcd leads to an explicit index identity below.
The restriction applies to these operations, leaving open other ways
of using the recurrence or an implicit representation of M.

## A second exact label test

Use \(E:y^2=x^3-225x,\ P=(60,450),\ T=(0,0)\), and the
[bitmap parameters](grid_gaussian_bitmap.md#construction)
\[
 s=83090433,\qquad F=2^s,\quad G=F/2,\quad L=FW,\quad d=WH.
\]
Write \(\psi_j=\psi_j(P)\) for the standard elliptic division
polynomial, including \(\psi_1=1,\ \psi_2=900\).
For every product M of a subset of the labels, the desired result is
\[
   \boxed{D=\frac{\gcd(M,\psi_{Fd})}{\gcd(M,\psi_{Fd/2})}}.
\]
At each prime \(q>5\), divisibility of \(\psi_j\) means
\(\rho_q=\operatorname{ord}(P\bmod q)\mid j\). When \(\rho_q\mid j\),
\[
      v_q(\psi_j)=v_q(\psi_{\rho_q})+v_q(j/\rho_q).                 \tag{1}
\]
Indeed the abscissa map for multiplication by j has degree \(j^2\)
also in good reduction, so the usual numerator and denominator
\(\phi_j,\psi_j^2\) cannot acquire a common zero there. At a point
reducing to infinity the denominator valuation of its abscissa is
twice the valuation of the local parameter. The formal logarithm on
the kernel of reduction is valuation preserving at \(q>5\), giving (1).

The quotient retains precisely the prime powers of M at which
\(\rho_q\mid Fd\) and \(\rho_q\nmid Fd/2\). In particular the order
has exact two-part F. At any such divisor of
\(N=(1+La)^2+(Lb)^2\), minus one must be square. Otherwise q divides
b since \(q\nmid L\), yet
\[
        0<|b|<\sqrt N/L<(G-1)^2/F<F/4,\qquad
        q\ge(\sqrt F-1)^2\ge F/4
\]
by the label bound and Hasse. Thus the Gaussian action is rational
and the point \([d]P\) has order F. As in the
[Gaussian exclusion](grid_gaussian_bitmap.md#a-common-prime-criterion-with-a-larger-coefficient-range),
twice this point and twice its i-image generate \(E[G]\). A proper
split would force \(N\ge(G-1)^4\). Hence \(q=N\). Conversely every
prime label gives \([Fd/2]P=T\), so it is retained. Such a label
divides no other one. This proves the formula.

I evaluated both terms with Ward's division-polynomial recurrences
using a moving block of nine consecutive indices. The modular division
by 900 is legal because M is coprime to 30. The gcd in the
denominator removes genuine earlier-order contributions.

| r | s | Bits in \(\gcd(M,\psi_{Fd/2})\) | Bits in D | 28-bit weighted sum |
|---:|---:|---:|---:|---:|
| 1 | 71 | 43 | 1 | 0 |
| 1 | 73 | 50 | 270 | 2 |
| 1 | 79 | 22 | 581 | 144 |
| 2 | 141 | 40 | 1 | 0 |
| 2 | 143 | 26 | 548 | 1 |
| 2 | 149 | 57 | 1,688 | 10 |

The original common recurrence reproduced each D. FLINT independently
classified all 144 labels, including seven primes, and supplied the
same six weighted sums.

## What the unreduced sequence contains

For positive odd e write the primitive coordinates
\[
     x([Fe/4]P)/15=X_e/Z_e,\qquad U_e=X_e^2+Z_e^2 .
\]
The raw terminal in the original recurrence is \(U_e\) times a
power of two. Here are details ensuring that the primitive normalization
preserves the needed congruence.

Start with the projective ladder for \([e]P\). At every differential
addition the adjacent even and odd ratios have respective coordinates
\((\text{odd},0\bmod16)\) and \((4\bmod8,\text{odd})\).
The addition pair \(((XY+ZD)^2,4(XD-YZ)^2)\) has common two-part
four, and dividing it by four reproduces the odd pattern. Doubling
gives the even pattern in both cases. There is no common odd prime
in the two outputs of doubling. In an addition a common odd prime
would require equal abscissas of normalized square −1. At good
reduction the difference point would be O or T, whereas the difference
is P. Modulo 3 or 5 the adjacent ratios alternate between infinity
and 4 directly by the formulas, so these primes do not divide both
outputs either. This proves primitivity by induction. Omitting the
cancellations rescales by powers of two only.

Starting from the odd multiple \((X,Z)\), set
\((u,v)=(X^2-Z^2,X^2+Z^2)\). Two steps of
\((u,v)\mapsto(v^2,2u^2-v^2)\) give precisely the new pair of
squared difference and sum for the doubled coordinates. Thus after
\(2s-4\) steps the second entry is \(U_e\). Initially \(u=-1,v=1\)
modulo eight. After one step both equal one modulo 16, and each
further step gains one bit. Consequently
\[
               U_e=1\bmod 2^{2s-1},\qquad \gcd(U_e,30)=1.            \tag{2}
\]

For \(e\mid d\), a prime \(q\mid U_e\) has
\(\rho_q=Ff,\ f\mid e,\ [\rho_q/2]P=T\bmod q\).
Conversely those conditions imply \(q\mid U_e\). At this q,
\[
                 v_q(U_e)=v_q(\psi_{Fe}).                           \tag{3}
\]
In fact \([Fe/4]P\) reduces to a point of order four doubling to T.
The four-torsion point lifts uniquely at good odd q. Its normalized
abscissa is a simple root of \(x^2+1\) and its ordinate is a unit,
so its distance is measured by that polynomial. Multiplication by
four preserves the valuation of this distance in local parameters,
giving (3). The same argument is used in the
[multiple-seed gcd law](grid_gaussian_seeds.md#rational-points-on-the-original-curve).

The congruence of Frobenius to one modulo G gives
\(q\ge(G-1)^2>2^{166180862}>d\), since d has 117,609,164 bits.
Thus (1) and (3) give the same valuation for every \(e\mid d\)
with \(f\mid e\). Grouping by that exact f now gives pairwise
coprime positive integers
\[
 A_f=\prod_{e\mid f}U_e^{\mu(f/e)},\qquad
 U_e=\prod_{f\mid e}A_f.
\]
Every \(A_f\) retains (2), since all the denominators in the Möbius
formula are odd. In particular, for **any** positive j,
\[
 \gcd(U_d,\psi_j)=
 \begin{cases}
 1 & F\nmid j,\\
 U_{\gcd(d,j/F)} & F\mid j .
 \end{cases}                                                        \tag{4}
\]
Even if a prime of \(U_d\) divides j, the gcd caps its valuation.

## Why one whole component is already too large

Use the [normalized canonical height](grid_gaussian_seeds.md#primitive-terminals-and-their-size)
\(\mathcal H(P)\) in bits. For \(x(P)/15=4\) it is at least \(4/3\).
The height error at each multiple is at most \(2/3\). Passing to a
sum of two squares gives
\[
 \left|\log_2 U_e-2^{2s-3}\mathcal H(P)e^2\right|\le7/3 .
\]
After Möbius inversion the main term has \(e^2\) replaced by
\(J_2(f)=f^2\prod_{p\mid f}(1-1/p^2)\ge f^2/2\), by telescoping the
product over all integers from two onward. The error is at most
\((7/3)2^{\omega(f)}\le7f/3\). Thus
\[
                  \log_2 A_f>2^{2s-4} f^2 .
\]
In contrast the full label product has fewer than
\(332192827\cdot2^{23}<2^{52}\) bits.

Starting with (4), products and exact divisions add or subtract
component exponents, and gcd and lcm take minima and maxima.
Every positive integer produced is a product of whole \(A_f\)'s.
It is one modulo \(2^{2s-1}\), so the 28 bits starting at bit
\(s+2\) vanish. The desired prime product has this property only
for an empty batch.

## Changing the order of division and gcd

Even starting from unprojected \(\psi_j\)'s, multiplication, exact
division, gcd and lcm followed by a final gcd with \(U_d\) cannot
split these components if every index has odd part below
\((G-1)^2\). Indeed no such index is divisible by any q in \(U_d\).
By (1), on all primes in \(A_f\) the valuation of each input is the
same multiple of \(v_q(A_f)\), either zero or one. This property
persists under the allowed operations.

For larger indices there is an exact exception. For every positive k,
\[
     \boxed{\gcd\!\left(U_d,\frac{\psi_{Fdk}}{\psi_{Fd}}\right)
                     =\gcd(U_d,k)} .
\]
The quotient is integral by division-polynomial composition, or by
clearing the weighted degree \(k^2-1\) in the coordinates of
\([Fd]P\). Formula (1) gives the claimed valuations. Taking \(k=M\)
recovers the desired gcd, at the cost of putting the entire product
into the index.

As a direct integer check, at \(s=4,d=15\) the four components for
\(f=1,3,5,15\) had 69, 551, 1,653 and 13,220 bits. The replay
constructed them from the unreduced recurrence and checked (4) against
28 integer Ward values. At \(s=4,d=1\) it checked the final quotient
identity for six multipliers including 257, \(257^2\) and \(U_1\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_division.py
~~~
