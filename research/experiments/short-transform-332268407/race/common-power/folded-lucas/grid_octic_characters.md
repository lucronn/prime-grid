# Nine character profiles on the octic grid

For the [octic family](grid_octic.md), **three cubic symbols recover
exactly the position modulo nine**. Every quadratic, cubic and sixth-power
symbol of a fixed element supported over 2, 3 and 7 is a function of that
position. The quadratic signs alone give precisely one bit. This includes
the eight reciprocal roots, all 28 pairwise differences and all products
and quotients of those quantities. Each of the nine profiles occurs at
both a certified scaled prime and a screened scaled composite.

The character of seven gives a new exact test using the exponent
\((N-1)/6\). This saves only one or two binary squarings compared with
\((N-1)/2\). The [replay](grid_octic_characters.py) checks the profile
counts, the two types of controls and the new decision.

## The shorter exponent

Write \(t=2^R v\), \(R=41524074\), \(v=134217731+14j\) for
\(0\le j<28758602\). Put
\[
 A=t(2-t),\quad B=1-2t^2,\quad X=A^2+B^2,\quad Y=A^2,\qquad
 N=F(t)=X^2+3Y^2 .
\]
We have \(N=1\bmod 6\). With \(u=7^{(N-1)/6}\bmod N\), accept exactly
when
\[
 \begin{cases}
 u=-1\bmod N & t=1\bmod3,\\
 2A^2 u+B^2=0\bmod N & t=0,2\bmod3.
 \end{cases}
\]
For a prime the cubic character calculated below gives
\(u^2=\omega^e\), where \(e=[t\ne1\bmod3]\) and
\(\omega=(-1-X/Y)/2\) is a primitive cube root modulo \(N\).
The [Euler criterion for this family](grid_octic.md#a-grid-of-inputs-with-a-deterministic-witness)
gives \(u^3=-1\). Hence \(u=-\omega^{-e}\), and
\(-\omega^2=1+\omega=-B^2/(2A^2)\).
Conversely each displayed target cubes to \(-1\) even at composites,
since \(A\) is a unit and \(\omega^2+\omega+1=0\bmod N\).
Cubing a pass therefore proves primality by the same Euler criterion.

Dividing the exponent by three reduces its binary length by one or two.
It can also introduce long alternating digit runs. For \(3\nmid v\),
the lowest \(R\) bits of \((N-1)/(6\cdot2^{3R})\) represent
\((a\,2^R-4v^3)/3\) with \(a\in\{1,2\}\) chosen for divisibility.
The leading part of this block comes from the binary expansion of
\(a/3\). The replay compared the two decisions on 785 smaller cases,
obtaining the same 12 passes and 773 rejections.

## Field, orientation and scope

Let \(\lambda\) be a root of the monic reciprocal polynomial
\[
 P(Z)=Z^8F(1/Z)=Z^8-8Z^5+58Z^4-96Z^3+88Z^2-64Z+28 .
\]
It is irreducible, with discriminant \(2^{30}3^4 7^{12}\).
The [splitting calculation](grid_octic.md#the-only-possible-divisor-classes)
identifies \(K=\mathbf Q(\lambda)\) with the subfield of
\(\mathbf Q(\zeta_{48})\) fixed by the automorphism with exponent seven.
Its roots of unity are exactly \(\mu_6\), since those in the larger field
are the 48th roots and the fixed ones satisfy \(z^7=z\).

Put \(\pi=1-\lambda t\), of norm \(N\). The quotient
\(\mathcal O_K/(\pi)\) is canonically \(\mathbf Z/N\mathbf Z\).
Indeed the index of \(\mathbf Z[\lambda]\) in \(\mathcal O_K\) has prime
divisors only among 2, 3 and 7, which are coprime to \(N\). Thus
\(\mathbf Z[\lambda]\) maps onto the quotient. Its generator becomes
\(t^{-1}\), since \(\gcd(t,N)=1\). Counting elements proves the assertion.

To label the conjugates in \(K\), use \(T=1/\lambda\) in the following
formulas, and substitute \(T=t\bmod N\) to obtain their residues.
\[
 r=\frac{1-2T^2}{T(2-T)},\qquad s=\frac{r^2+2}{r},\qquad
 \omega=-r/s,\qquad c=((r-2)T-r)\omega .
\]
Then \(s^2=2,\ \omega^2+\omega+1=0,\ c^2=s-2\).
Also \(r^2=2\omega^2\), giving \(\omega=(-1-X/Y)/2\) at the input.
Take, in order, \((x,y)=(s,c),(-s,(1+s)c)\), then
\(z=\omega,\omega^2\), then sign minus, plus. The eight conjugates are
\[
              \lambda_i=-xz\pm yz^2,\qquad i=0,\ldots,7 .
\]
In particular \(\lambda_0=\lambda\). Indeed \(r=-s\omega\) and the
two quadratic roots in the reciprocal variable are
\(r\pm\sqrt{r^2-r+2}\), with the first equal to \(1/T\).
The other choices follow from \(((1+s)c)^2=-s-2\).

Let \(S\) be the primes of \(K\) over 2, 3 and 7. An \(S\)-unit is a
nonzero field element \(\beta\) of valuation zero outside \(S\).
The product of the roots is 28 and the product of their squared
differences is the discriminant, so each root and difference is such a
unit. For \(A(T),B(T),X(T),1-T+2T^2,1-T,1+T\) the resultants with
\(F\) are respectively \(7^4,2^4 7^4,3^4 7^8,4\cdot7^4,7,7^3\).
Their norms differ from those resultants by powers of 28, so these
elements are also covered.

For \(m=2,3,6\) take the power-residue symbol
\[
 \chi_m(\beta;t)=\prod_{\mathfrak p\mid(\pi)}
   \left(\frac{\beta}{\mathfrak p}\right)_m^{\operatorname{ord}_{\mathfrak p}\pi},
 \qquad
 \left(\frac{\beta}{\mathfrak p}\right)_m
      \equiv\beta^{(\mathrm N\mathfrak p-1)/m}\pmod{\mathfrak p}.
\]
The latter congruence chooses a unique element of \(\mu_m\).
At composite \(N\) the product definition counts multiplicities.
The theorem treats fixed \(\beta\) and their whole list of symbols.
Additional probes at primes outside \(S\) and other arithmetic on
individual inputs require their own analysis.

## Why only nine profiles occur

For any two inputs \(t,t'\) with \(8\mid t,t'\), \(t=t'=4\bmod7\)
and \(t=t'\bmod9\), the quotient \(\pi(t)/\pi(t')\) is a sixth
power in every completion at \(S\).

* Over 2 both elements are in \(1+8\mathcal O\). The 2-adic logarithm
  identifies \(1+4\mathcal O\) with \(4\mathcal O\), so sixth powers
  of that group fill \(1+8\mathcal O\).
* Over 7 the quotient is 1 modulo the maximal ideal. The derivative
  of \(Z^6-1\) at 1 is a unit there, giving a sixth root by Hensel lifting.
* Over 3 the quotient belongs to \(1+9\mathcal O\). The logarithm
  identifies \(1+3\mathcal O\) with \(3\mathcal O\). Multiplication
  by six takes \(3\mathcal O\) onto \(9\mathcal O\).

Apply Hilbert reciprocity in \(K\) to \(\beta\) and this quotient.
At places of \(S\) the Hilbert symbols are one by the local sixth powers,
and all infinite places are complex. At every other prime the tame
Hilbert symbol equals the corresponding power-residue symbol of
\(\beta\) raised to the valuation of the quotient, up to simultaneous
inversion according to convention. Their product is one. Consequently
\(\chi_m(\beta;t)=\chi_m(\beta;t')\) for every \(m=2,3,6\).
This holds across different scaled exponents as well as on the real grid.

For quadratic symbols only, the place above 3 contributes at most one
bit. It is unique, with residue degree four and ramification index two.
Indeed 3 has order four modulo 16 up to multiplication by 7, and
adjoining \(\sqrt{-3}\) ramifies there. Equivalently the irreducible
quartic in \(P(Z)\bmod3=(Z^4+2Z+2)^2\) accounts for the residue
degree and the quadratic subfield forces ramification.
The norm of \(\pi\bmod\mathfrak p_3\) from \(\mathbf F_{81}\) to
\(\mathbf F_3\) is \(1-4t^3+5t^4=X\bmod3\), negative exactly at
\(t=1\bmod3\). This norm is also its quadratic character.
Thus a fixed \(\beta\) has a constant sign times
\((-1)^{[t=1\bmod3]\operatorname{ord}_{\mathfrak p_3}\beta}\).
The pairwise differences in the replay realize both signs.

## Attainment and independent calculations

The three-digit column records the exponents of \(\omega\) for the
cubic symbols of \(\lambda_0,\lambda_1,\lambda_2\). Column \(e\) gives
the exponent for 7. All nine triples differ. Each row's scaled prime
and composite pass trial division through 1,048,575 and the size
conditions for the Euler equivalence. Both have exactly the same
quadratic and cubic symbols for all 39 probes. Every production
label has \(t=v\bmod9\) since \(6\mid R\).

| \(t\bmod9\) | Triple | \(e\) | Prime \((R,v)\) | Composite \(v\) at \(R=114\) | Survivors through 1,048,575 |
|---:|:---:|---:|---:|---:|---:|
| 0 | 000 | 1 | (114, 3609) | 459 | 978,330 |
| 1 | 022 | 0 | (102, 739) | 109 | 978,745 |
| 2 | 011 | 1 | (42, 11) | 137 | 977,843 |
| 3 | 010 | 1 | (102, 4575) | 543 | 977,774 |
| 4 | 220 | 0 | (90, 2461) | 319 | 978,516 |
| 5 | 001 | 1 | (108, 2111) | 599 | 978,566 |
| 6 | 020 | 1 | (78, 501) | 753 | 978,084 |
| 7 | 121 | 0 | (84, 403) | 403 | 977,335 |
| 8 | 021 | 1 | (78, 53) | 305 | 977,835 |

The replay verifies both FLINT primality and the Euler congruence,
then computes the 39 symbols on the eight roots, their 28 differences
and 2, 3, 7. For a reduced probe \(b\bmod N\) the quadratic value is
its ordinary Jacobi symbol. The cubic computation uses the Eisenstein
integer \(\rho=X+Y(1+2\omega)\). Its norm is \(N\) and its quotient
identifies \(\omega\) with the chosen residue, since \(Y\) is a unit
modulo \(N\). Both quotient maps therefore give the same residue
fields, reductions of \(\omega\) and prime-power multiplicities.

The Eisenstein Euclidean algorithm computes \((b/\rho)_3\), applying
cubic reciprocity to primary elements congruent to \(-1\bmod3\).
For a primary denominator \(d=a+c\omega\) the supplements for
\(\omega\) and \(1-\omega\) have exponents \((\mathrm Nd-1)/3\) and
\(-(a+1)/3\) modulo three. All 351 prime-side cubic evaluations also
agree with direct modular powers. The survivor counts reproduce the
[original mask digest](grid_octic.md#how-the-visual-sieve-works).
The larger [diagonal screen](grid_octic_strips.md) uses a higher cutoff.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_characters.py
~~~
