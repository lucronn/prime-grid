# Grouping binary sections of the quintic equations

One repeated matrix can skip a long run of the same power. At a
block size of \(2^{26}\), 143,067,652 consecutive copies reduce
to 2,564. But restricting the calculation to that power in the
interior missed **37 of 56 primes** in one small control. The
[endpoint identity](grid_parallel_pelldiskendpoint.md) instead
combines all nine powers at every site.

[Replay](grid_parallel_pelldiskjump.py) ·
[Full-width test and correction](grid_parallel_pelldiskseries.md)

## The nine matrices

Use the [notation of the endpoint calculation](grid_parallel_pelldiskendpoint.md#a-single-column-for-the-prime-grid),
including \(h=4L,\ 8\le h\le B,\ a=15^{-1}\bmod 2L\).
Use even depth r, \(s=5^r,\ p=-S/(15s),\ p_0=p\bmod h,\ \beta=(p-p_0)/h\).
Set \(A(y)=1+y+y^4,\ P(y)=y+y^4+y^5,\ C(y)=1+y+y^2\).
The successive simple roots near zero solve
\[
 F_0=P(y_0)+u(1+y_0^5),\qquad
 F_j=P(y_j)+y_{j-1}^5 A(y_j)\quad (1\le j<r)
\]
with \(F_j=0\). Write \(u_r=y_{r-1}^5/(1+y_{r-1}^5)\)
and \(F'_j=\partial F_j/\partial y_j\).
The corrected coefficient at k is
\[
 [u^{k+sp_0}] H(u) u_r^{p_0}\mathcal C(u_r^8)
                      (u_r/u^s)^{h\beta},\qquad
 H=(1+u)^{98/15} C(u)^{14/3}.
\]
This uses the leading unit \(u_r/u^s\) and the correction polynomial
from the [shared calculation](grid_parallel_pelldiskseries.md).

Since \(k+sp_0+2a=-1\bmod h\), multiply the numerator by \(u^{2a}\).
Write \(\Gamma\) for applying \(\Lambda_{h,h-1}\) in u and each
\(y_j\), before substituting the roots. Then the answer is
\[
 [u^{(k+sp_0+2a+1)/h-1}]
 \frac{(u_r/u^s)^\beta}{\prod_j F'_j}
 \Gamma\left(u^{2a} H(u) u_r^{p_0}\mathcal C(u_r^8)
                \prod_j F'_j F_j^{h-1}\right).
\]
Indeed express substitution by iterated formal residues with factors
\(F'_j/F_j\), taking the last variable first and expanding around the
simple branch. Replace \(1/F_j\) by \(F_j^{h-1}/F_j^h\).
The denominator and residual unit come through the section by
Frobenius. Section at \(h-1\) preserves a residue since exponent
\(-1\) maps to \(-1\). Substituting back contributes \(1/\prod F'_j\).

For the interior equation \(F=P(y)+x^5 A(y)\), the coefficient of
\(x^{5b}\) in \(F_y F^{h-1}\) at \(0<b<h\) is
\[
 C(y)^4 A(y)^{b-1}P(y)^{h-b-1}.
\]
This uses \(P'A+PA'=1+y^4+y^8\) and odd binomial coefficients.
The same formula holds at the first site with \(x^5\) replaced
by u and A replaced by \(A+P=1+y^5\). The initial prefactor has
only even exponents, forcing b odd. The displayed polynomial then
has only even powers and the next b is also odd.

Writing consecutive carries as \(2i+1,2j+1\) and halving the even
exponents gives the matrix for output power d:
\[
 M_d[i,j]=[Y^{2L(d+1)-3-5j}]
 C(Y)^2 A(Y)^i P(Y)^{2L-1-i},\qquad 0\le i,j<2L .
\]
At the terminal site, with \(t=y_{r-1}^5\), only the odd part of
\(t^{p_0}(1+t)^{-p_0}\mathcal C((t/(1+t))^8)\) contributes.
Removing one t and halving powers gives
\((1+X)R(X^2)\) for the [terminal series R](grid_parallel_pelldiskendpoint.md#how-the-right-endpoint-disappears).
Thus adjacent input entries are equal. This property propagates from
right to left. Summing two adjacent columns multiplies by \(1+Y^5\).
Adding the two corresponding rows introduces a further factor
\(A+P=1+Y^5\), leaving only even powers at a requested odd index.
Taking one row of each identical pair and halving again yields
\[
 \boxed{N_d[i,j]=[Y^{L(d+1)-2-5j}] C(Y)^3 A(Y)^i P(Y)^{L-1-i}},
 \qquad 0\le i,j<L .
\]
For this last step the odd part of \(P(Y)(1+Y^5)\) is \(Y C(Y)^4\).
The degree bound permits only \(d=0,\ldots,8\).

The first site expands \((A+P)^b\) in the A basis. Before pairing,
the weights of the outgoing row are the coefficients of
\[
 \sum_{j=0}^{2L-1}(1+X)^j
 \Lambda_{2L,2L-1}^u
 \big(u^{a+j}(1+u)^{49/15} C(u)^{7/3}\big).
\]
Adding adjacent coefficients removes odd j. The even part of
\((1+u)C(u)=1+u^3\) is one. Halving the remaining exponents and
using \(\sum_{b<L}\binom bj u^b=u^j(1+u)^{L-1-j}\) gives the row
\(\ell\) of the endpoint formula. The terminal entries are
\((\Lambda_{L,j} R)(y_{r-1}^5)\), including the higher blocks of R.
Consequently the full numerator after the section is
\(\ell(u)\prod_j N(y_j)\) times this column, with
\(N(y)=\sum_{d=0}^8 N_d y^d\).

## How far a repeated power can jump

Define the upper triangular Pascal matrix \(E_{ij}=\binom ji\bmod2\)
with \(E^2=I\). Changing both bases gives
\[
 (E N_4 E)_{ij}=[t^{L-1}]Q_i(t)(1+t)^{L-1-i+j},
 \qquad
 t Q_i(t)=\Lambda_{5,0}\big(y^2 C(y)^3 A(y)^i\big)(t).
\]
On the left use \(\binom ji=\binom{L-1-i}{j-i}\bmod2\) and
\(A+P=1+y^5\). One has \(\deg Q_i\le i\) and \(Q_i(1)=1\).
Indeed sum over fifth roots of unity. There \(y^2 C(y)^3=1\)
and \(A(y)=A(1/y)\), leaving only the root 1 after pairing.
Shifting t by one preserves the coefficient of degree \(L-1\)
on polynomials of degree at most \(2L-2\), by the parity of the
binomial coefficients. The matrix entry is therefore
\([t^{i-j}]Q_i(1+t)\). It is unit lower triangular and \(N_4^L=I\).

There is a shorter bound of order \(\sqrt L\). Use
\(U_5\sum a_n z^n=\sum a_{5n}z^n\) and \(X=u+u^4\).
With rows as inputs, \(E N_4 E\) represents \(U_5\) on the basis
\(X^3(1+u)^{4i}\). To check this, use the one-step parameter y
with \(t=y^5,\ v=\lambda(z^5),\ 1+v=1/(1+t)\).
Summing the basis functions over the five choices of y above t
performs \(U_5\) evaluated at \(z^5\), because
\(e(\xi z)=\xi e(z)\) for \(\xi^5=1\). The rational identities
\(X/(v+v^4)=(C(y)/y)^4\) and \(1+u=A(y)(1+v)\) give the sum
\[
 (v+v^4)^3 \big((1+v)^i Q_i(t)\big)^4 .
\]
Using \(t=1+1/(1+v)\) gives exactly the row just computed.

Let \(b=u+u^2,\ F=b(1+b)^5=\Delta(z),\ G=b^5(1+b)=\Delta(z^5)\).
The [theta identities](grid_parallel_pelldisklambert.md#the-first-sections-of-the-disk)
give F and \(F+G=X\). The action of \(U=U_5\) commutes with
\(u\mapsto1+u\), since replacing y by its reciprocal adds one
to both u and v. Its invariants under this translation are polynomials
in b, since every polynomial is uniquely \(f(b)+u g(b)\).
The invariant part of the basis span has b-degree at most \(2L+4\).

For \(f(b)\) take the ordinary field trace over the degree-six map F.
One has
\[
 U f=f(1+b)+\operatorname{Tr}_{b/F}(f(1+b)).
\]
Indeed the six roots at \(F(z^5)\) are \(b(z^5)\) and
\(1+b(\xi z)\) for \(\xi^5=1\). The trace has degree at most
\(\lfloor\deg(f)/6\rfloor\) in F, by the monic equation
\(b(1+b)^5=F\) or by the pole order at infinity.
Consequently \((U+1)^2 f\) is a sum of polynomials in F and G,
each of degree at most \(D=\lfloor(2L+4)/6\rfloor\).
On these pairs U acts by \((a,b)\mapsto(T_5 a+b,a)\), since
\(T_5=U_5+V_5\) modulo two with \(V_5 f=f(z^5)\).
Thus \((U+1)^2=T_5 U\) on the pairs, where \(T_5\) acts componentwise.

Write \(m=\lfloor\log_2 D\rfloor\) and
\(g=2^{\lceil m/2\rceil}+2^{\lfloor m/2\rfloor}-1\).
The mod-two Hecke nilpotence theorem kills each component under
\(T_5^g\). For an odd exponent the theorem gives at most one plus
the sum of the two integers obtained by separating its alternating
binary digits above the units bit. These integers have at most
\(\lceil m/2\rceil,\lfloor m/2\rfloor\) digits respectively.
Even powers follow by Frobenius, and \(T_5\) kills constants.
[Nicolas and Serre, sections 4.1 and 5](https://arxiv.org/abs/1204.1036)

It follows that \((U+1)^{2g+2}\) kills the invariant part.
The difference under translation maps the entire span into the
invariants, so this same power sends the entire span into the
invariants. Hence \((U+1)^{4g+4}=0\) on the span. Rounding that
exponent up to a power of two gives a period. At \(L=2^{24}\)
one gets \(D=5592406,\ g=4095\) and period dividing 16,384.
This applies to consecutive copies of \(N_4\) only.

## Actual boundary ranks and reduced controls

At depth 143,067,654 fix the first u output to zero and the final
site output to four. The initial row is \(\ell(0)\), and the last
column is \(N_4\) times the first L entries of R. Higher terminal
blocks have a factor \(y_{r-1}^5\). The script propagates row spans
on the left and column spans on the right, using all nine choices
for each new site and keeping words of equal length. Full spans
persist because \(N_4\) is invertible. When both sides span, the
array of coefficients across that cut has rank L before substituting
the roots. This rank concerns the unreduced array.

| h | L | Order of \(N_4\) | Left ranks | Right ranks |
|---:|---:|---:|---|---|
| 8 | 2 | 1 | 2 | 2 |
| 16 | 4 | 2 | 2, 4 | 4 |
| 32 | 8 | 4 | 3, 7, 8 | 4, 8 |
| 64 | 16 | 8 | 6, 14, 16 | 8, 16 |
| 128 | 32 | 8 | 9, 28, 32 | 9, 32 |
| 256 | 64 | 16 | 9, 50, 64 | 9, 64 |
| 512 | 128 | 16 | 9, 62, 128 | 7, 62, 128 |
| 1,024 | 256 | 32 | 9, 73, 252, 256 | 9, 81, 256 |
| 2,048 | 512 | 32 | 9, 69, 395, 512 | 9, 81, 512 |

Independent direct \(U_5\) on binary series agreed on 1,639
coefficients in each of 128 rows. On smaller progressions, the
full calculation agreed with direct circle counts at depths two
and four. At depth four, retaining all choices on the two outer
sites but just \(N_4\) on the two interior sites gave these errors.

| B | K | h | Wrong marks / positions | Missed primes / primes |
|---:|---:|---:|---:|---:|
| 16 | 1 | 8 | 66 / 128 | 37 / 56 |
| 16 | 1 | 16 | 66 / 128 | 48 / 56 |
| 256 | 1 | 16 | 33 / 64 | 13 / 22 |
| 256 | 1 | 32 | 36 / 64 | 16 / 22 |
| 256 | 1 | 64 | 33 / 64 | 15 / 22 |
| 256 | 241 | 16 | 26 / 64 | 15 / 23 |
| 256 | 241 | 32 | 33 / 64 | 15 / 23 |
| 256 | 241 | 64 | 22 / 64 | 11 / 23 |

The last two grids with \(B=256\) require the same four correction
bits, packed as 7. They disagree on 32 raw marks and 31 prime flags.
The correction alone cannot identify the prime positions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskjump.py
~~~
