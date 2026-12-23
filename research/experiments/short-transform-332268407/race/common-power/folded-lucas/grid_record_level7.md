# Exact signed trace parities at level seven

Take \(D=332192849,\ q=2^D\), so \(4q=2^{332192851}\), the
[same power as the mixed-stride family](grid_record_mixed.md).
Use signed integers \(z\) with \(|z|<2\sqrt q,\ z=1\bmod4,\ 3\nmid z\).
Put \(n=4q-z^2\). In each cell sum \(\tau(n)/2\) modulo two, where
\(\tau\) counts positive divisors.

| \(z\bmod7\) versus \(z\bmod32\) | 1 | 5 | 9 | 13 | 17 | 21 | 25 | 29 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 1 |
| 2 | 0 | 1 | 1 | 1 | 0 | 0 | 1 | 0 |

These are exact parities at the full exponent. The [replay](grid_record_level7.py)
uses a 102-by-102 binary matrix with four formal markers.
The two rows at \(z=\pm(q+1)\bmod7\) have period 48 in \(D\)
from \(D\ge49\) on odd degrees prime to three. Thus this table can
be read at degree 65. At \(D=332192839\), the degree used in the
[earlier power-of-two family](grid_translate_family.md), the
corresponding two rows are \(00100011\) and \(00101110\).

Each one in the table forces a value \(n=p d^2\) with \(p\) prime
and \(v_p(d)\) even, by the divisor count. The seven ones force
**seven distinct primes**, all \(7\bmod24\) and quadratic nonresidues
modulo seven. Indeed \(n=7\bmod24\) and \(n=5\bmod7\) here.
If the same \(p\) occurs twice then
\[
 (z_1 d_2-z_2 d_1)(z_1 d_2+z_2 d_1)=4q(d_2^2-d_1^2).
\]
Both \(d_i\) are odd. For unequal \(d_i\) one left factor has
two-adic valuation one and the other is divisible by \(2^{D+4}\),
although its magnitude is below \(8q\). Hence \(d_1=d_2\), and the
sign convention gives \(z_1=z_2\).
The primes' sizes and the values of \(d\) remain unknown. Each cell
contains about \(\sqrt q/84\) traces. The stronger congruences on the
mixed-stride candidates require another calculation.

[Removing lower ideal orders](grid_record_level7_order.md) forces a
prime greater than \(2^{53}\) in each of these seven cells and seven
more distinct primes at the earlier exponent.

## Resolving the two signs with a marked point

We give the construction for odd \(D\ge5,\ 3\nmid D\).
Then \(q=2\) or \(4\bmod7\). For an ordinary elliptic curve
\[
 E_a:\quad y^2+xy=x^3+a,\qquad a\in\mathbf F_q^\times,
\]
let \(z_a=q+1-\#E_a(\mathbf F_q)\). Its trace is \(1\bmod4\).
The ordinary class-number and three-division identities give
\[
 \#\{a:z_a=z\}=\tau(4q-z^2)/2\bmod2
 \quad(3\nmid z),\qquad
 [3\nmid z_a]=\operatorname{Tr}(a^{1/3}).
\]
Here and below \(\operatorname{Tr}\) is the field trace to
\(\mathbf F_2\). [Derivation](grid_igusa_witt.md#from-class-numbers-to-the-filter)

Use the Tate normal form of a point \(P=(0,0)\) of order seven:
\[
 y^2+Axy+By=x^3+Bx^2,\qquad
 C=t^2+t,\quad B=tC,\quad A=1+C .
\]
For clarity, moving a point to the origin and its tangent to \(y=0\)
sets the constant and linear \(x\) coefficients to zero. The remaining
coefficients of \(x^2\) and \(y\) are nonzero since the point has
order greater than three. A unique scaling makes them equal.
In this form \(2P=(B,BC)\) and \(3P=(C,B-C)\). For a point of
order seven \(C\ne0\). Writing \(t=B/C\), the chord through \(P,3P\)
gives \(x(4P)=t(t-1)\). Equality with \(x(3P)\) forces
\(4P=-3P\), giving the displayed parameterization in both directions.

Define
\[
 F=t^7(1+t)^7(1+t+t^3),\quad G=A^{12},\quad
 J=t^3(1+t)^2,\quad L=A^3.
\]
The discriminant is \(B^3(A^4+A^3+B)=F\), and \(1/j=F/G=a(t)\).
As \(D\) is odd, \(A\) has no zero in \(\mathbf F_q\).
The singular parameters \(F=0\) are discarded.
After scaling \(x=A^2 X,\ y=A^3Y\) and translating \(X\) by
\(B/A^3\), the \(X^2\) coefficient becomes
\[
             B/A^2+B/A^3=J/L.
\]
A constant shift in \(Y\) kills the linear \(X\) term. The remaining
quadratic coefficient is removable by \(Y\mapsto Y+cX\) exactly
when \(\operatorname{Tr}(J/L)=0\). Thus the parameterized curve
is the canonical \(E_a\) for trace bit zero and its twist for bit one.

At each ordinary \(j\), at most one of the two twists has order
divisible by seven, since \(q+1\ne0\bmod7\). When it does, its
rational seven-torsion has exactly seven elements: the Frobenius
eigenvalues \(1,q\) are distinct modulo seven. The six generators
give three marked isomorphism classes under the automorphisms
\(\{\pm1\}\), hence three parameters. This multiplicity is odd.
Consequently, summing over \(t\) retains precisely the signed trace
classes \(z_a=\pm(q+1)\bmod7\). The bit
\(\eta=\operatorname{Tr}(J/L)\) chooses the plus sign at zero and
the minus sign at one.

## The three trace bits

Let \(e_i=e_i(a)\) be the binary elementary symmetric functions
of \(a,a^2,\ldots,a^{2^{D-1}}\) and set \(T=e_1,\ U=e_2\).
Then
\[
 z_a=1+4T+8U+16\big((1+T)U+Te_3+e_4\big)\pmod{32},            \tag{1}
\]
where the parenthesis is evaluated in \(\mathbf F_2\).
We include a derivation to account for carries.

Write \(A_i\) for the Teichmüller lifts of the conjugates of \(a\)
in the unramified two-adic extension. Put
\(S=\sum A_i,\ R=\sum_{i<j}A_iA_j\) in \(\mathbf Z_2\).
Since squaring the individual lifts permutes them,
\(S^2=S+2R,\ R^2=R+2V\), with \(V\) the sum of pairwise products
of distinct two-element monomials. Overlapping index pairs contribute
\(Te_3\bmod2\), and disjoint pairs contribute \(3e_4=e_4\bmod2\).
Thus \(V=Te_3+e_4\bmod2\). For a two-adic integer \(c\), \(c^2\)
modulo four equals its low bit. The two identities give
\[
 S=T+2U\bmod4,\qquad R=U+2V\bmod4,\qquad
 S=T+2U+4(TU+V)\bmod8 .
\]

By counting \(E_a\) at each nonzero \(x\), or expanding the binary
Kloosterman sum, one has
\[
 z_a=q+1-4N,\qquad
 N=\sum_{x\ne0}\operatorname{Tr}(x)\operatorname{Tr}(a/x)
\]
with the trace bits now ordinary integers. Modulo eight the bit at
\(x\) is \(S_x^4=S_x+6R_x+4S_xR_x\), using the same lift notation.
Summing powers of the lifted \(x\)'s leaves exactly equal exponents
modulo \(q-1\) between the two factors. The singleton exponents of
\(S_x\) and the two-bit exponents of \(R_x\) are disjoint.
The two diagonal terms contribute \((q-1)(S+4R)\).
The only other possible terms modulo eight pair \(S\) with \(SR\).
In \(SR\) a singleton exponent arises once per output bit: the
repeated bit doubles into the adjacent bit already present, with
indices cyclic. The two cross terms therefore contribute
\(8(q-1)S=0\bmod8\). It follows that \(N=-S-4R\bmod8\).
Substituting proves (1).

## A fixed matrix for both grids

Use markers \(X,Y,Z,W\) in the binary ring
\[
 \mathcal R=\mathbf F_2[X,Y,Z,W]/(X^2,Y^3,Z^5,W^2).
\]
A monomial \(X^iY^jZ^kW^l\) will read the sum of
\(e_i e_j e_k\eta^l\) over the desired marked parameters with
\(3\nmid z_a\). Here \(e_0=1\).
For any of these weights, which are Frobenius-invariant binary
values, summing against \(\operatorname{Tr}(a^{1/3})\) gives the
same field sum as summing against \(a^{1/3}\): the latter sum is
Frobenius-invariant and \(D\) is odd.

Put \(R_0=(2q-1)/3,\ K_0=(q-2)/3\). Then
\(a^{1/3}=F^{R_0}G^{K_0}\), with alternating exponent bits:
\(R_0\) has the even positions and \(K_0\) the odd ones.
The polynomials for the even and odd digit positions are
\[
 \begin{split}
 P_{\rm e}(t)&=F(G+XF)(G+YF)(G+ZF)(L+WJ),\\
 P_{\rm o}(t)&=G(G+XF)(G+YF)(G+ZF)(L+WJ).
 \end{split}
\]
In \(\prod_{i=0}^{D-1}P_{i\bmod2}(t^{2^i})\), the markers stay
fixed. On field elements the denominator products cancel since
\(G^{q-1}=L^{q-1}=1\). Each of the first three marked factors
generates the elementary functions \(e_i\). The last generates
\(1+W\eta\) after truncation. The unmarked prefactor removes every
singular parameter since \(R_0>0\).

For either digit polynomial define
\[
 (A_P)_{ij}=[t^{2i-j}]P,\qquad 1\le i,j\le102,
 \qquad B=A_{P_{\rm o}}A_{P_{\rm e}} .
\]
Both degrees are at most 102. The generating polynomial of all
the field sums just described is
\[
             \operatorname{tr}(A_{P_{\rm e}} B^{(D-1)/2}).       \tag{2}
\]
Indeed summing a polynomial over the field selects its positive
powers divisible by \(q-1\). When the selected digit exponents
are \(c_i\), write \(\sum_i2^i c_i=m(q-1)>0\).
The successive carries \(r_0=m,\ r_{i+1}=(r_i+c_i)/2\)
are integral, lie between 1 and 102 and end at \(r_D=m\).
Conversely a closed carry sequence yields exactly that exponent.
This is the matrix trace in (2).

To extract a column \(1+4t+8v+16w\) with bits \(t,v,w\),
sum the moments for the product of binary indicators
\[
 (1+t+e_1)(1+v+e_2)
 \big(1+w+(1+t)v+t e_3+e_4\big).
\]
Use the additional multiplier \(1+\eta\) or \(\eta\) for the
plus or minus row respectively. The substitution of \(t,v\)
in the third factor is valid since the first two indicators
already fix those bits.

## Why the period is short

The replay verifies \(B^{48}=B^{24}\) by two methods. First it
multiplies the coefficient matrices directly, retaining 38 channels
after symmetry of \(X,Y,Z\) before truncation. A second check needs
only the constant and linear channels. Put \(C=B^6+B^3\).
The constant matrix \(B_0\) satisfies \(B_0^6=B_0^3\), so \(C\)
has zero constant term. By symmetry its linear part is
\[
                  (X+Y+Z)U+WV
\]
for binary matrices \(U,V\). Terms of degree nine or higher
vanish in \(\mathcal R\), so \(C^8\) uses only the linear part.
Since \(W^2=0,\ (X+Y+Z)^8=0\), the only possible contribution is
\[
      W(X+Y+Z)^7 \sum_{i=0}^7 U^i V U^{7-i}.
\]
The replay verifies this matrix sum is zero by ordinary binary
matrix products. Thus \(C^8=B^{48}+B^{24}=0\).
The trace for \(D\ge49\) has period dividing 48 in \(D\).
Any shift preserving the degree domain must be a multiple of six.
A shift by 24 changes the table at \(D=332192849\), ruling out all
proper such divisors of 48.

For independent checks the replay enumerates divisor pairs at
788 signed traces in degrees \(5,7,11,13,17,19,23\). It also
computes four tables by [finite-field Kloosterman sums](grid_igusa_witt.py)
through degree 13. Every entry agreed. The complete run took about
0.7 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_level7.py
~~~
