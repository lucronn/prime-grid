# Sharing the fixed-point filters across binary sections

Use the [reflected norm](grid_inspector_mersenne_fixed.md). Set
\(X=\Delta(q)\), let \(Q(X)=XB(X)^8\) be the compositional inverse,
and take \(U=1+XU^4\) with constant term one. Put
\[
 W=\sum_{i\ge0}X^{4^i},\quad G=XB^5U,\quad
 \Lambda\left(\sum a_n X^n\right)=\sum a_{2n}X^n .
\]
At \(p=2r+3\) we want \([X^{5\cdot4^r}]GW^4\).
Choose \(h\ge1,\ m=2^h\). There are two useful simplifications.

* All shifts \(4^i\ge m\) share a single unary series. After h
  sections their total is \(W\Lambda^h G\) for h even and
  \(W^2\Lambda^h G\) for h odd. The unary series is
  \[
  (\Lambda^h G)(\Delta(q))
   =\sum_{s=\alpha\bmod 4m}q^{(5+3s^2)/(8m)},\quad
    3\alpha^2\equiv-5\pmod{8m}.
  \]
  Here s is signed. There is one pair of roots modulo \(4m\)
  up to sign, because \(-5/3\equiv1\bmod8\). Either sign works.
  Indeed \(G(\Delta)^8=q^5\Delta(q^3)\). Sectioning commutes
  with substitution of \(\Delta\), so only the indicated squares
  survive. The high-shift factor follows by moving each multiple
  of m through the h sections.
* A single cyclic field of degree m suffices for both families of
  square classes, at q and at \(q^3\), over the level-three field.
  The complete normalized section including the lower shifts has
  degree **exactly \(m/2\)** over \(\mathbf F_2(X,U,W)\).
  For \(m\ge256\) this also holds for every finite mask keeping
  the first shift, including the screened mask.
  Even after the high shifts have been summed, a representation of
  this whole series by a basis of its field needs exponential
  dimension in h. This degree concerns one specific normalization.
  It leaves open sparse formulas and individual coefficient algorithms.

## Exact normalization at the target

Write
\[
 \theta_{m,a}(q)=\sum_{x=a\bmod4m} q^{x^2},\quad
 Y_m(X)=\sum_{x=1\bmod4m} Q(X)^{(x^2-1)/(8m)},\quad
 B_m=B\,Y_m^m .
\]
Thus \(B_m^8=\theta_{m,1}/X\), and \(B_m\) is the
[signed-class approximation](grid_inspector_mersenne_lift.md#consequences-for-approximating-the-inverse).
Define
\[
 \Psi_m=\Lambda^h(XB_m^5 U)=Y_m^5\Lambda^h G,\qquad
 \Phi_m=\Lambda^h(XB_m^5 U W^4)=Y_m^5\Lambda^h(GW^4).
\]
Since \(Y_m=1+X^{2m-1}+\cdots\) and both sections have zero
constant term, they agree with the respective exact sections
through degree \(2m-1\). For \(r\ge1\), choosing \(h=r+1\) gives
\[
 [X^{5\cdot4^r}]GW^4=[X^{5m/4}]\Phi_m .
\]
At \(p=332192831\), this choice gives \(h=166096415\) and
\(m/2=2^{166096414}\). The precision and degree statements apply
to the sum with the full tail. The separate high-valuation sieve
can remove that tail at particular target indices.

## The square classes form a cyclic extension

Work first over \(\mathbf F_2(X)\), identifying series in q with
series in X by substitution of Q. Write \(L_h\) for the field of
the square classes \(\theta_{m,a}\) with a odd. The
[child identities and degree proof](grid_inspector_mersenne_modular.md#the-exact-field-degree-before-projection)
give degree m for any one class. We show that all classes lie in
that same field and that the extension is cyclic. We may adjoin
all purely inseparable roots of the base for this proof, since
separable degrees and Galois groups are preserved under perfection.

For \(j=2,\ldots,h+1\) set
\[
 Z_j=\theta_{2^{j-1},a}/\theta_{2^{j-2},a},\qquad
 w_j=Z_j^{1/2^{j+1}}.
\]
The sum and product of sibling classes give
\[
 w_2^2+w_2=X,\qquad w_j^2+w_j=
 X^{2^{j-2}}\frac{1+w_{j-1}}{w_{j-1}}\quad(j\ge3).
\]
These are the equations for consecutive doublings on the ordinary
elliptic curve \(y^2+xy=x^3+X\). Indeed doubling acts on the
x coordinate by \(D_X(x)=x^2+X/x^2\). Start with \(x_2=X^{1/4}\),
the x coordinate at exact order four, and choose successive
preimages \(D_X(x_{j+1})=x_j\). For \(z_j=x_{j+1}/\sqrt{x_j}\),
\[
 z_j^2+z_j=\sqrt X/x_j,\qquad
 (z_j^2+z_j)^2=\sqrt X(1+z_{j-1})/z_{j-1}\quad(j\ge3).
\]
Hence \(w_j=z_j^{2^j}\) gives the same recursion with both choices
at every step. The whole chain can be reconstructed from its last
x coordinate, and the two systems generate the same field after
perfection.

The geometric points killed by \(4m\) form a cyclic group of
order \(4m\). Indeed doubling has just two points in its geometric
kernel, and every point has two preimages. Successively halving
the point of order two gives a generator. The action on primitive
x coordinates therefore factors through
\((\mathbf Z/4m)^\times/\{\pm1\}\), cyclic of order m. Since a
single class has degree m, the splitting field already has degree
m, with full cyclic action.

## Sharing the tower with the other square variable

Put \(v=1/U\) and \(K=\mathbf F_2(v)\). The
[level-three identities](grid_inspector_mersenne_cubic.md) give
\[
 X=v^3(v+1),\qquad X'=\Delta(q^3)=v(v+1)^3.
\]
The rational map
\[
 f(x)=x+\frac{vx}{(x+v)^2}
 \qquad\text{satisfies}\qquad f(D_X(x))=D_{X'}(f(x)).
\]
Cross multiplication verifies the equality. Its pole v is a fixed
point of \(D_X\). A nonzero x with \(f(x)=0\) satisfies
\(x^2=v+v^2\) and \(D_X(x)=v\). Neither case can occur in a
doubling chain ending at zero. Thus f carries such a chain to one
of identical length for \(X'\).

Over either \(\mathbf F_2\) or \(\mathbf F_4\), the field of v has
degree four over the field of X and no proper intermediate field.
An intermediate quadratic extension would give a nonidentity
automorphism of the rational function field in v preserving X.
It would fix the unique pole, the simple zero and the triple zero
of X, which forces the identity. This separable quartic extension
is therefore disjoint from every Galois extension of 2-power
degree. Otherwise it would lie inside such an extension, impossible
since a maximal subgroup of a finite 2-group has index two.
The same proof works for \(X'\) by swapping v and \(v+1\).

Consequently either chain still generates a degree m extension
over K. The map f puts the second in the first after perfection,
so the separable fields already coincide. In particular all
\(\theta_{m,s}(q^3)\) belong to \(K L_h\). The identical argument
works after adjoining \(\mathbf F_4\), since the original class
field embeds in \(\mathbf F_2((X))\) and has constant field
\(\mathbf F_2\).

## Why the unary filter retains every class

The unary formula gives
\[
 \Psi_m^{8m}=\theta_{m,1}(q)^5\,\theta_{m,\alpha}(q^3).
\]
Its conjugates have the form
\(\theta_{m,a}(q)^5\theta_{m,b}(q^3)\) with a,b odd in \((0,2m)\).
All m choices of a occur. Products with different a are distinct
even if b varies arbitrarily.

To see this, put \(T=q^{8m}\). After removing the leading
\(q^{a^2}\), the first factor before taking its fifth power is
\[
 F_a=1+T^{2m-a}+T^{2m+a}+O(T^{4m+1}).
\]
If two products agreed, comparing leading terms and normalizing
would imply that \((F_a/F_c)^5\) has only powers of T divisible
by three. The same holds for \(F_a/F_c\), since the first
off-progression term survives the odd power. Suppose \(a<c\).
For a quotient on this progression, residues of a numerator and
denominator must have the same first nonzero exponent in each
nonempty residue class modulo three, since the quotient is a unit
in \(T^3\). Each displayed pair \(2m\pm a\) has at least one
exponent off the zero class because \(3\nmid4m\). The displayed
exponents for a and c are disjoint, a contradiction. Thus
\(\Psi_m\) has degree m over K, also with constants extended to
\(\mathbf F_4\).

For membership, any finite separable series field E here is
closed under binary sections and under extracting square roots
that exist in the ambient Laurent series field. Indeed
\(E=E^2\oplus XE^2\), since E has degree two over its squares
and X has odd valuation. Uniqueness of this decomposition gives
both assertions. In particular \(B_m,\Psi_m\in K L_h\).

## The full section has exact degree

The high shifts give
\[
 \Phi_m=P_m+\Psi_m W^\epsilon,\qquad
 \epsilon=1\ \text{for h even},\quad\epsilon=2\ \text{for h odd},
\]
where \(P_m\) uses the shifts \(4^i<m,\ i\ge1\) and lies in
\(K L_h\). Extend constants temporarily to \(\mathbf F_4\).
The equation \(W^4+W=X\) gives a Galois extension of degree four
with group the additive group of the constants, by the degree
of that rational function and the disjointness above. Its
intersection with the cyclic tower has degree exactly two.
Indeed \(W^2+W\) solves \(w^2+w=X\), the first child equation,
and a cyclic group cannot have the four-element additive group
as a quotient.

The compositum therefore has abelian Galois group of order \(2m\).
It contains a translation \(\tau\) fixing the cyclic tower and
sending W to \(W+1\). Then \(\tau(\Phi_m)+\Phi_m=\Psi_m\).
Every automorphism fixing \(\Phi_m\) must also fix \(\Psi_m\) by
commutativity. Such an automorphism fixes the cyclic tower pointwise,
so is either the identity or \(\tau\). Since \(\Psi_m\ne0\),
only the identity works. It follows that \(\Phi_m\) has degree
\(2m\) over the field of v and \(m/2\) after W is adjoined.
These lower bounds descend to binary constants. The same upper
bounds hold there from the common quadratic subfield and membership
in \(K L_h(W)\).

## The screened mask still has full cyclic degree

For \(m\ge256\), choose **any finite** \(I\subset\{1,2,\ldots\}\)
containing 1. This includes the retained shifts after the reflected
norm sieve. The normalized output
\[
 H_I=\Lambda^h\left(XB_m^5U\sum_{i\in I}X^{4^i}\right)
\]
has degree exactly m over K, hence \(m/2\) over \(K(W)\). The
precision argument above applies to every such I.

Indeed \(H_I\in K L_h\), whose cyclic group has one involution.
Its fixed field is \(K L_{h-1}\), so the involution swaps every
pair of children \(a,2m-a\), \(0<a<m\), a odd. A nontrivial
stabilizer in a cyclic 2-group must contain this involution and
would then fix every conjugate under it. We exhibit one conjugate
which differs from its sibling.

Binary sections commute with the automorphisms because the
decomposition into a square plus X times a square is unique.
After substitution \(X=\Delta(q)\), the conjugate corresponding
to class a has coefficient at n equal to the coefficient at
\(8mn\) of
\[
 \theta_{m,a}(q)^5
 \left(\sum_{u>0,\ u\ \mathrm{odd}}q^{3u^2}\right)
 \left(\sum_{\substack{z>0\\ 1+\nu_2(z)\in I}}q^{32z^2}\right).
\]
We find \(a<m\) and a positive \(c=3^j13^k\) such that
\[
 8m\mid 5a^2+35c^2,\quad
 35c^2<\min\{20m(m-a),\,8m(2m-a)\}.
\]
Then at exponent \(5a^2+35c^2\) the sibling cannot yet start,
and the first factor contributes only its initial term. The
remaining norm \(3u^2+32z^2=35c^2\) has the unique positive
solution \(u=z=c\). Each factor three in c forces three to divide
z and then u. Each factor 13 forces both variables divisible
by 13, since \(-96\) is nonsquare modulo 13. Descent gives
\(3u^2+32z^2=35\), with just \((1,1)\). The solution is retained
because c is odd. The two conjugates therefore differ.

To construct the witness choose \(0<b<2m\) solving
\(5b^2+35=0\bmod8m\), possible since \(-7=1\bmod8\).
For \(b<m\) take \(a=b,c=1\). Otherwise set \(x=2m-b\) and
choose the first power \(c=3^j\) with \(cx>m\). Thus
\(m<cx<3m\). For \(j\ge3\) make the following adjustment using
the original value \(t=cx/m\).

* For \(t<5/4\), replace c by \(13c/9\).
* For \(t>11/4\), replace c by \(13c/27\).

Take \(a=|2m-cx|\) with this final c. Since c is odd,
\(a\equiv\pm cb\bmod4m\), proving the divisibility. When
\(j\le2\), \(35c^2\le2835<20m\), and \(a<m\) suffices.
When \(j\ge3\), the adjustment puts \(cx/m\) in \([5/4,11/4]\),
so \(a\le3m/4\). Also \(5x^2+35\equiv4m\bmod8m\), hence
\[
 35c^2<315m^2/x^2\le1575m^2/(4m-35)<420m<5m^2 .
\]
Both strict bounds follow. The starting order argument concerns
the conjugates of the normalized filter, and uses no presumption
about cancellation at the requested Mersenne coefficient.

## Checks

The [replay](grid_inspector_mersenne_cartier.py) verifies the
rational-map identity symbolically over the binary field. For m
from 2 through 256 in powers of two it checks 87,380 distinct
theta-product signatures and 4,464 coefficients of the exact and
normalized unary and full filters against direct square counts.
It checks sibling witnesses for all 4,089 heights from 8 through
4,096 and enumerates the positive norm solutions at each of the
13 scales used. The script runs offline on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_cartier.py
~~~
