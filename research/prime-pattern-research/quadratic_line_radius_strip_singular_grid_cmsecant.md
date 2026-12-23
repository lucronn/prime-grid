# Alternating dyadic secants and unbounded interpolation loss

## Protocol · 2026-12-19

Let \(G_i=(1+z+z^3)^{-i}\gamma_i\). The
[four-block calculation](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
determines the first digit of \(G_{i+L}/G_i+1\).
The next digit at gaps four and eight is zero and one
at the first two indices. Predict that at every fixed
index it eventually toggles each time the dyadic gap
doubles. Derive the change from the interior scales in
the multiplier proof. Test the scale contribution
at \(m=16,32,\ldots,512\), the branch derivative to
one further digit, and the secants at starts zero,
one and two through gap 16. Require a failure when
dropping the affine correction. Test the obstruction
using sparse second divided differences on both
the original grid and fixed residue classes. A
finite pattern alone cannot establish divergence.
No fitting, large search powers or accelerator.

## Result

For each fixed nonnegative integer \(i\), let
\[
 c_i=\omega+(i\bmod2),\qquad
 q_L(i)=[z^{4L-1}](G_{i+L}/G_i).
\]
For all sufficiently large dyadic \(L\) one has
\[
     \boxed{q_{2L}(i)+q_L(i)=1.}                               \tag{1}
\]
The proof gives eventual alternation. It does not need
a uniform starting gap or a formula for the first value.
Together with the preceding coefficient \(c_i\) this
excludes locally analytic interpolation in the
[fourth-power coordinate](quadratic_line_radius_strip_singular_grid_cmrigid.md)
on **every fixed dyadic residue class**, even with an
arbitrary common geometric tilt and any finite allowance
of negative powers. The failure already occurs in
second divided differences at sparse triples.

### Consequence for interpolation

Fix a dyadic stride \(s\ge1\), a start \(i\ge0\), and
units \(A,d\) over the field of four elements with
\(v_z(A+1)=1\). Put
\[
       S_j=d^jG_{i+sj}/G_i,\qquad
       u_j=(A^{4sj}+1)/z^{4s}.
\]
For dyadic \(J\) take the three indices \(0,J,2J\).
Write \(L=sJ\) and \(t=A^{4L}+1\). The node gaps
from zero have orders \(4L-4s\) and \(8L-4s\).
The second divided difference has order
\[
 v_z\big(S_{2J}+1+t(S_J+1)\big)-(12L-8s).
\]
Indeed the other short gap is \(1+t\) times the
first short gap. For all sufficiently large \(J\)
this order is at most
\[
                        -4L+8s-1 .                           \tag{2}
\]
If \(h=v_z(d+1)<4s\), the first sum \(S_{2J}+1\)
has exact order \(2Jh\), lower than the other term
once \(J\) is large. This includes a nonidentity
constant term in \(d\). Otherwise the tilt is invisible
through the two leading digits of both differences.
The four-block result gives
\[
         G_{i+L}/G_i=1+c_i z^{4L-2}+q_L(i)z^{4L-1}
                                                 \pmod {z^{4L}}.
\]
If \([z]A\ne1\), the coefficient at \(8L-2\) of the
numerator is \(c_i(1+([z]A)^{4L})\ne0\). Otherwise
it vanishes, and the next one is exactly
\(q_{2L}(i)+q_L(i)=1\), since \(t\) has no degree
strictly between \(4L\) and \(8L\). This proves (2).

In the latter case the slopes from zero to \(J\) and
to \(2J\) differ at the fixed order \(4s-1\), and for
\([z]A\ne1\) at \(4s-2\). For \(h<4s\) the slopes
are unbounded. Thus even differentiation along these
nodes fails. The same conclusion at any integer start
within the grid follows by reindexing, since node gaps
are multiplied by a fixed unit. Every open neighborhood
in the grid contains integer starts.

The sparse estimate also implies unbounded loss in
the original consecutive Newton coefficients starting
at zero. Interpolate the first \(2J+1\) values by
the finite Newton formula. Every basis polynomial is
monic with integral coefficients, so its second divided
difference at the three selected nodes is integral.
At least one of the first \(2J+1\) Newton coefficients
must therefore have order no greater than (2).

## Proof of (1)

Use the notation of the
[four-block proof](quadratic_line_radius_strip_singular_grid_cmjetfour.md),
in particular its equations (2) through (12) and its
explicit multiplier \(J(X,z)\). From here on \(J\)
denotes that polynomial, independently of the grid
index used above. Write \(I=i+L,\ N=4L,\ M=N-2\),
\(T=X(1+X)\), and
\[
    y=1+z^L+z^{3L},\qquad y_*=y+c_i z^M .
\]
Use trial normalized unit \(y_*\gamma_i\) instead of
\(y\gamma_i\). It is correct through degree \(M\).
We need the central residual at degree \(N\) after
solving the noncentral equations. At this degree a
unit residual changes the coefficient at \(N-1\)
of the normalized root by \(\omega\), by division
by \(z\) and the scalar derivative \(\omega^{-1}\).
Dividing by \(y\gamma_i\) therefore changes the
coefficient of the quotient \(G_{i+L}/G_i\) by one.

We show that the residual at \(N\) is a sum of an
eventually constant term and one per interior scale
\[
                  4\le r\le L/16,\qquad r\ {\rm dyadic}.
                                                                  \tag{3}
\]
Doubling \(L\) adds exactly one such scale. All
assertions of constancy below fix \(i\) and let \(L\)
run through powers of two.

### Refining the derivative term

Keep \(Z=z^2,\ H=X^r,\ v=Z^r\). Let \(f(x)\) be
the odd kernel of the [three-block proof](quadratic_line_radius_strip_singular_grid_cmjetthree.md).
The operator
\[
   \mathcal D(X^j)=Z^{1-j}\Delta^j(x f(x))|_0
            =(j\bmod2)\big(H_1(X^{j-1})+Z H_1(X^j)\big)
\]
is integral and independent of \(r\), with value zero
at \(j=0\). The equality follows from the shifted
\((j-1)\)-st difference of \(f\). For \(r\ge4\)
dyadic the branch formula through \(Z^{3r}\) becomes
\[
 \begin{aligned}
 H_1(D(X^r)P)={}&D((1+H)(1+v+v^2+v^3)) H_1(P)\\
    &+Z^{3r-1}D'(1+H)\mathcal D(P)
                                     \pmod {Z^{3r+1}}.        \tag{4}
 \end{aligned}
\]
To check the new precision, in the kernel ratio
\(f(x+r)/f(x)\) the sole term of positive Mahler degree
with excess at most \(4r\) is \(x Z^{4r}\). Indeed
the next term from that first Mahler coefficient has
cost at least \(8r\), the rational exponent starts
at \(8r\) in positive degree, and an index \(k\ge2\)
costs at least \(r4^k\) per occurrence. The constant
ratio has no positive degree below \(r\). These are
the same degree estimates as in the four-block proof
with one more digit retained. For the constant ratio,
\(\ell(r)=7r\bmod 8r\) and \(r/(1+4r)=r\bmod 8r\).
The first assertion follows from
\(\log(1+4r)/(4r)=1\bmod8\) and \(\log(5)/4=7\bmod8\).
Thus the constant kernel multiplier through \(v^3\)
is \((1+H)(1+v+v^2+v^3)\). For iterating the result
from \(D(H)=H\) to arbitrary \(D\), use
\(\mathcal D(X^rP)=(1+H)\mathcal D(P)\bmod Z^2\),
immediate from its formula on monomials.

The derivative terms at the interior scales come
only from the first polynomial \(A_m\) in (5) of the
four-block proof, where \(m=L/r\). Their sum is
\(z^M\mathcal D(P)\sum A_m'(1+X^r)\). Each derivative
is invariant by translation and equals
\[
  (1+X^L)(X^{L-4r}+X^{L-2r})
      +X^L\big((1+X)^{L-4r}+(1+X)^{L-2r}\big).
\]
This telescopes at consecutive powers of two.
Only its two endpoints remain, also at order \(N\).

### The ordinary contribution of one interior scale

Write \(\sigma H=1+H\), acting by substitution.
At order \(N\), the shift in the affine branch
contributes \(H^4 A_m'(H)\) since its argument is
\(X+Z^3X^4+O(Z^4)\). The coefficient of \(Z^3\)
here follows from \(\rho=5\bmod8\) in the affine
exponent. The ordinary part of (4) on the two
polynomials contributes four more terms. Together,
after removing the common factor \(P_0=T^i\), they are
\[
  H^4A_m',\quad
  \sigma(HA_m'),\quad \sigma(H^3 A_m^{[3]}),\quad
  \sigma(HB_m'),\quad \sigma(H^2B_m^{[2]}).                   \tag{5}
\]
Here the bracketed derivatives are Hasse derivatives.
These come from degree three in \(v\) on \(A_m\) and
degree two on \(B_m\). No cross term from the second
Hasse derivative on \(A_m\) survives at degree three.

The central functional on (5) is
\([T^L]\) after substituting \(X=X(T)=\sum_{a\ge0}T^{2^a}\).
On a polynomial in \(H=X^r\) this is the sum of its
coefficients of degrees one through \(m\). This follows
from the coefficient identity in (12) of the preceding
proof, with \(T^r\) as local variable. On \(\sigma H^k\),
for \(0\le k\le3m\), it is one precisely for
\(1\le k\le m\) or \(2m<k\le3m\), by binary binomial
parity. For \(m\ge16\) the low powers of \(A_m\)
through \(m\) are \(m-3,m-1\). Those of \(B_m\)
are \(m-10,m-6,m-2,m-1\), with the only powers above
\(2m\) at \(2m+4,2m+8\). This uses the explicit
polynomials before their \(r=1\) change.

Consequently (5) has central coefficients
\[
                        1,\quad 0,\quad 1,\quad 1,\quad 0 .
\]
In the first term only \(m-3\) remains after shifting
the exponent by three. The other four tests select
respectively odd exponents, exponents three modulo
four, odd exponents, and exponents two or three modulo
four. Their combined contribution is one.

### Extra input terms at the new precision

For the unmatched input
\(\mathcal R=yJ+z^{-2L}J(z^2X^2)\), the earlier proof
listed all terms with positive deficit \(s\).
At \(s=0\) only offsets \(j>0\) can affect the center
at order \(N\), since the low even and high input
bounds gain one at nonpositive offsets. Low odd
conditions at the last digit are fitted freely.
From the two input pairs of the earlier proof, each
interior scale contributes just two positive offsets
at zero deficit. They come from \(H^{m+3}\) in \(A_m\)
and \(H^{m+2}\) in \(B_m\), both with coefficient one
by the binary binomial rule. The factor \(y\) on
(5) of the previous proof only adds terms past the
cutoff. The resulting high inputs can be removed by
adding to the vector
\[
               z^N(X^{2L+6r}+X^{2L+4r})T^i .
\]
Each power contributes one to the central coefficient
of its sum with its translate, by the same interval
test as above. They cancel. This also works when a
monomial repeats between two scales, by linearity.
Thus the sole growing count of contributions is the
sum of (5) over (3).

### Stability of all other terms

Here is a coefficient argument to justify that endpoints,
interpolation and the final change of trial unit cannot
add another oscillating term. It avoids evaluating the
constant that depends on the start \(i\).

Call a family elementary in this proof if it is a fixed
finite sum of terms
\[
             c X^{aL/D+b}(1+X)^{a'L/D+b'}
\]
with fixed dyadic denominator \(D\), nonnegative integers
\(a,a'\), fixed integer offsets \(b,b'\), and eventually
constant coefficient \(c\). Bounded negative offsets
are allowed in Laurent expansions. The family is closed
under multiplication, translation by one, and fixed
Hasse derivatives. For the last assertion, the derivative
acts only on the fixed offsets once \(L/D\) exceeds
its order.

Coefficients of elementary families in \(X\) or in
\(T\), at any index \(a_0 L/D_0+b_0\) of the same
kind, are eventually constant. In \(X\) use Frobenius
for the growing powers. For the fixed offsets the
only possible denominators are powers of \(X\) or
\(1+X\). The positive tail of \((1+X)^{-k}\) is
periodic with power-of-two period by multiplying through
by \(1+X^{2^j}\) for \(2^j\ge k\). In \(T\) expand
\(X(T)^{L/D}=\sum_{a\ge0}T^{2^a L/D}\), where only
a bounded number of terms reach the requested index.
Fixed powers of \(X,1+X\) reduce to Laurent polynomials
in \(T\) times \(1,X\), using \(X^2=X+T,\ 1/X=(1+X)/T\)
and \(1/(1+X)=X/T\). Whether a positive integer
\(a_0L/D_0+b_0\) is a power of two stabilizes as \(L\)
doubles. This proves the coefficient assertion in \(T\).

The remaining sources in the residual are elementary.

* In the initial polynomial (4) of the four-block proof,
  each monomial \(z^k X^j\) has its lowest occupied
  binary place \(r\) of \(j\) a fixed multiple of \(L\),
  with \(k\ge N-6r\). Formula (4) here applies through
  order \(N\). Its constant substitution uses a fixed
  polynomial in \(X^r,v\), and its derivative acts on
  the old vector at fixed orders. The same reasoning
  applies to \(r=L/8\), the first correction scale.
  For \(r=1,2\) the correction polynomials are elementary
  directly and only a fixed number of branch digits
  are needed. At each fixed digit the branches on a
  vector are finite linear combinations of fixed Hasse
  derivatives at \(X\) and \(1+X\) with fixed polynomial
  factors, by their substitution and Hasse formulas.
  The two endpoints of the telescoping derivative in
  (4) are elementary as well.
* The unmatched inputs at positive deficit are exactly
  the final list of the preceding proof with fixed
  offsets from \(2L\). Its odd-input conversion uses
  two consecutive powers of \(z\) around the nominal
  input order. In particular the \(s=1/2\) terms
  now affect the even equation at \(N\) and give
  elementary contributions there. Extra zero-deficit
  high inputs outside (3) are elementary by the same
  two input pairs, since each fixed endpoint uses
  only the monomials at the specified offsets from
  \(m\). Their coefficients are eventually constant
  by the binary rule. The initial polynomial has a
  fixed number of input terms.
* Changing the trial unit from \(y\gamma_i\) to
  \(y_*\gamma_i\) changes the matched output by a
  multiple \(c_i z^M/y\) of \(J H_e(P)\) in each
  branch. Only the first three digits can enter, so
  only \(J\bmod z^3=T^L\) is used. On the unmatched
  inputs this change costs at least another \(M\)
  digits, and their scaled orders already start at
  \(N-3\). High-column division by the new unit uses
  only a bounded number of low digits. All these
  operations have elementary coefficients.

For completeness, the low interpolation step truncates
series and needs a separate check. The trial input
has residual starting at \(N-3\) by the exact
four-block calculation. Only four successive scalar
digits need to be solved. At any of them the high
correction is supported at \(2I+j\) for \(1\le j\le4\)
because the high output delays start at one and grow
in pairs. Here the explicitly removed high input
monomials are already included in the trial vector.
The RHS of the low and central equations uses only
the coefficients of earlier corrections at \(2I+j\)
with bounded \(j\), by the same delay rule. The other
required output coefficients are the jets through
\(I+O(1)\) at zero and one.

Writing \(\Pi_I\) for truncation to degrees below
\(I\) in the variable \(T\), a low correction is
\(X\Pi_I F+\Pi_I H\), using the required even sum
at zero and one to fix \(\Pi_I F\), then the odd
jet to fix \(\Pi_I H\). The required even and odd
series are expressed in \(T\) using \(X(T)\).
At fixed offsets from \(I\) the jets of each such
truncation, and of all its bounded Hasse derivatives,
can be computed from the untruncated expression by
subtracting only a bounded number of terms at and
above \(I\). Their coefficients stabilize by the
coefficient assertion. In performing translation,
first use that the truncated polynomial in \(T\)
is invariant. Its derivatives also commute with
translation. Then do the local replacement at zero.
For example, the re-substitution \(X(T(X))=X\)
returns an untruncated expression to its elementary
form. Products have at most bounded pole order at zero,
so increasing the jet precision by a fixed amount
at each of these finitely many operations suffices.
For the input coefficients at \(2I+j\), only the top
bounded number of coefficients of \(\Pi_I F,\Pi_I H\)
can contribute, since \(T^k\) has degree \(2k\).
This proves by induction over the four digits that
the remaining central scalar contribution is eventually
constant. In the last digit the even output is projected
by \([T^I]\), and the low odd jet can be prescribed
freely. Thus the interior contributions arriving only
at this digit are exactly the ones counted in (5).
This completes the proof of (1).

## A digit correction and finite checks

One can remove the forced alternation using a separate
factor on alternate index bits. For \(i=\sum i_j2^j\)
put
\[
             D_i=\prod_{\substack{j\ge3\\j\ {\rm odd}}}
                      (1+z^{4\cdot2^j-1})^{i_j}.
\]
For \(L=2^j,\ j\ge3\), adding \(L\) toggles bit \(j\).
Any carries to higher bits are invisible modulo \(z^{4L}\).
The ratio \(D_{i+L}/D_i\) is therefore
\(1+(j\bmod2) z^{4L-1}\) at this precision.
For \(G_i/D_i\) both displayed secant digits now
stabilize at every fixed integer start. Convergence
of the remaining digits is open. This factor needs
only the bits of the index and supplies no full
spectral coefficients on its own.

The [replay](quadratic_line_radius_strip_singular_grid_cmsecant.py)
matched the five central contributions on all six
scales and 1,064 affine and odd branch digits.
Omitting the affine correction failed 28 cases.
At starts zero, one and two the next quotient digits
at gaps four, eight and sixteen were \(0,1,0\).
All 108 sparse triples passed (2), including strides
one, two and four, both possible behaviors of the
linear coefficient of \(A\), and three tilt choices.
The eigenvector checks use the existing spectral solver.
The tests at small gaps illustrate the result, whose
eventual assertion follows from the scale argument.
Two independent proof audits checked the derivative
excess, the five contributions, the two high offsets,
the order of local replacement under translation and
the sparse divided-difference denominator.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmsecant.py
~~~

The pilot and replay took .50 and .51 M4 CPU seconds,
**1.01 M4 CPU seconds** total, 1.04 summed wall,
peak RSS 19,464,192 bytes. The sparse obstruction
rules out the bounded-pole interpolation shortcut on
these grids. It leaves the production answer cost open.
