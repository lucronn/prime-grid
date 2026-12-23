# How many odd keys can reuse one short equation?

## Result · 2026-12-19

Freeze the grid and anchor in the [compact
construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md).
Use its physical precisions \(b\) at widths
\(w=2,4,8,91\), with \(d=k-2047,\ k=166096404\).
Count the odd keys \(0<x_0<2^b\) at which the same
nonzero tuple of integer polynomials
\((\alpha,\beta,\gamma,\delta)\) satisfies **all the
positive-order formal conditions** at precision \(4b\).
Each polynomial has degree below \(w\) in \(D\).
Use the compact paper's weighted absolute sum \(L\),
with \(Z=2^{4068}\) per power of \(D\), and take
\(L<2^{4b-129}\). Write \(J\) for the minimum
two-adic valuation of all the integer coefficients,
with \(\nu_2(0)=\infty\).

* If either quadratic coefficient polynomial
  \(\beta,\delta\) is nonzero, the number of keys is
  at most
  \[
             \min\big(2^{1+\lfloor J/2\rfloor},
                       2^{2+\lfloor J/3\rfloor}\big),
             \qquad J\le4b-2k-132.                          \tag{1}
  \]
  In particular a tuple of odd content works at
  at most **two** keys.
* Otherwise \(J\ge2b-1\), and there are at most
  \(2^{J-2b+2}\) keys. The exact maximum across
  **all** tuples under the stated height cap is
  \(2^{2b-k-130}\). A linear equation attains it.
  The probability that any key admitting *any*
  such linear equation contains a physical point
  in any slot is below \(2^{3b-2k-231}\).

The bounds extend to a fixed direction over
\(\mathbb Q(D)\) with arbitrary rescaling allowed
at each key, using the greatest admissible scalar
power of two as detailed below. They concern reuse
of one equation up to common factors. A new equation
obtained by changing coefficient ratios can have a
different set of keys.

## A minimum-content block and both signs

Use the branch \(3Y(x)^2=A-4x^2,\ Y=1\bmod4\).
All odd \(x\) are in one analytic disk for this
branch. Indeed if \(y=Y(x)\), squaring the expansion
\(Y(x+h)=y+\sum_{s\ge1}p_s h^s\) gives
\[
 p_1=-4x/(3y),\qquad p_2=-(4+3p_1^2)/(6y),
 \qquad p_s=-\frac1{2y}\sum_{i=1}^{s-1}p_i p_{s-i}
              \quad(s\ge3).
\]
Every \(p_s\) is even and the series converges for
even \(h\), keeping the same sign modulo four.
The first five valuations are \(2,1,3,1,3\).
For example the \(p_2^2\) term dominates in \(p_4\)
and \(p_1p_4\) dominates in \(p_5\). The inverse
series \(1/Y\) is integral.

For the coefficient at \(D^i\) write
\[
 f(x)=\alpha_i x+\beta_i x^2+(\gamma_i+\delta_i x)Y(x)
     -\frac{2^d}{3P}\frac{\gamma_{i-1}+\delta_{i-1}x}{Y(x)},
                                                               \tag{2}
\]
with missing indices zero. This is the exact
coefficient for the positive-order tests modulo
\(2^{3b}\), by the [compact expansion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md).
All contributions from at least two powers of the
root shift vanish at that precision. The previous
block in (2) has every Taylor coefficient divisible
by \(2^{d+J}\). Let \(f_s(x)\) be the coefficient of
\(h^s\) in \(f(x+h)\). At every valid key
\[
       2^{3b}\mid f_1(x),\qquad
       2^{2b}\mid f_2(x),\qquad 2^b\mid f_3(x).               \tag{3}
\]
Here \(f_1=f'\). The signs of the represented
integer \(y\) are normalized exactly as in the
compact construction. Replacing the root branch
everywhere by the other branch is equivalent to
negating \(\gamma,\delta\). If either branch may
be chosen per key, union the two bounds. Folding
the positive \(x\) keys by sign cannot increase
the number of attained residue pairs \(\{x,-x\}\).

Suppose \(J<b-3\). Choose a block where some
coefficient has valuation \(J\). Abbreviate the four
coefficients by omitting the index, and set
\(C=\gamma+x\delta,\ g=-p_1/y\). The third test
requires
\[
      \delta+gC=0\bmod 2^{b-1},
       \qquad (A-4x^2)(\delta+gC)=A\delta+4x\gamma .
\]
In particular \(2^{J+2}\mid\delta\).
The second test forces \(2^{J+1}\mid\beta\)
from \(\beta+p_2 C+p_1\delta\), and the first
forces \(2^{J+2}\mid\alpha\) from
\(\alpha+2x\beta+p_1 C+y\delta\). Hence
\(\nu_2(\gamma)=\nu_2(C)=J\). Returning to the
third, second and first tests in turn gives
\[
       \nu_2(\delta)=J+2,\qquad
       \nu_2(\beta)=J+1,\qquad
       \nu_2(\alpha)=J+2 .
\]
For the last equality the three terms besides
\(\alpha\) each have valuation \(J+2\).
The previous block is too divisible to affect any
of these conclusions. The height of \(\delta\)
then gives \(J\le4b-2k-132\).

Conversely, \(J\ge b-3\) forces all \(\beta_i,\delta_i\)
to vanish by their strict height bounds at the
physical precisions. This proves the dichotomy.

## Two-key and four-key tests

In the regular case use the same chosen block at
every key. At **every odd** \(x\) we have
\[
  \nu_2 f_4(x)=J+1,\quad \nu_2 f_5(x)\ge J+3,\quad
                 \nu_2 f_s(x)\ge J+1\quad(s\ge6).
\]
Indeed the uncorrected higher terms are
\(C p_s+\delta p_{s-1}\), and (2) adds only
terms of valuation at least \(d+J\).

Take two valid keys \(x,x+h\), \(n=\nu_2 h\)
with \(1\le n<b\). The expression
\[
 f_1(x+h)-f_1(x)-h\{f_2(x+h)+f_2(x)\}
         =\sum_{s\ge4}\frac{s(3-s)}2 f_s(x) h^{s-1}
\]
has valuation exactly \(J+2+3n\) from the fourth
term. The fifth and all later terms have strictly
higher valuation. The left side is divisible by
\(2^{2b+n}\) by (3). Thus \(2(b-n)\le J+2\),
giving the first bound in (1).

For the other bound take four distinct valid
keys \(x_1,\ldots,x_4\). Their third divided
difference of \(f_1\) has valuation **exactly**
\(J+3\). Expand around \(x_1\). Terms of degree
below three disappear, and the cubic contributes
\(4f_4(x_1)\). For \(s>4\) the contribution is
\(s f_s(x_1)\) times the complete homogeneous
symmetric polynomial of degree \(s-4\) in the
four differences \(x_i-x_1\). The latter is
divisible by \(2^{s-4}\). This divided-difference
identity follows by applying the difference to
\((1-zt)^{-1}\) in the variable \(t\), obtaining
\(z^3/\prod_i(1-z(x_i-x_1))\) in shifted coordinates,
then comparing coefficients. The terms \(s=5,6\)
have valuation at least \(J+4\) by the fifth-order
bound and the even multiplier six, and so do all
\(s\ge7\).

On the other hand the divided difference is
\(\sum_i f_1(x_i)/\prod_{j\ne i}(x_i-x_j)\).
With \(c_{ij}=b-\nu_2(x_i-x_j)\), (3) implies
\[
              \min_i\sum_{j\ne i} c_{ij}\le J+3 .            \tag{4}
\]
Put \(e=1+\lfloor J/3\rfloor\). If there were
more than \(2^{e+1}\) keys, split them at their
first differing bit from the low end. All cross
distances \(c_{ij}\) are equal and at least \(e+2\),
since a class with \(c_{ij}\le e+1\) contains
at most \(2^{e+1}\) keys. The larger child has
more than \(2^e\) keys. Split it again at its
first differing bit, yielding cross distance at
least \(e+1\). Its larger child has more than
\(2^{e-1}\) keys and thus contains two keys at
distance at least \(e\). Take this pair, one
key across the second split and one across the
first. Every distance sum in (4) is at least
\(3e+3>J+3\), a contradiction. This proves (1).

## The linear exception and the exact maximum

Suppose now that \(\beta=\delta=0\) as polynomials.
There must be a nonzero \(\gamma_i\), as otherwise
(3) and the height force every \(\alpha_i\) to vanish.
The global minimum \(J\) occurs on some \(\gamma_i\),
since the first-order test for \(\alpha_i\) has all
other terms divisible by \(2^{J+2}\) and the height
gives \(J+2<3b\). In that block the second test
forces \(J\ge2b-1\). The correction in (2) now
vanishes modulo \(2^{3b}\) in every block. Thus
\(\nu_2(\alpha_i)=J+2\) in the chosen block and
\[
    \frac{\alpha_i}{2^{J+2}}=
       \frac{\gamma_i}{2^J}\,\frac{x}{3Y(x)}
                   \bmod 2^{3b-J-2}.                        \tag{5}
\]
The slope is a permutation on odd residues. In fact
subtracting the two norm identities gives
\(\nu_2(Y(x')-Y(x))\ge\nu_2(x'-x)+2\) on this
branch, so taking the ratio preserves valuations of
differences. At the bits needed in (5) the slope
depends only on the common norm class, since
\(3b-J-2\le b-1<d\). This gives at most
\(2^{J-2b+2}\) keys.

The chosen pair alone costs at least \(5\cdot2^{k+J}\)
in the weighted height. Conversely the expression
\[
                       2^J(4x+y)
\]
attains this height and exactly that many keys for
\(J\ge2b-1\) in the admitted range. The second and
third conditions are automatic, (5) asks for slope
one, and every shift correction vanishes. Under the
uniform cap \(J\le4b-k-132\), so the exact maximum
is \(2^{2b-k-130}\). At the rank-eight cap
\(L\le2^{4b-130.25}\) the top exponent for \(J\)
falls by one, making the exact maximum
\(2^{41526649}\). In each case this exceeds (1).

To bound the union of exceptional keys put
\(\ell=2b-k-128,\ j=J-(2b-1)\). Up to simultaneous
sign reversal the two odd integers
\(a=\alpha_i/2^{J+2},\ c=\gamma_i/2^J>0\) satisfy
\(4|a|+c<2^{\ell-j}\). For \(r=\ell-j\ge3\) the
number of such pairs is
\[
         \sum_{u=0}^{2^{r-3}-1}\big(2^r-4(2u+1)\big)
                          =2^{2r-4}.
\]
Smaller \(r\) gives no pair. Each pair permits at
most \(2^{j+1}\) keys by (5). Summing over \(j\)
gives fewer than \(2^{2\ell-2}\) keys in the entire
union. This union can be chosen independently of
the anchor, the mask and the vector selection rule.
The [shell mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md)
of at most \(8\cdot2^{-b}\) records per slot per
key and the \(2^{24}\) slots give the asserted
probability \(<2^{3b-2k-231}\) over the uniform anchor.

## Allowing a different common factor at each key

Fix the coefficient ratios over \(\mathbb Q(D)\).
Take an integral core \(Q\) of four polynomials
with no common nonconstant divisor and collective
integer content one. Every integral representative
is \(G(D)Q\) for an integer polynomial \(G\). Indeed
a denominator polynomial would divide all four
entries. Clearing scalar denominators and reducing
modulo each prime of the denominator then proves
integrality by the content condition.

Write \(G=2^J G_0\) with \(G_0\) nonzero modulo two.
The positive-order part of the composed series is
linear over polynomials in \(D\). Multiplication by
\(G_0\) is injective modulo \(2^{4b}\) on the formal
series: reduce first modulo two, use the integral
domain property, divide the input series by two
and repeat. Thus the validity test is identical
to that of \(2^JQ\). This handles a common factor
that vanishes at a physical mask, where the compact
reader would have to use a live Hasse coefficient.

Removing \(G_0\) cannot increase the weighted height.
For a component \(V(D)\) and any complex \(z\), put
\(U=(D-z)V\), of degree below \(w\). If \(|z|\le Z\),
recover the coefficients of \(V\) from the highest
degree down using \(V_i=U_{i+1}+zV_{i+1}\).
This gives \(|V_i|Z^i\le\|U\|_{1,Z}/Z\).
If \(|z|\ge Z\), use \(V_i=(V_{i-1}-U_i)/z\)
from the lowest degree up for the same bound.
Hence \(\|V\|_{1,Z}\le(w/Z)\|U\|_{1,Z}\).
Factor \(G_0\) over the complex numbers and use
its integer leading coefficient of absolute value
at least one. Since \(w<Z\), the claim follows
componentwise, including the coordinate weights.

The largest power of two multiplying \(Q\) that
fits the height thus includes the valid keys of
every allowed representative, as increasing the
power preserves all congruences. This justifies the
same bounds for the full direction even if a different
common factor is selected adaptively at each key.

## Cost of literal reuse

At rank eight there are \(2^{103811591}\) odd keys.
Even the sharp exceptional maximum requires at least
\(2^{62284942}\) distinct directions for complete
coverage. Outside the linear union, (1) bounds reuse
by \(2^{27684478}\) keys per direction under the
uniform cap. More than \(2^{76127112}\) directions
are then required to cover those keys. These are
counts of distinct valid equations up to scaling.
A procedure transporting many different directions
implicitly or testing only selected keys has another
cost model. The estimates give no new
acquisition timing, proof-speed gain or change to
discovery odds. This was a paper calculation with
no arithmetic runs.
