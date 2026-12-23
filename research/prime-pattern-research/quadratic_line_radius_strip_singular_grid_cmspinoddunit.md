# Units on the two integer exponents

## Protocol · 2026-12-19

Use the [uncorrected two-factor query](quadratic_line_radius_strip_singular_grid_cmspinoddraw.md)
on the unforced 55M starts. Act by powers of \(1+\sqrt2\)
on each square root. Test whether a common power gives a
shorter fixed first exponent while retaining the full address.
Try reducing each target separately to a fundamental cone,
and folding the two individual factors there using relative
unit shifts. Count the possible first coordinates, the number
of relative shifts and the support left by this reorganization.

Check exact integer coefficients, orbit representatives and
signed bins through center 64 and then through 128. Compare
the fundamental-cone reconstruction to an independent binary
representation count with common content. Test omitting
relative shifts and retaining only the two adjacent shifts.
Check the dyadic period on small integers. For the actual
lags 20, 21 and 22 use integer boundary comparisons only,
without constructing large inputs. Reject an equality at
any discrepancy. Use one low-priority local core.

## Exact action before taking a section

Write \((Q,H)\) for an exponent \(Q+2H\sqrt2\). Put
\(\epsilon=1+\sqrt2,\ u=\epsilon^2=3+2\sqrt2\) and
\(u^j=A_j+B_j\sqrt2\). The action of a totally positive unit is
\[
 U_j(Q,H)=(A_jQ+4B_jH,\ B_jQ/2+A_jH).
\]
Here \(A_j\) is odd and \(B_j\) even. In either theta factor
multiply the square root \(a+c\sqrt2\) by \(\epsilon^j\),
and change its global sign if the first coordinate is negative.
Its first coordinate stays odd, so this is a bijection on the
sign-reduced summands. This proves integer coefficient invariance
of each factor and their product under \(U_j\).

For a target \(Q=4y,\ H=x\), write
\[
      y'=A_jy+B_jx,\qquad x'=2B_jy+A_jx .
\]
The label \(N=2y^2-x^2\) stays fixed. At \(x=b+2^k t\)
the new second coordinate is constant modulo \(2^k\);
its slope in \(x\) is a unit. The first exponent varies by
\(4B_j2^k\) per step. A nonzero \(j\) sends two distinct
members to different exact first exponents. Equivalently,
substitution on the unreduced Laurent monomials sends
\(X^{2^k}\) to \(q^{4B_j2^k}X^{A_j2^k}\). This descends to
the relation \(X^{2^k}=1\) only with an additional relation
on \(q\). If the first exponent is also periodic modulo
\(2^\ell\), the necessary and sufficient condition for that
particular relation is \(\ell\le k+3+v_2(j)\) for \(j\ne0\).

In fact, for \(j\ne0\) and \(y\) even, \(x\) odd,
\[
    v_2(y'-y)=v_2(B_j)=1+v_2(j).
\]
For odd \(j\) use \(u^2=17+12\sqrt2\) modulo four.
Doubling the exponent doubles \(B_j\) times the odd \(A_j\).
Also \(v_2(A_j-1)\ge v_2(B_j)\), by the odd case and
\((A_j-1)(A_j+1)=2B_j^2\) with \(A_j=1\bmod4\) in the
even case. This proves the valuation and also gives
\(x'=x\bmod 2^{1+v_2(j)}\). In particular preserving
the scheduled divisibility \(2^{55745323}\mid y'\)
requires \(2^{55745322}\mid j\).

## Minimal representatives of the actual targets

The first exponent reaches its minimum on the cone
\[
                            4|H|<Q .
\]
Indeed use \(U_{-\operatorname{sgn} H}\) when outside:
it lowers \(Q\) to \(3Q-8|H|>0\), by total positivity.
For an interior point either neighboring step increases
the first exponent, and along an orbit that exponent
has the form \(c u^j+d u^{-j}\) with \(c,d>0\), strictly
convex. There are no ties on our inputs. The individual
first exponents are odd; for the product at \(Q=4y\)
the coordinate \(x\) is odd and \(y\) even. Both properties
persist along the respective orbits.

Let \((4y_*,x_*)\) be the minimal representative. For
\(j\ge1\), a point obtained by moving \(j\) steps in either
direction has
\[
    A_j-B_j < y/y_* < A_j+B_j,\qquad
    y/\sqrt N > A_j-B_j .
\]
The second inequality follows by minimizing
\((A_j+B_jt)/\sqrt{2-t^2}\) for \(-1<t<1\), absorbing
the direction into \(t=\pm x_*/y_*\). Its derivative
has the sign of \(2B_j+A_jt>0\), since \(B_j\ge2\)
and \(A_j^2=2B_j^2+1\).
By the [scheduled geometry](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md),
\(N>2^{2K-22}\) and \(y\le2^{K+1}\), so \(y/\sqrt N<4096\).
Already \(A_6-B_6=5741\). Thus \(|j|\le5\) and
\[
    y/y_*<2^{12.5},\qquad
    v_2(y_*)=1+v_2(j)\le3\quad\text{when }j\ne0 .
\]
The real-valued logarithmic saving is below 12.5 bits.

Distinct points of an address outside the central cone
have distinct reduced first exponents. Indeed
\(A_{j+1}-B_{j+1}=A_j+B_j\) makes the displayed intervals
for \(y/y_*\) disjoint. A given \(y_*\) fixes the number
of steps, then \(y_*=A_j y-B_j|x|\) fixes \(|x|\).
Only one sign can belong to \(b=1\bmod4\). More generally
no two distinct points of this address even have the same
norm, so the unit action cannot identify two of its labels.

### Exact root counts

For lag \(a\) put \(k=K-a-1,\ L=2^{a+2}\).
Then \(x_i/2^k=i+\delta,\ y/2^k=L-\eta\) with
\(0<\delta<2^{a+1-60},\ 0\le\eta<2^{a+1-75}\).
The last admissible \(|i|\) is \(\lfloor L\sqrt2\rfloor\).
The upper endpoint in \(|x|/y\) after \(j\) steps
from the cone is \((A_j+2B_j)/(A_j+B_j)\). For \(1\le j\le5\)
the endpoints times \(L\) are nonintegral with denominator
at most 5,741, and the perturbations cannot cross an integer.
The central endpoint \(L\) is integral, but both \(\pm L\)
are rejected at five since \(x_0=0\bmod5\) and
\(L2^k=2^{K+1}=3\bmod5\). Count the three progressions
\(i2^k=0,\pm1\bmod5\) in these ranges.

| Lag | Central | 1 step | 2 | 3 | 4 | 5 | Distinct reduced first exponents |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 5,033,165 | 2,013,266 | 69,424 | 2,052 | 62 | 0 | 2,084,805 |
| 21 | 10,066,329 | 4,026,534 | 138,846 | 4,106 | 122 | 2 | 4,169,611 |
| 22 | 20,132,659 | 8,053,064 | 277,692 | 8,216 | 242 | 6 | 8,339,221 |

These count possible selected positions before computing
any representation. The central positions all retain \(4y\).
The noncentral positions turn one first exponent into millions
of distinct ones even after the five selection.

## A resummation with relative shifts

Let \(F\) contain the terms of \(\Phi\) in the fundamental cone
and \(F_5\) their multiples by five in both exponents. Let
\(\mathcal R\) move each individual monomial of a sum to its
minimal representative, retaining multiplicity. On the product
restricted to \(Q=0\bmod8\), the coefficients in the cone equal
those of
\[
                 \sum_{t\in\mathbb Z}\mathcal R(F\,U_t F_5).
\]
Indeed each pair of original summands has unique individual
shifts \(j_1,j_2\) from the cone. Remove the common \(j_1\)
and keep \(t=j_2-j_1\). For fixed base terms and \(t\)
one common shift puts their sum in the cone. The first-index
restriction is preserved because \(4B_j=0\bmod8\).
The addressed coefficients elsewhere are obtained by reducing
their targets before lookup.

For base exponents \(P_i=Q_i+2H_i\sqrt2\) of the unscaled
factor in the cone, both embeddings are greater than \(Q_i/4\).
The two cross terms in the norm give
\[
            N_{\mathbb Q(\sqrt2)}(P_1+5u^tP_2)
                 > (5/16) Q_1 Q_2 u^{|t|}.
\]
A reduced first exponent at most \(4y\) gives norm at most
\((4y)^2\). Also \(Q_1,5Q_2\le4y\), since a common shift
attaining the minimum cannot make either individual summand
smaller than its own cone representative. Thus every finite
truncation of this sum is well defined. From \(u^2>32\)
and \(4y\le2^{K+3}\) it suffices to use
\(5|t|<4K+16\), or \(|t|\le133192519\).

The list of base terms is still too large for enumeration.
Take \(k_0=166490620\) and \(V=2^{k_0/2-4}\).
For \(V\le a<2V\) odd and \(1\le c<V/4\), the inequality
\(4ac<a^2+2c^2\) puts each term inside the cone.
The [single-factor injection](quadratic_line_radius_strip_singular_grid_cmspinoddraw.md)
gives distinct terms. Even after multiplication by five
the first exponent is below \(21V^2<2^{k_0}\), so no
second-coordinate wrap can collide at that first exponent
by \(2\sqrt2 |H|\le Q\). Both factors therefore have over
\(V^2/16=2^{166490608}\) necessary entries in a literal
list of their cone terms. This defeats explicit enumeration
even at the idealized \(2^{70}\) visits per answer. The
resummation gives no measured change to the cost of locating
the contributing terms.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddunit.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddunit.py)
matched the common-content binary formula on 599 and 1,791
labels, including 700 noncentral ones. It matched 8,840
signed address counts. Keeping only the zero relative shift
changed 1,404 bin parities. Keeping shifts \(-1,0,1\)
changed 860. All 2,048 dyadic comparisons passed.
Timed **.09 M4 CPU seconds**, .11 wall, peak RSS
19,333,120 bytes. No production powers, training or GPU.
