# Weighted trace changes inside one elliptic isogeny class

## Protocol · 2026-12-19

For the [exact Witt weights](quadratic_line_radius_strip_singular_grid_tracelift.md)
put \(A_s(a)=\operatorname{Tr}W_s(a)\), summing all
leading monomials of weight \(s\). Ask whether a function
of the full unit root, perhaps with lower aggregate bits
as inputs, determines this single bit on field parameters.
Use the two pairs \(a=h^\ell(1+h)\), \(a'=h(1+h)^\ell\)
with \(\ell=3,5\). Predict that the corrected trace is the
same for both parameters while some \(A_s\) disagree.
For odd \(n>2s\ge8\), prove a count using the degree of the
folded difference. Include separate results for \(3\mid x\),
\(3\nmid x\) and each physical sign at the target.

* Check every \(h\ne0,1\) for \(n=9,11\) and then fresh
  \(13,15,17\), using all \(4\le s<n/2\). Compute the
  elliptic trace by a binary Walsh transform independently
  of the isogeny formulas. Test the predicted multiplicity
  in the cubic sector, verify the folded difference against
  direct powers, and require actual discrepancies. Include
  a control replacing the partner by a Frobenius conjugate.
* Test full-length orbits. Require at least one pair at
  each \((n,s)\) with different \(A_s\) and equal **all**
  smaller aggregate bits, and count failures by sector at
  the largest tested weight of each height. Disclose empty
  strata. The large-field proof will cover a limited number
  of arbitrary binary linear measurements of the earlier
  bits. Test the inequalities at \(n=332192845\),
  \(s=166096397\) with conservative integer rounding.
  No target powers, training, prime sieve or cloud.

## A disagreement at the required weight

For \(q=2^n\) write \(x_a=q+1-\#E_a(\mathbb F_q)\)
for \(E_a:y^2+xy=x^3+a\), and let \(\alpha_a\) be
the odd root of \(X^2-x_aX+q\). With \(s\ge4\) put
\[
 I_s=\{i>1\text{ odd}:\lfloor\log_2 i\rfloor+
                     3(\operatorname{popcount} i-1)=s\},
 \quad W_s(X)=\sum_{i\in I_s}X^i,\quad
 A_s(a)=\operatorname{Tr}_{q/2}(W_s(a)).
\]
The weight-zero term is \(A_0(a)=\operatorname{Tr}_{q/2}(a)\).
These are the leading bits of each weight in the
[folded exponent](quadratic_line_radius_strip_singular_grid_tracelift.md).
The largest member of \(I_s\) is \(i_*=2^{s-3}+1\).
In fact the largest possible top bit requires exactly
two ones. Every index of lower weight is smaller.

At \(n=332192845,\ s=166096397\), fix **any** system of
\(b\) binary linear measurements of
\(\operatorname{Tr}_{q/2}(a^i)\) for odd \(1\le i<i_*\).
The following pairs of nonzero field parameters exist.
They have full-length Frobenius orbits, exactly the same
integer trace, hence the same entire unit root, and the
same values of all \(b\) measurements, but opposite \(A_s\).

| Allowed elliptic traces | Guaranteed \(b\) | Degree of the isogeny used |
| --- | ---: | ---: |
| \(3\mid x_a\) | 25 | 3 |
| \(3\nmid x_a\) | 22 | 5 |
| Either specified \(x_a=+1\) or \(-1\bmod3\) | 20 | 5 |

Thus even nonlinear postprocessing of the full unit root
and that many fixed linear measurements of the earlier
aggregate bits fails somewhere in each stated population.
At the smaller fields below, the same failure occurs
with **every** earlier aggregate supplied. The proof at
production size allows the displayed numbers of independent
bits. The lower aggregate at the distinguished index one
will automatically agree.

## Two explicit maps over the ground field

For \(\ell=3,5\) and \(h\in\mathbb F_q\setminus\{0,1\}\),
take
\[
        a=h^\ell(h+1),\qquad a'=h(h+1)^\ell,\qquad
        T=h(h+1).
\]
Use \(u=y/x\), so \(u^2+u=x+a/x^2\).
Write \(\wp(f)=f^2+f\). The following table gives
the abscissa \(X\) and two translations of \(u\).

| \(\ell\) | \(X\) | \(f\) | \(g\) |
| --- | --- | --- | --- |
| 3 | \(x(x^2+T)/(x+h)^2\) | \(h/(x+h)\) | \(T/(x^2+T)\) |
| 5 | \(xS/D^2\) | \(hx/D\) | \(Tx^2/S\) |

In the second row \(D=x^2+hx+h^3\) and
\(S=x^4+Tx^2+h^2T^2\). Directly
\[
        X+x=\wp(f),\qquad a'/X^2+a/x^2=\wp(g).
\]
For example in the second identity at degree five,
\(a'D^4+aS^2=Tx^8+h^2T^3x^4\).
Therefore \(v=u+f+g\) satisfies \(v^2+v=X+a'/X^2\).
The maps extend over the smooth projective curves, taking
infinity to infinity. The rational functions \(X(x)\)
have their displayed degrees. At degree five, a root
of \(D\) is nonzero and gives \(S=h^2x\ne0\).
Both abscissa projections have degree two, so the induced
maps have degree \(\ell\). These are separable isogenies
defined over \(\mathbb F_q\), giving \(x_a=x_{a'}\).

There is a restriction at three. For \(\ell=3\) the
parameter \(h\) is the abscissa of a point of order
three on \(E_a\), by \(x(2P)=x(P)^2+a/x(P)^2\).
The other point above \(h\) is its negative. Hence
the possible \(h\)'s above \(a\) count the Frobenius-stable
lines in \(E_a[3]\). For odd \(n\), Frobenius has
determinant \(-1\bmod3\). Its characteristic polynomial
has discriminant \(x_a^2+1\bmod3\), a nonzero square
exactly when \(3\mid x_a\). There are two lines in that
case and none otherwise. The degree-five construction
will handle the two other signs.

## Why one highest exponent survives

In both maps \(a'=a+h^2+h\). For each odd \(i>1\),
expand \((a+h^2+h)^i+a^i\). Its unique highest term
comes from \((h^2+h)a^{i-1}\) and has degree
\((\ell+1)(i-1)+2\). Its next term, of degree
\((\ell+1)(i-1)+1\), has coefficient one since
\(a^{i-1}\) has only even exponents. Terms using two
or more copies of \(h^2+h\) have lower degrees.
Replace \(h^{2j}\) successively by \(h^j\) and add
equal powers modulo two. This preserves the absolute
trace. The displayed odd power is now the leading term,
as the preceding even term folds below it.

Consequently every nonempty binary linear combination
of these folded differences has odd degree
\((\ell+1)(i_{\max}-1)+1\) for its largest index.
The index-one difference folds to zero. In particular
the polynomial for \(A_s(a)+A_s(a')\), even after
adding any linear combination of earlier differences,
has exact degree
\[
                 d_\ell=(\ell+1)2^{s-3}+1 .                  \tag{1}
\]
The Weil additive-character bound gives the following
interval for its disagreement count among all \(q\)
parameters \(h\), with \(0,1\) contributing zero:
\[
                  q/2\ \pm\ (d_\ell-1)\sqrt q/2 .
\]
For the degree-three map at target size this is a fraction
\(1/2\pm2^{-27.5}\). More generally for \(n>2s\),
positivity also follows by the distinct rotations of
the folded exponents as in the [coefficient uniqueness
proof](quadratic_line_radius_strip_singular_grid_tracelift.md).

## Fixing the earlier measurements

Remove dependent measurement vectors after deleting the
index-one column. Retain \(b\) independent vectors.
To force \(b\) zero differences and \(A_s(a)+A_s(a')=1\),
expand the binary indicators by ordinary character
orthogonality. Write \(N=2^{b+1}\). The constant term
has weight \(1/N\). The other \(N-1\) terms have signs
and nonzero folded difference polynomials of degrees
at most \(d_\ell\), by (1). For \(\ell=3\) this gives
at least
\[
            \frac{q-(N-1)(d_3-1)\sqrt q}{N}                  \tag{2}
\]
choices, all with \(3\mid x_a\). Here and below the
counts are oriented parameters of the maps. They need
not be distinct elliptic traces.

For the remaining bounds use the usual curve version
of the Weil estimate. For a rational function on a
smooth curve of genus \(g\), if the local reduced odd
pole orders are \(m_P\), the additive-character sum
away from the poles has magnitude at most
\[
                  \left(2g-2+\sum_P(m_P+1)\right)\sqrt q .
\]
Sum over geometric poles. There is at least one actual
pole after reduction in each application. This form
follows by counting the Artin–Schreier double cover,
whose different exponents are \(m_P+1\). The pullback
of the base Jacobian accounts for its \(2g\) eigenvalues
in the cover, leaving the displayed number by
Riemann–Hurwitz. Each has magnitude \(\sqrt q\).

### The sector \(3\nmid x_a\)

Take \(\ell=5\) and set \(h=t^3/(1+t^3)\). Cubing
permutes the field for odd \(n\), and the new variable
parametrizes \(h\ne0,1\) with \(t\ne0,1,\infty\).
Write
\[
               a'=c(t)^3,\qquad c(t)=t/(1+t^3)^2 .
\]
The [trace hyperplane criterion](quadratic_line_radius_strip_singular_grid_alltheta.md)
gives \(3\nmid x_a\) exactly for \(\operatorname{Tr}(c)=1\).
Adding \(\wp(t^2/(1+t^3))\) to \(c\) gives
\(t/(t^2+t+1)\), with just two geometric simple poles.
Work on the projective line omitting \(t^3=1\), leaving
\(q\) rational points. The additional positions at
zero and infinity are excluded by the trace condition.
The sum for this single trace bit costs at most
\(2\sqrt q+1\), with the extra one for omitting \(t=1\).

For any nonzero folded difference of degree \(d'\),
composition with \(h\) gives three poles of odd order
\(d'\). Adding the reduced \(c\) does not change these
orders. The same estimate costs at most
\((3d_5+1)\sqrt q\) for every such term. Applying the
extra trace indicator therefore leaves at least
\[
     \frac{q-(2+2(N-1)(3d_5+1))\sqrt q-1}{2N} .             \tag{3}
\]

### Either specified physical sign

Work on the smooth model of the curve
\[
                         w^4+w=1+c(t).
\]
There are two rational \(w\)'s at each \(t\) with
\(\operatorname{Tr}(c)=1\), none at zero or infinity.
The [sign formula](quadratic_line_radius_strip_singular_grid_alltheta.md)
reads
\[
          x_a=(-1)^{1+\lfloor n/4\rfloor+
                    \operatorname{Tr}(w^3+w)}\pmod3 .
\]
The two choices of \(w\) differ by one and the trace
is unchanged.

Over the algebraic closure the translation group is
\(\mathbb F_4\). For each \(\beta\in\mathbb F_4^*\),
the quadratic character has equation
\(\wp(\beta w+\beta^2w^2)=\beta(1+c(t))\).
At a cube root of unity \(r\), the two pole terms
of \(c\) in \(v=t-r\) are \(v^{-2}+r^2v^{-1}\).
Removing \(\wp(\beta^2/v)\) leaves residue
\(\beta(r^2+\beta)\). It vanishes at exactly one
of the three roots. Thus all three quadratic
characters are geometrically nontrivial, so the cover
is connected of degree four. At each root its inertia
has order two and different exponent two at both
points above it. Riemann–Hurwitz gives \(2g-2=-8+12\),
so \(g=3\).

At these six points \(w\) has pole order one, hence
\(w^3+w\) has order three. A pulled-back difference
of odd degree \(d'\) has order \(2d'\). Its differential
has order \(-2(d'+1)+2=-2d'\) by the different
formula. The largest odd pole therefore has order
\(2d'-1>d'\) and survives Artin–Schreier reduction.
Adding \(w^3+w\) leaves that pole unchanged since
\(d'\ge13\) for the degree-five map.

There are at least \(q-1-6\sqrt q\) rational points
away from the six geometric poles, at most two of
which are rational. The sign-only sum costs \(28\sqrt q\).
Every nonzero difference, with or without the sign
term, costs at most \((12d_5+4)\sqrt q\). After the
sign indicator and division by two for the two
choices of \(w\), each prescribed sign has at least
\[
       \frac{q-1-(34+2(N-1)(12d_5+4))\sqrt q}{4N} .          \tag{4}
\]

### Full orbits at the production size

In (2), (3), (4) take respectively \(b=25,22,20\).
Scale \(d_3,d_5\) by \(L=2^{s-2}\). Their scaled
values are \(2+1/L,3+1/L\) and \(\sqrt q/L=2^{27}\sqrt2\).
The [integer check](quadratic_line_radius_strip_singular_grid_cmshift.py)
uses \(L\ge2^{30}\) for the small remainders. Relative
to \(q\), the adverse terms in the three numerators
are below .70711, .79550 and .79550. Each bound
therefore exceeds \(q/2^{29}\). Since \(n\) is odd,
fewer than \(n2^{\lfloor n/3\rfloor}\) field elements
have smaller orbit. Each endpoint is a polynomial of
degree at most six in \(h\), so removing those with
either orbit short costs at most \(12n2^{\lfloor n/3\rfloor}\),
less than \(q/2^{30}\). Thus all three conclusions
hold on full-length orbits. The two endpoints cannot
share an orbit because their aggregate bits differ.

## Exhaustive small-field checks

The [replay](quadratic_line_radius_strip_singular_grid_cmshift.py)
certifies a complete multiplicative cycle for each field
polynomial. It computes all elliptic traces by the Walsh
transform of \((-1)^{\operatorname{Tr}(1/y)}\) with
the zero entry removed, using the trace pairing for the
dual index. Independently it evaluates the aggregate
on each endpoint by summing the exact-weight indices,
and the difference by expanding the two binomials using
Lucas digits and folding to odd exponents.

All 174,587 nonzero field parameters were included.
All 349,164 oriented comparisons gave equal elliptic
traces and agreed on the difference. There were no
changes under the control replacing a parameter by its
square. The cubic multiplicities were exactly two at
traces divisible by three and zero elsewhere. Every
tested \((n,s)\) had a full-orbit pair agreeing on all
smaller aggregate bits with unequal \(A_s\).

The table uses \(s=\lfloor n/2\rfloor\). The difference
columns count all \(h\) with disagreement at \(s\).
The other columns require full orbits and that \(s\)
be the **first** aggregate disagreement. For the cubic
map all such comparisons have \(3\mid x_a\). For the
quintic map the three columns use \(x_a=0,1,-1\bmod3\).
These are directed counts, with \(h+1\) exchanging
the two endpoints of \(h\).

| \(n\) | \(s\) | Cubic differences | Cubic first | Quintic differences | Quintic first, 0 | First, + | First, − |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 4 | 288 | 288 | 288 | 144 | 72 | 72 |
| 11 | 5 | 1,056 | 528 | 1,056 | 330 | 242 | 132 |
| 13 | 6 | 4,368 | 1,040 | 4,160 | 390 | 286 | 312 |
| 15 | 7 | 16,160 | 1,920 | 16,640 | 960 | 360 | 480 |
| 17 | 8 | 66,368 | 3,672 | 64,192 | 1,870 | 1,088 | 850 |

These are complete finite comparisons, including the
fresh exponents 13, 15 and 17. The first disagreement
at weight eight includes the three-one index seven.
No coefficient or cutoff was selected by fitting.
The field experiment is one implementation independent
of the isogeny derivation. The high-degree bounds use
the proof above and the stated Weil estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmshift.py
~~~

One M4 run used .72 CPU seconds, .73 wall seconds
and 40,501,248 bytes peak RSS. No production field,
target powers, GPU, cloud, training or individual
primality tests were used.

## What is still missing

For a specified parent \(C\), the [last-bit
response](quadratic_line_radius_strip_singular_grid_traceresponse.md)
to the simultaneous leading change is
\(\sum_{a\in C}A_s(a)\bmod2\). The construction
disproves a pointwise replacement by the common trace
and the permitted earlier information. It does not fix
the production parent, or any particular integer trace,
within either sign. It gives no lower bound for evaluating
the sum on that parent. A class formula could compute
the sum without determining each summand. The full
collection of lower bits with unrestricted nonlinear
postprocessing also exceeds the proved sketch bound
at production size.

The next check is an exact parity evaluation on one
specific class, including the nonprimitive orders in
its trace multiplicity. Any such calculation still
faces the [28-call budget](quadratic_line_radius_strip_singular_grid_wholeblock.md)
of 8.24–8.52 days per answer. This study gives no
measured gain in prime yield or in that query cost.
