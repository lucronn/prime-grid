# Rational pairings at the singular ternary projection

## Protocol · 2026-12-19

For \(A=8\bmod16,\ A=1\bmod3\) let
\(N=A-3u^2>0\) at odd \(u>0\) with \(3^b\mid u\).
Use both [norm markers](quadratic_line_radius_strip_other_forms.md)
\[
       Q_\lambda(x,z,u)=x^2+4\lambda z^2+3u^2=A,\qquad
       \lambda=1,3 .
\]
Test whether the singular projection permits a rational
involution, or a list of rational changes of coordinates
chosen by congruences, which pairs the terms. Predict that
all maps using denominators supported at two and three
reduce to a four-point orbit and that the unpaired local
classes require a large number of maps even with other
denominators. Include the full square-step residues.

* For \(b=1,2,3\) compare the four-point orbit and all
  direct positive norm counts at every eligible \(A<2^{15}\).
  Require \(A=1\bmod3^{2b}\). Retain both the complete
  row and its upper half \(N>A/2\). Check separate
  diagonal contributions. Seek odd examples proving
  that zero parity does not hold. Compare to elementary
  divisor parity throughout. At the first power, check
  a further Gaussian descent to labels \(A/8-6s^2\)
  with \(s=0\) or \(3\nmid s\). Check whether this
  first-power answer transfers directly at larger powers.
* At each norm check all singular lines modulo
  \(3,9,27,81\) with right side one. For \(q^k\) in
  \(5,7,11,13,25,49,125\), check every right side for
  the unit-label shell count. Check primitive isotropic
  planes by a complete enumeration at the primes, and
  all right sides on one lifted plane at each higher
  power. Verify the dyadic denominator obstruction
  by exhaustive parity checks. Reject the bound on any
  mismatch. Use one local thread and no large powers.

## What the two forms can pair

Here \(f(N)=\tau(N)/2\bmod2\) counts positive odd
\(x,z\) in either model, since \(N=13\bmod24\).
For any even weight \(H(u)\) on signed parameters, the
desired parity is the sum of \(H(u)f(N)\) over positive
odd \(u\). The weight can include the size cut and all
the divisibility conditions. Choose signs with
\(x=u\bmod4\), identifying simultaneous negation, and put
\[
        a=(x+3u)/4,\qquad d=(x-u)/4,\qquad
        a^2+\lambda z^2+3d^2=A/4 .
\]
The inverse is \(x=a+3d,\ u=a-d\). Take \(a>0,z>0\).
At \(\lambda=1\), \(a,z\) are odd and \(d\) even by
reduction modulo four. Moreover \(a,z\) cannot be equal
as just one is divisible by three. At \(\lambda=3\),
\(a\) is even and a unit at three, while \(d,z\) are
odd. These statements justify the sign choice and keep
both inverse coordinates nonzero.

* Gaussian case \(\lambda=1\). Sum over \(a<z,\ d\ge0\)
  with weight \(H(a-d)\oplus H(a+d)\oplus
  H(z-d)\oplus H(z+d)\). When \(d=0\), use only
  \(H(a)\oplus H(z)\).
* Eisenstein case \(\lambda=3\). Sum over \(0<d\le z\)
  with weight \(H(a-d)\oplus H(a+d)\oplus
  H(a-z)\oplus H(a+z)\). When \(d=z\), use only
  \(H(a-d)\oplus H(a+d)\).

In each case the four-point orbit comes from choosing
the sign of \(d\) and exchanging coordinates with equal
coefficients. A two-point orbit has one of these
symmetries fixed. This gives an exact weighted identity
including both diagonals. Common content at the auxiliary
prime removed one in the
[primitive cut](quadratic_line_radius_strip_crossing_cut.md).

### First-power descent and its failure at nine

For \(H(u)=[3\mid u]\) the Gaussian case reduces to
\[
 \bigoplus_{\substack{s\ge0,\ s=0\ {\rm or}\ 3\nmid s\\
                 r=A/8-6s^2>0,\ r=1\bmod4}}
                       \tau(r)/2\bmod2 .
\]
Indeed with \(d=2s>0\) there are two surviving endpoints
when \(3\mid d\), and exactly one otherwise. At \(d=0\)
there is one. The unordered pair \(a<z\) gives the two
distinct positive coordinates \((z+a)/2,(z-a)/2\) of
an unordered sum of squares of \(r\). The inverse uses
their sum and difference. Here \(r\) is odd and
\(r=2\bmod3\), hence nonsquare. For \(r=1\bmod4\)
the two-square theorem gives parity \(\tau(r)/2\) by
pairing complementary divisors, and for \(r=3\bmod4\)
there are no such pairs.

At \(A=568=1\bmod81\) the complete \(3\mid u\) answer
is zero. The two positions are \(u=3,\ N=541\) prime
and \(u=9,\ N=325=13\cdot5^2\) marked. The \(9\mid u\)
answer is one, also after retaining only \(N>A/2\).
The first-power descent loses the higher congruence.
This example uses the unsieved singular row.

## Rigidity at two and three

Consider rational linear isometries of \(Q_\lambda\)
mapping an odd integral triple to another, with signs
freely chosen. A chain of rational linear changes of
form returning to the same norm and form is such an
isometry. A rational isometry between the two displayed
forms at the same norm is impossible since their
determinants have nonsquare ratio three.

At three every such matrix \(M\) is integral. For
\(\lambda=1\), divisibility of \(Q_\lambda\) by nine
forces first \(3\mid x,z\) and then \(3\mid u\).
For \(\lambda=3\), it forces first \(3\mid x\) and
then \(3\mid z,u\). A denominator at three in a column
would contradict this after clearing its power of three.

Normalize source and target separately to \(a,z,d\)
as above, allowing sign changes. Denote the resulting
matrix by \(B\), preserving \(G=\operatorname{diag}(1,\lambda,3)\).
If the largest denominator at two is \(2^h,\ h>0\),
a primitive row \((r,s,t)\) of \(2^hB\) satisfies
\[
             3r^2+(3/\lambda)s^2+t^2=0\bmod4
\]
by \(BG^{-1}B^\mathsf{T}=G^{-1}\). At \(\lambda=1\)
this forces odd \(t\) and exactly one odd entry among
\(r,s\). At \(\lambda=3\) it forces odd \(r\) and
exactly one odd entry among \(s,t\). Either way the row
evaluates to an odd number on every normalized source
triple, preventing an integral image. Thus \(B\) is
integral at two, and the original denominator at two
is at most four by the normalization and its inverse.

With no primes other than two and three in the denominator,
\(B\) is integral everywhere. The shortest vectors of
\(G\) are precisely the signed unit vectors at coefficients
one. Their orthogonal complement is the coordinate space
at coefficient three. Hence only sign changes and the
one exchange of like coordinates occur. This exhausts
the two four-point orbits even if a different map is
chosen at every point.

## A local covering bound with arbitrary denominators

The following bound concerns a congruence proof of pairing.
Supply a finite list of rational isometries, with arbitrary
branch selection and free coordinate signs. Require each
locally admissible source to have some branch giving an
odd integral image with \(3^b\mid u'\), other than a sign
change. Drop all further target restrictions.
Test the source conditions independently at each prime,
using \(Q_\lambda=A\) and the required source projection.
The local choices can be joined by CRT at every finite
precision. There is no assertion that every such tuple
is represented at the exact positive integer \(A\).

Take the [square-step parameters](quadratic_line_radius_strip_square_budget.md)
\(b=34931722,\ R=3^b,\ D=3^{2b-1},\ X=D^3/3,\ A<X\).
Suppose \(A=1\bmod3D\), so that \(N=1\bmod3D\)
is precisely \(R\mid u\). The wheel has product
\(P=P_{24}\) over the primes from 5 through \(2^{24}\).
Allow a prescribed \(N=C'\bmod24DP^2\), unit on the
wheel, with at least one local parameter at each prime.
At an optional additional odd screening prime \(p>2^{24}\)
dividing \(A\), require \(p\nmid u\). The same argument
allows an empty wheel. In this model a cover needs
**more than \(2^{6792100}\) maps**.

Use the following local distribution. At two choose any
odd solution. Taking \(z=u=1\) leaves a square
\(A-4\lambda-3=1\bmod8\) in the 2-adic integers.
At three use \(u=0\bmod R\) and all norm pairs with
\(x^2+4\lambda z^2=A\bmod R\) uniformly. Each lifts,
since one partial derivative is a unit. At every
\(q\ge5\) in the list of denominators or wheel or
additional screen, first take the uniform shell
\[
       Q_\lambda=A,\qquad q\nmid N=A-3u^2 .
\]
The added unit condition may be imposed for a lower
bound because it restricts the set to be covered.
It gives the additional screen automatically at \(p\).
Every such point lifts uniformly by a unit derivative
in \(x,z\). At \(q\mid P\) condition further on one
admissible \(u\bmod q^2\). For a unit \(N\) the number
of norm pairs modulo \(q^k\) is
\((q-(-4\lambda/q))q^{k-1}\) by the quadratic character
sum and lifting. Thus each admissible \(u\) has the
same weight and all wheel conditioning costs at most
a factor \(P^2\) in any probability bound. Use independent
choices across primes.

### A map fixing the parameter

If the last row of \(M\) is \((0,0,\pm1)\), the other
coordinates give a binary isometry. An odd denominator
\(q\ge5\) there would force \(q\mid N\). Indeed after
clearing the largest power of \(q\), a primitive row is
isotropic for the inverse binary form modulo \(q\).
Integrality of the image puts the input in the
orthogonal of an isotropic vector, its own line.
Thus its binary norm vanishes. This contradicts the
choice of local shell.

It remains to check a dyadic binary isometry of
denominator at most four. Its first row \((r,s)/4\)
satisfies \(4\lambda r^2+s^2=64\lambda\). Besides
\((\pm4,0)\), the Gaussian possibilities \((0,\pm8)\)
give an even first coordinate, and the Eisenstein ones
\((\pm2,\pm12)\) give a nonintegral first coordinate.
So only signs remain.

### A map moving the parameter

Write its last row as \((\alpha,\beta,\gamma)\), with
\((\alpha,\beta)\ne(0,0)\). Let \(n\) be the odd part
of the common denominator of \(M\) in lowest terms and
\(j=\min(b,v_3(\alpha),v_3(\beta))\). We have
\[
        1-\gamma^2=3\alpha^2+\frac{3}{4\lambda}\beta^2,
        \qquad |\gamma|<1,\qquad 3^{2j}\le8n .
\]
Indeed one of \(1\pm\gamma\) vanishes modulo \(3^{2j}\)
when \(j>0\), while its numerator over \(4n\) is nonzero
of absolute value at most \(8n\). For \(j<b\), landing
again at \(R\mid u'\) requires a primitive homogeneous
linear equation in \(x,z\bmod3^{b-j}\). Its line meets
the unit norm in at most two points, by substitution in
the quadratic form. The complete norm curve modulo
\(3^\ell\) has \(4\cdot3^{\ell-1}\) points in the Gaussian
case and \(2\cdot3^\ell\) in the Eisenstein case, by the
count modulo three and lifting. The probability at three
is therefore at most \((3/2)3^{j-b}\), also for \(j=b\).

For \(q^k\parallel n\), multiplying \(M\) by \(q^k\)
over the \(q\)-adic integers gives a primitive row
\(L\) isotropic modulo \(q^k\) for the inverse form.
Integrality forces \(L V=0\bmod q^k\) for the source
vector \(V\). On this plane \(Q_\lambda\) becomes
\(h t^2\) for a unit \(h\), with one free coordinate.
Indeed \(Q_\lambda^{-1}L^\mathsf{T}\), with the form
identified with its matrix, is primitive and in the
radical of the plane. Complete it to a plane basis.
The second vector has unit norm, since modulo \(q\)
a nondegenerate ternary form cannot have a two-dimensional
totally isotropic subspace.

For \(q\nmid A\) this gives at most \(2q^k\) points
on the plane. The full unit-label shell has at least
\((1-2/q)(1-1/q)q^{2k}\) points, by discarding at most
two \(u\bmod q\) and using the binary count. The ratio
is at most \(q^{-k/2}\) for \(q\ge11\) and at most
\(2q^{-k/2}\) for \(q=5,7\).
For \(q\mid A\) there are at most \(q^{k/2}\) roots
of \(h t^2=A\bmod q^k\). At \(A=0\bmod q^k\) there are
\(q^{\lfloor k/2\rfloor}\), while at valuation \(2l<k\)
there are at most \(2q^l\le q^{k/2}\). Odd valuations
below \(k\) give none. The full shell now has at least
\((1-1/q)^2q^{2k}\) points, since only \(u=0\bmod q\)
is lost. The ratio is at most
\((1-1/q)^{-2}q^{-k/2}\).

Multiplying gives the odd-prime bound away from three
\[
         4 P^2 (1+\log_2 A)^2 n^{-1/2}.
\]
Here the \(i\)-th distinct prime divisor of \(A\) is at
least \(i+1\), so the inverse product over these primes
is at most \(1+\omega(A)\le1+\log_2 A\). Combining the
bound at three, \(3^{2j}\le8n\), and at most eight
choices of input signs gives a per-map fraction below
\[
                256 P^2(1+\log_2 A)^2/3^b
                       <2^{-6792100}.
\]
Use \(\log_2(3D)>110730938,\ 1+\log_2 A<2^{29}\)
and the [first-moment bound](quadratic_line_radius_strip_wide_center.md)
\(\log_2 P<24286631\). The union bound proves the claim,
even if the branch is chosen after inspecting all local
coordinates. In particular it bounds how much of this
distribution can be paired if some points are left for
another calculation.

## Checks and price

The [integer replay](quadratic_line_radius_strip_singular_orbits.py)
compared the two orbit reductions, the two positive
norm counts and divisor parity on 2,738 positions.

| Depth | Centers | Odd full | Odd after cut | Changed by cut | Different from depth one |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 227 | 112 | 110 | 110 | 0 |
| 2 | 25 | 14 | 13 | 9 | 8 |
| 3 | 2 | 1 | 0 | 1 | 0 |

There were 2,397 Gaussian and 2,092 Eisenstein orbits,
including 135 and 161 short ones. Before the size cut,
1,595 and 969 orbits respectively had exactly one
retained point. The local checks covered 32 primitive
dyadic rows, 320 projective lines at three, 470 odd-prime
shell counts and 1,198 plane answers across 86 planes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_orbits.py
~~~

Two M4 runs used .16 CPU seconds, .20 wall seconds and
16,547,840 bytes peak RSS. No production powers, cloud,
GPU, training or inference. Visiting a literal covering
list at one streamed bit per entry and 320 GB/s would
take more than \(2^{6792033}\) years. This prices only
such lists. It does not price a succinct rule generating
a map from a representation, a method using global
integral restrictions, or cancellation by a nonlinear
identity. The [direct model](quadratic_line_deep.md)
therefore receives no credited improvement on its
252,934–253,125 modeled T4-years. The separate
[trace certificate](quadratic_line_radius_strip_third.md)
still costs 90.23–101.97 modeled T4-days including
independent replay. A further pairing argument would
need to control the unpaired cases without enumerating
the rational maps or assuming local cover implies an
actual integral representative.
