# The norm-one group and a local orientation for the signed shell

## Protocol · 2026-12-19

On one [fixed signed grid](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md),
parameterize the relative norm fiber at \(m=2^l\).
Use generators independent of the target. Determine the
action of the six rotations and conjugation before parity,
and the subgroup giving the [eight prefixes with equal
tangent](quadratic_line_radius_strip_singular_grid_cmspinoddeisfiber.md).
Test whether a single low residue or modular character
can recover one copy of every twelve-element orbit.
Distinguish identities on the full integer hits from
identities on all possible low tuples. This is a paper
calculation.

## A local test retaining exactly one copy

Use \(R=\mathbb Z[\pi]\), \(\pi=\sqrt2,\ \epsilon=1+\pi\),
\(\mathcal O=R[\omega]\), \(\omega^2+\omega+1=0\).
Write \(\delta=1+2\omega=\sqrt{-3}\). Bar fixes \(R\)
and interchanges \(\omega,\omega^2\). Write
\(Q(r)=r\bar r\). The [orientation and ideal calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
gives twelve integral tuples per contribution, acted on
by \(\mu_6=\{\pm1,\pm\omega,\pm\omega^2\}\) and bar.
Their common relative norm is
\[
             \alpha=\epsilon(x+\pi y),\qquad
                    x=1\bmod4,\qquad y=0\bmod2 .
\]
All grid positions agree on the low norm under consideration.
Every such target satisfies \(\alpha=\epsilon\bmod\pi^3\).

For \(l\ge2\), take the fixed tuple
\[
 r_*=1+(2+\pi)\omega=(1,1,0,1),\qquad
 Q(r_*)=5+3\pi=\epsilon\bmod\pi^3 .
\]
The coefficient tuple denotes \(a+b\omega+\epsilon(c+d\omega)\).
Exactly one of the twelve orientations obeys
\[
                       r=r_*\bmod\pi^3.                       \tag{1}
\]
In scalar coordinates the test is
\[
   a+c=1\bmod4,\quad b+d=2\bmod4,\quad
   c=0\bmod2,\quad d=1\bmod2 .
\]
These use only the first two ordinary bits. They specify
a single representative even when the height and signed
address are unknown above the low target. This orientation
can be applied before enumerating prefixes, or after the
[exact lift check](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md)
when emitting a contribution.

### The group at the ramified prime

Use \(\nu_\pi(\pi)=1\), so \(2=\pi^2\). The residue
field of \(R\) at \(\pi\) is \(\mathbb F_2\), and that
of \(\mathcal O\) is \(\mathbb F_4\) by irreducibility
of the polynomial of \(\omega\). Write \(H(j)\) for the
relative norm-one group modulo \(\pi^j\). For \(j\ge1\),
\[
              |H(j)|=3\cdot2^{j-1}.
\]
Indeed every nonzero residue modulo \(\pi\) has norm
one. At each further bit the four multipliers \(1+\pi^j t\),
with \(t\bmod\pi\) arbitrary, change the norm by the bit
\(\operatorname{Tr}_{\mathbb F_4/\mathbb F_2}(t)\).
Exactly two match the next bit, proving the count and
surjectivity of reduction. The fixed-target fiber is a
torsor for \(H_l=H(2l)\) of size \(3m^2/2\).

One may lift \(r_*\) to a base \(r_0\) of the target
through any required precision. Starting at \(j=3\),
multiply by \(1+\pi^j\omega\) precisely when the next
norm bit disagrees, since \(\omega+\bar\omega=-1\).
This makes the choices compatible under reduction.
Only this base needs the target. The following three
units are independent of it:
\[
        g=\bar r_*/r_*,\qquad U=-g^2,\qquad
        V=(1+4\omega)/(1+4\bar\omega).
\]
All denominators are units at \(\pi\). The depth of a
unit \(h\) here means \(\nu_\pi(h-1)\).

The depth of \(g\) is one, since \(2+\pi=\pi\epsilon\).
Write \(g=1+\pi u\), with \(u=1\bmod\pi\) from the
displayed formula for \(r_*\). Then \(1+u^2=0\bmod\pi^2\).
We have \(\nu_\pi(g^2-1)=2\) and
\[
                g^2+1=2(1+\pi u+u^2)
\]
has valuation exactly three. Thus \(U\) has depth three,
and \(V\) has depth four from the difference of its
numerator and denominator. At depth \(j\ge3\) squaring
adds two since \(h+1\) has valuation two. An odd power
preserves depth. The powers of \(U\) have odd finite
depths starting at three, those of \(V\) even finite
depths starting at four.

Consequently the subgroup \(P_l\) reducing to one
modulo \(\pi^3\) is precisely
\[
        P_l=\langle U\rangle\times\langle V\rangle
             \simeq C_{2^{l-1}}\times C_{2^{l-2}} .            \tag{2}
\]
Indeed the two cyclic groups intersect trivially by
their different depths, and the product of their orders
equals \(|H_l|/|H(3)|\). Here \(C_n\) is cyclic of order
\(n\). The value \(l=2\) allows a trivial second factor.

Modulo \(\pi^3\), \(g^2=-1\ne1\). Together with \(\omega\)
it generates \(H(3)\simeq C_4\times C_3\simeq C_{12}\).
For the full group, \(g\) has order \(2^l\) since
\(g^4=U^2\) and its image already has order four.
The decomposition
\[
 H_l=\langle\omega\rangle\times\langle g\rangle
                   \times\langle-1\rangle\times\langle V\rangle
       \simeq C_3\times C_{2^l}\times C_2\times C_{2^{l-2}} \tag{3}
\]
follows because the generators contain \(U\), cover the
quotient and have the correct product of orders.

### Dividing out the twelve orientations

Write \(r=r_0 h\), \(h\in H_l\). Rotation multiplies \(h\)
by an element of \(\mu_6\). Conjugation sends it to
\[
             h\longmapsto(\bar r_0/r_0)h^{-1},\qquad
                    \bar r_0/r_0=g\bmod\pi^3 .
\]
In \(H(3)\simeq C_{12}\) take additive coordinates
\(g\mapsto3,\ \omega\mapsto4\), so \(-1\mapsto6\).
The six rotations give the six even translations, and
conjugation sends the coordinate \(j\) to \(3-j\).
The two sets have opposite parity, so every orbit maps
bijectively onto all twelve residues. This proves (1)
for both residues and integral tuples. In particular the
canonical low prefixes on one grid are exactly
\[
            r_0 U^a V^b,\qquad
           a\bmod 2^{l-1},\quad b\bmod2^{l-2}.                 \tag{4}
\]
The choice is local, with no positive-sign comparison
or ordering of long integers. At \(l=1\) opposite signs
are indistinguishable, so that precision cannot make
a unique choice among all twelve.

## A single character for parity

An ordinary multiplicative character with values in a
field of characteristic two sends \(-1\) to one. Its
sum over the orbit is zero from opposite pairs. The
same cancellation holds for an additive character of
the residue group into a characteristic-two field's
multiplicative group.

A ring with a nilpotent element allows one character
to retain the normalized parity. Use the coordinate
\(j\) above modulo four, writing
\[
          \chi(h)=(1+Z)^{j(h)}
                     \quad\text{in }(\mathbb F_2[Z]/Z^4)^\times .
\]
This is multiplicative since \((1+Z)^4=1\). Every orbit
has three of each exponent \(0,1,2,3\). Hence
\[
                  \sum_{\text{orbit}}\chi(h)
                     =3\sum_{j=0}^3(1+Z)^j=Z^3.              \tag{5}
\]
Changing the torsor base multiplies (5) by a power of
\(1+Z\), fixing \(Z^3\). The coefficient of \(Z^3\)
counts one contribution modulo two independently of
that choice. The same parity results from retaining
the three tuples with \(r^3=r_*^3\bmod\pi^3\), which
selects the class zero modulo four in place of class
three. Equation (1) is preferable
when each integer contribution must be emitted once.

There is also a direct formula on the four tuple
coordinates. Weight a tuple by the product of bit one
of \(a\) and bit zero of \(d\), with bits counted from
zero. This weight is
\[
                        \binom a2 d\bmod2 .                  \tag{6}
\]
In a sign pair the two bit-one values of \(a,-a\)
sum to bit zero of \(a\), and the parity of \(d\)
is unchanged. The six sign pairs realize the six
ordered pairs of distinct nonzero binary vectors
\((a,b),(c,d)\) exactly once. Indeed \(x\) odd and
\(y\) even force this condition, and rotations and bar
act on the three nonzero field elements by multiplication
and inversion. Of these ordered pairs exactly three
have \(a=d=1\bmod2\). Thus (6) sums to one per orbit.

In the ring \(\mathbb F_2[X,Y]/(X^3,Y^2)\), the single
additive character
\[
                     (1+X)^a(1+Y)^d
\]
sums to \(X^2Y\) on every orbit. All lower terms cancel
on signs except possibly \(X^2\), which occurs on four
of the six sign pairs. This also proves (6) for negative
coordinates by taking exponents modulo four and two.
The parity identities assume that the included integral
tuples are closed under all orientations. They apply
to a slot weight depending only on the common \(x,y\).
A partial list of individually recovered orientations
requires a separate error bound.

## What the tangent quotient removes

For \(l\ge3\), two prefixes lie in the same tangent
module exactly when their ratio in \(H_l\) is real.
This follows from the [relative trace formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisfiber.md)
\(\Lambda_r/m\mathcal O=\delta r(R/mR)\).
The subgroup of real elements is \(H_l[2]\), the elements
of order dividing two. Indeed \(\bar h=h^{-1}\), and
in \(a+b\omega\) the difference from the conjugate is
\(b\delta\) with \(\delta\) a unit. The subgroup consists
of
\[
        \{\pm1+2^{l-1}z:z\in R/2R\}
          =\langle-1,U^{2^{l-2}},V^{2^{l-3}}\rangle .
\]
The first equality with all square roots follows by
the valuations of \(h-1,h+1\), differing by two as
ring elements. The second follows from (2), (3) and
the additional independent whole sign. It has order
eight, four of which belong to \(P_l\).

On the full prefix set there are \(3m^2/16\) tangent
modules. Two canonical prefixes from (4) agree on a
module precisely when their exponents agree modulo
\(2^{l-2}\) and \(2^{l-3}\), respectively. The resulting
number of modules after orientation is
\[
                   2^{2l-5}=m^2/32 .
\]
Each has four canonical prefixes. This is also the
count obtained by transporting the full modules by
the six rotations and conjugation, with the common
sign already identified. In fact the image of
\(H_l[2]\) in \(H(3)\) is just the two signs. A rotation
or conjugation transporting one canonical module to
another must therefore act by a sign on the canonical
residues. The conjugating coset has odd coordinate
and cannot do this. The remaining signs already fix
the module.

## The exact parity recursion and a limited obstruction

Choose compatible low bases \(r_0\) across precisions.
On the fixed grid let \(f_l(a,b)\in\mathbb F_2\) be
the parity of **integral** contributions with canonical
prefix (4), after the full norm, address and selection
checks. For \(l\ge3\), reduction to \(l-1\) groups
the four children of each parent by
\[
 f_{l-1}(a,b)=
   \sum_{i,j\in\{0,1\}}
      f_l(a+i2^{l-2},\,b+j2^{l-3}).                          \tag{7}
\]
These four children have equal tangent module, but
can have different affine origins. Equation (7) is a
partition of the actual validated hits. Counting all
formal children would give even parity at every parent.

A binary translation-invariant linear model containing
the entire table \(f_l\) on a grid with odd total
parity must have dimension \(2^{2l-3}\). Identify the
table with an element of
\[
 \mathbb F_2[P_l]\simeq
    \mathbb F_2[X,Y]/\big((X+1)^{2^{l-1}},
                          (Y+1)^{2^{l-2}}\big).
\]
An odd total is value one at \(X=Y=1\). The difference
from one lies in the nilpotent ideal \((X+1,Y+1)\), so
the element is invertible by a finite geometric sum.
Multiplication by it sends the group basis to all of
its translates, proving linear independence. For a
single prime slot the normalized table has just one
nonzero entry, an immediate example. The argument
concerns exact linear models of the complete table.
It leaves open a direct calculation of its one parity.

At \(l=49966882\), there are \(2^{99933761}\) canonical
prefixes and \(2^{99933759}\) oriented tangent modules.
A scan at one operation per module cannot fit the
[grid budgets](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md).
The local orientation and character identities give no
measured production cost for acquiring a grid.
