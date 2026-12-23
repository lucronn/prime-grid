# Skipping a block of repeated odd primes

## Protocol · 2026-12-19

On the [odd matrix sum](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
normalize the action by the invertible signed scalar at
each level. Test whether the parity transfer for a high
power \(p^a\) is the identity on dyadic addresses before
the stride changes. Predict that the difference from
identity starts at degree \(2^{v_2(a(a+1))-1}\) in the
normalized neighbor sum and that each neighbor sum
lowers binary binomial degree. Test \(a=2^{20}\) as
an alternative to the [forced odd power](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.md).

First check the polynomial orders through 512, then
2048. Verify the dyadic action at \(p=3,11,13,19\)
on short even-center shells and powers through 64.
Then add a single strike prime \(q=7,17\), working on
the **full** local shell and the strike indicator
itself. Compare direct recurrence, repeated squaring
and orbit dependence over the binary field. Test
whether long blocks still act trivially, and include
a nonresidue strike prime as a control. These matrix
checks model a universal transfer on local inputs.
Test the conclusions on actual small integer shells
separately where the sizes permit. Reject any exact
claim on a mismatch. Use only low-priority tiny runs,
without target primes, powers, or GPU use.

## An exact degree cutoff

Let \(p\) be odd away from five, \(p\nmid y\), \(y\)
even. Divide each center-\(p^a y\) coordinate by
\(\widehat p^a\), using the signed scalar and modular
inverses on the tested residues. Keep the original
odd-prime mask separate for the moment.
On functions of the normalized positions write
\[
  D F(v)=\sum_\ell F(M_\ell v/\widehat p)
             \quad\text{over }\mathbb F_2 .
\]
The [matrix multiplication rule](quadratic_line_radius_strip_singular_grid_cmspinoddfold.md)
gives the full normalized operator \(F_a(D)\), where
\[
       F_0=1,\quad F_1=1+z,\quad F_{j+1}=zF_j+F_{j-1}.
\]
Write \(z=t+t^{-1}\). Then \(F_a=\sum_{i=-a}^a t^i\).
In particular, for \(a\ge1\),
\[
 \begin{aligned}
 F_a+1&=t^{-a}(t^a+1)(t^{a+1}+1)/(t+1),\\
 F_a+F_{a-1}&=t^a+t^{-a},\\
 \operatorname{ord}_z(F_a+1)&=2^{v_2(a(a+1))-1},\\
 \operatorname{ord}_z(F_a+F_{a-1})&=2^{v_2(a)}.
 \end{aligned}                                                \tag{1}
\]
These orders follow from \(z=(t+1)^2/t\) and the
multiplicity of one in \(t^a+1\). For \(a\) a power
of two the second polynomial is exactly \(z^a\).

### The sign classes save two bits

Use the physical coordinates \((z_0,x,w)\) of the
[signed lattice](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
and put
\[
 J=\{(i,j,k)\in\mathbb Z_2^3:j=k\bmod2\}.
\]
The shell belongs to \(v_*+4J\) for \(v_*=(1,1,1)\)
at \(y/2\) odd, \((1,5,1)\) otherwise. This follows
from the signs and the norm modulo sixteen.
Every normalized neighbor \(A=M_\ell/\widehat p\)
preserves that coset, and is the identity on \(J/2J\).

For completeness, the [row calculation](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
gives the physical \(x\) row of \(M_\ell\) as
\((2t,b,5s)\) for \(2t^2+b^2+5s^2=p^2\). Here \(t\)
is even by reduction modulo eight. The last row
minus the \(x\) row is four times the last lattice
coordinate of \(M_\ell v\), hence integral in physical
coordinates. Its first coefficient is a multiple of
four since the physical vector \((1,0,0)\) is half
the second basis vector and \(M_\ell=I\bmod2L\).
Thus the first column has \(x,w\) divisible by four.
Its \(z_0\) coordinate is integral by \(M_\ell=I\bmod2L\),
and odd by the norm. The \(z_0,x\) entry is integral
by the same row formula on the adjoint. The \(z_0,w\)
entry is now integral by evaluating at \((1,1,1)\).

Check the basis \((1,0,0),(0,1,1),(0,0,2)\) of \(J\).
The first has the stated congruences. For the second
subtract the first from \((1,1,1)\), whose image has
all entries odd and last difference divisible by four.
The last basis vector has lattice coordinates
\((3/2,-1,1/2)\), so the difference of its final
two physical entries stays two modulo four. Its
entries remain even by integrality. This proves the
identity on \(J/2J\), also after dividing by the odd
scalar. The image of \(v_*\) belongs to \(v_*+4J\)
by normalization and the norm.

In the three coordinates \(u\) of \(J\) after removing
\(v_*\) and dividing by four, each map therefore takes
the form \(u\mapsto u+c+2Tu\) over the two-adic integers.
On the basis of products \(\prod_i\binom{u_i}{j_i}\bmod2\),
a difference between such a pullback and the identity
lowers total degree by at least one. Indeed substitute
in \(\prod_i(1+t_i)^{u_i}\). The translation contributes
constant coefficients, and each additional positive
degree \(l\) from the linear part \(2Tu\) costs at
least \(2l\) powers of the \(t_i\), by squaring in
characteristic two. Equivalently, the coefficient of
\(t_i^{2j}\) in \((1+t_i)^{2(Tu)_i}\) has binomial
degree at most \(j\) by the binomial addition law.
The top term cancels. Since \(p+1\) is even, \(D\)
lowers degree as well.

A signed address modulo \(2^{b+2}\) depends on just
the second coordinate of \(u\) modulo \(2^b\), so
has degree at most \(2^b-1\) by binomial inversion
on these residues. Consequently \(F_a(D)\) acts as
the identity for
\[
                 b\le v_2(a(a+1))-1 .                          \tag{2}
\]
The original address must be divided by \(\widehat p^a\).
For the five selector one may use all shell points
when \(5\nmid y\), since every represented residual
is a nonsquare at five.

### Striking the supplied prime itself

For \(p=3,5\bmod8,\ p\ne5\), the label \(2y^2-x^2\)
has even valuation at \(p\), by removing common
powers from \(x,y\). Multiplication by \(p^2\) leaves
the ordinary bit unchanged: the affected divisor factor
is odd in either case. The part of the output with
\(p\mid x\) therefore has the preceding center's bit
at the correspondingly rescaled address. This uses
the ordinary parity identity, and applies also with
other strikes coprime to \(p\) after normalization.
Thus adding the strike at \(p\) replaces \(F_a(D)\)
by \(F_a(D)+F_{a-1}(D)\) in the answer. With **only**
that strike the output is zero through \(b=v_2(a)\).
At \(a=2^{20}\) this gives an exact block skip through
19 address bits before the strike, and zero through
20 bits with it. If the base already contains \(p\)
use the full valuation in (1). The chosen ordinary
population needs at least 166,490,621 bits and all
preliminary strikes. This cutoff alone does not
increase the modeled discovery probability.

## One further strike

For each \(q=7,11,17\) different from \(p\), use
the full local shell \(2z_0^2+x^2+5w^2=2\bmod q\)
with the center scaled to one, assuming \(q\nmid y\).
Take \(f=[2-x^2\ne0\bmod q]\). Compute the first
binary dependence of \(f,Df,D^2f,\ldots\) by exact
elimination. In the table a hexadecimal integer packs
the annihilator with bit \(j\) at degree \(j\).
The two counts show where \(F_a(D)f\) differs from
\(f\), and where the additional \(p\)-strike polynomial
is nonzero. They concern the full local shell with no
further dyadic restriction. The two counts in each
cell use the same mask.

| \(p\) | \(q\) | Minimal polynomial on \(f\) | \(a=2^{20}\) | \(a=1150000\) |
|---:|---:|---:|---:|---:|
| 3 | 7 | 28 | 20, 12 | 20, 12 |
| 11 | 7 | c | 24, 24 | 24, 24 |
| 13 | 7 | a | 24, 24 | 24, 24 |
| 19 | 7 | 8 | 0, 0 | 0, 0 |
| 3 | 17 | 38d6000 | 120, 108 | 124, 132 |
| 11 | 17 | ae000 | 120, 152 | 128, 136 |
| 13 | 17 | ec80 | 128, 96 | 104, 104 |
| 19 | 17 | 3388 | 128, 120 | 128, 96 |

At the inert control \(q=11\), the indicator is
constant, the annihilator is \(z\), and all counts
vanish. With \(p=19,\ q=7\) it is \(z^3\).
On the span generated by the local indicator, \(D^3\)
then vanishes. The same conclusion with a dyadic
address needs care: different prime branches act on
the dyadic and local coordinates together, and the
span of the indicator under the sum need not be
invariant under each branch. The other seven active
cases already disprove a universal identity or zero
on local states. These are small-prime controls.
Neither the supplied prime 1,048,589 nor the whole
physical mask has been tested in this model.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddskip.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddskip.py)
verified both orders through 2,048, direct and doubled
polynomial evaluation through 64 on every local module,
and 276 actual integer-shell strike comparisons.
At dyadic modulus sixteen each orbit from the first
lattice basis vector had 32 points. The indicator
vector for all signed residues was killed by powers
4, 2, 2, 2 for the four primes respectively. The
integer-shell run and separate dyadic replay used
**.25 M4 CPU seconds**, .28 summed wall, peak RSS
19,628,032 bytes. No large powers, accelerator or
production sieve.
