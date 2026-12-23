# A shorter elliptic scalar for the packed axis

The [shared Euler exponent](grid_axis_packed.md) has 340,589,467 bits.
A multiplication on \(y^2=x^3-x\) with a **170,294,733-bit scalar**
gives the same prime product. I found 21 starting abscissas covering all
8,388,608 labels. Two calculations agreed on the assignment at every
position. This step chooses the starting point for each candidate.
The prize-size primality decisions remain open.

On 784 reduced labels the elliptic calculation took **498.89 ms**
versus **100.41 ms** for the power of three on identical groups.
A version predicting the exact final point took 518.04 ms. The extra
work in each step consumed the scalar saving. A degree bound below
explains the difficulty for a polynomial in a variable starting point.
[Replay and parameter checks](grid_axis_elliptic.py)

## Setup and the shared exclusion

Use \(U=2^s,\ s=57185927,\ a=Ft_j,\ Y=Ua,\ n=1+Y^2\), with the
[packed multipliers](grid_axis_packed.md#grid-on-a-single-axis). Put
\[
       h=F t_0 t_{M-1},\qquad m=Uh/2,\qquad E=2m^2 .
\]
The quotient \(h/a=t_{M-1-j}\) is odd. Every prime divisor p of n
is above 151,000,000 and is one modulo four. We first exclude a
proper Gaussian divisor of \(1+iY\) equal to one modulo U.

The replay checked \(\sqrt n<2^{3s-64}\). Apply the
[prefix calculation](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue)
to the linear product \(Ft_j/U\), multiplying by the first powers
of the choices at every level. The minimum and maximum stored
64-bit fractional prefixes were 1,032,567,122,475 and
18,446,741,790,861,714,079. The positive uncertainty is below 24
units in the last place. Thus every \(a/U\) has distance at least
\(2^{-32}\) from an integer.

A putative proper split gives \(1+iY=(1+Ux)(1+Uy)\) for nonzero
Gaussian integers x,y. Since \(|1+Ux|\ge(U-1)|x|\), it forces
\[
 |x+y|\le |xy|+1\le\sqrt n/(U-1)^2+1,\qquad
 x+y\equiv ia\pmod U.
\]
Dividing by U contradicts the distance just proved. Complex
conjugation covers either orientation.

## Choosing 21 starting points

For a prime label n let \(\chi\) denote its quadratic character.
Then \(\chi(-1)=\chi(2)=1,\ \chi(3)=-1\). Every prime up to 300
equal to one modulo four divides F and has character one by
reciprocity. For a prime \(r\equiv3\bmod4\) in \((3,300]\), choose
\(u,v>0\) with \(u+v=r\) and with every prime congruent to three
modulo four occurring to even exponent in each of
\(u/3,v,|u-v|\). Here u is a multiple of three. For example
\(r=23\) gives \(u/v=3/20\).

Assign a label to r only if n is a nonsquare modulo r. The assignment
works without a primality assumption on n. If n is prime then
\[
  (\chi(u),\chi(v),\chi(u-v),\chi(u+v))=(-1,1,1,-1).
\]
Thus for \(x=u/v\) the product \(x(x-1)(x+1)\) is a nonzero square
and there is a point P with this abscissa on the curve.

The first pass built the masks with 11 low and 12 high bits, joining
the two multiplier lists through a table modulo r. Take the mask
covering the most unassigned positions, using the smaller r at a tie.
The first three primes 23, 43 and 47 cover 4,575,608, 1,997,479 and
947,445 positions respectively. The remaining choices in order are
59, 67, 107, 103, 131, 199, 151, 251, 283, 139, 167, 239, 271,
223, 163, 19, 211 and 79. The last covers one position.

The second pass built each squared multiplier list in reverse bit
order by interleaving and applied Euler's criterion at each r. The
original replay checked group sizes. The updated replay packs the
second pass in little-endian bit order and compares all 21 masks
bit for bit with the first pass. All matched. The SHA-256 of
the assigned r values in index order as little-endian unsigned
16-bit integers is
1e2d3395ff7dac480688c199834aa9683a63b38c57d69fa291ef0ddf1ffe7349.

## Predicting the sign at a prime

Write \(T_e=(e,0)\) for \(e=0,1,-1\). At a prime n take \(i=Y\bmod n\)
and let \([i](x,y)=(-x,iy)\). The Frobenius endomorphism is
\([1+iY]\). Indeed the latter has degree n by the Gaussian norm,
and zero differential, so is Frobenius followed by an automorphism.
The automorphisms fixing the identity are the four Gaussian units.
The rational two-torsion rules out both imaginary units, and
\((i,1-i)\) is rational of order four, ruling out minus one since
\(4\mid Y\).

Choose a geometric point R with \(2R=P\), and write \(R=(b,c)\).
Frobenius sends R to \(R+T\) for some two-torsion point T.
The duplication formulas give square roots of x and \(x-1\) as
\[
       z_0=(b^2+1)/(2c),\qquad z_1=(b^2-2b-1)/(2c).
\]
Adding \(T_0\) replaces \((b,c)\) by \((-1/b,c/b^2)\), preserving
the first root and negating the second. Adding \(T_1\) replaces them
by \(((b+1)/(b-1),-2c/(b-1)^2)\) and flips exactly the first root.
The opposite signs of \(\chi(x)\) and \(\chi(x-1)\) therefore give
\(T=T_1\). As \(T=[iY]R=[i][Y/2]P\) and \(h/a\) is odd,
\[
                         [m]P=T_{-1}.
\]

## Converse at every prime divisor

For any prime p dividing n, take a point P over the algebraic closure
with the specified abscissa. Frobenius sends it to \(\pm P\).
Since \(p=1\bmod4\), a Gaussian integer \(\gamma\) of norm p
represents Frobenius. To see this, among the two Gaussian factors
of p take the one with zero differential, then adjust by a Gaussian
unit as above.

Suppose \([m]P\) equals either \(T_{-1}\) or \(T_1\).
Then \(J=[h]P\) has order U, and \([U/2]J,[U/2]iJ\) are the two
independent points \(T_{\pm1}\). Any relation \(bJ+c[i]J=O\)
forces both coefficients divisible by U. Otherwise strip the
largest common power of two less than U and multiply up to the
two-torsion to get a contradiction. Since \([\gamma]J=\pm J\),
we have \(\gamma=\pm1\bmod U\). One of \(\gamma,\bar\gamma\)
divides \(1+iY\), so adjusting its sign gives a divisor one modulo
U. The exclusion forces \(p=n\).

Consequently for each group of assigned positions the gcd of its
label product and the terminal numerator equals its prime product.
Each prime label divides only itself by the original ordinary
[proper-divisor test](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue).
Multiply the group answers to recover the same D for the 24-bit count.

## Arithmetic and cost

The [projective ladder](grid_gaussian_shared.py) uses the starting
abscissa \(u/v\). In differential addition the two squared coordinates
are multiplied by v and u respectively. Their simultaneous vanishing
would force the difference to be the identity or \(T_0\), impossible
for the specified starting ratio. After applying h, the
[common recurrence](grid_gaussian_shared.md#computing-the-common-integer)
for \(2s-3\) steps gives the test for either sign. For a direct check
of the predicted sign, take \(s-2\) ordinary doublings after the
ladder and write the result as \((X:Z)\). The final numerator is
\((X+Z)^2-2Z^2\), whose vanishing means the next double has abscissa
minus one. This follows from
\((X^2+Z^2)^2+4XZ(X^2-Z^2)=(X^2+2XZ-Z^2)^2\).

The controls used the primes one modulo four up to 211 in F, the
16 multipliers with depth four and off value five from the original
Euler replay, and \(80\le s\le128\). Every label exceeded \(U^4\).
Each passed the exact linear distance check. In each row choose the
first eligible r for each position. The 211 resulting groups included
27 prime occurrences. Both terminal calculations and the shared
power of three agreed with FLINT in three runs. The reported medians
include the modular arithmetic and gcd on the same prebuilt groups.
They omit group construction. The signed group products also gave
every expected position through the original decoder. The repeat
medians were 512.87 ms for the elliptic test, 527.89 ms for the signed
test and 102.51 ms for the shared power. The ratio of 5.00 measures
Python elliptic loops and native FLINT powering on these small groups.

The following limit applies to a polynomial in the initial abscissa
over characteristic zero. The preimage of \(T_{-1}\) under \([m]\)
consists of \(m^2\) points, paired by negation, none two-torsion.
A nonzero polynomial vanishing at all these abscissas needs degree
at least \(m^2/2\). Both signs require \(m^2\). Starting with a
degree-one variable, additions and multiplications with binary
product gates therefore need at least **340,589,465** and
**340,589,466** successive multiplication levels respectively.
The Euler exponent \(2m^2\) uses 340,589,466 binary squarings.
The bound leaves open specialized calculations on a fixed rational
seed and direct methods for an aggregate gcd.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_elliptic.py
~~~
