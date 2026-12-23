# A shared polynomial for a group of coordinate residues

## Protocol · 2026-12-19

Fix the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) and its entire
anchor. In the [earlier lookup](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md)
a supplied \(r=110731000\)-bit low coordinate
led to a predicted high anchor. Instead take
the actual high anchor as input. Try grouping
all completions of an odd residue \(x_0\bmod 2^b\)
with \(b<2k/3\). Construct one integer polynomial
that vanishes on the exact norm points for the
whole group and every mask. Charge every remaining
slot-dependent operation and all empty groups.

Use \(N=A+(M H-S D)/P\) with the two short
integer arguments \(D,H\) of each mask. Treat
them as formal variables as well as the unknown
coordinate increment. Expand the signed dyadic
root and impose divisibility coefficientwise.
Use \(1,x,\ldots,x^n\) and \(y,xy,\ldots,x^{n-1}y\)
times monomials in \(D,H\). Account for all
terms beyond the chosen support before choosing
a lattice. Test the determinant bound in degrees
two through five and price a low-dimensional
menu, including its size in bits. Compare with
one exact reduction for each individual slot.
Test whether the first nonzero translated
coefficient handles specializations where the
whole polynomial becomes zero. Require a nonzero
univariate eliminant of degree at most \(2n\)
at every slot, including those exceptional cases.

For reduced controls use the true rounded grid
and all shifts, both signs of the second coordinate,
gcd, individual records and tag parities. Compare
an exact modular lattice implementation with
direct enumeration of positive coordinates.
Plant points with seeds fixed by the heights,
and include empty neighboring classes. Check
both the ordinary and primitive masks separately.
Test cancellation of a specialization by
multiplying by a vanishing parameter factor.
Omit a carry or a high parameter as a negative
control. Reject any missed or extra point,
any unsound forced zero, any lost specialization
or use of a list of all completed residues as
part of the proposed solver. No fitted ranking,
production-sized lattice or GPU job.

## Replay choices before the first polynomial run

Use the dyadic grid with two denominator primes
67 and 71, \(C=64\), unit numerators, \(k-d=4\),
wheels 3 and 105, and four slots. Set \(b=k-9\),
\(n=2,I=2,J=1,\ q=3b\). Start at \(k=256\)
and check at \(k=320\). Use two planted masks
per panel, one neighboring empty-or-occupied
probe and seed \(104k+W\). Keep a full odd
square root expansion, the physical labels
before dilation, and the fixed-point precision
certificate for each input. If the determinant
margin fails, report it separately. Bound the
number of ordinary roots of the eliminant before
filtering. Compare low-class queries with direct
integer square roots over every permitted \(x\).
Scale the tests by coefficient size, without
a full physical-size run. The physical exponent
search uses the explicit determinant inequality.

## Exact rectangular construction

Let \(k=166096404,\ d=k-2047,\ S=2^{d+1},\
X=2^{2k},\ M=8X\). Keep the wheel, grid,
\(A=A_0+ma\) and \(P\) of the [dyadic draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
For a mask \(e\), use the exact integers
\[
 H_e=\sum_j e_j(P/r_j)b_j,\quad
 D_e=(M H_e-Pm\sum_j e_j\Delta_j)/S,\qquad
 N_e=A+(M H_e-SD_e)/P.
\]
Here \(0\le D_e<2^{4068}\) and
\(0\le H_e<P<2^{2472}\), since the numerator
ratios sum to at most \(24/2048\). The requested
positive points of \(4x^2+3y^2=N_e\) are odd.
Use the unique signed representative \(y=1\bmod4\)
of either physical sign.

Take an odd supplied residue \(x_0\bmod R=2^b\),
represented between 0 and \(R\). Write \(x=x_0+Rt\).
Put \(T_0=A-4x_0^2\), a unit with \(T_0/3=1\bmod8\),
and let \(y_0\) be the dyadic square root of \(T_0/3\)
congruent to one modulo four. A simultaneous analytic
root over all \(t,D,H\in\mathbb Z_2\) is
\[
 \begin{split}
 U&=\frac{-2x_0Rt-R^2t^2+(MH-SD)/(4P)}{T_0},\\
 Y&=y_0\sqrt{1+4U}
   =y_0\left(1+2\sum_{j\ge1}(-1)^{j-1}
           \frac{\binom{2j-2}{j-1}}{j}U^j\right).
 \end{split}                                                  \tag{1}
\]
The integer coefficients in the sum are Catalan
numbers. The four terms of \(U\) have valuations
\(b+1,2b,2k+1,d-1\) respectively. The series
therefore converges coefficientwise and at all
integral arguments, with a finite polynomial left
at any prescribed precision. Its sign is fixed.
At an actual point it agrees with the signed
integer coordinate. Compute \(y_0\bmod2^q\) using
the square congruence one bit higher.

Use the polynomial
\[
 F=\sum c_{pvia} x^p y^v D^i H^a,\qquad
 v=0,1,\quad p+v\le n,\quad 0\le i\le I,\quad0\le a\le J .
\]
The coefficient dimension is \(h=(2n+1)(I+1)(J+1)\).
Require every coefficient of
\(F(x_0+Rt,Y,D,H)\) to vanish modulo \(2^q\).
For a target \(t^s D^u H^z\), the coefficient has
automatic valuation at least
\[
        bs+(d-1)(u-I)_+ +(2k+1)(z-J)_+ .
\]
Indeed each power of \(t\) costs at least \(b\)
and every excess parameter power must come from
the series (1). Here \(v_+=\max(v,0)\).
Subtract this lower bound from \(q\), retaining
only positive terms, and sum over \(s,u,z\ge0\).
Call the result \(C\). The coefficient lattice
has index at most \(2^C\), by the size of the
image of each congruence. Dependence can only
decrease that index.

Scale the integer columns by
\(2^{k(p+v)+4068i+2472a}\). The log base two of
the scale determinant is
\[
       L=k n(n+1)(I+1)(J+1)+h(4068I+2472J)/2 .
\]
A sufficient certificate for a nonzero row of
weighted absolute sum below \(2^q\) is
\[
     4(hq-C-L)-h\big(h-1+2\lceil\log_2 h\rceil\big)>0.        \tag{2}
\]
The LLL length bound at parameter \(3/4\), with exact
half-size reduction, is \(2^{(h-1)/4}\) times the
geometric mean determinant length. Multiply by
\(\sqrt h\) to bound the absolute sum. Exact row
checking is enough even if an implementation uses
different reduction parameters. A full lattice
can be built by adjoining \(2^q\) times the identity
to the rows of the congruence matrix, computing a
row Hermite basis \(B_0\), and taking the dual
\(2^q B_0^{-T}\) before scaling. The divisor
condition is precisely that each row pairing be
a multiple of \(2^q\).

## No exceptional slot is lost

At any genuine point of any mask, the value of
the small row is divisible by \(2^q\), and the
physical bounds on \(x,y,D,H\) make its magnitude
strictly smaller. Thus it vanishes over the integers.
The following extra step treats a conceivable loss
of the entire equation at a special mask.

Translate \(D=D_e+u,\ H=H_e+v\). If the specialization
is identically zero as a polynomial in \(x,y\),
use a nonzero translated coefficient of least total
degree in \(u,v\). Such a coefficient exists by
invertibility of translation over the integers.
It is a Hasse derivative, with no factorial
division in the congruence. In the composed series
the same coefficient is precisely this polynomial
at \(x_0+Rt,Y(t,D_e,H_e)\), since every lower
coefficient vanishes identically. The divisibility
of the composed series survives translation by
integral arguments by (1). For translation order
\(j\) in \(D\) each multiplier obeys
\[
     \binom{i}{j}D_e^{i-j}\le 2^{4068i}
\]
since \(i\le I\le2^{4068}\). Similarly for \(H\)
with \(J\le2^{2472}\). Thus the original height
bound proves vanishing at the real integer point
even for this first nonzero coefficient.

Write the resulting equation as \(A_1(x)+yB_1(x)=0\).
The integer eliminant
\[
               3A_1(x)^2-(N_e-4x^2)B_1(x)^2                 \tag{3}
\]
is nonzero of degree at most \(2n\). The quadratic
in parentheses has simple roots, precluding a
rational function square. Isolate its integral
candidates by exact polynomial root isolation,
as in the [angular construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md).
Check the positive coordinate, original congruence,
norm, sign, specialized equation and gcd. XOR
the correct mask tag once per accepted point,
dropping nonprimitive points only in the primitive
version. This counts the entire requested group
of completions, including empty groups.

## Physical bounds and finite comparison

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.py) checks these menus at
\(q=2nb\). The last column is the integer left
side of (2). A one-bit reduction in \(b\) along
this line fails the stated sufficient bound.

| \(n,I,J\) | Rank | \(b\) | \(q\) | \(C\) | Margin |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2, 11, 1 | 120 | 110,081,097 | 440,324,388 | 28,918,207,190 | 16 |
| 2, 15, 2 | 240 | 106,199,457 | 424,797,828 | 54,107,783,147 | 964 |
| 2, 24, 3 | 500 | 103,841,347 | 415,365,388 | 107,998,524,399 | 2,304 |
| 3, 38, 8 | 2,457 | 99,754,474 | 598,526,844 | 770,766,677,143 | 1,268 |

A second researcher obtained \(L=23,920,715,376\)
and the same index bound at rank 120. At that
rank a single dense array of \(h^2\) entries
stored at \(q\) bits would use 792,583,898,400
bytes, before scaling and workspace. Each initial
residue costs one such reduction and up to
\(2^{24}\) specializations and root tests.
In contrast, fixing a single slot first and
omitting both parameter variables gives rank
\(2n+1\) and \(C=bn(2n+1)\) at \(q=2nb\).
The sufficient precision approaches \(k/2\)
as degree increases, with a separate reduction
for every slot and residue. The common polynomial
saves repeated basis construction. Its large
dimension and the exponential count of residues
prevent an annual acquisition claim.

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.py
~~~

The two miniature heights used rank 30 and
precisions 741 and 933. Twelve reductions covered
48 slots, including eight planted records, four
nonprimitive records and four empty groups.
The signed convention used a negative coordinate
twice. Direct enumeration agreed on every record
and both parity words. Multiplication by
\((D-D_e)^2(H-H_e)\) at every specialization
raised the first live order by three and recovered
the same equation in all 48 cases. Ignoring either
parameter lost every planted hit. Actual weighted
heights had at least 79 spare bits. The computed
log indices lay at least 712 bits below the
conservative bound, prompting the [smaller
construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md). These control
heights used \(b=k-9\) so the integer enumeration
was affordable. The physical threshold is analytic.
