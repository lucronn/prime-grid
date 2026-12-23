# A subgroup on a quartic curve and three successive proof states

## Scope and checks · December 22, 2026

Use the [common witness and grid notation](gfn_discovery_prefix_triples.md#which-trajectories-qualify).
The earlier parabola argument left up to 672 starts with a large
kernel among 01 and 10. Remove these exceptions and also treat 00,
including arbitrarily long preceding runs of zeros. Test the
intermediate statements on small groups. The first checks of the
conic argument motivated a fourth-power extension. In both cases
keep every zero-frequency projection separate, account for singular
fibers, and check examples where dropping a hypothesis fails.

For any prime in that grid, **every strict triple with appended bits
00, 01 or 10** has normalized additive bias below \(2^{-80000}\)
at every nonzero frequency. This result is conditional on the input
being prime. Its consequence is support for every sufficiently large
digit cell among witnesses preserving the terminal proof. The
[simultaneous endpoint argument](gfn_discovery_prefix_ends.md)
also covers 11 outside one central interval. This leaves only 11
starts inside that interval unresolved by these statements.

## A small curve intersection bound

Let p be a prime with \(2^{332000000}<p<2^{333000000}\). Let X
be a multiplicative subgroup of order
\[
       \sqrt p\,2^{-505}< L \le p^{4/5}.
\]
For a plane curve of degree at most four, discard any components
where x or y vanishes identically. Suppose on every remaining
absolutely irreducible component, no \(x^i y^j\) with nonzero
integer vector \((i,j)\) is constant. Then at most
\(4096 L^{7/8}\) points of \(X^2\) lie on the curve.

Work over an algebraic closure on one reduced irreducible component
\(F=0\) of degree \(d\le4\). This also handles a repeated factor in
the original polynomial. Write
\[
 B=\lfloor L^{1/8}\rfloor,\quad A=B^2,\quad h=\lfloor A/20\rfloor,
 \qquad D=xy(F_y\partial_x-F_x\partial_y).
\]
Use an auxiliary polynomial
\[
 \Psi=\sum_{0\le b,c<B} P_{bc}(x)x^{bL}y^{cL},
                  \qquad \deg P_{bc}<A .
\]
There are \(AB^2=A^2\) scalar coefficients. After applying
\(D^j\), each term still has the displayed monomial times a
polynomial of degree at most \(A-1+dj\). This follows by the
product rule and the factors x and y in D. At \(X^2\) the displayed
monomials equal one. Set the sum of the remaining polynomials
equal to zero modulo F for every \(0\le j<h\). The dimension
of restrictions of degree at most t is at most \(d(t+1)\),
by subtracting the dimension of multiples of F. Hence there are
at most \(4h(A+4h)<A^2\) homogeneous conditions. Choose a nonzero
coefficient vector.

### Why the auxiliary polynomial survives on the component

Suppose some such polynomial vanishes identically. Choose a minimal
linearly dependent subset of its nonzero summands, over the constant
field, absorbing nonzero scalar factors into the polynomials.
A single summand is nonzero since x is nonconstant. The subset
has \(n+1\le B^2\) members. The determinants with rows
\(D^j,\ 0\le j<n\), on omitting any one summand are proportional
up to nonzero constants by minimal dependence.

They are nonzero even in this characteristic. At a smooth point
off the axes the tangent D has a nonzero local coefficient. In
any n independent columns, perform constant column operations to
obtain distinct vanishing orders. The orders are at most
\(4(A+2BL)\le12p^{9/10}<p\) by Bézout, since each nonzero linear
combination is represented by a polynomial of degree at most
\(A+2BL\). The leading Wronskian coefficient is a nonzero scalar
times the Vandermonde in these orders. Indeed ordinary local
derivatives give falling factorials and passing to D performs
triangular row operations with nonzero diagonal at the point.

Factor the displayed monomials out of the n columns of each
determinant. The remaining polynomial has degree at most
\(n(A+4n)\le5B^4\). Dividing two determinants with different
omissions now expresses a nonconstant monomial raised to L
as the ratio of two such polynomials times a constant. On the
smooth projective model of F the ratio has pole degree at most
\(40B^4<L\) by Bézout, counting zeros of the denominator and
poles of the numerator. But a nonconstant rational function has
a pole, so its L-th power has pole degree at least L. This is
a contradiction.

### Counting the intersections

At a smooth point in \(X^2\) the first h vanishing derivatives
force multiplicity at least h because \(h<p\) and D is a
nonvanishing tangent there. An irreducible polynomial of degree
less than p has a nonzero partial derivative unless constant.
Bézout with that derivative bounds the number of singular points
by \(d(d-1)\). Thus on each component there are at most
\[
 4(A+2BL)/h+12
 \le 96+336L^{7/8}<512L^{7/8}
\]
points, using \(h\ge A/21,\ B\ge L^{1/8}/2\). Summing over at
most four components proves the stated looser bound.

A multiplicatively dependent component in the torus would be
an irreducible binomial. Indeed take the primitive exponent
vector after extracting roots over the algebraic closure. A
primitive Laurent monomial can be made the first variable by
an invertible integral change of monomials. In ordinary coordinates
the possible equations are \(x^a y^b=c\) or \(x^a=c y^b\)
with positive coprime exponents and nonzero c, or one coordinate
constant. This gives a direct check on the fibers below.

## Additive Fourier estimates

Let P have any nonempty subset of the coordinates
\((x,x^2,x^4)\). Replace x by its square or fourth power and
X by the corresponding image when the smallest retained power
exceeds one. For the applications **each** image exceeds the
stated lower bound on L. Thus the possibilities after reduction
are \(x,\ (x,x^2),\ (x,x^4),\ (x,x^2,x^4)\). For dimension n
write
\[
 S(b)=L^{-1}\sum_{x\in X} e_p(b\cdot P(x)).
\]
All retained frequencies are nonzero. If \(L>p^{4/5}\), use
\(x=t^{(p-1)/L}\) with t uniform on the nonzero field. The
[additive polynomial bound](gfn_discovery_prefix_ends.md#complete-sums-and-digit-cells)
gives at most \((4p^{1/5}\sqrt p+1)/(p-1)\), already below
\(2^{-160001}\). In the remaining cases the following two counts
suffice.

| P | Ordered collisions of sums of n points | Exceptional tuples of n+1 points | Maximum ordinary fiber for n+1 points |
| --- | ---: | ---: | ---: |
| \(x\) | L | L | \(4096L^{7/8}\) |
| \((x,x^2)\) | \(2L^2-L\) | \(2L^2\) | \(4096L^{7/8}\) |
| \((x,x^4)\) | \(4L^2\) | \(L^2\) | \(4096L^{7/8}\) |
| \((x,x^2,x^4)\) | \(8L^3\) | \(5L^3\) | \(8192L^{7/8}\) |

All entries are upper bounds. Collisions include ordered pairs
of tuples. The last two columns count tuples with multiplicity.

### Lines and two-coordinate sums

For one coordinate the fiber \(x+y=s\) with \(s\ne0\) is a line
satisfying the curve condition. At s = 0 there are at most L
ordered pairs.

For two coordinates the sum s of two inputs and the sum of their
squares determine an unordered pair. For fourth powers instead,
\(x^4+(s-x)^4\) is quartic with nonzero leading coefficient, so
there are at most four ordered pairs. For triples with sums
\((s,v)\), eliminate the last input and apply the curve estimate
to
\[
                 x^j+y^j+(s-x-y)^j-v=0,\qquad j=2,4 .
\]
For j = 2 the conic is smooth unless \(s^2=3v\). The exceptional
triples number at most \(2L^2\), by fixing two inputs and solving
the quadratic for the last one. For j = 4 remove all s = 0
triples, at most \(L^2\). The top forms are
\(2(x^2+xy+y^2)\) and \(2(x^2+xy+y^2)^2\). Consequently a
binomial component must be \(y=\omega x\) for a primitive cube
root \(\omega\). For j = 2 this would be a line component of
a smooth conic. For j = 4 its cubic coefficient is
\(-4s(1+\omega)^3\ne0\).

### Four inputs and the missing cubic coordinate

For three inputs let \(e_i\) denote their elementary symmetric
functions. The first and second power sums give \(e_1,e_2\).
The fourth power sum is
\(e_1^4-4e_1^2e_2+2e_2^2+4e_1e_3\). If \(e_1\ne0\) this fixes
the cubic and permits at most six ordered triples. At zero sum
there are at most \(L^2\) initial triples, with at most \(2L\)
partners per triple from the first two power sums. This proves
the sixth-moment collision bound.

For four inputs let the three sums be s, q, r. They determine
\[
 k=e_2=(s^2-q)/2,\qquad
 d=e_4-se_3=(s^4-4s^2k+2k^2-r)/4.
\]
For the first two inputs put \(t=x+y,\ u=xy\). The last pair
has sum \(s-t\) and product \(R=k-u-t(s-t)\), hence at most two
orders. Its necessary equation is
\[
 \begin{aligned}
 0&=uR-s[u(s-t)+tR]-d\\
  &=-u^2+u(t^2+st+k-s^2)-st^3+s^2t^2-skt-d .
 \end{aligned}
\]
Remove tuples with \(s=0\) or \(d+ks^2=0\). The latter expression
equals the product of the four differences \(s-x_i\) by evaluating
the monic root polynomial at s. One of the four triples then sums
to zero. The union costs at most \(5L^3\) tuples.

The top form is \(xy(x^2+xy+y^2)\). Its simple roots leave
only vertical or horizontal lines, \(xy=c\), or \(y=\omega x\)
as possible binomial components. With \(x=c\) the cubic coefficient
in y is \(c-s\), and at c = s the constant value is
\(-s^2 k-d\ne0\). Interchanging x and y gives the other case.
At \(xy=c\) the cubic coefficient in t is \(-s\ne0\).
At \(y=\omega x\) one has \(u=t^2\), reducing the expression
to \(kt^2-skt-d\), which would force \(k=d=0\). This was
excluded. The curve bound and the two orders for the last pair
give the final row of the table.

### Multiplicative averaging and the bit margin

Let Y be the sum of \(n+1\) independent points P. Multiplying
all inputs by the same uniform element of X permutes them,
so with coordinatewise multiplication
\[
                S(b)^{n+1}=\mathbb E_Y S(bY).
\]
The exceptional tuples contribute at most \(5/L\). The ordinary
mass at any Y is at most \(8192L^{7/8}/L^{n+1}\).
The map \(Y\mapsto bY\) is bijective since every retained
frequency is nonzero. Orthogonality gives
\(\sum_r |S(r)|^{2n}\le8p^n/L^n\) by the collision column.
Hölder on the ordinary tuples now gives
\[
 |S(b)|^{n+1}
 \le 5/L + \left(2^{16}p^n/L^{2n+1/8}\right)^{1/(2n)}.
\]
The binary logarithm inside the parentheses is less than
\(16+505(6+1/8)-332000000/16<-20746000\).
Thus in all three dimensions \(|S(b)|<2^{-160001}\).
Multiplying individual coordinates by fixed nonzero constants
merely rescales b.

## Application to the mixed power

Return to \(U=(p-1)/m\), with \(m<2^{500}\). Every strict
exponent e has \(\gcd(e,U)^2<p-1\) by the
[positive remainder argument](gfn_discovery_prefix_triples.md#which-trajectories-qualify).
Its coordinate image has size greater than \(\sqrt p/2^{501}\).
For 00 the three exponents are \(a,2a,4a\). The preceding bound
therefore applies to every nonempty choice of coordinates,
including the singletons.

For 01 or 10 permute the triple to \((x,x^2,z)\), with exponents
\(e,2e,f\) and \(\gcd(e,f)=1\). When \(D=\gcd(e,U)\le2^{75000000}\)
use the [previous bound](gfn_discovery_prefix_triples.md#pair-sums-cut-down-the-large-fourier-coefficients).
For a larger D the parabola estimate suffices whenever the
coefficient on z is zero. Otherwise average over the kernel of
the x projection in the witness subgroup. Its D elements multiply
z by D distinct scalars because e and f are coprime. Apply
Cauchy–Schwarz to the remaining witness average. The factors
depending on x disappear. Expanding the squared inner mean gives
a diagonal \(1/D\), while every off-diagonal term is a nontrivial
single-coordinate average over the full z image. With S now the
original triple average,
\[
 |S|^2\le 1/D+(1-1/D)2^{-160001}<2^{-160000}.
\]
This removes every large-kernel exception for those two types.

The [digit Fourier calculation](gfn_discovery_prefix_triples.md#digit-cells-and-scope)
now holds on all three types. For instance, at 75,000 total
bits in at most two windows per state, every cell satisfying
the clipping condition occurs. Such a rule cannot exclude a job
on the grounds that its cell contradicts the common terminal
constraints alone. This experiment measures neither prime yield
for literal witness three nor differences across prime and
composite inputs.

## Reduced checks and reproduction

The [line and conic checks](gfn_discovery_prefix_conic.py) enumerate
all 28 subgroups for p = 5, 7, 11, 13, 17, 19. They verify the
5,380 parabola fibers and cubed Fourier identities, 336 line
orbits, 3,628 kernel second moments and 959,116 frequencies with
nonzero z coefficient. The largest numerical residual was below
\(5.7\cdot10^{-14}\). Omitting the z membership check overcounted
1,989 fibers. Dropping the diagonal term in the kernel bound
failed 802 times. Applying it at zero z frequency failed in 27
panels. The zero line exceeded the reduced energy estimate
that omitted its exceptional count in 17 groups.

At \(p=7681,\ L=256,\ A=4,\ B=2\) all 16 columns were independent
on the line \(x+y=1\) and three smooth conics. With derivative
orders chosen separately at this reduced scale, the constraints
had rank 13 on the line and 12 on each conic. Direct tangent
expansions verified at least triple vanishing at 12 line hits
and double vanishing at 10, 6 and 13 conic hits. On two
multiplicatively dependent lines the ranks of the columns fell
to 12. At \(p=257,\ L=256\) the sampled line rank fell to four.
Here \(x^{257}+(1-x)y^{256}-1\) vanishes on \(y=1-x\), showing
the need for the characteristic check.

The [quartic checks](gfn_discovery_prefix_quartic.py) use exact
fractions for the production margins. All 34 reduced panels
over p = 5, 7, 11, 13 passed with 38,198 ordered tuples and
22,022 frequencies. Fourteen three-input fibers had more than
six representations. The fourth-power tests counted 9,910
tuples with a zero-sum triple and 2,990 with zero total. The
wrong sign of d failed 31,176 tuple checks. A common shift using
the same power on each coordinate disagreed with the histogram
17,925 times. The component identities also passed for every
parameter tuple over 7 and 13. These small fields test the
algebra and the failure controls. The numerical theorem uses
the large field and size hypotheses above.

Use the [offline Python prefix](gfn_discovery_survival.md#reproduction-and-resources)
with each file, or run the four checks sequentially in one interpreter.

~~~python
import runpy
for suffix in ("triples", "ends", "conic", "quartic"):
    runpy.run_path(f"gfn_discovery_prefix_{suffix}.py", run_name="__main__")
~~~

The combined low-priority M4 replay took 1.21 CPU / 1.26 wall
seconds and 33,964,032 peak resident bytes. No GPU, cloud time,
target powers or reserved labels. The [matched discovery price](gfn_discovery_prefix42.md#result-at-matched-odds)
receives zero credit from these checks.
