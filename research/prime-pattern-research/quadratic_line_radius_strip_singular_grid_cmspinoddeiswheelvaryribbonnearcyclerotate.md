# Many dyadic directions from one scaled quartic

## Question · 2026-12-19

Use the [rank-eight construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md)
on the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Can rational norm-one rotations move a supplied key while
preserving both the dyadic equations and the real height?
There are two separate gains to test. A common denominator
can share the entire mask phase and quartic. A different
denominator for each rotation can still share the original
reduction, with a fresh scaled test. The latter has a
coverage bound even with arbitrary rational normalization
of the transported coefficients.

The explicit common-denominator construction below divides
the full set of odd keys into groups of 256 without any
overlap. It is an exact grouping, with no model for the rate
of passing the larger centered interval. The necessary full
scan still exceeds the available budget.

## The real and dyadic action

Write \(w^2=-3,\ z=2x+yw,\ 4x^2+3y^2=N\) with \(x>0\)
odd and \(y\) signed to be one modulo four. Put
\(b=103811592,\ q=4b,\ k=166096404\). A rotation of our
chart has the form
\[
 \rho=(a+4cw)/d,\qquad a^2+48c^2=d^2,\qquad
           d>0\text{ odd},\quad a=d\bmod4 .
\]
The action on the scaled coordinates is
\[
    Z=d\rho z=2X+Yw,\qquad X=ax-6cy,\quad Y=8cx+ay.          \tag{1}
\]
Thus \(X/d\) stays odd and \(Y/d=1\bmod4\), where
division here is dyadic. Both coordinates may have either
real sign. On the real ellipse \(4X^2+3Y^2=d^2N\)
we have \(|X|<d2^{k-1},\ |Y|<d2^k\).

These conditions on a rational rotation are necessary to
preserve the chart. In reduced integral coordinates
\((a+c'w)/d\), an even \(d\) forces \(a,c'\) both odd
and the real numerator \(2ax-3c'y\) odd. For odd \(d\)
the norm equation and integrality of the real coordinate
force \(a\) odd and \(c'\) even. Oddness of the new
\(x\) forces \(4\mid c'\), then the sign of the new
\(y\) forces the stated real congruence. Reflections
can be treated by the change \(x\mapsto-x\) before
the rotation, at most doubling any upper bound below.

For the action on \(x\bmod2^b\), use the unique root
\(y=1\bmod4\) of \(3y^2=-1-4x^2\bmod2^{b+3}\)
modulo \(2^{b+2}\). This is common to every mask and
anchor at this precision. The action is a permutation
since the inverse rotation preserves the same chart.
For \(\rho\ne1\), letting \(c'=4c\), the identity
\((a/d-1)(a/d+1)=-3(c'/d)^2\) gives
\[
  \nu_2(a/d-1)=2\nu_2(c')-1,\qquad
  \nu_2(X/d-x)=\nu_2(c')-1 .                                \tag{2}
\]
The second equality follows from (1) since \(y\) is odd.
Two rotations yield the same key precisely when their
ratio acts trivially at the precision in (2).

For coprime \(u,v\) of opposite parity and \(3\nmid u\)
put \(\pi=u+vw\) and define
\[
     g(\pi)=\epsilon\pi/\bar\pi,\qquad
     \epsilon=1\ (u\text{ odd}),\quad
     \epsilon=-1\ (u\text{ even}).
\]
Its real part is one modulo four and its imaginary
coefficient is \(2\epsilon uv/(u^2+3v^2)\).
Its displacement valuation is \(\nu_2(uv)\). Squaring
raises that valuation by one because the real part
is odd.

## One phase and one quartic for a common denominator

Let \(d\) be any odd product of split primes in the wheel,
with arbitrary multiplicities. Then \((d,N)=1\) for
every mask. Consider all rotations of the displayed chart
with \(d\rho\) integral, including those of reduced
denominator dividing \(d\). Supply a key \(x_0\bmod2^b\).
The original keys being tested are exactly its inverse
images under the chosen rotations. The dyadic key condition
on a scaled pair is
\[
                 X=d x_0\bmod2^b,\qquad Y=d\bmod4.          \tag{3}
\]

For one actual mask use the live coefficients
\(\alpha,\beta,\gamma,\delta\) from the compact construction,
including its Hasse correction at a zero specialization.
Write \(F=\alpha x+\beta x^2+\gamma y+\delta xy\),
\(J\) for its dyadic constant, and \(L\) for its
weighted height bound. In the dyadic ring, the rotated
pair \((X/d,Y/d)\) has norm \(N\) and satisfies the same
root branch. The positive-order identity holds for every
dyadic integral parameter \(t=(X/d-x_0)/2^b\), since
the convergent substituted series is constant modulo
\(2^q\). Therefore
\[
 \begin{split}
    J_d&=\operatorname{center}_{2^q}(d^2J),\\
    d\alpha X+\beta X^2+d\gamma Y+\delta XY&=J_d,\qquad
                         |J_d|\le d^2L                     \tag{4}
 \end{split}
\]
whenever \(d^2L<2^{q-1}\). Both the congruence and the
real-height test use the original \(N\) in the construction
of \(J\). Centering must follow multiplication by \(d^2\).
An original phase outside the unscaled threshold may now
pass.

One polynomial for the whole set of rotations is
\[
  3(d\alpha X+\beta X^2-J_d)^2
               -(d^2N-4X^2)(d\gamma+\delta X)^2=0 .         \tag{5}
\]
It is nonzero by the same argument as for the compact
quartic. Recover all integral roots, and use both possible
signs of the square root if the linear coefficient of
\(Y\) vanishes. Test the norm, (3), and (4) exactly.
The six phase coefficients can be multiplied by \(d^2\)
modulo \(2^q\) **before** the guard-bit truncation in the
compact paper. This keeps its 2,331-tick outward error
and uses the enlarged threshold.

## Peeling the known multiplier

Work in the Eisenstein integers
\(\mathcal O=\mathbb Z[(1+w)/2]\). Each odd split prime
\(p\) has a generator \(\pi_p\in\mathbb Z[w]\) of norm
\(p\), since the ring has class number one and a unit
can normalize a generator to one modulo two in
\(\mathcal O\). Exactly the two signs preserve that
normalization. The two integer coefficients of \(\pi_p\)
then have opposite parity. The square has odd real
part and imaginary coefficient divisible by four.

For \(p^e\Vert d\), the two ideal exponents of \(Z\)
above \(p\) add up to **exactly \(2e\)**, since
\(Z\bar Z=d^2N\) and \(p\nmid N\). If the exponent
at \(\pi_p\) is \(i\), take the factor
\(\pi_p^i\bar\pi_p^{\,2e-i}\). This is a power of
\(p\) times an even power of one of the generators.
Multiply these factors over all \(p\mid d\). The
product has odd real part, imaginary coefficient
divisible by four, and norm \(d^2\). Choose its unique
sign \(A\) with real part \(d\bmod4\). Then
\(\rho=A/d\) has precisely the required chart.
There is no other chart-preserving choice of unit:
non-sign units change the nonzero residue one modulo
two in \(\mathcal O\).

Divide \(Z\) by \(A\) exactly to recover \(z\).
All required prime powers are known from \(d\).
The exponents are obtained by up to \(2e\) successive
exact divisibility steps at each \(p\), with a final
check if needed. The quotient lies in \(\mathbb Z[w]\)
since the division has odd denominator and the only
possible denominator in \(\mathcal O\) is two.
Verify \(x>0,\ y=1\bmod4\), the original norm and
tag, and membership in the chosen rotation subset.
Test \(\gcd(x,|y|)=1\) **after** division for primitive
parity. A rational factor \(p^{\min(i,2e-i)}\) of \(A\)
can make a primitive input look imprimitive at the
scaled level. This proof covers repeated wheel factors
in the multiplier. It also proves uniqueness of the
rotation for a recovered scaled point.

## An explicit disjoint scan

Use \(g(1+2w)\) with exponent zero or one. Independently
use each of the following seven rotations with exponent
minus one or plus one.

| \(\pi\) in \(g(\pi)\) | Norm | \(\nu_2(uv)\) |
|---|---:|---:|
| \(2+w\) | 7 | 1 |
| \(4+w\) | 19 | 2 |
| \(8+w\) | 67 | 3 |
| \(16+5w\) | 331 | 4 |
| \(32+3w\) | 1051 | 5 |
| \(64+3w\) | \(4123=7\cdot19\cdot31\) | 6 |
| \(128+5w\) | \(16459=109\cdot151\) | 7 |

Take \(d\) equal to the product of these norms times
13. The listed prime divisors are all split wheel
primes, as can be checked by trial division through
32 and reduction modulo three. In particular \(7,19\)
occur twice. The eight factors, starting with 13, have
base-two logarithms bounded above by
\(4,3,4.5,6.25,8.5,10.25,12.25,14.25\), summing to
63. All denominators divide this common \(d<2^{63}\).

The first switch has displacement valuation one.
Each of the other switches takes a ratio equal to
the square or inverse square of the listed rotation,
so has successive valuations two through eight.
For any two distinct products the earliest different
switch fixes the valuation of the ratio displacement:
higher switches leave that bit alone. By (2), for
**each** odd input the 256 images are every odd
residue modulo 512 exactly once. This statement holds
for the inverse products as well.

Consequently it suffices to use the source keys
\(x_0=1\bmod512\), of which there are \(2^{b-9}\).
Every original positive record rotates to exactly one
of these source keys under exactly one allowed product.
The same statement for all odd residues at precision
\(b\) makes the partition disjoint before seeing the
labels. One may tabulate the product taking each low
input to one, then compare the recovered \(A\) to the
prescribed product times \(d\). This avoids counting
any of the other norm-\(d^2\) multipliers in (5).

## Larger sets and their price

For \(d=\prod p^e\) over split primes the whole chart
set has \(\prod(2e+1)\) rotations by the ideal choices.
All give distinct keys at the physical precision for
\(d\le2^{64}\): the ratio of two distinct rotations has
denominator dividing \(d^2\), nonzero imaginary numerator
of absolute value at most \(d^2/\sqrt3\), and thus cannot
have displacement valuation \(b\). A real ratio would
be one by the chart condition. For example the eleven
primes \(7,13,19,31,37,43,61,67,73,79,97\) give
\(d<2^{63}\) and \(3^{11}=177147\) distinct keys per
source. This cardinality alone does not prove a disjoint
complete scan. A sufficient test is surjectivity of the
rotations at a smaller power-of-two quotient. Choose
one representative taking each low input to one, retain
only those representatives during inversion, and restrict
the sources to that quotient class.

For any \(d\le2^{64}\) the count is below \(2^{21}\).
Indeed for \(p\ge81\), \(2e+1\le3^e\le p^{e/4}\).
For the ten split primes below 81 the maximum of
\((2e+1)p^{-e/4}\) is at \(e=1\) except for seven
where it is at two. Their product of maxima is
less than \(2^5\): the sum of the floors of the
base-two prime logarithms is at least 46 and the
extra factor at seven is \(5/(3\cdot7^{1/4})<1.1\).
The same upper bound applies when inert or ramified
primes enter a common denominator, since they supply
no orientation choices.

The [compact height bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md) gives
\(L\le2^{q-130.25}\), sufficient for all these
denominators. At \(d<2^{63}\) the interval half-width
is below \(2^{-4.25}\) of a turn. The previous tiny
interval cannot be retained for free. The exact
256-way scan still has \(2^{103811583}\) reductions,
each with 50,331,321 short additions and 16,777,216
interval tests using the existing cube routine, plus
all surviving quartics, multiplier removal and verification.
The construction establishes no particular number of
surviving masks. It gives no measured hardware gain.

## Different denominators and integral cancellations

For a varying denominator the same source can still
supply (4), now with a different scale at each test.
Reduced rotations of denominator at most \(H\) number
\(O(H)\), and more explicitly at most \(8H\) for \(H\ge1\).
Indeed a nonidentity chart rotation has a unique
parameter \(v/u\) with \(u>0\) odd, \(v\) even,
\((u,v)=1\), from \((4c/d)/(1+a/d)\).
Then \(\rho=(u+vw)/(u-vw)\). Its denominator is
\((u^2+3v^2)/g\), \(g=1\) or 3, by coprimality.
Thus \(u\le\sqrt{3H},\ |v|\le\sqrt H\), including
the identity as \(v=0,u=1\). Conversely the rectangle
\(1\le u\le\sqrt H/2,\ 1\le v\le\sqrt H/4\)
with the indicated parities has a positive asymptotic
fraction of coprime pairs: the union bound for common
odd divisors uses \(\sum_{n\ge3}n^{-2}<1/2\) and
\(O(\sqrt H\log H)\) endpoint errors. It gives
\(\gg H\) rotations as \(H\) increases. Two parameters
give the same dyadic key iff \(2^b\mid vu'-v'u\)
by the group law and (2). This excludes collisions
in the displayed upper rectangle when
\(2\sqrt3H<2^b\). Hence ordinary denominator clearing
can reach order \(2^{64}\) keys at this height, with
a separate test at each distinct denominator.
At width two the guaranteed spare bits increase by two
per additional supplied bit by the compact determinant.
This doubles the sufficient denominator cap as the
number of keys doubles.

Even allowing arbitrary rational rescaling and removal
of common content, there is a limit to transporting
one **direction** of the coefficient vector. In each
\(D\)-block use
\[
            z_1=2\gamma+\alpha w,\qquad z_2=2\delta+\beta w.
\]
Substitution of (1) divided by \(d\) into \(F\),
followed by \(y^2=(N-4x^2)/3\), gives the nonconstant
blocks \(\rho z_1,\rho^2 z_2\). Explicitly, in the
numerator at scale \(d^2\) the four coefficients are
\[
 \begin{split}
   \alpha'&=d(a\alpha+8c\gamma),&
   \gamma'&=d(a\gamma-6c\alpha),\\
   \beta'&=(a^2-48c^2)\beta+16ac\delta,&
   \delta'&=(a^2-48c^2)\delta-12ac\beta .
 \end{split}
\]
The constant removed is
\(N(12c^2\beta-2ac\delta)\). This term changes the
centered phase and must be restored if using reduced
blocks directly. Multiplying every coefficient by
one common rational scalar is allowed in the following
upper bound. Only integral output vectors meeting the
compact positive-order tests and height \(<2^{4b-1}\)
are counted.

If a quadratic block is nonzero, use that same block
throughout the orbit. Its complex magnitude is less
than \(U=2^{4b-2k}\) by height. Put \(\eta=2\).
For a purely linear vector take the first nonzero
\(D\)-block. The compact second and first rows force
\(2^{2b-1}\mid\gamma,\ 2^{2b+1}\mid\alpha\) since
the second square-root coefficient has valuation one
and the first has valuation two. This is the first
live block, so corrections from preceding blocks
vanish. Divide the linear block by \(2^{2b-1}\).
Its magnitude is then less than \(U=2^{2b-k+1}\).
Here put \(\eta=1\).

For a nonzero block \(z\), let \(n_p\) be its difference
of ideal valuations at the two primes above a split
rational prime \(p\), with a fixed ordering. A rational
scalar does not change \(n_p\), and a norm-one rotation
changes it by a multiple of \(2\eta\). The vector of
these differences determines the applied rotation
uniquely in our chart: the ratio of two possibilities
would have trivial ideal valuations everywhere, hence
be a unit, and only one unit is in this chart. Inert
and ramified primes automatically have zero rotation
valuation.

For each split \(p\) denote the smallest absolute
representative of its required difference modulo
\(2\eta\) by \(r_p\), and put \(D_0=\prod p^{r_p}\).
If the difference class is zero its possibilities
are \(0,\pm2\eta,\pm4\eta,\ldots\). Otherwise split
the possibilities by sign. For either sign the
absolute values start at least at \(r_p\) and
increase by \(2\eta\). Thus for some integer \(D_1\)
supported on split primes,
\[
        D_0D_1^{2\eta}\le \prod p^{|n_p|}
                       \le |z|^2<U^2 .
\]
At fixed \(D_1\) there are at most
\(2^{\omega(D_0)}2^{\omega(D_1)}\) choices.
The sum of \(2^{\omega(n)}\) over split-supported
\(n\le Y\) is at most \(5Y\) for \(Y\ge1\).
Each summand is bounded by the number of ideals
of norm \(n\), and every ideal has six generators.
In the coordinates \(a+b(1+w)/2\) the norm is
\(a^2+ab+b^2\ge(a^2+b^2)/2\), giving the bound by
an enclosing square. Finally
\(2^{\omega(D_0)}D_0^{-1/(2\eta)}<2\), since only
7 and 13 among the split primes are below 16.
The total number of rotations of a single projective
direction is therefore below
\[
                      10U^{1/\eta}<2^{2b-k+6}.             \tag{6}
\]
At the stated precision this leaves more than
\(2^{62284805}\) starting directions for a full cover.

A second bound allows changing the auxiliary at a fixed
source. For two short endpoints of a transport with
reduced rotation denominator \(d\),
\[
           d^{2\eta}=\prod p^{|n'_p-n_p|}
                    \le |z|^2|z'|^2<U^4 .
\]
Indeed a reduced norm-one denominator has only split
primes, and a prime to exponent \(e\) contributes
opposite valuations \(e,-e\). It follows that
\(d\le2^{4b-2k+2}\). Every source key, independently
of the anchor information used to choose its vector,
can therefore reach at most \(8\cdot2^{4b-2k+2}\)
keys by this operation. For \(L_0\) sources fixed
independently of the anchor, the [uniform mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md)
and the \(2^{24}\) slots bound the probability of any
record there by
\[
                   L_0\,2^{3b-2k+32}.
\]
This is a statement about rational rotations of one
auxiliary, including scalar changes. Recombining
independent lattice vectors or solving for the supplied
key directly from the anchor is a different operation.
The common-denominator quartic above uses its own real
bound and does not require the reduced blocks to meet
a separate height test. All estimates here are analytic,
without a large arithmetic job or timing measurement.
