# Recovering a representation from intermediate precision

## Protocol · 2026-12-18

Keep the [one-layer block](quadratic_single.md), the
[normalized four-square coordinates](quadratic_lift.md) and the
[short-seed uniqueness question](quadratic_collision.md). No new
prime labels or prediction holdouts. This is a deterministic
completion experiment. The input is \(A,z\) and a compatible seed.
A successful completion must return every point exactly once.

1. Put \(g=8T,\ h=gT\). Test the direct two-row lift from \(g\)
   to \(h\), compare with all canonical seeds at \(T=1,2,4\)
   and check the size of the real quadratic unit orbits. Check
   the proposed two-element pairing of affine congruence fibers.
   Bound how many spurious points survive the next linear lift
   at \(g^3\), including a narrow real window. A full residue
   count alone need not describe the bounded region.
2. For \(q\) a power of two between \(g\) and \(h\), try a
   second lattice on polynomial coefficients of the relative
   norm circle. At a solution write \(t=2\Re\lambda,\ u=2\Im\lambda\)
   over \(\mathbb Z[\sqrt2]\), \(t^2+u^2=4\alpha\).
   For \(r=x+iy\bmod q\) use
   \(V=\alpha+r\bar r-xt-yu,\ W=yt-xu\).
   Use \(1,W,V,WV,V^2,\ldots,WV^{d-1},V^d\) with successive
   required divisibilities \(q^\ell\). Reduce to
   \(1,u,t,ut,t^2,\ldots,ut^{d-1},t^d\). Test the predicted
   unscaled lattice index \(q^{2d(2d+1)}\) and certify an exact
   zero using the size in both real embeddings. Extract all
   integral roots, including double roots and zero ordinates.
   An uncertified row triggers the complete affine fallback.
3. Replay every \(g\)-seed and slope of the previous three toy
   shells at degree two, including the double at \(A=3071,z=800\).
   Compare sorted point sets with the full solver and direct
   positive square pairs. Charge all prefix generation, empty
   branches, reductions, root tests and fallback. Use larger,
   deterministically planted congruent shells at \(T=2^k\),
   \(k=16,24,32\), to test the sufficient precision at degree
   two where the small examples may lose to constants. Build
   one point by rounding a reduced four-dimensional lattice
   for the single congruence on \(Q\), then set \(A=Q,z=D\).
   Test the supplied prefix and three other legal prefixes,
   exhaust their full-seed extensions as a control, and compare
   the recovered sets including empty cases. These inputs do
   not measure the frequency of primes or predict the seed.
4. At target size compare degrees 1, 2, 4, 8 and 32 and the
   limiting exponent. Charge obtaining the supplied prefixes
   and bound coefficient sizes. Reject any universal recovery
   guarantee contradicted by a single point. Reject a one-year
   route if just visiting the required prefixes exceeds the
   budget even before lattice arithmetic. Use one low-priority
   CPU thread, no GPU, Colab, full-size powers or wheel replay.

### Follow-up protocol after the degree-two replay

Test whether a single auxiliary polynomial can cover many unrelated
prefixes. Price every explicit polynomial, allowing its coefficients
to depend on the full target. For a positive fraction of a dyadic
seed tree, bound the mean valuation of the distance to any fixed
root by counting the occupied levels. Test this estimate on
every nonempty subset of a 16-leaf tree and compare actual dyadic
distances for canonical seeds at \(h=8,16,32,64,128\). Include
the exception for a root matching a supplied leaf to higher
precision. Check the extreme-harmonic extraction used for
four-coordinate polynomials through total degree eight against
every other harmonic of no larger degree. Use exact rational
or integer inequalities for all final target exponents. No
additional prime labels, large inputs or costly search.

The independent audit suggests using the binary refinement at
half-integer valuations, and extending coverage to arbitrary
polynomials in all four coordinates. Before testing this extension,
check the rational rotations against the entire canonical tree
through \(h=128\). Check the bound on the sum of child degrees and
on content increments using every nonzero binary polynomial of
total degree through three, with nonconstant even perturbations.
Price any leaf at which the leading reduction is nonconstant as
an exception. Compare the mixed bound to the single-circle bound
both for the whole tree and for a supplied short seed.

## Result

A supplied prefix shorter than the [full affine seed](quadratic_lift.md)
now suffices for **deterministic recovery of every completion**.
At degree two the required precision falls from 55,365,475 to
49,828,930 bits in each coordinate. At high degree it can fall
to 41,524,108. All rates here count the two free bits per level.

Even allowing arbitrary subsets of the seed tree, an explicit
cover by single-circle polynomials needs more than
\(2^{83048199}\) certificates per slope under the size criterion
below. The constructive high-degree bound is within 13 bits in
the exponent. Allowing all four coordinates in each polynomial
still requires more than \(2^{41524095}\) certificates. This
leaves open a method to locate occupied prefixes directly, a
shared implicit calculation, or a direct calculation of parity.

Use \(n=166096422,\ X=2^n,\ h=2^H=8T^2,\ g=2^G=8T\),
\(H=55365475,\ G=27682739\). Write \(\zeta=\zeta_8,\ i=\zeta^2\),
\(O=\mathbb Z[\zeta],\ O_+=\mathbb Z[\sqrt2]\) with
\(\sqrt2=\zeta-\zeta^3\). For a point
\(\lambda=a+b\zeta+c\zeta^2+d_0\zeta^3\), put
\[
 Q=\|\lambda\|_2^2,\quad D=a(b-d_0)+c(b+d_0),\quad
 \lambda\bar\lambda=Q+\sqrt2D.
\]
Here the vector norm uses the four integer coefficients.
The target is \(\alpha=A+\sqrt2z\), \(z=Zs\), with
\(X^2/2^{27}<N_s=A^2-2z^2<X^2\).
Use the [original orientation and start distribution](quadratic_reverse.md).
Normalize the dyadic valuation by \(v(2)=1\).

## Middle digits and real units

From a legal seed \(r\bmod g\) to \(r+gu\bmod h\) the new
digits solve
\[
 r\cdot u=-(Q(r)+1)/(2g),\qquad
 \nabla D(r)\cdot u=-D(r)/g \pmod T.
\]
Indeed \(T\mid g/2\) and the first two columns have odd
determinant. Hence there are exactly \(T^2\) middle choices.
The same formula works from \(q\) to \(h\) when \(h/q\mid q/2\).
At every further doubling there are four legal children for the
prescribed \(A,z\), by the independent rows modulo two. Every
seed therefore admits an exact local solution over the 2-adics.

For a fixed full extension \(\rho\), all middle choices are
\(\rho(1+igw)\bmod h,\ w\in O_+/T\). These are distinct since
\(\rho\) is a dyadic unit, and \(g^2=8h\) makes the extra norm
term zero modulo \(2h\). Starting with an exact solution, even
the rational rotations
\((1+i(g/2)w)/(1-i(g/2)w)\) give these same middle residues and
preserve both real radii. Picking \(w\) divisible by any
prescribed finite odd modulus is compatible by CRT. The global
integrality of a rotated point needs a separate argument.

The real units \(\pm\epsilon^j,\ \epsilon=1+\sqrt2\) are much
more restrictive. For \(j\ne0\) the largest power of two
dividing both coefficients of \(\epsilon^{2j}-1\) has exponent
\(1+v_2(j)\). For odd \(j\) use \(\epsilon^2-1=2\epsilon\)
and an odd geometric sum. The first squaring gives \(16+12\sqrt2\),
and every subsequent squaring gains exactly one bit. The
formula for negative \(j\) follows by inversion. Preserving
the target modulo \(h\) requires \(h/2\mid j\). Modulo \(h\)
this leaves only \(1,1+(h/2)\sqrt2\) among units preserving
the short seed, with just the identity at \(T=1\). The second
residue follows by squaring from \(\epsilon^4=17+12\sqrt2\).
The sign is fixed modulo four. A root of unity multiplier must
also be real, by dividing its congruence by its conjugate.
Preserving the norm modulo \(h^2\) already forces identity
modulo \(h\). Exact real-unit preservation gives only identity
with this orientation.

There is a matching obstruction for **exact affine covers**.
Let \(S\) contain the lifts of one short seed modulo \(h^2\)
satisfying the full norm congruence. If a coset in \(S\)
contains \(x,x+y\), it contains \(x+2y\). Second differences
give \(2y\bar y=0\bmod h^2\), hence \(v(y)\ge H-1/2\).
This leaves at most two middle choices, differing by
\(T/\sqrt2\bmod T\) in \(w\). Conversely these two fibers
form one coset. If \(x,x+y\) are compatible representatives,
the homogeneous kernel of \(h\)-multiple translations agrees
for both, since
\(\operatorname{Tr}_{O/O_+}(O)\subset\sqrt2 O_+\) and
\(y\in(h/\sqrt2)O\). The second difference makes \(2y\) a
kernel vector. Thus the exact minimum for \(T\ge2\) is
\(T^2/2=2^{55365471}\) cosets. Allowing extraneous points
changes this problem.

## How much survives a second linear lift?

Write \(\lambda=r+gu+g^2w\). Modulo \(g^2\), exactly \(2g^2\)
middle vectors \(u\bmod g\) solve the two norm congruences,
using moduli \(g/2,g\). At each such \(u\), imposing the next
congruences modulo \(g^3\) leaves a translate in \(w\) of
\[
 K_r=\{w:r\cdot w=0\bmod g/2,\ \nabla D(r)\cdot w=0\bmod g\},
 \qquad \det K_r=g^2/2 .
\]

Fix \(k=100000,\ p=k+100\). For **all but a fraction below**
\(2^{4p+8}/g^2=2^{-54965070}\) of the uniform canonical short
seeds the dual minimum exceeds \(2^p/g\). Indeed
\(gK_r^*\) consists of vectors
\(v=(2a_0+b_0\sqrt2)r\bmod g\) for integers \(a_0,b_0\),
since multiplication by \(\sqrt2\) is the gradient matrix.
Then \(v\bar r\) is real modulo \(g\), so \(iv\in K_r\)
with the same length. The [short-vector count](quadratic_lift.md)
at modulus \(g\) bounds the expected nonzero vectors of length
at most \(2^p\) by
\[
 \frac{8\pi^2}{g^2}\sum_{j=0}^p4^j(2^{p-j}+2)^4
 <\frac{2^{4p+8}}{g^2}.
\]
All reduced moduli \(g/2^j\) exceed 16, sufficient for the
sign and tangent count in that argument.

For the remaining seeds, Minkowski's second theorem for the
four-ball gives \(\prod l_j\le(32/\pi^2)\det K_r\) for the
successive minima. The exterior product of the first three
independent vectors, divided by the determinant and identified
with its normal vector, is in the dual. Consequently
\(l_4<4g/2^p\), and rounding in their four-vector sublattice
gives covering radius below \(8g/2^p\). In \(\lambda\)-space
the error is below \(8g^3/2^p\). Since \(g^3=64\sqrt X\), this
changes each of \(Q,D\) by less than \(\delta/8\) for
\(\delta=X/2^k\) in the region used below.

Use the inner rectangle
\(A-3\delta/4\le Q\le A-\delta/4,\ |D-z|\le\delta/2\).
It lies inside the two real circles' allowed range by the
endpoint margin. Its [exact volume](quadratic_reverse.md) is
\(\pi^2\delta^2/(2\sqrt2)\). Every nearest lattice point
has \(A-\delta<Q<A,\ |D-z|<\delta\). Dividing by the
Voronoi volume \(g^{10}/2\) gives more than
\(g^2/2^{2k+22}=2^{55165456}\) points per \(u\), and more than
\(2^{110530935}\) in total per such short seed and slope.
**Every witness here fails the exact equality \(Q=A\)**.
These are bounds on a rectangular tolerance window and the
explicit third-level congruences. The exceptional fraction is
over seeds, without assuming occupied seeds are uniform.

## Constructive polynomial recovery

Use a canonical seed \(r\bmod q\), \(q=2^\ell\), with
\(g\le q\le h\). Both \(r\) and a possible \(\lambda\) belong
to \(O_+[i]\) because \(b,d_0\) are odd. Write \(r=x+iy\),
\(t=2a+(b-d_0)\sqrt2,\ u=2c+(b+d_0)\sqrt2\). On the circle
\(t^2+u^2=4\alpha\) put
\[
 V=\alpha+r\bar r-xt-yu,\qquad W=yt-xu .
\]
Here \(V=(\lambda-r)(\bar\lambda-\bar r)\) and
\(W=i(\bar r\lambda-r\bar\lambda)\), so \(q^2\mid V,\ q\mid W\)
in \(O_+\) by intersection with the real field. Define
\(E_0=1,\ E_{2j}=V^j,\ E_{2j-1}=WV^{j-1}\).
The value of \(E_l\) is divisible by \(q^l\).

Reduce \(u^2\) in the basis \(1,u,t,ut,t^2,\ldots,ut^{d-1},t^d\).
By degree the transformation from \(E_l\) is triangular in
pairs. At top degree put \(u=it\) formally, so the factors
for \(V,W\) are \(-r,-ir\). Each pair has determinant
\(\pm(r\bar r)^j\), a unit at two. Thus the transformation is
invertible modulo \(q^{2d}\). Generate the coefficient lattice
over \(O_+\) by \(q^{2d-l}E_l\) and \(q^{2d}\) times the
coordinate vectors. Include both \(1,\sqrt2\) multiples over
the integers. With \(m=2(2d+1)\) the rank, the index is
\(q^{2d(2d+1)}\). Every evaluation at a compatible solution
lies in \(q^{2d}O_+\).

Choose \(S\ge2\sqrt{2A}\), scale columns of degree \(j\) by
\(S^j\), and let \(B\) be a nonzero scaled row. The determinant
gains \(S^{2d(d+1)}\). In either real embedding,
\[
 |F(t,u)|\le\sqrt{3(2d+1)}\,\|B\|_2
\]
by Cauchy–Schwarz on pairs of coefficients. A strict bound
below \(q^{2d}\) forces an exact zero by the integral norm.
The classical LLL first-vector bound at parameter \(3/4\)
therefore suffices whenever
\[
 \ell>\frac{d+1}{2d+1}\log_2 S+
 \frac{m-1}{4d}+\frac{\log_2(3(2d+1))}{2d}.
\]
This is a deterministic existence and construction bound
with exact reduction. The replay checks the index, unimodular
transformation, exact integer length and divisibility of the
rescaled columns after FLINT reduction. A failed size check
returns the branch to the affine search.

For an accepted \(F=P(t)+uB(t)\), form
\(C(t)=P(t)^2+(t^2-4\alpha)B(t)^2\). This is nonzero since
\(4\alpha-t^2\) has simple roots and the row is nonzero.
Multiply by its real-field conjugate to obtain a nonzero
integer polynomial of degree at most \(4d\). Factor it exactly.
Every integral \(t\in O_+\) has a monic linear or quadratic
minimal polynomial. For the latter, test
\(t=a_0\pm b_0\sqrt2\) by the trace and constant coefficient.
For each retained \(t\), solve \(u^2=4\alpha-t^2\) by trying
both signs of the square root of its rational norm, then
both coordinate signs. Filter by integrality, the original
seed and both target equations. Repeated factors and a zero
ordinate give one copy each. At fixed degree the matrix
dimensions and polynomial degrees are bounded and the bit
lengths grow linearly with \(n\). Exact LLL and integer
polynomial factorization give polynomial bit cost per supplied
prefix. Enumerating the prefixes still dominates.

### Size at the target

Use \(S=2^{n/2+2}\). The first row below lies beyond the
available \(h\). The last row is a finite existence bound
checked by integer inequalities without allocating the matrix.

| Degree | Bits per coordinate | log₂ prefixes | log₂ prefixes given one short seed |
|---:|---:|---:|---:|
| 1 | 55,365,479 | 110,730,954 | 55,365,480 |
| 2 | 49,828,930 | 99,657,856 | 44,292,382 |
| 4 | 46,137,898 | 92,275,792 | 36,910,318 |
| 8 | 43,966,703 | 87,933,402 | 32,567,928 |
| 32 | 42,162,941 | 84,325,878 | 28,960,404 |
| 50,000,000 | 41,524,108 | 83,048,212 | 27,682,738 |

Generate prefixes by the same four children per doubling or
by the direct lift from \(g\), with \((q/g)^2\) choices per
short seed. The complete count is \(q^2/16\). Each supplied
target and prefix needs the coefficient calculation, reduction,
certification, root isolation and filtering. For an HNF basis
containing the modulus rows the scaled entry bound is
\(2d\ell+d(n/2+2)+1\) bits. At degree two a dense 10 by 10
array storing each entry at this width would use 4.57 GB,
at degree 32 a 130 by 130 array would use 11.31 TB, before
temporaries. These are illustrative fixed-width allocations.
The last row has rank 200,000,002. Even granting one free
short seed and a trillion complete prefix tests per second,
the 233.276-day budget permits fewer than \(2^{65}\) visits.

## How many prefixes can one certificate cover?

Fix the entire target, including the slope. A certificate here
is a polynomial with coefficients integral away from two in
\(\mathbb Q(\zeta)\). It must be nonzero on the circle after
using the norm equation, with actual harmonic degree \(d\ge1\).
Require the product of its absolute suprema in the two
nonconjugate embeddings, on the full real circles, to be
strictly less than \(2^{2b}\). A leaf modulo \(h\) is counted
as covered if **even one** exact 2-adic norm solution on that
leaf has polynomial valuation at least \(b\). This generously
allows a different witness at every leaf. A protocol requiring
universal divisibility on each selected leaf can only cover
fewer. Coefficients, thresholds and selected sets may depend
on the entire numerical input.

Write \(K=2\) for all canonical leaves or \(K=G\) for those
extending one supplied short seed. There are
\(4^{H-K}\) leaves. Work in the unique completion at two.
The dyadic unit condition on \(\alpha\) makes every local
solution a unit.

### A single circle

Write the restriction in positive powers of \(\lambda\)
and \(\bar\lambda\). Interchange the variables if necessary
to arrange a leading coefficient \(C\) of \(\lambda^d\).
The size of each Fourier coefficient is bounded by the
corresponding supremum. With radii
\(R_\pm=\sqrt{A\pm\sqrt2z}\), their product is \(\sqrt{N_s}\).
Since \(|\mathrm N C|\ge2^{4v(C)}\) by integrality away from
two and total ramification, we get
\[
 2^{2v(C)}N_s^{d/2}<2^{2b},\qquad
 v(C)<b-\tfrac d4\log_2 N_s .
\]
For the specific weighted lattice above one can already see a
precision barrier. If the actual degree is \(j\le d\), the
zero higher pairs can be successively eliminated modulo
\(q^{2d}\) by their invertible top blocks. The leading
coefficient is divisible by \(q^{2d-2j}\). With
\(b=2d\ell\) the strict size condition forces \(q>N_s^{1/8}\),
regardless of reduction quality.

For arbitrary certificates factor the polynomial
\(\lambda^d F(\lambda,\alpha/\lambda)\) over the algebraic
closure of the dyadic field. It has \(2d\) roots with
multiplicity and leading coefficient \(C\). At a covered
witness the sum of valuations of its differences from those
roots exceeds \(d\log_2 N_s/4\). Remove at most \(2d\) leaves
with a difference of valuation greater than \(H\), since one
root can be this close to at most one leaf.

The remaining witnesses occupy a fraction \(P\) of the
original leaves. Each increment of **one half** in valuation
splits a cluster into two equal parts. At precision \(k\ge3\)
the four children differ at the next digit in the directions
\(2^k i(s+t\sqrt2)\) for two bits \(s,t\). Distinct children
differ with valuation \(k\) or \(k+1/2\). The four original
seeds modulo eight split at \(2,2+1/2\) by differences
\(4i,4\sqrt2\). This also verifies that all use the same
residue modulo four.

By the ultrametric inequality, for any fixed root \(\rho\)
the mean positive valuation over those witnesses satisfies
\[
 E[v(\lambda-\rho)^+]\le K+
 \frac12\sum_{j=1}^{2(H-K)}\min(1,2^{-j}/P)
 \le K+\frac{1+\log_2(1/P)}2 .
\]
For the last inequality split at the integer part of
\(\log_2(1/P)\) and use \(2^x\le1+x\) on \([0,1]\).
Comparing to the required sum gives the covered fraction
\[
 \boxed{\quad <2^{2K+1} N_s^{-1/4}+2d\,4^{K-H}.\quad}
\]
This applies even if only a sparse, disjoint selection of
prefixes is considered for a given polynomial.

### Polynomials mixing all four coordinates

Let \(\tau\) fix \(i\) and negate \(\sqrt2\), and put
\(\mu=\tau\lambda\). On the real torus use the two independent
circles for \(\lambda,\mu\). The second embedding swaps their
radii and conjugates the coefficients by \(\tau\). Impose the
same product bound on the two torus suprema. A polynomial in
the four integer coordinates is a polynomial in
\(\lambda,\bar\lambda,\mu,\bar\mu\) with only powers of two
in the change-of-variable denominators. Reduce products with
their conjugates. Its actual support is in
\(|a|+|c|\le d\), where negative exponents denote positive
powers of the conjugate. At any nonzero extreme coefficient
\(C\), \(|a|+|c|=d\), the two Fourier estimates again give
\(v(C)<b-(d/4)\log_2 N_s\). The coefficient in a Laurent
expansion relative to any local origin has this valuation
because the local radii squared and the origins are units.

Fix one exact local solution \(\lambda_0\) in the input class.
Write
\[
 s=i2^{K-1}(x+y\sqrt2),\quad t=i2^{K-1}(x-y\sqrt2),\qquad
 \lambda=\lambda_0\frac{1+s}{1-s},\quad
 \mu=\tau\lambda_0\frac{1+t}{1-t},\qquad x,y\in\mathbb Z_2.
\]
The difference between two rotations has valuation
\(K+v(\Delta x+\sqrt2\Delta y)\), as both denominators
are units. Thus the square modulo \(2^{H-K}\) maps injectively
onto the leaves. At \(K=2\) the residues modulo eight are
precisely the four canonical seeds, and for \(K\ge3\) the
orientation is inherited. Equality of the counts gives
surjectivity at every depth, hence on the full local class.

Clear denominators by \((1-s^2)^d(1-t^2)^d\) to obtain a
polynomial \(J(x,y)\) of total degree at most \(4d\). The
multiplier has unit value everywhere. For each box at depth
\(j\), substitute \(x=x_0+2^j X',y=y_0+2^jY'\). Let \(V\)
be the minimum valuation of its coefficients and \(\nu\)
the degree after dividing out this content and reducing at
the unique prime over two.

**A bound at any box.** Put \(k=K+j\). In relative coordinates
\(U=\lambda/\lambda_{\rm center}-1,\ W=\mu/\mu_{\rm center}-1\)
the inverse substitution is
\[
 X'+\sqrt2Y'=2^{-k}\frac{1-s_0^2}{i}
 \frac{U}{1+(1+s_0)U/2},
\]
and similarly for \(X'-\sqrt2Y'\) using \(W,t_0\). The
degree-\(r\) coefficients on the right have valuation at
least \(-k-(r-1)\ge-kr\). Taking sums and differences to
recover \(X',Y'\) loses at most another \(3/2\) per factor.
Undoing the clearing multiplier in the box uses integral
power series with unit constant. The coefficient of total
degree \(r\) in the expansion of \(F\) about the center has
valuation at least \(V-r(k+3/2)\).

An extreme coefficient at \((a,c)\) can be isolated by
multiplying the expansion by
\[
 (1+U)^{|a|-[a<0]}(1+W)^{|c|-[c<0]}
\]
and reading the coefficient of \(U^{2|a|}W^{2|c|}\).
If either absolute exponent is smaller, its shifted power
is a nonnegative integer below the requested degree. On the
boundary the opposite sign also vanishes. For a chosen
negative exponent the remaining power is \(-1\), giving
coefficient one at the even degree. This uses only terms
through \(2d\), with no factorial loss. Hence
\[
 V\le v(C)+2d(K+j+3/2).
\]

**The cost of further branching.** At any child, let \(m\)
be the multiplicity of the parent's nonzero reduction at
that binary point. Translation and scaling by two give
\(0\le V_{\rm child}-V\le m\) and \(\nu_{\rm child}\le m\).
Indeed some translated coefficient of degree \(m\) is a
unit before scaling, and higher degrees then have strictly
larger valuation. The four multiplicities sum to at most
\(2\nu\). Factor out both vertical line powers over the
residue field. Their total contribution to the multiplicity
sum is twice their combined degree. On each vertical line
the remaining nonzero univariate restriction contributes
at most its degree. Thus at depth \(j\) the sum of active
degrees is at most \(4d\,2^j\).

Remove leaves of positive active degree, a fraction at most
\(4d\,2^{K-H}\). All other covered leaves have \(V\ge b\)
since their normalized reduction is a nonzero constant.
Let \(P>0\) denote their fraction of the original tree.
At depth \(l\) a node contains at most \(4^{-l}/P\) of
these leaves under the conditional law. Consequently the
mean increase in content after depth \(j\) is at most
\(8d\,2^{-j}/P\). Take \(j=\lceil\log_2(1/P)\rceil+1\),
truncated at the leaf depth if needed. With
\(w=j-\log_2(1/P)\) before truncation,
\(w+4\cdot2^{-w}\le3\) by convexity on \([1,2]\).
Truncation reduces the depth term and removes the tail.
Combining the pointwise estimate with the mean increase gives
\[
 b\le v(C)+2d(K+\log_2(1/P)+9/2).
\]
The resulting total coverage bound is
\[
 \boxed{\quad <2^{K+9/2}N_s^{-1/8}+4d\,2^{K-H}.\quad}
\]

For \(1\le d<2^{99}\) the following are strict lower bounds
on the log base two of the number of polynomials in any
explicit cover, by summing the covered fractions.

| Class | Whole tree | One supplied short seed |
|---|---:|---:|
| Single circle | 83,048,199 | 27,682,725 |
| All four coordinates | 41,524,095 | 13,841,358 |

The [integer checks](quadratic_middle_bounds.py) use just
\(N_s>2^{2n-27}\), charging the exceptional leaves separately.
For a full cover the single-circle upper construction and
lower bound leave a gap of 13 bits in either column. These
bounds concern explicit divisibility and full-radius size
certificates. A proof that skips most leaves by some other
criterion, uses cancellation across them, or directly locates
the globally integral solutions requires its own analysis.

## Replay and cost

Run the [recovery solver](quadratic_middle.py) and the
[local and coverage checks](quadratic_middle_bounds.py)
sequentially. The command for each file was

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_middle.py
~~~

At \(T=1,2,4\) all 504 short-seed and slope pairs failed the
degree-two size check. The fallback covered 1,092 full seeds,
6,600 translations, 13,920 nodes, 559 ball points and 12 exact
points. The 6,589 translations without an exact result include
the nonempty balls rejected at the final step. The known double
and every direct square pair agreed. At \(T=4\) the extra
lattice work raised CPU time from 0.121 to 0.286 seconds.

For the planted tests use the first canonical full seed,
round the single \(Q\) congruence near \(7T/8\) in its first
coordinate, and compute \(A,z\) from the result. Each group
contains the four prefixes at the last supplied doubling.
All 12 rows certified and all three planted points were recovered,
with nine empty prefixes. There were 12 integer polynomial
factorizations, 24 abscissae, 24 circle points and three final
outputs. Full lifting independently visited 1,104 translations
and 111 ball points. The examples satisfy the dyadic congruences
and are constructed tests of recovery only.

| \(k=\log_2 T\) | Bits in \(A\) | Supplied bits | Full translations | Polynomial CPU s | Full CPU s |
|---:|---:|---:|---:|---:|---:|
| 16 | 102 | 34 | 16 | 0.01228 | 0.00432 |
| 24 | 150 | 49 | 64 | 0.01778 | 0.02155 |
| 32 | 198 | 63 | 1,024 | 0.02281 | 0.48873 |

Generating the three targets and sibling lists used 0.00098
CPU seconds separately. Timings are single small replays.
The independent prime-researcher audit used 80 exact box
comparisons on 40 signed input points, with 14,635 candidate
tuples, 40 hits and 40 empty cases. A separate 48 signed
50–61-bit planted points all certified, and 35 designed
extraction tests exercised repeated factors, both axes and
the double example. Another audit checked the 16,644 ordered
middle pairs independently, including 131,584 individual
lifts at the two smallest sizes. Both agents audited the
polynomial argument and contributed to the local obstructions.

The saved checks covered 16,644 directed pairs with 2,180
valid triples, all 65,535 nonempty subsets of the small tree,
72,564 valuation comparisons, 12,144 extreme coefficient
tests, 2,728 chart leaves and 4,092 child reductions.
The two final scripts used 3.41 CPU seconds, 3.92 seconds
wall time together, peak 60,424,192 bytes on one low-priority
M4 thread. Pilot runs and independent audits were additional.
No target arithmetic, predictive holdouts, GPU or Colab.

The [existing direct projection](quadratic_single.md) remains
400,722 T4-years at 50% with independent replay. The
[conditional stream calculation](quadratic_reverse.md)
still needs the entire output within 233.276 days, including
rejected prefixes. The measured gain concerns completion from
a supplied prefix. A way of producing the occupied prefixes
at the required cost remains open.





