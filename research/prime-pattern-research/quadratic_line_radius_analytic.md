# Predicting a coordinate by modular inversion

## Protocol · 2026-12-18

Use the [complete radius](quadratic_line_radius.md) with
\(k=83048208,\ X=2^{2k+1},\ A=X-1,\ H=4k/3,\ h=2^H\)
and \(I=82292722\) random bits in \(u=u_0+2i\).
For one prescribed positive odd slope \(t<2^{14}\)
consider all points
\[
       x^2+8y^2=A^2-XL^2t^2u^2,\quad
       x=1\bmod4,\quad y>0\text{ odd}.
\]
Signing \(x\) counts each positive point once.
Predict the [balanced prefix](quadratic_line_radius_midpoint.md)
\(y\bmod h\) by \((ai+b)/(ci+d)\) with odd
denominator. Count every match including a composite
or a point later canceled by parity. Allow a different
rule per batch and slope. Charge all 1,024 batches
of 8,192 slopes.

* First derive the fewest affine formulas that cover
  the predicted function. Include the extra bit in a
  two-point secant, determinant and denominator
  valuations, singular cylinders and the negative
  control of taking a tangent. Test if nondyadic
  assignment to a menu of lines can reduce the count.
  Adjudicate what follows from the [older affine
  prediction bound](quadratic_line_radius_affine_prefix.md).
* Try to count all matches at once with a determinant
  in \(i,y,x\), taking only exponents zero and one
  on \(x\). Use dyadic expansion on a seed class with
  weights \(s,H\), then force a nonzero cut by a real
  size bound. Apply the [two-projection argument](quadratic_line_radius_symmetry.md)
  to the remaining seed. Target probability below
  \(2^{-10000000}\) per rule for the full seed. Try
  freely chosen affine coefficients after observing
  the bottom 61,800,000 seed bits, analytic functions
  of the seed, and a right shift before returning the
  low word. State the exact local regularity needed.
* Try granting all except one block of 4,096 or 8,192
  bits and arbitrary formulas after the observation.
  Scale the first determinant's weights to the shorter
  input and charge every end piece and exceptional
  fiber. Target a saving of 200 bits after the union
  for 4,096. Include selection of the unknown block,
  an empty-path query strategy and a fallback prime
  guess. Distinguish coordinate predictions from
  computing an aggregate over many prefixes at once.
* Exhaust \(a,b,c,d\bmod 2^m\), \(m=2,3\), all
  seeds of \(m\) bits and all affine formulas on
  the unit part. Check all congruence solutions at
  nonunits, including identically zero denominators.
  Include higher resolutions \(m=4,\ldots,8\) on
  fixed examples. Check the two-variable valuation
  by exact determinants, the orientation of the odd
  root, and failures when the regularity condition
  is removed. For \(k=3,6\) use the same labelled
  slopes 1, 3, 5, 7 and wheels 1, 7 as the earlier
  affine study, and small positive odd multipliers.
  Cross-check the inequality for the sorted local
  weights against exact sums on small rectangles.
  One low-priority CPU thread, no new training or
  predictive data, cloud, GPU or target powers.

## How many affine formulas does inversion require?

Use \(f(i)=(ai+b)/(ci+d)\) on unit denominators
modulo \(2^H\) and write
\(\kappa=v_2(c),\ \nu=v_2(ad-bc)\), allowing infinity.
For \(c\) even the unit domain is all seeds when
\(d\) is odd and empty otherwise. If \(c\) is odd
the unit domain is one parity. Let \(s_0=0\) or 1
respectively on a nonempty domain. For \(P=2^s\),
\(s\ge s_0,\ i=r+Pj,\ D=cr+d\) odd, use the secant
\[
     f(r)+\frac{(i-r)(ad-bc)}{D(D+cP)} .
\]
The error after subtraction from \(f(i)\) is
\[
       -\frac{P^2 c(ad-bc)j(j-1)}{D(D+cP)(D+cPj)} .
\]
The factor \(j(j-1)\) supplies one bit beyond the
tangent, attained at \(j=2\). On any cylinder with
three or more seeds no other affine formula improves
this test, since its first two values fix the whole
progression. For a seed of \(I\ge2\) bits the
minimum depth and number of formulas are
\[
 s_*=\min(I-1,\max(s_0,\lfloor(H-\kappa-\nu)/2\rfloor)),
                   \qquad 2^{s_*-s_0}.
\]

Even arbitrary assignments of inputs to a menu
of affine formulas require this many. For one
formula with at least two matches, choose matches
\(i,j\) minimizing \(r=v_2(i-j)\).
If \(r\ge s_*\), they all occupy one class modulo
\(2^{s_*}\). Otherwise every third match \(k\)
is closer dyadically to exactly one of \(i,j\).
If it is closer to \(i\), compare the slopes on
\((j,i)\) and \((j,k)\). They agree modulo
\(2^{H-r}\), so
\(\kappa+\nu+v_2(i-k)\ge H-r\).
By symmetry there are at most two classes at
depth \(H-\kappa-\nu-r\ge s_*+1\).
These contain at most \(2^{I-s_*}\) seeds even
if the depth exceeds \(I\). This proves optimality.

Thus \(c=2,\ d=1,\ a=1,\ b=0\) needs exactly
\(2^{55365471}\) formulas. Multiplying the
[earlier affine bound](quadratic_line_radius_affine_prefix.md)
by this number loses all savings. A prime-researcher
derived the secant and the matching lower bound.
The next argument counts the whole graph at once.

## An integral Taylor rule on a window of bits

Fix all the seed bits outside a predetermined
contiguous window of \(w\) bits. Its value
\(j\in[0,2^w)\) is uniform. The multiplier
\(u=u_*+2^b j\) for some \(b\ge1\). Hence
\[
        x^2+8y^2=Q(j)=A^2-XL^2t^2(u_*+2^b j)^2 .
\]
The quadratic is negative at real infinity. Use
\(B=166096417\) for the bit bound on \(x,y\).

On **each** class of \(j\bmod2^s\) allow a
different rule for the coordinate. For any
center \(j_*\) on that class, require a power
series in \(j-j_*\) with coefficients in
\(\mathbb Z_2\) giving the prediction modulo
\(2^H\). A single expansion on the class suffices
since translating by a multiple of two preserves
integrality and convergence. This condition holds for
integer polynomials of arbitrary degree, rational
functions with unit denominators and their compositions.
It also holds for any assignment of an affine
intercept and slope per class. When \(2s\ge H\)
all higher terms disappear modulo \(2^H\).
The series must use the original displacement.
Arbitrary functions of \((j-j_*)/2^s\) need not
meet the condition.

For a fixed choice of the window, the following
bounds include all 8,192 slopes and 1,024 batches.
The rules can differ by slope and batch and can
use all other draws and independent coins. Following
the [symmetry calculation](quadratic_line_radius_symmetry.md),
count seeds giving at least one match, including
imprimitive and composite cases.

| Window \(w\) | Free low bits \(s\) | \(d\) | Remaining \(r=w-s\) | Match probability below |
| ---: | ---: | ---: | ---: | ---: |
| 82,292,722 | 61,719,650 | 2,097,152 | 20,573,072 | \(2^{-10286338}\) |
| 4,096 | 3,128 | 25,000 | 968 | \(2^{-286}\) |
| 8,192 | 6,256 | 25,000 | 1,936 | \(2^{-770}\) |

The table holds for the positive \(y\) coordinate
or for a prescribed sign convention on \(x\).
The two prime-researchers who checked the surface
argument independently obtained a weighted triangle
comparison and the short-window projection estimates.
The constants below use the same counting proof on
all three windows.

### Local coordinates on the surface

Suppose \(y=f(j)\bmod2^H\) at a match.
Write \(y=f(j)+2^H z\) in \(\mathbb Z_2\).
Around one matching point the local variables
\(j-j_*,\ 2^H(z-z_*)\) have valuations at least
\(s,H\). Both \(j,y\) are integral series in them.
For the signed coordinate \(x=1+4a\),
\[
               a+2a^2=(Q(j)-1)/8-y^2 .
\]
The right hand side is integral coefficientwise
and the derivative \(1+4a\) is a unit. Solve
successive coefficients by this unit and use
the unique lift on the class. Thus \(x\) also
has such a series.

For an \(x\) prediction use the sign of \(y\)
making it \(1\bmod4\). Write \(y=1+4a\) and
\(a+2a^2=(Q(j)-x^2-8)/64\).
Scale both displacement variables down by 64.
Then their nonconstant contributions to the
numerator carry a factor 64, and the center term
is integral after division. This leaves the common
conservative weights \(S=s-6,\ T=H-6\) for both
coordinate choices. The sign of the lifted variable
is essential for a single analytic branch.

### A nonzero polynomial cut

Take the \(d^2\) pairs of nonnegative exponents
\((a,b)\) of smallest weight \(wa+Bb\), breaking
ties arbitrarily. Use each twice, with and without
the factor \(x\), as columns
\[
                        j^a y^b x^\epsilon,\qquad
                 \epsilon=0,1,\quad n=2d^2 .
\]
These functions are independent in the coordinate
ring over \(\mathbb Q\). Indeed the defining
relation is monic quadratic in \(x\).
The same list works when \(x\) is the predicted
variable. No determinant of target size is built.

For the archimedean estimate integrate the weight
\(wu+Bv\) over its first-quadrant triangle of area
\(d^2\). Flooring the coordinates assigns at most
one unit of mass per lattice point at no larger
cost. The chosen \(d^2\) whole points are at
least as cheap as this fractional selection.
The maximum weight is at most \(d\sqrt{2wB}\)
and the mean at most two thirds of that.
Consequently every \(n\)-row determinant has
base-two log magnitude at most
\[
            n\left(\tfrac23 d\sqrt{2wB}+B/2+\log_2 n\right).
\]

For the dyadic lower bound expand the columns
in the two local variables. Repeating a monomial
gives a zero determinant. The required valuation
is at least the sum of the \(n\) smallest weights
\(Sa+Tb\). This follows first at any finite
precision by multilinearity, then in the limit.
Place one unit square with lower left corner at
each chosen pair. The integral of the weight
over their union is the discrete sum plus
\(n(S+T)/2\). Among sets of area \(n\) the
least integral fills the triangle below the
corresponding level. Thus the valuation is at least
\[
           n\left(\tfrac23\sqrt{2nST}-(S+T)/2\right).
\]
The determinant vanishes if
\[
 \frac{8d}{3}\left(\sqrt{ST}-\sqrt{wB/2}\right)
                    > S+T+B+2\log_2 n .
\]
Using \(s+H+B+100\) on the right and outward
fixed-point square roots, the three margins exceed
31,433,280, 38,317,414 and 195,480,262 bits
respectively. The replay also checks
\(d\sqrt{2B/s}+1<2^{23}\). Therefore all points
of the class lie on a polynomial of degree below
\(2^{23}\) nonzero on the surface. Fewer than \(n\)
rows already imply a relation by dimension.

### From the cut to a count of seeds

Write \(j=j_0+2^s l,\ 0\le l<2^r\). This affine
substitution preserves the nonzero cut. Eliminate
\(x\) and \(y\) separately using the conjugate
products in the [projection proof](quadratic_line_radius_symmetry.md).
Both projections are nonzero since the surface
ring is a domain. Their total degrees are at
most \(M<2^{24}\). Vertical factors cost at most
\(2M\) seeds in total. A linear factor in each
coordinate gives two rational functions of \(l\).
Their sum of weighted squares cannot equal \(Q\)
identically by negativity at real infinity.
Clearing denominators costs at most \(6M^2\)
seeds across all pairs of linear factors.

For completeness, let \(F(l,z)\) be a remaining
irreducible factor of total degree \(m\) and
coordinate degree at least two. Put
\(\nu=(m+1)(m+2)/2<2^{48}\).
With more than \(m^2\) integral points, interpolation
by minors recovers its primitive coefficients since
a second relation would contradict Bézout.
Each entry in the evaluation matrix has absolute
value below \(2^{Bm}\), so
\(\log_2|F_z|\le(B+64)m\nu<2^{100}\) when
the derivative is nonzero. Charge the at most
\(m(m-1)\) zeros of the derivative separately.

Set \(p_0=r/2+8\), at least 492. The [central
binomial estimate](quadratic_line_radius_symmetry.md)
supplies \(2^{92}\) primes in
\((2^{p_0},2^{p_0+1}]\). Their product exceeds
\(2^{2^{100}}\), so at least one sees a unit
derivative at each remaining point. For each
prime \(p\) there are at most \(mp\) such classes
modulo \(p\). On one class the implicit \(p\)-adic
series for \(z\) gives divisibility by
\(p^{N(N-1)/2}\) for determinants of the
\(N=2D+2,\ D=2^{24}-1\) columns
\(l^a,zl^a,\ 0\le a\le D\).
After dividing the logarithms by \(D+1\), the
margin over the real size bound is at least
\[
                  p_0(2D+1)-rD-B-50>100000000 .
\]
The resulting relation is linear in \(z\), hence
coprime to \(F\). Bézout leaves at most \(m(D+1)\)
points in the class. As in the projection proof,
a rationally irreducible factor sharing a component
over the algebraic closure must divide the other
rational polynomial by conjugation.

Summing squared degrees over the two projections
gives fewer than
\[
  2M+6M^2+2M^2(1+2^{92}\,2^{p_0+1}\,2^{24})
                         <2^{p_0+167}
\]
seeds on one initial residue. Multiply by \(2^s\)
for those residues and by \(2^{23}\) for the
slope and batch union, and divide by \(2^w\).
This gives the stated exponents \(r-p_0-167-23\).
No randomness in the points within a slope is used.

## Singularities, shifted words and larger menus

**Nonunit denominators.** At a single integer input
the linear congruence \(D y=N\bmod2^H\) has either
zero solutions or \(\gcd(D,2^H)\) solutions separated
by \(2^H/\gcd(D,2^H)\), according as that gcd fails
or succeeds in dividing \(N\). A zero denominator
and numerator modulo \(2^H\) admit every residue.
In that case the congruence alone predicts no bits.

**Exact quotients.** Fix a rational function
\(N(j)/D(j)\) before revealing this window, with
nonzero polynomials and total degree sum \(e\ge1\).
Count only where it takes an integral dyadic value.
Even if the rule supplies arbitrary values at its
zeros and poles, the table applies with a multiplier
at most \(e(r+2)+1\). First cancel any common factors,
charging removed roots if values there were special.
For every input away from roots set
\[
 v=\max\left(0,\ \max_{\alpha}
                    \lceil v_2(j-\alpha)\rceil\right)
\]
over all original roots in the algebraic closure of
the dyadic field. For \(v\ge1\) these inputs occupy
at most \(e\) classes modulo \(2^v\). Two integers
closer than \(2^{-(v-1)}\) to the same root agree
modulo \(2^v\). Inputs with \(v\ge r\), including
exact roots, cost at most \(e\,2^{-r}\) in probability
per slope and batch.

For \(v<r\), fix such a class and use its rescaled
input \(l=(j-j_0)/2^v\). Around one hit each root
factor is normalized to
\(1+(l-l_*)2^v/(j_*-\alpha)\). Its coefficients are
integral in the extension. Denominator factors
invert at constant one, and the value at the
center is integral. The quotient coefficients lie
in \(\mathbb Q_2\), hence in \(\mathbb Z_2\).
Restrict \(l\bmod2^s\) and apply the same argument,
allowing the original \(w,r\) as upper size bounds.
This charges at most \(1+e(r-1)\) groups of classes
plus the exceptional tail. The zero and constant
rules themselves are regular. For a fixed 4,096-bit
window even \(e=2^{100}\) gives probability below
\(2^{-175}\) after the union.

**Polynomial congruences.** If \(N,D\) have integral
coefficients and at least one has a unit coefficient,
the congruence \(D(j)y=N(j)\bmod2^H\) admits the
same bound at the following degrees. Use degree at
most one in each polynomial on the full seed, and
at most 128 on the two short windows. For a primitive
polynomial the valuation at an integer is the sum
of the valuations of its integral root differences.
Indeed the Gauss norm is multiplicative by reduction
of unit-normalized factors over a finite extension,
so contributions of roots outside the unit disk
cancel the leading coefficient's valuation.
Consequently on a disk of depth \(v<r\) the valuation
of that primitive member is at most \(d_0v<H\)
where \(d_0\) is the degree limit. At a hit both
valuations agree because the coordinate is odd.
After dividing, retain at least \(H-d_0v\) bits of
precision in the quotient. For these disks use real
input weight \(w-v\) since \(l<2^{w-v}\). The key gap
\[
  \sqrt{(s-6)(H-6-d_0v)}-\sqrt{(w-v)B/2}
\]
is increasing throughout by the replay's check
\(B(H-6-d_0r)>2(s-6)d_0^2 w\). The degree bound
used \(s\le w-v\) already. Identically zero members
are handled by the primitive member's roots alone,
since oddness then requires its full divisibility.
An arbitrary common factor of two in a congruence
would lower the precision and must be charged.

**Right shifts.** Take the low \(H\) bits after
discarding \(b\le20000000\) low bits of an integral
Taylor output on the full seed. Fix \(s+b\) low
seed bits, increasing by one if needed for even
residual length. All low \(b\) output bits are
then constant on the class. In the prediction
differences divided by \(2^b\), the linear term
keeps valuation at least \(s\) and higher terms
have at least the corresponding multiple of \(s\).
Use local variable \((j-j_*)/2^b\) for this expansion.
The original surface estimate remains valid and
there are at least 573,072 residual bits. Repeating
the projection gives probability below \(2^{-286338}\).

## Observing the other bits

The regular 4,096-bit estimate holds after fixing
all other bits, including every other batch, provided
the rule in each low class has the specified series.
If a different window may be chosen after observing
the input, a union over positions costs fewer than
27 bits per batch, already included in the following
query bound. This allows a different preassigned
rule for every setting of the bits outside the
window and for its low 3,128 bits. An unrestricted
function of the same remaining 968 bits would
require a different analysis.

For an application, let a prefix query return all
points at the predicted \(y\bmod h\) in a chosen
batch, with a separate prediction allowed for
each slope. Grant success at the first nonempty
answer. Simulate the [empty path](quadratic_line_radius_occupancy.md).
Suppose for each query number and each possible
outside setting its prediction on the unknown
window has the regular form above. Then even
\(2^{200}\) queries cost at most \(2^{-286+27+200}
=2^{-59}\) in hit probability. The formula can
use the hidden bits arithmetically. The menu of
formulas and windows has to cover all its possible
choices on the simulated path.

For a fallback guess assume the empty observation
path is a bit-revelation tree with at least one
contiguous run of 968 free bits per seed on each
leaf. A path may pick different runs. For each
fixed realization of independent coins reveal all
remaining free bits except one such run per seed.
The refined leaves are disjoint products of dyadic
progressions. The guess must be fixed on each
refined leaf. The [prime numerator](quadratic_line_radius_reciprocal.md)
at level \(2^{452}\) gives total success at most
\[
 2^{-59}+\frac{9.636613}{.3115\cdot432\log2}
       +2^{904-968}(1+452\log2)^2 < .103314 .
\]
This restriction on the fallback is necessary.
For example a predictor returning the input itself
could disclose the whole seed to another algorithm
if its numeric value were revealed. The match
bounds alone concern points, without any restriction
on what an unrelated primality computation can do.

## Replay and cost

The [replay](quadratic_line_radius_analytic.py) checked
33,792 congruences, including 576 admitting all
residues and 11,072 empty singular cases. All 3,264
exhaustive affine menus attained the predicted maximum.
There were 24,584 secant checks and 1,322 failures
of the tangent at a successful secant depth.
The normalized pole test checked 1,077 expansions,
228 at nonunits. Keeping the original displacement
weight failed 132 times. The 95 miniature points
passed both sign lifts and 285 planted formulas.

All 720 discrete triangle comparisons passed.
The 72 exact determinants on finite dyadic lifts
were nonzero and had the required divisibility.
Replacing the predicted coordinates by unrelated
residues broke all 72 checks, as did mixing both
signs of the lifted root. The miniature controls
test algebraic identities. The full-size probability
bounds follow from the proof and integer margins.

In the [one-thread environment](quadratic_line_supply.md)
the initial M4 pass used .64 CPU seconds. The
extended pass took .72 CPU seconds, .91 wall seconds
and 61,440,000 bytes peak RSS. No new predictor
holdout, GPU, cloud or target power was used.
The experiment grants the guesses and point
lookups for free. It leaves the [17,950–20,120
second allowance](quadratic_line_radius.md) per
batch for a usable evaluator after all setup,
reserve, generation, proof and replay charges.
An aggregate calculation can bypass the need
to guess an individual point.
