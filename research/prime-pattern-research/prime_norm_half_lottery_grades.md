# Conditioning the signed moments on each low class

## Protocol · 2026-12-20

In the [three-projection test](prime_norm_half_lottery_triples.md)
the moment functional belonged to the parent chart.
Now recompute all the [mixed congruences](prime_norm_half_lottery_turns.md)
on each child. Test two ways this can affect acquisition
of the parity marks for the unguarded two-packet sampler.

* On a fixed ellipse use the two-dimensional lattice
  of highest harmonic coefficients at each grade.
  Predict its index for ordinary polynomials and for
  products of binomial polynomials. Compare a worst-case
  \(D!\) denominator to a degree-dependent local bound
  on turns coprime to the small primes. Ask whether a
  positive angular density with all mixed congruences
  and all pairs of separately prescribed integer marginal
  lists survives almost everywhere up to
  \(s=k/2-13\) at \(D=2^{21}\). The previous uniform
  depth was \(\lfloor k/3\rfloor\). Require a simultaneous
  deterministic exception bound for every row and branch.
* Test whether unusually short leading vectors identify
  an exceptional set of promising classes. Derive their
  low residue addresses without enumerating the tree.
  Bound the probability of any true representation there
  for a legal uniform start at fixed slope. Compare with
  selecting by the same prime residues alone. Include
  both packets, endpoints, proof and independent replay.
* In the other direction use an integral Gram determinant
  on the circle through order \(\lfloor D/4\rfloor\).
  Test whether singularity plus individual integer
  marginals forces an actual hit. Compute the first
  sufficient physical depth, including adjacent signs,
  for the ordinary and binomial bases. Compare lower
  and upper depths on the same scale. Seek a constructive
  method of obtaining the hits, charging its preparation,
  candidate supply, full chart count and parity recovery.
* Seed 169. For \(s=1,\ldots,8\), both branches and
  degrees through 12, compare the analytic index formulas
  to full integral row reductions on the actual product
  generators. Verify the slope map and the valuation of
  differences of powered directions. Compare inversion
  from short coefficients with exhaustive enumeration
  on small charts, using both primitive and even inputs.
  Test the transition of the binomial index at powers
  of two and three and at 5, 7, 11 and 13. Use direct
  dyadic line lifts for genuine signed plants, boundary
  turns, and independently certified empty windows.
  Reject a claimed guarantee on one discrepancy.
* On a small empty chart beyond the earlier depth,
  construct the actual mixed integral moments at low
  degree by solving two-dimensional harmonic constraints
  and verify positivity. Include an independent check
  of the determinant and support argument on exact
  circular examples. Use scalar inequalities at physical
  depths. No GPU, cloud or prize-size candidate labels.

## Further comparisons before replay

For the angular construction use scaled \(p=251,\ k=391\)
in the previous empty five-turn design. Fix the central
turn 2, both branches and \(s=182,190,195,196,200\).
Report every outcome. At degree six choose moments
divisible by \(6!\) off the constant, with two free
integer coordinates per grade chosen by dual rounding.
Check the lattice of all mixed restrictions by the
conic recurrence and the denominator argument. Reject
the witness if strict positivity fails.

For a constructive upper bound use the binomial basis
through order \(n\) on each conic and the mean-square
norm under uniform angle. Price a shortest-vector
bound via LLL, requiring sup norm strictly below one.
Recover every root by a univariate solve and substitution.
Compare \(n=2,4,8,32,17934,2^{19},2^{20},2^{21}\)
with the earlier per-slot jet bound on the same scales.
Test determinant ratios using an independent matrix of
rational circle evaluations and test actual annihilators
on small complete panels including empty and multiple-hit
cases. Charge the separate turn visits and distinguish
the cost of the rank from the number of charts.

## Additional physical comparisons after the short panels

The six small panels use origins \(4,0,20\) and \(3,8,6\)
on branches zero and one respectively at \(S=2,4,8\).
These were chosen by scanning for an example with two
hits on a chart. They test recovery and multiplicity.
The first scaled check at \(s=190\) on branch zero
failed the common maximum-coefficient sufficient test
for positivity. Also check the sum of all normalized
magnitudes, including every originally selected case.

For the physical determinant compare the registered orders
with \(2^{22},2^{23},2^{24},2^{25},2^{26},2^{27}\)
as a separate degree extension. Charge at least a dense
rank-squared array for the tested implementation. Compute
the direct bound on signed representations in the short
coefficient classes, including the maximum count of starts
compatible with one signed pair. Do not infer an annual
gain from a reduction in the required low bits.

## Result

The new bound for a polynomial that vanishes on every
hit at one turn is **83,048,209 low bits** at order
\(2^{21}\). The [earlier per-turn inequality](prime_norm_half_lottery_cubics.md)
gives 83,048,231 bits at that order. This divides the
number of chart calls in that comparison by \(2^{22}\).
The calculation still requires separate calls on an
exponential number of classes. The change in chart
count is not a measured end-to-end speedup.

Conversely, through **83,048,197 bits**, almost every
chart at every depth admits a positive witness at
every locally surviving interior turn, even on the
[empty legal packet](prime_norm_half_lottery_turns.md).
For the same regular charts there is no nonzero
restriction of that degree taking integral values on
unrestricted hits with sup norm below one on the circle.
The two bounds for this particular polynomial strategy
are just 12 bits apart. Integral moment feasibility and
explicit polynomial construction have different upper
bounds below.

## Fixed-turn coefficient lattice

Use the [signed chart and integer-valued test](prime_norm_half_lottery_turns.md).
Write \(k=166096420,\ F=2^{2k-59},\ S=2^s,\)
\(M=F/(2S^2),\ N=32767,\ 0\le i<N\), and
\[
 \begin{aligned}
 f&=6v^2+(6e-1)v+e+8t^2+3t,\quad e=0,1,\\
 (v,t)&=P+S\big(x(1,\lambda)+y(0,4S)\big),\\
 Q&=(f-E)/(2S^2),\quad T=Q/M,\qquad
 \ell=96(E+iF)+31,\quad r=\sqrt\ell .
 \end{aligned}
\]
The chart lies over one \(v\bmod S\) and enforces
\(f=E\bmod4S^2\). Here \(\lambda\) is the chart
slope, independent of the notation for the row stride.
On \(T=i\), let
\(X=24v+12e-2=r\cos\theta,\ Y=16t+3=r\sin\theta/\sqrt3\).
Put
\[
 \omega=\sqrt{-3},\quad \mathcal O=\mathbb Z[\omega],
 \quad z=2\lambda+\omega,\quad C=8S,\quad L=r/(384S^2).
\]
The positive-frequency coefficients of \(x,y\) are
\(LC,-Lz\). Integral homogeneous polynomials of degree
\(j>0\) therefore have top coefficients \(L^j\Lambda_j\)
with
\[
 \Lambda_j=\sum_{a=0}^j\mathbb Z C^a z^{j-a}
           =\mathbb Z z^j+C\mathcal O,\qquad
 [\mathcal O:\Lambda_j]=C.                              \tag{1}
\]
Indeed \(z^j\) is primitive at two since its norm is
odd. The right-hand lattice has index \(C\) and contains
the generators. The first and last adjacent minors of
the generators have absolute determinants
\(C\,\mathrm{Norm}(z)^{j-1}\) and \(C^{2j-1}\), with
gcd \(C\). This proves equality.

For \(\binom xa\binom y{j-a}\) factor out \(L^j/j!\).
The remaining lattice \(\Gamma_j\) has generators
\(\binom ja C^a z^{j-a}\) up to signs. Its exact index is
\[
          [\mathcal O:\Gamma_j]=C u_j,\qquad
          u_j=2^{\nu_2 j}3^{\nu_3 j}.                     \tag{2}
\]
The same pair of minors gives an upper divisor \(Cj\).
At two, every generator except \(z^j\) contains
\(C2^{\nu_2j}\), by
\(\nu_2\binom ja\ge\nu_2 j-\nu_2 a\) for \(a\ge1\).
At three every imaginary coordinate contains
\(3^{\nu_3j}\). In its term with odd power \(l\)
of \(\omega\), use
\(\binom ja\binom{j-a}l=\binom jl\binom{j-l}a\)
and \((l-1)/2\ge\nu_3l\). At a prime \(p\ge5\)
put \(b=p^{\nu_p j}\). Pair \(C^j\) with the row
for \(a=j-b\). Lucas gives a unit binomial factor
and Frobenius gives the coefficient of \(\omega\)
in \(z^b\) equal to \(1\) or \(-1\bmod p\).
This removes every other prime.

These are top lattices of the displayed families of
generators. The full degree-\(D\) lattice on unrestricted
hits may contain additional lower-grade rows obtained
by cancellation. The lower bound below accounts for
all such rows. For the constructive bound it suffices
to lift a basis of (2) at every grade.

## Low-degree witnesses after conditioning

### What makes a coefficient unusually short

Let \(D=2^{21}\) for the bounds, and set
\[
 s_*=k/2-13=83048197,\qquad
 R_s=2^{1024}D!\,2^{2(s-s_*)},\qquad 1\le s\le s_* .
\]
Call a chart exceptional if for any \(1\le j\le D\)
its \(\Lambda_j\) contains a nonzero vector of modulus
below \(R_s\). This definition is independent of
the proposed turn. The least radius in the row obeys
\[
 r\ge 2^{k-30}\sqrt{192\cdot401408},\quad
 \log_2 L\ge .51487367+2(s_*-s).
\]
In particular, on a regular chart the magnitude of
every nonzero top harmonic coefficient of every
degree-\(D\) restriction of actual degree \(j>0\)
is at least \(L^j R_s/D!\ge2^{1024}\).
Here we use the [local denominator argument](prime_norm_half_lottery_turns.md)
which clears by \(D!\) after reduction to the actual
degree. At odd primes interpolate on the dense plane
and divide by the primitive conic. At two the two
unit-separated roots for \(x\) at every \(y\) make
the remainder \(A(y)+xB(y)\) integer-valued in both
coefficients. Intersect the local integral images.
The argument covers the entire restricted lattice.

A slot survives the local test precisely when there is
no odd inert prime with
\(\nu_p(\ell)=2m-1,\ 3p^m-1\le D\). On such a slot
the restricted constant subgroup is \(\mathbb Z\)
by the mixed finite difference and digit masks.
A circle sup norm below one bounds every Fourier
coefficient by less than one. It follows that any
such small polynomial must restrict identically to
zero on a regular chart. This applies to the stated
integer-valued class of polynomials and the sup norm
on the whole ellipse.

### Counting and inverting the exceptions

For fixed branch and row the chart slopes cover one
class modulo four inside \(\mathbb Z/(4S)\). Indeed
the [slope valuation](prime_norm_half_lottery_lines.md)
is \(\nu_2(\lambda-\lambda')=2+\nu_2(v_0-v'_0)\)
for distinct low coordinates. In the coefficient
coordinates \(1,\omega\),
\[
 \nu_2\det(z(\lambda)^j,z(\lambda')^j)
     =1+\nu_2(\lambda-\lambda')+\nu_2 j.                  \tag{3}
\]
To see this take \(z(\lambda)\overline{z(\lambda')}\).
Its real part is odd and its imaginary coefficient
is \(2(\lambda'-\lambda)\). Raising to an odd power
preserves that valuation by expansion, and each
squaring adds exactly one.

For a nonzero \(\beta\in\mathcal O\) with common
dyadic coordinate valuation \(h\), membership in
(1) means \(\det(\beta,z^j)=0\bmod C\). After
division by \(2^h\), the primitive direction is
determined projectively modulo \(2^{s+3-h}\)
when this precision is positive. Thus (3) bounds
the number of classes by \(\min(S,2^{h+\nu_2j})\).
For direct inversion put \(a=\min(s,h+\nu_2j)\).
Check \(v_0=0\) first modulo \(2^{3+a}\) in the
determinant condition. A failure excludes all
classes. Otherwise each further bit has exactly
one lift since the change of direction at the
next input bit has exactly the current valuation.
This gives one \(v_0\bmod2^{s-a}\) in at most \(s-a\)
single-bit steps. The [replay](prime_norm_half_lottery_grades.py)
compares the returned progression to enumeration.
Each step needs a slope evaluation, conjugate-power
arithmetic and a determinant at sufficient precision.

Counting coefficient pairs in a square at fixed
\(h\) gives at most \(9(R_s/2^h)^2\) possibilities
when \(2^h\le R_s\), and none above. Summing yields
\[
 f_s=\Pr_{\text{uniform low class}}(\text{exceptional})
 \ \le\ \frac{18 R_s^2}{S}\sum_{j=1}^D 2^{\nu_2j}
 \ \le\ 2^{-1016814}.
\]
The sum is \(D+21D/2\), and
\(\log_2(D!)=41014653.03535775\ldots\).
The bound increases with \(s\) and applies
deterministically at each row. Locating one exceptional
direction avoids full traversal, but listing all these
flags still costs too much. At \(s_*\) alone use
\(j=1,\ \beta=a+\omega,\ 0<a<R_{s_*}/2\), with
\(a\equiv2\lambda\bmod8\) for the branch. Each
gives a distinct slope from \(2\lambda=a\bmod8S\).
There are over \(2^{41015671}\) of them.

### Why prioritizing these classes misses the signed hits

Write \(B_0=2^b,\ b=d-4,\ K=2^{2k-63-b}\) for
the [packet law](prime_norm_half_lottery_runs.md).
At both proof depths \(s_*\le b<k-19\). The chart
slopes only need \(E\bmod S\), so the flags above
are independent of the random anchor. For fixed row
and stride the initial anchor is uniform on \(K\)
choices. Both signed coordinates of a hit satisfy
\(|v|,|t|<2^{k-20}\). For one low class there are
at most \(2^{k-19-s}\) possible \(v\). At each \(v\)
the second summand must take one prescribed value
modulo \(B_0\), allowing at most \(2^{k-19-b}\)
choices of \(t\) by the odd difference quotients.
A pair fixes at most one anchor over **all** turns
since \(K B_0=F/16\) and successive turns differ by
\(F\). The expected number of representations in
all exceptional classes at this depth is therefore
at most \(2^{25} f_s\) per row and branch.

Charge two packets, 1,024 rows, two branches and fewer
than \(2^{27}\) depths. The chance of even one signed
hit in the union is below **\(2^{-1016750}\)** by a
first-moment bound. No independence of the classes,
prime indicators or turns is used. This rules out
searching only these exceptional classes for a hit.
They cannot safely be omitted from a deterministic
parity computation on the strength of that probability.

### Positive angular law and pairwise integer support

At each actual harmonic grade extend the previous
integral expectation across the free rank-two quotient
of restrictions. These quotients are saturated since
the filtration uses vanishing higher harmonic coefficients.
Starting at mass one fixes every constant. Identify
the new complex moment \(m_j=\mathbb E e^{ij\theta}\)
with its two real coordinates. An initial extension
is possible by linear inversion. Shifting \(m_j\)
by the real dual of the lattice
\(2L^j\Lambda_j/D!\), with conjugation as appropriate,
preserves the integral values. If \(\mu_j\) is the
shortest modulus in \(\Lambda_j\), a Gauss-reduced
basis has dual vectors of lengths at most
\(2/(\sqrt3\,\mu_j)\) by the angle bound. Round in
their parallelogram to get
\[
              |m_j|\le D!/(\sqrt3 L^j\mu_j).
\]
On every regular chart the density
\(1+2\operatorname{Re}\sum_{j=1}^D m_j e^{-ij\theta}\)
relative to uniform angle has distortion below
\(2^{-1000}\). This single law satisfies all the
mixed congruences.

The grade-one lattice is also the spatial kernel
under \((a,b)\mapsto2b+\omega a\). Its area is
\(8\sqrt3 S\). A Gauss-reduced basis has longest
vector at most \(16S/\mu_1\). The [common mod-512
grid for any two lines](prime_norm_half_lottery_turns.md)
can be transported to that basis. Each basis step in
\((X,\sqrt3Y)\) has length \(\sqrt{192}S\) times
the corresponding kernel length. The normalized
error from rounding to that grid is at most
\[
              2^{17} S^2/(r\mu_1)<2^{-1000}.
\]
In particular the previous two-direction separation
argument applies with its radial move \(2^{-120}\),
gradient bound \(20D^2\) and density above one half.
The integer marginal quadrature at the boundary
also applies with the new error bounds.

Thus every interior survivor passes the mixed and
paired test on every regular chart, even with all
constraints recomputed after conditioning. At a
boundary slot the pair of squared coordinate moments
can already force a genuine hit. The [row calculation](prime_norm_half_lottery_turns.md)
gives probability above .9999372 of an interior
survivor. Given any deep witness, its pushforward
to each ancestor satisfies the corresponding mixed
congruences by the integral affine inclusion of
classes. Projected lines pull back to integer affine
forms, which can be made primitive by translation
and division by the content. True local lifts and
the common ring are preserved. This supplies a
consistent path of witnesses for each regular leaf.

### Uniform result on inert-rough labels

There is a separate bound without a slope exception
for the continuous law alone, if no odd inert prime
through \(D\) divides \(\ell\). This is a necessary
condition for primality in the target size range.
At actual harmonic grade \(j\), one can clear the
restricted representative by
\[
      b_j=\gcd\big(D!,\ 3^j\lfloor7j/3\rfloor!\big).
\]
Here is a local proof for restrictions of polynomials
integer-valued on the unrestricted hit set.

* At two the unit-separated roots and actual degree
  of the remainder allow \(j!\). At three use the
  signed coordinates \(v,t\), whose chart change is
  invertible there. Divide by the conic in \(t\).
  On the residue class of \(v\) making \(t=1\)
  a solution modulo three, both \(t=\pm1\) lift to
  separated simple roots. The remainder coefficients
  in \(v\) are integer-valued on this class. Interpolating
  on \(v_*+3\mathbb Z_3\) costs at most \(3^j j!\).
* For \(5\le p\le D\) write \(U=X+\omega Y,\ V=X-\omega Y\).
  At a split prime use \(U\) a unit and \(V=\ell/U\),
  and reverse their roles for the other side. Write
  the restriction as a constant and powers of \(U,V\)
  through order \(j\). Multiplying by \(U^j\) gives
  a polynomial of degree at most \(2j\). Its coefficients
  at exponents \(j,\ldots,2j\) give the constant and
  the positive \(U\)-powers directly, even when \(p\mid\ell\).
  The reversed interpolation supplies the \(V\)-powers.
* At an inert prime work over the unramified quadratic
  extension. Since \(\ell\) is a unit, the norm fiber has
  \(p+1\) classes modulo \(p\), each with \(p\) lifts
  per successive digit. Interpolate the same polynomial
  in \(U\), using these norm points. Now dividing the
  coefficients for the negative powers by powers of
  \(\ell\) costs nothing. Conjugation interchanges the
  two sides, giving a representative over the base field.
* In both interpolations take \(2j+1\) points balanced
  recursively among residue classes. Each Lagrange
  denominator has valuation at most
  \(\sum_{a\ge0}\lfloor 2j/((p-\chi)p^a)\rfloor\),
  with \(\chi=1\) for split and \(-1\) for inert.
  Indeed there are at most the ceiling of the mean
  number in a class at each level, including the
  point itself. The sum is at most
  \(\nu_p(\lfloor7j/3\rfloor!)\) since the first split
  prime here is seven. Primes above \(D\) are already
  covered by \(D!\).

Intersect the local images as before. The resulting
denominator obeys \(b_j\le3^j D^{7j/3}=3^j2^{49j}\)
at the stated cap. Through \(s=83048170\) we have
\(L>3\cdot2^{51}\), and now \(\mu_j\ge1\) suffices
for a positive angular law by the geometric series.
The almost-everywhere result reaches deeper and
includes all slots surviving the original local test.

## A complementary exactness bound

For each \(j=1,\ldots,n\) choose two integral
combinations of binomial polynomials lifting a basis
of (2). Along with 1 these give \(m=2n+1\) independent
restrictions. Use the orthonormal angle coordinates
\(1,\sqrt2\cos(j\theta),\sqrt2\sin(j\theta)\).
The change of basis is block triangular. By (2)
its determinant in absolute value is
\[
 \Delta_n=(16\sqrt3 S)^n L^{n(n+1)}
                  \prod_{j=1}^n\frac{u_j}{(j!)^2}.          \tag{4}
\]
Indeed the area of a top block is
\(2\sqrt3 C u_j L^{2j}/(j!)^2\). The ordinary integral
basis from (1) omits the product in (4).

At \(D\ge2n\) every entry of the polynomial Gram
matrix is integral under a feasible measure. In
orthonormal angle coordinates the trace is always
\(2n+1\), since each sine/cosine pair contributes
two pointwise. Thus the determinant in the lifted
basis is at most \(\Delta_n^2\), with equality for
uniform angle. If \(\Delta_n<1\), the Gram matrix
is singular. Some nonzero trigonometric polynomial
of degree at most \(n\) vanishes on the support,
which therefore has at most \(2n\) points.

At \(D\ge4n\) require the two coordinate marginals
separately to match integer-site moments as above.
For each coordinate the square of the product of
linear factors at the distinct support values has
degree at most \(4n\). Its expectation is zero, so
the matching measure has support among these values.
Vandermonde inversion recovers the same positive
masses. Every support coordinate is integral, giving
a genuine hit. At \(D=2^{21}\), singularity alone
is guaranteed at **83,048,228** bits using \(n=D/2\),
and a genuine hit at **83,048,269** using \(n=D/4\)
with individual integer marginals. The former
inference stops at finite support.

For an additional borderline case, suppose all pairs
are matched and the actual support has \(D/2+1\)
points. The following argument assumes \(D\) even
and at least four. By compactness of distributions
on the finite integer ring, matching extends to
arbitrary real directions after dropping the local
line constraint. Pick three consecutive support
points and project onto a normal \(U\) to the chord
joining the outer two. There are \(l\le D/2\)
distinct values \(u_i\), with the middle point
alone in its fiber. Choose an independent \(V\).
For each \(\epsilon>0\) take a common grid law for
\(U,U+\epsilon V\). The squared vanisher forces
the exact \(U\) law as above. Along a convergent
subsequence, subtract the moment equations for
\(R(U+\epsilon V),R(U)\) and divide by \(\epsilon\).
Interpolation of \(R'\) gives equality of conditional
first moments of \(V\). Then take
\(R'=\prod_i(t-u_i)Q_0(t)\) with \(\deg Q_0\le l-1\).
The first variation vanishes identically. Divide by
\(\epsilon^2\) and interpolate \(R''(u_i)\) to recover
the conditional second moments. The singleton has
zero conditional variance, giving a genuine integer
site. This argument does not settle arbitrary larger
finite supports.

## Constructive recovery at one turn

One can also find the actual sites directly without
solving a moment feasibility problem. Build the
Gram matrix of the lifted polynomials for **uniform**
angle. It is rational, since odd coordinate moments
vanish and the squared radius is integral. Clear
denominators by a common multiplier. Apply exact
Gram-form LLL with Lovász parameter \(3/4\) and
half-size reduction. In the unscaled mean-square
metric the first vector gives a polynomial \(P\)
with
\[
 \|P\|_\infty\le\sqrt m\,\|P\|_2
       \le \sqrt m\,2^{(m-1)/4}\Delta_n^{1/m}.             \tag{5}
\]
The first step uses the constant squared evaluation
norm \(m\) of the orthonormal angle functions.
When (5) is strictly below one, \(P\) vanishes on
every integer chart point of this turn by integrality.
It has nonzero restriction since the chosen lifts
are independent. Thus it has no common factor with
the nonsingular conic. Clear polynomial denominators,
eliminate \(y\), find the integer roots in \(x\)
of the nonzero resultant of degree at most \(2n\),
solve the quadratic in \(y\) at each root and check
the original signed equation. Each recovered
representation toggles its slot, including all
multiplicities from distinct sites. The conic
leading coefficient in \(y\) is nonzero and constant.
This procedure has no exceptional conic factor to
remove. It works with a separately built lattice for
each turn. No moment-degree limit is needed for (5).

### Directed physical scan

Use the radius upper bound
\(2^{k-30}\sqrt{192\cdot434175}\). In \(\log_2\Delta_n/n\)
the slope in \(s\) is \(-(2n+1)\). For (5) add
\(m(\log_2 m+n)/(2n)\) before solving for the crossing.
For the product use
\[
 \sum_{j=1}^n\log j!=(n+1)\log n!-\sum_{j=1}^n j\log j.
\]
Directly sum small orders. For the rest integrate
\(x\log x\) from 1 to \(n\), add \(n\log n/2\)
and an error between zero and \((\log n)/8\)
to bound the second sum. This follows by integrating
the trapezoid error kernel against \(1/x\), since
the kernel on a unit interval is between zero and
\(1/8\). Also use
\(\prod u_j=2^{\nu_2(n!)}3^{\nu_3(n!)}\).
The [directed scalar scan](prime_norm_half_lottery_grades.py)
checks both adjacent integers at every listed crossing.
The comparison column uses the earlier [per-slot
jet inequality](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.md).

| Order \(n\) | Ordinary Gram | Binomial Gram | Constructive (5) | Earlier per-slot | Dense entries, \(\log_2\) total |
|---:|---:|---:|---:|---:|---:|
| 2 | 99,657,838 | 99,657,838 | 99,657,839 | 99,657,854 | 99,657,870.64 |
| 4 | 92,275,776 | 92,275,775 | 92,275,776 | 92,275,790 | 92,275,809.34 |
| 8 | 87,933,386 | 87,933,385 | 87,933,386 | 87,933,400 | 87,933,421.17 |
| 32 | 84,325,862 | 84,325,861 | 84,325,862 | 84,325,876 | 84,325,901.04 |
| 17,934 | 83,050,513 | 83,050,507 | 83,050,508 | 83,050,526 | 83,050,565.26 |
| \(2^{19}\) | 83,048,277 | 83,048,269 | 83,048,269 | 83,048,290 | 83,048,336.00 |
| \(2^{20}\) | 83,048,237 | 83,048,228 | 83,048,229 | 83,048,251 | 83,048,298.00 |
| \(2^{21}\) | 83,048,218 | 83,048,208 | 83,048,209 | 83,048,231 | 83,048,280.00 |
| \(2^{22}\) | 83,048,208 | 83,048,198 | 83,048,198 | 83,048,221 | 83,048,271.00 |
| \(2^{23}\) | 83,048,203 | 83,048,192 | 83,048,193 | 83,048,216 | 83,048,268.00 |
| \(2^{24}\) | 83,048,200 | 83,048,189 | 83,048,190 | 83,048,213 | 83,048,267.00 |
| \(2^{25}\) | 83,048,199 | 83,048,188 | 83,048,188 | 83,048,212 | 83,048,267.00 |
| \(2^{26}\) | 83,048,198 | 83,048,186 | 83,048,187 | 83,048,212 | 83,048,268.00 |
| \(2^{27}\) | 83,048,198 | 83,048,186 | 83,048,186 | 83,048,211 | 83,048,269.00 |

The last column charges \(2^{s+12}N m^2\) entries
over two complete packets, both branches and every
turn at the constructive cutoff. The smallest value
on the grid occurs at \(2^{25}\), marginally below
the \(2^{24}\) value before rounding. Just one bit
per entry at 320 decimal GB/s costs more than
\(2^{83048199}\) years. A single rank-67,108,865
array at that order needs over 562 TB even at
one bit per entry. The actual signed rational
Gram entries, transforms, coefficient generation,
LLL work, root isolation, validation, retries and
memory traffic increase the cost. Even one turn
at that depth has \(2^{83048188}\) classes in
one branch. Retire explicit traversal. The bound
does not price every possible compressed method.

## Replay and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_grades.py
~~~

* Seed 169. Complete Hermite row reductions gave 26,520
  matching indices. All 13,260 sampled powered-direction
  valuations matched (3). All 1,664 inverse queries
  returned exactly the 14,311 low addresses found by
  direct search, including empty and multiple classes.
* For the legal scaled five-turn window take \(p=251\),
  \(k=391,\ F=2^{723},\ B_0=2^{311}\). The five labels
  have valuation one at 11, 17, 23, 29 and 41 respectively.
  Impose \(Q(0,0)-2M=0\bmod720\) by the dyadic lift
  and a separate odd congruence. Force all nonconstant
  moments to be divisible by 720. At each grade the
  top homogeneous conic multiples give the recurrence.
  Complete their rows with two lifts of a basis in (1).
  The matrix has determinant \(\pm1\) since the
  homogeneous kernel consists of integral multiples
  of the primitive top form. Solve the recurrence
  exactly, then adjust the free pair by multiples of
  720 using the reduced two-dimensional basis. The
  two changes independently control the real and
  imaginary components of the new harmonic. Verify
  each recurrence and all divisibilities. At odd
  primes the ordinary binomial basis suffices.
  At two the cleared remainder has constant divisible
  by the dyadic part of 720, by evaluating at the
  nearby even root with \(y=0\).
* On both branches at \(s=182\) the angular distortions
  are below \(1.7\cdot10^{-26}\). At 190 the first
  maximum-coefficient test failed on branch zero.
  Directly summing twice the absolute coefficients
  bounds the distortions by .315671 and .034165,
  giving positive densities on both branches.
  At 195, 196 and 200 on both branches at least one
  chosen Fourier moment exceeded one in magnitude.
  Those six particular roundings fail. Other choices
  remain possible.
* Twelve independent determinant checks used rational
  parametrizations of the unit ellipse and direct
  evaluation of all basis polynomials. The Gram
  construction uses the exact even moments from
  integration of powers of sine and cosine. Removing
  one evaluation point gave twelve rank defects and
  24 projected vanisher and Vandermonde checks.
* The order-five construction on the six selected
  small panels recovered exactly the 27 signed sites
  found by independent enumeration. Of 168 chart-turn
  cases, 148 were empty and seven contained two sites.
  The signed counts gave seven odd slots when tabulated
  per panel. The panels use separate origins. A further
  14 scaled cases recovered all four planted endpoints
  at \(s=109\) and no points on the ten certified
  empty turns at \(s=207\). Each case checked (4),
  (5), exact Gram transformation, the actual returned
  norm and the final signed substitutions. FLINT used
  exact Gram mode with its default reduction parameters
  and the returned vector was certified directly.
* Two prime-researchers independently derived the
  local and global lattice bounds, the finite-support
  argument and the constructive reduction. The replay
  and proofs concern signed representations. There are
  no new prime labels, training results or empirical
  enrichment estimates. Six low-priority M4 Python
  invocations and two rule-page reads used 7.52 CPU
  seconds, 9.28 summed wall seconds and 72,826,880
  bytes peak RSS. Of this the final replay used
  4.60 CPU seconds and 4.82 wall seconds. No GPU or
  cloud compute.

## Discovery model

Retain the [unguarded two-packet calculation](prime_norm_half_lottery_runs.md)
with uniform independent starts and slopes, 1,024 rows,
32,767 turns, no initial exclusions beyond the unit
conditions at two and three, zero prior exclusions
and Dirichlet GRH for the distribution estimate.
Eligible prime anchors at fixed slope and position
exceed \(2^{221461753}\) and \(2^{166096735}\).
The .52667404 and .52470821 conditional floors
require full acquisition in 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds. These budgets
charge input, 10,800 seconds setup, bitmap and
rank selection, 75 reserve days, a primary proof
and an independent signed replay. Each proof
path has 553,654,609 or 498,289,591 squares and
996,578,221 or 830,483,167 linear operations at
.0066899224 and 0–.001 T4 seconds respectively.
The explicit search above exceeds both budgets.

The [direct estimate](prime_near_precision.md) remains
**139,017–159,354 years for 50%** on one M4 thread
and one T4 under pilot prices and independent final
survivors. Both the [EFF listing](https://www.eff.org/awards/coop)
and [official rules](https://www.eff.org/awards/coop/rules)
returned HTTP 200 on December 20. The $150,000 tier
for at least 100 million decimal digits remains listed.
Priority among valid claims uses the earliest verifiable
UTC proof of primality. A distinct prime needs a
deterministic certificate, full methods, code, hardware
and time records, unrestricted reproducibility, independent
verification and prior publication in a refereed journal
with EFF-approved review. No qualifying discovery.

**Next experiment.** Look for reuse across charts and
turns before reducing a lattice per call. Test whether
the graded circle lattices can be transported by an
angle change or by a rational change preserving all
lower harmonic spaces. Measure how many distinct
reductions survive and whether a weaker summary can
still recover signed parity. Charge any grouping key
and every required individual correction.
