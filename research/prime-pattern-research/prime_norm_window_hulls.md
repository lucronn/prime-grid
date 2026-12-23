# Skipping empty arcs and sharing an auxiliary polynomial

## Protocol · 2026-12-20

Keep the [joint address draw](prime_norm_window_annuli.md)
and the calendar with one primary and independent replay.
Test three ways of avoiding the full tangent scan.
Use exact algebra first, then small offline arithmetic,
one low-priority M4 thread, no production draws, GPU,
cloud expenditure or predictive holdouts.

* Try to certify an angular interval empty by any convex
  enclosure of its real arc and a congruence modulo any
  divisor of the full rank step. Allow adaptive cells,
  actual rank selection and direct checks of admitted
  lattice points. Seek a lower bound above \(2^{20000000}\)
  on the sum of cell count and spurious interior points.
  Try first a guaranteed affine lattice, then the complete
  conic modulo the step and a directional Fourier estimate.
  Check the affine lattice, transformed tent and angular
  averaging separately at small scales.
* Replace line corrections by an integer polynomial of
  degree \(d\) vanishing on every true site in a segment.
  Try both a single rank and **one reduction for all ranks**.
  Compare a fixed and a rank-dependent normal origin. Use
  an exact conic change of variables and a weighted
  coefficient lattice. Test both coordinate orientations,
  signs, first and last rank and an interior rank, the
  determinant and the strict norm guarantee. Remove every
  identically vanishing specialization before recovering
  points. Force an exceptional specialization as a control.
  Recover true sites by exact integral roots. Test a
  sign error and loss of rank dependence. Price the
  degree sweep and address length, and try to prove a
  lower bound for this polynomial strategy even with a
  degree chosen after seeing the draw.
* Revisit centered unary sections on the [first parity
  query](prime_norm_window_zero.md). Test redistributing
  the offset between the factors after all high-order
  products contract. Seek a lower bound on the dimension
  of a shared table using the actual masked replies
  across the 24 quartets. Test the triangular coefficient
  identity on complete small periods, including shifts
  past both cyclic endpoints, repeated summands and
  cancellation. Bound one-origin cost separately if possible.

Compare the best exact route with the supplied-address
decoder, separate rank scans and the cost of acquiring
the occupied addresses. The end-to-end criterion includes
all positions, proof, verification, transfers and risks.

### Refinement before the first parent replay

On the unfiltered three-dimensional test, try to
force persistent false triples by the lattice covering
radius and a count of small simultaneous denominators.
At the full \(K\) congruence, test the directional
mean of a product of two tents using the conic sum.
Test all dyadic ancestors on a scaled positive arc.

For the polynomial take a centered rank \(s\), normal
and tangential variables \(U,V\), and weights
\(B=2^{20}L^2,\ C=2^{20}TL,\ n\). In the shared
rank-dependent frame test both \(j+k\le d\) for
\(s^j\) times a degree-\(k\) pair and the one-rank
basis. Compare the rank-independent frame \(2j+k\le d\)
by its determinant. Use exact integer reduction
transforms and weighted sums. Count the nullity of
the short rows. Include a planted pair of sites in
one segment and translated empty controls. Sweep
the theoretical degree bounds without building
target-size matrices. For the converse, allow
polynomials integer-valued in both original integer
coordinates with rational coefficients. Try
interpolation on rational rotations and on the
real circle, with exact miniature denominator checks.

For the contracted sections test the triangular
diagonal, then a stronger recursive support inequality
on the actual summed low-index table. Use subcubes
of dimension eight, retaining full within-quartet
dependence and 24 independent quartets. Check the
same result on a folded table and test a fixed origin
as a control.

### Refinement after the planted controls

The first highly regular plants did not pass all
nullspace controls. Repeat with a reproducible
small interior perturbation, preserving the original
double-site case. Test the old regular plants again
to identify the exceptional behaviour. Include
translated empty segments. For the real-width
converse test the rational rotation denominators
at all small primes including 2 and 3.

For lifted convex cells, test an additional polynomial
shear before the full-step congruence. Charge the
absolute curvature only on its large set using
divided differences. Check at least degree 700,000
with a \(2^{67}\)-cell limit. In the unsheared
case also test the direct lattice of one dyadic
tangent class. For the scalar-origin table check
the full recursive inequality on every table of
width four by a separate agent and on translated
monomial products in the parent replay.

## Results

A quadratic auxiliary polynomial gives an exact
**99,657,882-bit address including the rank**.
A cubic with the rank as a variable gives one
**97,703,799-bit address across all ranks**. These
are addresses of segments. One can recover all
the sites in a supplied segment, or certify it
empty, without the previous ambiguity debit.
The earlier [joint tangent decoder](prime_norm_window_annuli.md)
used up to 110,808,414 bits at this group capacity.
At higher degrees the guaranteed address length
approaches half the coordinate length. The largest
reductions then have prohibitive dimension.

Three attempted ways of skipping the search still
cost too much.

* For the ordinary 32,768-rank tangent scan, more
  than \(2^{110730933}\) false triples pass even
  every ancestor test in the dyadic tree.
* Even requiring the full congruence, \(2^{67}\)
  convex tests after individually chosen polynomial
  shears of degree up to 750,000 cannot cover one
  positive arc without a cell containing more than
  \(2^{67}\) false points. A bound on small
  integer-valued polynomials lets the same test
  mix both kinds of cells.
* For the [centered parity](prime_norm_window_zero.md),
  after summing all high coefficients, the mean
  number of nonzero low sections over reallocations
  of the offset exceeds \(2^{178}\) with probability
  above .39261 under Dirichlet GRH. This does not
  price a particular, adaptively chosen origin.

## One polynomial for a segment

Use [the same sampler](prime_norm_window_annuli.md).
Put \(r=166096404,\ T=2^r,\ X=T^2,\ A=2^{110730963}\),
\(M_0=WJ,\ K=AM_0,\ P=T^2/2^{18}\). The wheel
contains the odd primes 5 through \(2^{25}\)
and the extra product \(J\) preserves the 7,284
guard squares. Use no historical exclusions.
For one band let \(t\) include its translate and
\(t_i=t+iK,\ 0\le i<n\le65535\). Write
\[
 \begin{aligned}
 F&=2x^2+x+9v^2-2v,\qquad p=12x+3,\quad q=18v-2,\\
 p^2+2q^2&=72F+17,\quad
 N_s=72t_i+17,\quad s=i-\lfloor n/2\rfloor .
 \end{aligned}
\]
All exact targets have \(T^2\le N_s<2T^2\).
Use the earlier two charts, normal sign and free
interval \([-T/8,T/8)\). In a segment of length
\(L\), take the free coordinate at its left edge
and the signed rounded normal root at the top
rank. Skip impossible charts as in the earlier
decoder. This gives \(p_0,q_0\) and
\(N_0'=p_0^2+2q_0^2\ge T^2/2\) on a segment
containing any site. Indeed the free displacement
is at most \(L\) and the normal displacement at
most \(20L\), by the same derivative proof for
every length used below. Check the norm lower
limit before reducing. The two coordinates at
the center are integral with odd norm.

For the shared calculation set
\[
 U=p_0p+2q_0q-(N_s+N_0')/2,\qquad V=p_0q-q_0p .
\]
On a site, \(2U=-(p-p_0)^2-2(q-q_0)^2\).
Thus \(|U|\le B=2^{20}L^2,\ |V|\le C=2^{20}TL\).
The exact inverse uses \(D=U+(N_s+N_0')/2\):
\[
       N_0'p=p_0D-2q_0V,\quad
       N_0'q=q_0D+p_0V,\quad 2V^2=N_sN_0'-D^2 .
\]
No Taylor expansion error occurs. Alternatively
freeze the \(N_s\) in the definition of \(U\)
at the central rank. This also fits the displayed
bounds if \(L^2\ge nK\), and then \(D\) is
independent of \(s\) in the new coordinates.

### The weighted lattice

Take one integral monomial \(s^j\) at spatial
degree zero, and a pair \(s^j p^k,s^j p^{k-1}q\)
at each allowed positive \(k\). Replace \(p,q\)
by \(U,V\) in the names of the target basis,
reduce \(V^2\) as above, and weight a column
\(s^j U^{k-h}V^h\) by \(n^j B^{k-h} C^h\).
The spatial cutoff \(d_j\) is

* \(d_0=d\) with only \(j=0\) at one specified rank,
* \(d_j=d-j\) with the rank-dependent center,
* \(d_j=d-2j\) with the frozen center.

Retain all nonnegative cutoffs. Substitution
preserves these spaces since the rank dependence
of \(D\) costs one degree in the moving frame,
and each new power of \(s\) in \(V^2\) costs two
spatial degrees in the frozen frame. The top
spatial pair at degree \(k\) has determinant
\((N_0')^{-k}\). For \(k=1\) this follows from
the inverse. Multiplication by \(p\) at the top
degree acts on the pair by the same two-by-two
map, because \(2V^2\) has top term \(-U^2\).
Lower spatial terms preserve triangularity.

Put \(m=\sum(2d_j+1),\ a_*=\sum d_j^2,\ b_*=\sum d_j\)
and \(J_*=\sum j(2d_j+1)\). The scaled lattice
determinant is exactly
\[
       \mathcal D=n^{J_*}B^{a_*}C^{b_*}
                          (N_0')^{-(a_*+b_*)/2}.
\]
The replay clears the common denominator by
\((N_0')^d\), introducing the single \(q\) before
the \(p\)'s in each product. The half in the
identity for \(V^2\) then cancels against \(2q_0\).

A lattice vector with weighted one-norm below
one yields an integer polynomial zero at all true
sites. Classical LLL suffices if
\(\sqrt m\,2^{(m-1)/4}\mathcal D^{1/m}<1\).
The code checks this with integer exponents,
rounding \(\log_2 m\) up and \(\log_2 n\) to
16, using
\[
 \log_2\mathcal D\le
 20.5(a_*+b_*)+16J_*+(2a_*+b_*)\log_2 L-a_*r .
\]
Thus a single rank allows leading length
\(T^{d/(2d+1)}\); the shared moving frame gives
\(T^{(2d+1)/(4d+5)}\) for fixed \(d\).
The dimension in that frame is \((d+1)^2\).

### Exact recovery, including exceptional ranks

All independent short rows annihilate the actual
monomial vector. If all \(m\) rows are short, the
segment is empty. With \(m-1\) such rows the
nullspace has dimension one. Normalize by the
constant entry, recovering \(p,q\) and, in the
moving frame, \(s\). Check all conditions including
integrality, rank, segment, chart, sign and the
original equality. At a single rank omit the rank
coordinate. A zero constant in the nullspace
excludes a site.

For fewer rows, choose one short polynomial and
write its normal form as \(a_s(p)+q b_s(p)\).
Both coefficients can vanish identically at a
particular \(s_0\). Divide out the common monic
factor \(s-s_0\) to full multiplicity in the
integral coefficients. This division is valid
also in the transformed normal form because
at \(s_0\) the spatial change of basis remains
invertible. Multiplication by \(s-s_0\) increases
the weighted one-norm by at least the factor
\(n-|s_0|\ge n/2\) by the reverse triangle
inequality. Thus for \(n\ge2\) the quotient
still has norm below one, including at the
exceptional rank. Iterate as needed. At a fixed
rank the original nonzero normal form suffices.

The nonzero eliminant
\[
                 2a_s(p)^2-(N_s-p^2)b_s(p)^2
\]
has degree at most \(2d\). Nonvanishing follows
from the simple zeros of \(N_s-p^2\). Isolate
integer roots by a univariate real-root algorithm,
check both signs of \(q\), and recheck each original
constraint. This fallback charges up to \(n\)
specializations. At fixed degree the work per
supplied address is polynomial in the input bits
per specialization. The nullspace route can avoid
this loop. The clustered test required the fallback.

### Address and dimension

With up to 256 quartets use eight group bits, two
translate bits, a chart and sign, and \(r-2-\log_2L\)
segment bits. A single-rank calculation uses another
16 bits. The [degree sweep](prime_norm_window_hulls.py)
takes the first degree attaining the largest
sufficient dyadic length through 65,536. The last
three rows are arithmetic bounds only.

| Frame | Degree | Dimension | \(\log_2 L\) | Address bits |
| --- | ---: | ---: | ---: | ---: |
| Single rank | 2 | 5 | 66,438,548 | 99,657,882 |
| Sharing ranks | 2 | 9 | 63,883,210 | 102,213,204 |
| Sharing ranks | 3 | 16 | 68,392,615 | 97,703,799 |
| Single rank | 65,470 | 130,941 | 83,047,557 | 83,048,873 |
| Sharing ranks | 12,735 | 162,205,696 | 83,038,517 | 83,057,897 |
| Frozen center | 17,940 | 160,948,711 | 83,041,352 | 83,055,062 |

The gain is in guaranteed coverage per address.
Even the single-rank optimum would need more than
\(2^{83048839}\) addresses for a plain scan of
one positive arc alone. Earlier [modular polynomial
methods](prime_norm_half_lottery_cubics.md) use a
different address and candidate law.

## How far can a small polynomial reach?

The next bound permits an arbitrary rational polynomial
\(P(x,v)\) integer-valued on all integer \(x,v\),
even if the coefficients depend on the actual label.
It must have a nonzero restriction to the conic.
Write the restriction in the other normal form
\(a(q)+p b(q)\) using \(p^2=N-2q^2\). Let
\(m=\max(\deg a,1+\deg b)\), and denote the
leading pair by \(\alpha=[q^m]a,\ \beta=[q^{m-1}]b\).
Use the convention \(\beta=0\) at degree zero.
The original total degree may exceed \(m\).

### Denominators after restriction

If the original degree is at most \(2^{25}\)
then for every physical label
\[
                  E_m\alpha,\ E_m\beta\in\mathbb Z,
             \qquad E_m=4^m36^{2m}(4m)! .                 \tag{2}
\]
For a prime label this holds without the original
degree cap. In particular one cannot evade a height
bound just by adding large multiples of the conic
before making the polynomial integer-valued.

To see this, at a rational prime \(\ell\), first
choose an integral local point \(p_*,q_*\) of norm
\(N\) satisfying the original coordinate conditions
over \(\mathbb Z_\ell\). At two or three solve
\(F=t_i\) by the odd derivative of \(f\) at two
or the unit derivative of \(b(v)=9v^2-2v\) at three,
using the opposite coordinate zero. At every other
wheel prime, the unit conic has a nonsingular point
by the local conic count and lifts. At primes
\(\ell>2^{25}\) and original degree at most \(2^{25}\)
the coefficients in \(x,v\) already have integral
local denominators, by the binomial polynomial
basis and finite differences. The substitutions
divide by 12 and 18, both units there. For the
unrestricted degree assertion on a prime label
use the same local point argument at all unit
primes. At \(\ell=N\) use the two orientations
of an integral representation of this prime by
\(p^2+2q^2\), which exists by the original prime
mark. Both signs of \(q_*\) are locally available
since \(\ell>3\).

Let \(\omega^2=-2\). Set \(D(t)=1+2t^2\) and rotate by
\[
 p(t)=\frac{(1-2t^2)p_*-4tq_*}{D(t)},\qquad
 q(t)=\frac{2tp_*+(1-2t^2)q_*}{D(t)} .
\]
At \(t=36j,\ 0\le j\le4m\) with \(D(t)\) an
\(\ell\)-adic unit, the rotation preserves local
integrality of \(x,v\). Integer-valued polynomials
take integral local values by continuity. At two
and three all nodes work. Otherwise at most two
residue classes are removed, leaving at least
\(2m+1\) nodes. Interpolate the polynomial
\(D(t)^m(a(q(t))+p(t)b(q(t)))\) of degree at most
\(2m\) there. Every interpolation denominator
divides \(36^{2m}(4m)!\) since the selected
differences at \(j\) divide \(j!(4m-j)!\)
after removing the factors 36.

Evaluate at \(1/\omega\) and multiply by
\(\omega^{2m}\). After clearing the interpolation
denominator the result
\[
          (2\omega)^m(p_*+\omega q_*)^m
                         (\alpha+\omega\beta)
\]
is integral in the free basis \(1,\omega\) over
\(\mathbb Z_\ell\). For unit norm the middle
factor is a unit. At \(\ell=N\), the two
conjugate choices generate the unit ideal even
after taking powers, since their sum before
powering is \(2p_*\), a unit. This gives the
same conclusion. Multiplying by \(\omega^m\)
clears the last factor of two as in (2).
A constant restriction therefore cannot be
nonzero and strictly smaller than one in magnitude.

### Interpolating on the real ellipse

Write \(p=\sqrt N\cos\theta,\ q=\sqrt{N/2}\sin\theta\).
The coefficient of frequency \(m>0\) has magnitude
\[
      (\sqrt N/(2\sqrt2))^m
          |\alpha+i\sqrt2\,\beta|
           \ \ge\ (T/(2\sqrt2))^m/E_m .
\]
If the restriction has magnitude below one on
a set of angular measure \(\lambda\) within a
semicircle, choose \(2m+1\) closure quantiles
separated by at least \(\lambda/(2m)\). Multiply
the Laurent polynomial by \(z^m,\ z=e^{i\theta}\).
Interpolating its leading coefficient using chord
length at least \(2/\pi\) times angular distance
gives an upper bound
\[
          (\pi m/\lambda)^{2m}\frac{2^{2m}}{(2m)!}
                       \le(\pi e/\lambda)^{2m}.
\]
Combining the two and using \((4m)!\le(4m)^{4m}\)
gives
\[
                      \lambda<2^{15}m^2/\sqrt T .          \tag{3}
\]
On the positive arc \(T/128\le v\le T/64\)
the angular rate is at least \(10/T\).
The same interpolation works on \(M\ge2m+1\)
isolated integer ordinates by taking every
\(\lfloor(M-1)/(2m)\rfloor\)-th point. Angular
spacing is at least \(M/(mT)\). Thus each
polynomial can handle fewer than \(2^{15}m^2\sqrt T\)
integer ordinates, also true if there are fewer
than \(2m+1\) of them. Covering this arc by
small-polynomial tests of original degree at most
\(2^{25}\) takes at least \(2^{83048130}\)
tests. For prime labels with arbitrary degrees,
the sum of the degrees is at least \(2^{41524090}\)
by summing their squares first. This last charge
applies to explicit degree work. It does not
lower bound arithmetic circuits given a sparse
high-degree expression. The real smallness
hypothesis is essential throughout.

## What survives hierarchical pruning?

### Persistent false triples at the ordinary scan scale

Take \(n=32768,\ L_0=(T/n)^{1/3}=2^{55365463}\).
On \(I=[T/128,T/64]\) put
\[
 g(v)=9v^2-2v,\quad E(v)=\sqrt{1+8(t_{n-1}-g(v))},
 \quad \xi(v)=(E(v)-1)/4,\quad
 \theta=-\xi'=g'/E,\quad \phi=K/E .
\]
Here \(.30T<E<T/2,\ 0<\theta<1\),
\(36/T\le\theta'=(18+4\theta^2)/E\le74/T\), and
\[
               K/(10T)\le\frac{d\phi}{d\theta}
                  =\frac{4K\theta}{E(18+4\theta^2)}
                         \le K/T .
\]
The bounds also follow directly from the physical
target bin \(3640P\le t_{n-1}<3644P\).

At a dyadic base segment of length \(L_0\)
meeting this interval use (1) of the
[joint scan](prime_norm_window_annuli.md), but
require slack in \([16L_0^2,4000L_0^2]\).
Let \(d_1,e\) be the free and normal derivatives
at its rounded origin. If this tighter box has
no point, its scaled dual has a nonzero vector
of length at most \(\sqrt7\). Indeed an LLL
basis of the dual has successive Gram–Schmidt
lengths at least \(\lambda_1,\lambda_1/\sqrt2,
\lambda_1/2\), with \(\lambda_1\) the shortest
dual length. Reversing and taking the dual gives
a primal nearest-plane radius at most
\(\sqrt7/(2\lambda_1)\). A radius below one
half reaches the open cube. The normal displacement
bound follows automatically from the slack and
the rounded upper root, since \(nK\ll T\),
\(4000L_0^2\ll T\) and \(|d_1/e|<1\).
The cube can use integer ranges centered at
\((L_0-1)/2,(n-1)/2\) for free offset and rank.

Writing out that dual as earlier gives an integer
\[
 1\le q\le Q=3T/(8192L_0^2),\qquad
 \|q d_1/e\|\le\sqrt7/L_0,\quad
 \|qK/e\|\le\sqrt7/n ,
\]
where the bars denote distance to an integer.
Indeed \(q=0\) cannot give a short nonzero vector
and \(\sqrt7\, (T/2)/(3984L_0^2)<Q\).
At any \(v\) in the segment the derivative
errors are at most \(90L_0/T\) and
\(100KL_0/T^2\), including rounding. Thus
\[
          \|q\theta(v)\|\le3/L_0,\qquad
          \|q\phi(v)\|\le3/n .
\]
For fixed \(q\) the second condition admits at
most \(qK/T+2\) integer choices, each restricting
\(\theta\) to length \(60T/(qnK)\). At most
\(61T/(nK)\) integers for the first condition can
then occur, with intervals of length \(6/(qL_0)\).
The total possible bad angular length is at most
\[
        \frac{366Q}{nL_0}+
        \frac{732T(1+\log Q)}{nKL_0}<.135 .
\]
Consequently more than \(T/256\) good free
length remains. Each base segment there has
a point with normal displacement at most \(L_0+3\).
Its quadratic remainder is below \(12L_0^2\),
so \(0<t_i-F\le4000L_0^2\). It is a false triple.

This very same triple belongs to every enclosing
dyadic segment of the original test in \([0,T/8)\).
From the ancestor's left edge to the chosen
ordinate the upper root is 1-Lipschitz. The
change in normal root due to rank and residual
is less than one. Hence the new displacement
is at most \(L+3\) and the new slack at most
\(4000L_0^2+9L^2+2(L+3)^2<4096L^2\).
There are over \(T/(256L_0)=2^{110730933}\)
distinct such triples. Either splitting to
these cells or enumerating an ancestor's feasible
triples incurs that scale of work. This addresses
pruning by affine emptiness and explicit enumeration
in this tree. A stronger test can reject a triple
before listing it.

### Enforce the entire rank-step congruence

Fix just rank \(n-1\) in a band. Every method in
this test must cover its real arc, or at least the
arc points at integer \(v\). A cell tests lattice
membership in an enclosure of the arc, possibly
after a shear \((v,x)\mapsto(v,x+\psi(v))\).
The enclosure is convex in the resulting plane.
Allow any additional condition \(F=t\bmod B\)
with \(B\mid K\). All parameters can be chosen
from the label. Charge any explicit list of
surviving points. For joint convex tests in
higher dimension this applies when fixing the
rank gives such a planar enclosure.

A first check uses a guaranteed affine lattice.
Put \(s_*=2^{55365482}, m_*=A/s_*=2k_*^2\),
\(k_*=2^{27682740}\). By the [dyadic permutation](prime_norm_window_strips.md)
choose \(F(x_0,v_0)=t\bmod A\) with slope
\(-(18v_0-2)/(4x_0+1)=k_*\bmod m_*\).
Adjoin any odd solution by CRT. Then all points
\[
 (x_0,v_0)+M_0s_*
       \big(\mathbb Z(k_*,1)+\mathbb Z(0,2k_*)\big)
\]
pass the full congruence. The quadratic changes
are divisible by \(A\), and both first derivatives
along the displayed vectors vanish modulo \(m_*\).
The scale \(M_0s_* k_*<2^{132164277}\) already
leaves a very large planar search.

For a stronger result use all congruent points.
Set
\[
      L_*=2^{135976900},\qquad
      \ell=L_*/16,\quad h=4L_*^2/T .
\]
Test a parallelogram in \(v,x+\theta v\) with
half-widths \(\ell/2,h/2\), using the product
of the two unit-height tents. Its translate is
arbitrary. Let \(C_K\) be the conic count mod
\(K\), \(S(a,b)\) its character sum, and \(\omega_W\)
the count of wheel primes. The [conic bounds](prime_norm_window_strips.md)
give
\[
 C_K>K/11,\quad
 |S(a,b)|\le3\cdot2^{\omega_W}
            \sqrt{K\gcd(K,a,b)},\quad
 \omega_W=2063687 .
\]
The count is also in the [TF25 replay](quadratic_line_radius_strip_dense.md).
Divide Poisson summation by the zero mode
\(C_K\ell h/(4K^2)\). The absolute relative
error is bounded independently of the translate.
For a common divisor \(d\mid K\) write the
nonzero frequencies as \(d(m,n')\) and use
\[
 \min(1,2K/(d\ell|m-\theta n'|))^2
 \min(1,2K/(dh|n'|))^2 .
\]
At zero argument use one. These bounds follow
from the squared sinc transform. For \(n'\ne0\)
the sum over \(m\) integrated over \(0\le\theta
\le1\) is exactly \(8K/(d\ell)\) for the first
majorant by periodicity. The remaining sum over
nonzero \(n'\) is at most \(8K/(dh)\) by monotonicity.
For \(n'=0\) the nonzero first sum is at most
\(8K/(d\ell)\). The divisor sums of orders
\(3/2,1/2\) are below 3 and \(2^{34000}\)
respectively as in the annulus calculation.
Thus the mean relative bound is at most
\[
 \frac{33\cdot2^{\omega_W}}{\sqrt K}
 \left(\frac{192K^2}{\ell h}+
                \frac{8\cdot2^{34000}K}{\ell}\right).
\]
Using \(\log_2 K<159847018\), the terms are
below \(2^{-67.37}\) and \(2^{-53955691}\).
Outside a set of slopes of length below
\(2^{-66}\), every translate therefore contains
more than \(\ell h/(88K)>2^{81987271}\)
congruent integer pairs.

Map each good real \(v\) in \(I\), trimmed by
\(\ell\) at the ends, to an integer \(v'\)
within \(\ell/2\) that admits at least one
congruent \(x'\), using this same result.
Every full-size parallelogram at slope
\(\theta(v')\) contains a half-size one at
\(\theta(v)\) with the same center, since
\(74\ell^2/(4T)<h/2\). This transfers the
uniform count to the discrete graph points.
The removed angular set costs at most
\(2^{-66}T/36\) in free length.

### Convexity after an adaptive shear

Suppose the transformed arc \(w=\xi+\psi\)
has one curvature sign with
\(|w''|\ge36\lambda/T\), \(0<\lambda\le1\),
on an interval. If a cell covers three of
the mapped points there with both consecutive
gaps \(a,b\ge L_*/\sqrt\lambda\), its triangle
has vertical height \(H\ge18\lambda ab/T\)
at the middle point. This follows by subtracting
the middle tangent and bounding the chord gap.
Reflect vertically if necessary. The magnitudes
of the side slopes after tangent subtraction are
at most \(H(1/a+1/b)\). Over \(\pm\ell\) the
boundary variation is at most \(H/8\); convexity
bounds the transformed arc's tangent remainder
by the same amount. The original root's remainder
is at most \(37\ell^2/T\). Consequently the
original straight parallelogram of half-widths
\(\ell,h\), centered halfway up the middle height
and following the original tangent, maps strictly
inside the triangle:
\[
            1/8+1/8+(4+37/256)/18<1/2 .
\]
These are strict false points by strict curvature.

If \(H\le2^{70}K\), the parallelogram stays inside
the physical chart and both unary clips, since
\(2^{70}K\ll T\) and on \(I\) we have
\(g(v)>T^2/2000,\ 4\xi+1>.30T\).
If \(H>2^{70}K\), instead use the middle integer
ordinate itself, moving inwards by distances
between \(2^{68}K\) and \(2^{69}K\) from the
graph. One congruent \(x'\) is known to exist
at this ordinate, so its progression with step
\(K\) alone supplies at least \(2^{68}\) clipped
false points. Thus a cell with at most \(2^{67}\)
survivors covers no such triple. A maximal
separated subset of covered ordinates has at
most two members on the interval, contributing
at most \(4L_*/\sqrt\lambda\) in covered length,
plus the small enlargement for mapping to integers.

For an unsheared continuous arc use \(\lambda=1\)
and the good real ordinates directly. The height
is already bounded by \(37ab/T\), and all
witnesses near the middle chord remain in the
chart on this arc. Covering the good length
above \(T/256\) requires more than
\(2^{30119494}\) cells unless one lists more
than \(2^{67}\) survivors. This allows even the
entire congruence modulo \(K\).

Now allow **any polynomial shear of degree at
most 750,000** per cell. Put \(d=750000,\ k=d-1\)
and \(f_*(u)=T w''(Tu)\). The \(k\)-th derivative
of this function is at most \(-(k+2)!\) on the
rescaled interval. Indeed
\[
        \xi(v)=(\sqrt{C_0-72(v-1/9)^2}-1)/4,
        \quad C_0=1+8t_{n-1}+8/9<T^2/4 .
\]
All nonconstant square-root series coefficients
are negative with magnitude at least \(4^{-j}\).
At derivative order \(m=d+1\), use just
\(j=\lceil m/2\rceil\) and \(v-1/9\ge T/256\).
This gives \(-\xi^{(m)}\ge
m!T^{1-m}72^j/(8\cdot256)>m!T^{1-m}\).
The shear derivative of this order vanishes.

If \(|f_*|<\epsilon=2^{-80k}\) on measure \(s_0\),
interpolate at \(k+1\) closure quantiles spaced
at least \(s_0/k\) apart. Divided differences
give \((k+2)!\le\epsilon(2k/s_0)^k\), hence
\(s_0\le6\cdot2^{-80}\). By Rolle the two level
sets \(f_*=\pm\epsilon\) have at most \(2k\)
points together. Outside this small set apply
the triangle result with \(\lambda=\epsilon/36\)
on at most \(2d\) intervals. Across \(2^{67}\)
cells the excluded normalized length from all
sublevels is at most \(6\cdot2^{-13}\), and
the rest covered without a large list has length
at most
\[
       2^{67}\cdot48d\, L_*\,2^{40(d-1)}<T/2^{1000}.
\]
Enlarging the interval components for the mapping
to integers costs at most \(2^{67}\cdot16d\ell\)
more. These bounds cannot cover \(I\).

The same conclusion allows mixing in the small
polynomial cells of (3) through degree \(2^{25}\).
The strict sublevel set on the arc has at most
\(4m+2\) interval components, by the two level
equations for the trigonometric polynomial. Its
measure bound plus enlargement by \(\ell\) per
component, summed even over \(2^{67}\) such
cells, is less than \(T/2^{1000}\). This mixed
cover result charges cells using either certificate.
It does not impose the same price on a solver
that uses a further nonlinear restriction inside
one cell or evaluates a whole family of tests
as one aggregate.

## Contract the centered unary sections before counting

Return to the [first decision](prime_norm_window_zero.md),
with 24 independent quartets and \(n=32768\).
For parity work modulo \(q^P=1\) over the binary
field, \(q=1+z\). The desired order is
\(m=P-1-(n-1)A\). For one pair of unary monomials
write their exponents as \(a,b\), putting the
quartet offset in the first. Thus
\(a+b=-1-U_0(F-t_0)\bmod P\), with
\(U_0=M_0^{-1}\bmod P\) and \(t_0\) the untranslated
target. Move \(\sigma\) from the first exponent
to the second. Let \(C_j(\sigma)\) count terms
in the product at order \(m\) for which the
second Hasse order has low word \(j\bmod A\).
The first low order is its bitwise complement.
Sum **all high indices, sites and quartets**
inside each section.

Define \(\delta=(a+b+1)\bmod A,\ \beta=b\bmod A\).
Let \(H_\delta(\beta)\) be the parity sum on
this class of \(\binom{a+b-\delta}{m}\), reducing
the exponent modulo \(P\) first. Lucas gives
\[
 C_j(\sigma)=\bigoplus_{0\le\delta<A}
               H_\delta\big((j\mathbin{\mathrm{OR}}\delta)
                                      -\sigma\bmod A\big).
\]
Indeed the two shifted low exponents must cover
all the low bits, with intersection exactly
\(\delta\); they add to \(A-1+\delta\). The
second is \(j\mathbin{\mathrm{OR}}\delta\).
The sum over the high orders now follows by
Vandermonde, independent of \(\sigma\). The row
sum \(Y_{-\delta}=\bigoplus_\beta H_\delta(\beta)\)
is the complete physical query shifted by
\(-\delta M_0\). Even these negative shifts stay
in the same high bin with labels in \((X/2,2X)\).

### Rank of a shared origin table

For a mask \(D<A\) sum the columns \(j\supseteq D\).
Every \(\delta\not\subseteq D\) cancels in pairs
in the preceding formula. The new column is
\[
 \bigoplus_{\delta\subseteq D,\ \beta<A}
                  H_\delta(\beta)\binom{\beta+\sigma}{D}.
\]
In the triangular basis \(\binom{\sigma}{i}\)
there are no terms above \(D\), and the diagonal
coefficient is \(\bigoplus_{\delta\subseteq D}Y_{-\delta}\).
Both basis changes are invertible. Nonzero
diagonals therefore lower bound the rank.

### Support over all origins

There is also a direct weight inequality with
\(k=\log_2 A\):
\[
 \sum_{\sigma,j} C_j(\sigma)\ \ge
 \sum_{\text{binary subcubes }S\subseteq\{0,1\}^k}
               \left[\bigoplus_{\delta\in S}Y_{-\delta}=1\right].
\]
Here the outer sums count ones as integers.
For the induction pair the high bit of \(j\)
and of \(\sigma\) in two-by-two blocks. Every
block has even parity. The three pairings of
the upper-left bit with each other bit give
the same smaller transform on the lower half
of the rows, the upper half, and their XOR,
respectively, in some order. To verify, changing
\(j\)'s high bit flips the OR exactly for rows
with the bit clear; changing the high origin bit
always flips the argument. In each surviving
pair the two halves of the \(\beta\) word add.
The sum of the three pairing bits is at most
the weight of the original block. Induct, with
the three choices fixing the bit low, fixing
it high, or leaving it free. This also proves
a folded version: sum over the low \(l\) bits
of \(j\) and fix the low \(l\) bits of the
origin. Only rows divisible by \(2^l\) survive.
The low-origin subtraction may borrow; it only
permutes the high \(\beta\) within the folded
row and preserves its total.

### Probability on the actual sampler

Use the eight-dimensional subcubes. There are
\(M=\binom{k}{8}\) based at zero for the diagonal
test and \(AM/256\) for the full support test.
Two distinct cubes differ on 256 through 512 rows.
Use the [high-word coupling](prime_norm_window_zero.md)
with \(l=\operatorname{round}(38690/j)\) for a
difference of \(j\) rows. With the earlier
nominal rate \(p\), \(x=8jlp\), the flip bound
\[
 x(1-10^{-6}-2^{-23})-
        (12.05153+7.382/(2l))x^2-l/Y>.0206
\]
holds throughout the range. The upper gap constant
still fits using \(2r-1\) for the lower logarithm.
Each quartet's absolute bias is at most \(1-.0206\).
The signed mean over either collection has second
moment bounded by \(1/M+(1-.0206)^{24}\).
Markov on its square gives probability greater
than
\[
       1-\frac{1/M+(1-.0206)^{24}}{(1-2^{-11})^2}
         >.39261
\]
that at least a \(2^{-12}\) fraction of its
subcubes are odd. These are separate probability
statements under Dirichlet GRH, with no assumption
of independence of different subcubes.

The actual origin table thus has rank above
\(2^{186.48}\) on the diagonal event. On the
support event the average number of surviving
sections per origin exceeds \(2^{178.48}\).
The two figures already include all high-index
cancellations. An implementation that only needs
one well-chosen origin may bypass both counts.
The miniature often gave different support sizes
at different origins.

## Reproduction and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_hulls.py
~~~

The [replay](prime_norm_window_hulls.py) checked
both signs and charts, the exact transformation,
determinant and recovered roots at 480- and
640-bit coordinate scales. All 16 perturbed
single-site cases had a one-dimensional nullspace;
the original regular cases had none of these
one-dimensional nullspaces. Both sets recovered
all 20 planted sites including two pairs via
specialization. Eight shifted panels certified
empty. Reversing the sign lost all 20 in each set.
Dropping the rank lost all ten nonzero-rank
cases in each. A forced common factor disappeared
only after monic division. The initial failed
uniqueness control is why the specialization path
is retained. The final replay computes its frame
from the supplied segment and the top rank.

Other checks included 3,600 interpolation denominators,
24 false triples on 696 ancestor intervals, 1,100
dyadic tangent points, 12 angular and 32 tent tests,
10,880 contracted entries, 960 pivots and 832
folds. In 91 of the 128 monomial tables the origin
mattered. Independent prime-researchers checked
24 single-rank conics, 20 shared-band controls,
1,392 ancestor tests, 96 sheared triangles,
9,344 centered cases and every one of the 65,536
binary tables at width four. Five timed low-priority
single-thread M4 parent runs including the initial
stopped control used 5.84 CPU seconds, 5.96 summed
wall seconds and peak 203,309,056 bytes. Replacing
the miniature inverse table by bit lifting reduced
the final peak to 78,725,120 bytes. No GPU, Colab,
production labels or predictive holdouts.

For the [stopped list](prime_norm_window_annuli.md)
there are over \(2^{221229661}\) prime choices per
position under Dirichlet GRH. At 39,936 ranks and
159 quartets, charge all 25,399,296 slots and up
to 4,396,942,275 input bytes. A complete generator
at cap 18,166,655 sites gives .50001 modeled net
if timely, keeping the same .002002 execution
debit, false union, seed, remainder and digit risks.
Retain the previous debit for ambiguous addresses
conservatively even though the full polynomial
fallback checks every root. The deterministic
base-3 proof and independent base-6 replay cost
2,444,125.94 and 2,555,016.36 projected T4 seconds.
Including setup, positions, one CPU second and 75
reserve days leaves 17,063,849.79 seconds for
acquisition, emptiness checks, decoding, transfer
and records. The allowance is .93929 seconds
per site at cap. Neither the scan nor a hierarchy
tested here meets it.

No qualifying prime or annual discovery result.
The [direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for a 50% chance on
one T4 and a concurrent M4 thread. The December 20
[EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
require a first distinct qualifying prime with
verifiable UTC priority at deterministic proof,
a reproducible certificate, screening and computing
records, unrestricted independent verification
and EFF-approved refereed publication.

Next try to select the origin **after** contracting
high coefficients without building the origin table.
On the geometric side, test whether the short rows
can be combined across segments by an exact
rank-conditioned polynomial identity. Include
the cost of finding any exceptional intervals.
