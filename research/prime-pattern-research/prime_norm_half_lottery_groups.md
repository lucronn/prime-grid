# A shared lattice test and the occupancy of low-address groups

## Protocol · 2026-12-20

Continue the [packet lattice calculation](prime_norm_half_lottery_orbits.md).
Keep the actual random starts and slopes,
both branches, all rows, all statutory proof
costs and the optional prescreen. Compare to
the complete affine parent test at the same
fine precision. Use no fitted prime predictor.

* Use the common split \(M=2^h,\ h=110730990\).
  Group \(n=2^d\) low second coordinates in
  one residue modulo \(m=M/n\). Test whether a
  single short dual vector works throughout
  a group after allowing the lifted intercept,
  centering jumps, reflected first branch
  coordinate, row stride and quadratic term.
  Locate all feasible row and grid-index pairs
  by floor sums, then solve a single quadratic
  congruence for the addresses in each pair.
  Require zero lost parent hits. Compare
  unrestricted grid, quadratic, exact projected,
  full lattice and original integer tests.
  Compare the number of reductions, prefix
  counts, roots and fine visits. Require a cut
  of at least 40 bits in expected fine visits
  per packet before crediting this acceleration
  over direct traversal of the same split.
* Challenge the shortcut with a lower bound for
  any single common multiplier that rejects a
  whole group by the centered box inequality.
  Allow the multiplier to depend on the complete
  input. Also test decomposing the lifted conic
  into affine pieces. Separate a fixed coset
  decomposition from adaptive rejection on a
  clipped region. Compare to the [earlier
  nonlinear group tests](prime_norm_half_lottery_runs.md)
  before evaluating practical cost.
* To test the actual physical occupancy of groups,
  first count all locations in a square of side
  \(MR\) satisfying the parent modulus \(2M^2\)
  on a specified branch, row and slot. Include
  every pair of different points with the same
  low address modulo \(m\). At \(d=320\) target
  concentration for a uniform class and a uniform
  start, even with the slope fixed. Then require
  proximity to the true real ellipse in addition
  to the modular test. Use disjoint vertical
  strips of height \(W=MR/2^c\) over a fixed
  angular range, one square per strip. Take
  \(d=c+320\), with \(c=27682440\) or \(18455070\)
  at the two respective proof depths. Prove or
  reject the prediction that almost every group
  contains at least \(2^{143}\) **spurious**
  hits near that position. Aim for at most
  \(2^{-50}\) exceptional fraction jointly
  across positions with failure below \(2^{-60}\).
  Account for the shorter anchor at deep proof
  depth, where \(W<2^b\) and an estimate with
  one rounding error per residue is inadequate.
  Avoid an independence assumption between
  slots, groups or levels.
* Retain an observation boundary. A lower count
  of groups that actually pass a specified
  partial test prices an algorithm that reaches
  each of them. A direct computation using the
  remaining bits could give a different result.

### Small checks fixed before the replay

Use seed 176 and one low-priority thread.
For \(h=8,10,12,16,18\), take all \(d\) from
one through \(\min(5,\lfloor(h-2)/2\rfloor)\),
box half-widths 2, 4 and 8 and four rows.
At each setting take eight targets, alternating
plain random data and planted integer points
on both branches. Include offsets from 0 to
3 extra stride bits. Check every child on
every row and both branches against a separate
affine scan. Compare the modular grid indices
from prefix counting to direct intervals.
Check the full lifted identity modulo the
period before any inequalities. Omit curvature
as a negative control. Count weak reductions
and keep the exact fallback. Check all ordinary
integer hits in the same box against the
unfiltered scan.

For the lower bound on a common projection
check complete multiplier lists for small
periods on the first unplanted setting of
each group width through \(h=12\). Count
the projected grid gaps before and after
centering and check the closest child. For
the affine decomposition use centered and
uncentered bases at \(m=4,8,16\), small
group widths, both row parities and all
intermediate precisions, including triples
with coincident low valuations.

For the moment calculation use small powers
of two and consecutive squares, including
a negative starting coordinate, a shifted
horizontal origin, repeated horizontal spans,
and both signs of the vertical gap. Count all
residues of the admissible target word.
Compare counts of ordered pairs by direct
histogram and by a separate progression
calculation using the secant valuation. Check
the rotation formula when the slope is fixed
on a progression, the shifted triangular sums,
and the cases where the step exceeds the
overlap. Compare a single large square to
a sequence of adjacent tiles, including a
subset with target stride larger than a tile.
Test the bounds on the two physical parameter
sets with integer exponents and rational
inequalities. Use no physical-size search.

### Additional checks before the first replay

A second reduced vector gives a second strip.
Test whether the two unreduced grid values
alone determine the physical coordinates,
including the reflected branch, for arbitrary
weak bases. Compare their full output to the
same scan, and charge every raw grid pair,
even the ones failing parity. When the box
half-width is two the earlier lattice reader
needs an integral row scale. Pad that reader
to half-width four and intersect its answer
with the original box.

For the second moment test an alternative
to completing short progressions separately.
Count the joint multiplicity of the two
gap coordinates for each slope. Bound the
error for that slope in terms of the shortest
vector of the same rotation. Include all
progressions with step below the square root
of the conditioned modulus. In addition to
the two grouped settings, take single addresses
at \(h=88584834,99657794\) and
\(c=66438148,33219268\) respectively.
Use the same mean, threshold and joint
exception budget. These cases trade some
congruence precision for a narrower band.

## A shared projection and its exact inverse

The [two-vector implementation](prime_norm_half_lottery_groups.py)
can read both coordinates directly from a pair of strip indices.
It uses one planar basis per \(2^{50}\) addresses, with fewer than
\(1/64\) raw pairs per basis in expectation across a packet's rows.
The number of such bases is still \(2^{110730940}\) per packet.
A separate occupancy calculation below shows why a much coarser
group can already contain many false matches even on imposing
millions of real bits in addition to a modular condition.

### Data and scaling

Use the [unguarded draws](prime_norm_half_lottery_runs.md) and the
[common split](prime_norm_half_lottery_orbits.md). In target units set
\[
\begin{aligned}
 k&=166096420,\quad L_0=k-21,\quad A=2^{L_0},\\
 b&\in\{110730997,166096015\},\quad h=110730990,\\
 M&=2^h,\quad R=A/M=2^\rho,\quad w=b-h,\\
 T_{ji}&=T_0+2^b(a+\lambda j)+iF,\qquad F=2^{2k-59}.
\end{aligned}
\]
Here \(0\le j<1024,\ 0\le i<32767\), the start \(a\)
is uniform on \([0,K)\), \(K=2^{2k-63-b}\), and the independent
odd slope is the prescribed packet slope. Fix the slope throughout
the calculations below. Write \(T=T_{00}\) and \(W_j=2^w\lambda j\).
The signed norm test for the label \(96T_{ji}+31\) uses
\[
 f_e(v,t)=a_e(v)+g(t),\qquad
 a_e(v)=6v^2+(6e-1)v+e,\qquad g(t)=8t^2+3t,
 \qquad e=0,1.
\]
The parent condition is \(f_e(v,t)=T+MW_j\bmod G,\ G=2M^2\).
The slot term vanishes modulo \(G\). An integer match requires
the exact quotient by \(F\) to be a slot in range. With centered
low coordinates, all physical high coordinates have magnitude
at most \(R\), by \(1.7A<\sqrt{T_{ji}+31/96}<1.9A\).

Set \(n=2^d,\ m=M/n,\ Q=4m\). For the selector take
\(d\ge1,\ m\ge4n\). Fix \(s_0\in[-M/2,-M/2+m)\) and let
\(s_l=s_0+ml,\ 0\le l<n\). Let \(B(t)\) be the unique
dyadic branch-zero root of \(a_0(B(t))=T-g(t)\).
Write
\[
 B(s_l)=r_l+M U_l,\quad -M/2\le r_l<M/2,\qquad
 t_l=(r_l-r_0)/m,\quad |t_l|<n .
\]
The odd divided differences make \(B\) an isometry, so
\(t_l\) is integral. Use
\[
 p=12B(s_0)-1,\quad L=-(16s_0+3)/p,\quad V=-(4+3L^2)/p.
\]
Both \(L,V\) are odd. Substitution gives
\[
 B(s_l)=B(s_0)+mLl+2m^2Vl^2\pmod{MQ}.                       \tag{1}
\]
The remaining cubic and quartic terms in the equation are
multiples of \(8m^3\), divisible by \(MQ=4m^2n\). The inverse
has unit derivative. The slopes at the \(s_l\) agree modulo
\(Q\), as do the reciprocals of their first derivatives
\(12B(s_l)-1\). A target shift \(MW_j\) therefore gives
\(U_{l,j}=U_l+W_j/p\bmod Q\). The next correction is divisible
by \(2M\) after division by \(M\).

### One vector

Gauss reduce the basis \((3,3L\bmod Q),(0,Q)\). For a vector
\((3a_i,c_i)\) put
\[
 k_i=(3a_i L-c_i)/Q,\quad E_i=3|a_i|+|c_i|,\qquad
 D_0=Q/(2n),\qquad z_i(l)=2k_i l+3a_i V l^2 .
\]
In this section \(i\) indexes vectors. Equation (1) gives
\[
 3a_i U_{l,j}\equiv
 3a_i(U_0+W_j/p)+D_0 z_i(l)+(c_i l-3a_i t_l)/n\pmod Q.       \tag{2}
\]
The final term is integral because \(t_l=Ll\bmod n\).
Its absolute value is below \(E_i\). This includes every
centering jump. Compute \(L\bmod nQ,\ V\bmod 2n\) and
\(U_0\bmod Q\) with a single lift of \(B(s_0)\bmod MQ\).

Put \(t=s_l+My,\ v=r_{l,e}+Mx\), with \(r_{l,0}=r_l\)
and \(r_{l,1}\) the centered other root. Fold the branches by
\(u=3x\) or \(u=-3x-\gamma_l\), where
\(\gamma_l=(1+3r_l+3r_{l,1})/M\in\{-2,-1,1,2\}\).
Indeed \(a_1(-v-1/3)=a_0(v)\). A parent match satisfies
\(u=3(U_{l,j}+Ly)\bmod Q\), hence
\[
 \|3a_i U_{l,j}\|_Q\le R E_i+2|a_i|.
\]
Here the norm is distance to the closest multiple. Before the
centering correction, use the safe window \(H_i=(R+2)E_i\).
For the first vector enumerate every signed index \(z\) with
\[
 |o+jr+D_0 z|\le H_1,\qquad
 o=3a_1 U_0\bmod Q,\quad r=3a_1 2^w\lambda/p\bmod Q.         \tag{3}
\]
A prefix of \(N\) rows has count
\[
 \operatorname{floorSum}(N,D_0,-r,H_1-o)
 -\operatorname{floorSum}(N,D_0,-r,-H_1-1-o).
\]
Bisect occupied intervals using [signed floor sums](pell.py).
The root needs one prefix and each pair adds at most ten more.
For each pair solve \(z_1(l)=z\bmod 2n\) using the
[quadratic progressions](prime_norm_half_lottery_lifts.py).
Keep \(0\le l<n\), check the exact projection, then use the
[certified lattice reader](prime_norm_half_lottery_orbits.md)
on the remaining children. The exact fallback scans the two
branches, 1,024 rows and \(2R+1\) ordinates for each weak
basis. Discarding all weak cases would cost probability below
\(2^{-91}\) over the original two draws, and would forfeit
the unconditional coverage of this reader.

The basis is fixed before the start word because \(L\bmod4M\)
depends only on \(T\bmod M\). The curvature modulo \(2n\) is
also fixed. For each row, \(U_{0,j}\bmod Q\) is uniform on a
coset of \(2^w\) by the odd divided difference and the length
of \(K\). For \(g_1=\gcd(a_1,Q)\), expected indices in (3)
and emitted children, **including repetitions**, are bounded by
\[
 \frac{4nH_1+2n\,2^w g_1}{Q},\qquad
 \frac{n(2H_1+2^w g_1)}{Q}.
\]
For the first count use the coset modulo \(D_0\). For the
second fix \(l\) and use the coset modulo \(Q\) after translating
by \(D_0 z_1(l)\). The endpoint error in counting an interval
is at most one lattice step divided by the period.

The Gauss angle gives \(E_1\le3\sqrt Q,\ E_1 E_2\le4\sqrt3 Q\)
since the covolume is \(3Q\). At \(d=50\),
\(1024nR/\sqrt Q=1/4,\ 2^w/R\le2^{-384}\).
Thus per group there are fewer than four expected grid pairs
and fewer than two expected fine visits across all rows.
This saves over 49 bits of expected fine reductions. The
fallback still needs separate pricing if this route is used.

### Two vectors give both integer coordinates

Use (3) on the first vector. At each returned row intersect
the second strip with the integer line of its own index \(z_2\).
Let \(b_i\) be the signed expression inside the absolute value
of (3) for vector \(i\). A parent hit has some pair with
\(z_i=z_i(l)\bmod 2n\) and
\[
 b_i=a_i(u+3t_l/n)-c_i(y+l/n).
\]
This follows from (2) by choosing the appropriate multiple of
\(Q\) for each strip independently. The determinant
\(\Delta=a_1 c_2-a_2 c_1=\pm Q\), so compute
\[
 Y=\frac{n(a_2 b_1-a_1 b_2)}{\Delta},\qquad
 U=\frac{n(c_2 b_1-c_1 b_2)}{\Delta}.                        \tag{4}
\]
Check integrality, recover \(l=Y\bmod n,\ y=(Y-l)/n\)
and check both quadratic congruences. The first coordinate
has **no further low-root dependency**. In fact
\[
 t=s_0+mY,\qquad 3r_0+mU=
 \begin{cases}
 3v & e=0,\\
 -3v-1 & e=1 .
 \end{cases}
\]
The residue modulo three fixes a branch or rejects both.
Recover \(x\) by centered division, check the original box,
then compute the integer residual. A physical site specifies
one \(b_i\) per vector and one index per strip. Thus there is
no duplicate toggle, even for ill-conditioned bases. There
are zero fine reductions and zero weak-case discards in (4).

For the cost, write \(\mathbf a=(a_1,a_2)\),
\(\mathbf c=(c_1,c_2)\). For each row the pair runs uniformly
over a coset of \(2^w\mathbb Z\mathbf a+D_0\mathbb Z^2\)
modulo \(D_0\). The vector \(\mathbf a\) is primitive and
\(2^w\mid D_0\) at \(d=50\), so the determinant is \(2^wD_0\).
The lattice contains the sublattice generated by
\(2^w\mathbf a,2^w\mathbf c\), by the slope congruence.
Tile separately for each coset of this sublattice using
centered fundamental parallelograms. Their full coordinate
widths are \(2^w(|a_i|+|c_i|)\le H_i\). Enlarge the strip
rectangle by these widths, divide its area by the lattice
determinant and multiply by \(2^w/D_0\) for the uniform draw.
The expectation, including all repeated translates, is at most
\(9H_1H_2/D_0^2\) per row. For compatible pairs fix \(l\),
translate by the prescribed indices and repeat with \(Q\)
instead of \(D_0\). This gives at most \(9nH_1H_2/Q^2\).
Over all rows,
\[
 \mathbb E N_{\rm raw}\le
 1024\cdot36\sqrt3(R+2)^2 n^3/M<2^{-6},\qquad
 \mathbb E N_{\rm compatible}<2^{-58}.
\]
The latter bound uses a factor \(1/(4n)\) on the former
upper bound. No independence between rows or addresses is
needed. This calculation prices the candidate locations
before asking for the full integer residual.

## Limits of whole-group affine rejection

### An adaptive single multiplier

Consider rejecting a group by the projected box inequality
on every child, even just for row zero. Permit a multiplier
selected from the entire data after the start is known. After
dividing out its power of two take an odd \(a_*\) at period
\(Q'\) dividing \(2M\), with the multiplier centered. Zero
cannot reject. By the [secant isometry](prime_norm_half_lottery_plateaus.md)
or its derivative version, the slopes at the children fill
one class modulo \(4m\) at period \(2M\). A larger \(Q'\)
would give at least two equally spaced projected slopes,
one with centered magnitude at least \(Q'/4\), preventing
whole-group rejection for \(R\ge2\). Thus \(Q'=4m/2^a\)
for some \(a\ge0\).

Set \(c_*=[3a_*L]_{Q'}\) centered, \(k_*=(3a_*L-c_*)/Q'\),
\(E=3|a_*|+|c_*|\) and \(j=\min(a,\nu_2 k_*,d)\), allowing
\(\nu_2 0=\infty\). In (2) multiply throughout by \(2n\)
before reducing modulo \(2nQ'\). The grid indices are now
\[
                 2k_*l+2^a3a_*V l^2\bmod 2n.                  \tag{5}
\]
The correction in these units has magnitude below \(2nE\).
The identity also holds when \(Q'<2n\).

The largest circular gap in (5) is at most \(2^{j+3}\).
If \(\nu_2 k_*<a\), divide by \(2^{j+1}\) when \(j<d\).
The odd linear term plus an even quadratic permutes all
residues at the resulting precision. If the quadratic is odd,
restrict to even \(l\) and divide out one additional two.
If \(a\le\nu_2 k_*\) and \(a<d\), complete the square after
dividing by \(2^a\). The odd squares contain the full class
one modulo eight at every higher precision. Translating
\(l\) modulo \(n\) suffices because (5) has period \(n\).
The remaining small precisions satisfy the gap bound trivially.

Thus some child has projected distance at most
\(E+2^{j+1}Q'/n\). Rejection requires
\(E<X_*=4\cdot2^jQ'/(nR)\). There are at most \(X_*\)
signed odd multipliers with \(3|a_*|<X_*\). For each one,
\(3a_*L=c_*\bmod 2^jQ'\) with \(|c_*|<X_*\).
Since \(2^jQ'\mid4m\) and the slopes over the group origins
fill an odd class modulo four, the fraction is at most
\(4X_* /(2^j Q')\). Summing over all \(a\) and
\(0\le j\le\min(a,d)\) gives a fraction at most
\[
                   512(d+2)\frac{M}{n^3R^2}.                \tag{6}
\]
At \(d=95\) the power before the coefficient is \(2^{-113}\).
Less than \(2^{-96}\) of groups admit such rejection. Any
coarser rejection in a nested tree by that same test would
also reject its descendants. This prices descent to almost
all of the \(2^{110730895}\) groups for such a tree. Other
ways of combining projections or further real constraints
are outside (6).

### Unrestricted affine pieces of the coarse conic

At low scale \(m\), fold both branches as in (4). Put
\(p_0=12r_0-1,\ Y_0=16s_0+3\). For a constant \(C\) fixed by
the origin the equation is
\[
 p_0U+3Y_0 Y-3nW_j-C+2m(U^2+12Y^2)=0\pmod{2m\,2^r},
 \qquad 0\le r\le2d.
\]
Here \(C=3(T-f_0(r_0,s_0))/m\). A homogeneous affine step
with \(\nu_2\Delta Y<d\) has the same valuation for
\(\Delta U\) by reducing modulo \(n\). The second difference
is \(4m((\Delta U)^2+12(\Delta Y)^2)\), of valuation
\(2+\log_2 m+2\nu_2\Delta Y\). Thus an entire affine coset
in the relation fixes \(Y\bmod 2^{\lfloor r/2\rfloor}\).
Conversely, fix such a residue and expand at one solution.
Both differences are multiples of \(s=2^{\lfloor r/2\rfloor}\).
For even \(r\) the quadratic remainder vanishes. For odd \(r\)
use \((\Delta U)^2=s\Delta U\bmod 2s^2\), with the other
square already killed. The resulting linear coefficient of
\(\Delta U\) is odd. One coset per residue suffices and is
necessary, giving exactly \(n\) pieces at full precision.
This concerns exact unrestricted affine pieces. A clipped
box may meet far fewer.

## How many groups really contain false matches?

The following argument uses the actual start distribution.
It needs no conjecture about primes. Fix one position, one
branch, the slope, and a fine split \(h\) from the table below
or the common split. Reuse \(M=2^h,\ G=2M^2,\ m=M/2^d\).
Here \(T\) denotes the target at the specified position.
Condition on the quotient of the start by \(G/2^b\).
Write \(T_-\) for the resulting lower endpoint of the target.
All tiles will depend only on this information. Further fix
the target modulo \(D\), where
\[
                    P=G/m,\qquad D=\max(P,2^b).
\]
The remaining target is uniform
on the \(G/D\) completions in \([T_-,T_-+G)\), since \(K\)
is a multiple of \(G/2^b\). Average also over an independent
uniform class \(s\bmod m\).

Count integer sites with \(t=s\bmod m\) and \(f_e(v,t)=T\bmod G\)
in a union of squares with integral corners, side \(W\)
and disjoint vertical spans. Denote the count by \(Z\),
put \(X=W/m\), and let \(\phi(t)\) denote the branch \(e\)
root for the conditioned target modulo \(D\). A single site
contributes weight \(D/(mG)\) if \(v=\phi(t)\bmod D\), zero
otherwise.

### Ordered pairs and a full square

Two contributing sites differ by \((mk,m l)\) in \((v,t)\)
because the first coordinate is fixed modulo \(m\) at given
\(t\bmod m\). Here \(k,l\) denote signed gaps. After dividing
the degree difference by \(m\), substitute \(\phi(t)\) for \(v\)
modulo \(P\). The divided difference of \(a_e\) is odd so
the second condition becomes exactly
\[
 k=l H_{ml}(t)\bmod P,\qquad
 H_\delta(t)=
 \frac{-(16t+3+8\delta)}
 {6(\phi(t+\delta)+\phi(t))+6e-1}.                          \tag{7}
\]
For \(l=0\) only the diagonal is possible since all horizontal
gaps have magnitude below \(mP\). For nonzero \(l\) set
\(g=2^{\nu_2 l}\). The [secant identity](prime_norm_half_lottery_plateaus.md)
gives \(\nu_2(H_\delta(t+u)-H_\delta(t))=2+\nu_2 u\).
Thus exactly the \(k=lH_{ml}(0)\bmod 4g\) are eligible.
Each gives one progression \(t=t_* \bmod p,\ p=P/(4g)\).
All uses below have \(4g\le P\). For each eligible ordered
pair of sites the weight is again \(D/(mG)\), since the
two labels now agree modulo \(G\).

First take the square \([0,A)^2\) with \(W=A,\ d=320\)
and the common split. Here \(D\mid W\). The first moment is
exactly \(\mu=W^2/(mG)=2^{147}\). For each eligible gap an
upper bound for the count before weighting is
\[
       \left(\frac{m(X-|l|)}p+1\right)
       \left(\frac{m(X-|k|)}D+1\right).
\]
At fixed \(l\), the sum of \(X-|k|\) over eligible \(k\)
with \(|k|<X\) equals \(X^2/(4g)\). For \(4g\mid X\)
this follows by counting two intervals modulo \(4g\).
For \(g=X/2\) the sole \(k\) has magnitude \(X/2\).
At most \(2X/(4g)\) terms contribute. Sum the bound using
\(\sum_{l\ne0}(X-|l|)_+=X^2-X\) and
\(\sum_{0<|l|<X}1/g<2X\). This gives
\[
 \mathbb E Z(Z-1)\le
 \mu^2(1+2D/W)(1-1/X+n/R).
\]
Here \(n=2^{320}\), \(n/R<2^{-384}\) and
\(D/W\le2^{-384}\). Even this coarse square therefore
has \(\Pr(Z<2^{146})<2^{-144}\).

### Narrow real bands

Take \(W=A/2^c\) and \(J=2^{c-3}\) consecutive squares,
partitioning the \(t\) range \([A/4,3A/8)\). At the lower
edge \(t_0\) of each square let \(v_*\) be the positive real
root of \(a_e(v_*)=T_- -g(t_0)\). Use the left edge
\(\lfloor v_*\rfloor+2W\). In the range of radii here
\(A/2<v_*<4A/5\), \(G<AW\) and \(W\ll A\). By taking
differences of the two quadratics every point has
\[
                       0<f_e(v,t)-T<64AW.                    \tag{8}
\]
All lie inside the high box. In particular every match
counted here is spurious for this specified target. These
are one-sided bands of relative degree width below
\(64\cdot2^{-c}\). The slot spacing exceeds this width
in absolute target units. Finer real brackets can still
reject these matches.

All logarithms in the table are base two. For every line
\(D\le m^2,\ P\ge4A/m,\ X=W/m\) is integral and
\(\mu=JW^2/(mG)=2^{144}\).

| \(b\) | \(h\) | \(c\) | \(d\) | \(\log m\) | \(\log X\) | \(\log(PD/W^2)\) | \(\log(P/W)\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 110,730,997 | 110,730,990 | 27,682,440 | 27,682,760 | 83,048,230 | 55,365,729 | −416 | −208 |
| 166,096,015 | 110,730,990 | 18,455,070 | 18,455,390 | 92,275,600 | 55,365,729 | −262 | −18,454,948 |
| 110,730,997 | 88,584,834 | 66,438,148 | 0 | 88,584,834 | 11,073,417 | −670 | −11,073,416 |
| 166,096,015 | 99,657,794 | 33,219,268 | 0 | 99,657,794 | 33,219,337 | −452 | −33,219,336 |

The last two lines use individual fine addresses at different
congruence precisions. The counts on different lines need
not be independent.

### Two estimates for an interval rotation

For the planar lattice \(x=\alpha y\bmod U\), let
\(\lambda_\alpha\) be its shortest nonzero Euclidean length.
For any translate and rectangle of real side lengths at most
\(S\), the discrepancy from area divided by \(U\) is at most
\(24(S/\lambda_\alpha+1)\). Indeed a reduced fundamental cell
has radius at most \(2U/\lambda_\alpha\) by the Gauss angle.
For \(S\ge U/\lambda_\alpha\), expand and erode by that radius
to get the bound. Otherwise the rectangle meets at most two
lines parallel to a shortest vector since the spacing is
\(U/\lambda_\alpha\). Each holds at most
\(1+\sqrt2 S/\lambda_\alpha\) points.

Among slopes modulo a power of two \(U\), at most \(6z^2\)
have \(\lambda_\alpha\le z\). For \(z<U\) fix
\(0<|y|\le z\). The admissible \(x\)'s are multiples of
\(\gcd(y,U)\), each supplying that many slopes, for at most
\(3z\) slopes in total per \(y\). Larger \(z\) is immediate.
On any subset of at most \(4B^2\) slopes, ordering their
lengths thus gives
\[
       \sum 1/\lambda_\alpha\le10B,\qquad
       \sum 1/\lambda_\alpha^2\le6(1+\ln U).                  \tag{9}
\]

Independently, the [interval Fourier bound](prime_norm_half_lottery_telescope.md)
for integer interval lengths gives discrepancy at most
\[
 \mathcal D(\alpha;U)=\frac U4
       \sum_{j=1}^{U-1}\frac{1}{\|j\|_U\|\alpha j\|_U}
\]
for odd slopes. Complete cycles can be deleted first.
By grouping frequencies according to their power of two,
the mean on either odd class modulo four is at most
\(4(1+\ln U)^2\). For \(U=1\) use zero and for \(U=2\)
the single odd slope. For real interval endpoints and
\(S\ge1\), rounding each interval adds at most \(3S/U\).
Both estimates hold uniformly over offsets depending on
the slope.

For the first moment, write \(t=s+mi,\ v=\phi(s)+mz\).
Since \(m^2\) is divisible by \(D\), the relation is
\(z=\phi'(s)i\bmod D/m\). The two index intervals have
integer length \(X\). As \(s\) ranges modulo \(m\),
the slopes cover an odd class modulo four uniformly,
by the derivative isometry and \(D/m\le m\). Summing
the interval estimate over classes and squares gives
\[
          |\mathbb E Z/\mu-1|\le 2^{56}mD/W^2.              \tag{10}
\]

### The joint distribution of the two gaps

Consider an **ordered** pair of tiles with lower-left
displacement \((\Delta v,\Delta t)\). Let
\[
 L_t=(W-|ml-\Delta t|)_+,\qquad
 L_v=(W-|mk-\Delta v|)_+ .
\]
For \(4g\le X\), summing \(L_v\) over eligible \(k\)
gives exactly \(mX^2/(4g)\) for every horizontal offset.
This is the triangular convolution of two intervals of length
\(W\), a multiple of \(4gm\). Also \(\sum_l L_t=mX^2\).
Consequently the sum of the area terms \(L_t L_v/(pD)\)
over these gaps is at most
\[
                 B_0=\frac{X^2 W^2}{PD}
\]
per tile pair. After multiplying by \(D/(mG)\) and summing
over tile pairs the main term is at most \(\mu^2\).

Bounding the two rounding errors separately at each gap
would be too costly when \(W<D\). Instead set
\[
 H=2^{\lceil(\log_2D)/2\rceil},\quad q=\max(1,H/p),
 \quad S=qp,\quad U=D/S,\quad T_*=\min(p,U),\quad
 B=X/g,\quad V_*=W/S .
\]
Here \(S^2\ge D,\ U\le m,\ U/T_*\le q,\ V_*\ge1\).
Split \(t=t_*\bmod p\) into \(q\) progressions modulo \(S\).
On each choose an origin \(t_1\) and write
\(t=t_1+Si,\ v=\phi(t_1)+Sz\).
The condition becomes \(z=\alpha i\bmod U,\ \alpha=\phi'(t_1)\).
Its area term is \(L_t L_v/(SD)\). By (7) and Taylor expansion,
\[
             k/g=\alpha(l/g)\bmod T_* .                     \tag{11}
\]
In fact the secant differs from the derivative by a multiple
of \(m\), and moving the origin by a multiple of \(p\)
preserves the derivative modulo \(p\).
At fixed \(k,l\), a given slope appears at most eight times.
For \(q=1\) this is immediate. For \(p<H\), derivative
differences between split origins have valuation
\(2+\nu_2 p+\nu_2(i-i')\), with \(U=H\) or \(H/2\).

For each \(\beta=\alpha\bmod T_*\) the two odd coordinates
\((k/g,l/g)\) lie in a shifted box of side \(2B\) on the
graph (11). Denote its shortest length by \(\lambda_\beta\)
at modulus \(T_*\). The multiplicity of \(\alpha\) is at most
\[
       8\{4B^2/T_*+48(B/\lambda_\beta+1)\}.                  \tag{12}
\]
There are at most \(4B^2\) supported \(\beta\)'s, since each
odd pair determines just one, and each has at most \(q\)
lifts. Use the Fourier estimate for the first summand in
(12), summed over **all** odd slopes modulo \(U\).
For the rest use the spatial bound
\(75(V_*/\lambda_\beta+1)\), since reduction modulo \(T_*\)
can only shorten a shortest vector. By (9), with
\(\mathcal L=1+\ln U<2^{26}\), the sum of absolute errors
at this \(g\) is bounded by
\[
\begin{aligned}
 &32q B^2(4\mathcal L^2+3W/D)\\
 &\quad +8\cdot48\cdot75q
       \{(6\mathcal L+10)B V_*+14B^2\}\\
 &\le 2^{62}qB^2+96qB^2 W/D+2^{47}qB V_* .
\end{aligned}
\]
The bound works even when the gap box is much shorter than
the period. Sum over powers \(g\le X/4\).
As \(H\le m\le P/2\), \(q\le2g\) and
\(\sum q/g^2\le4\). Also \(qB V_*=4XW/P\), with fewer
than \(2^{26}\) levels. Divide by \(B_0\) and use
\(4W/(PX)=4m/P\le2\).

The remaining \(g\ge X/2\) allow at most three nonzero
\(l\)'s per ordered tile pair and at most one \(k\) each.
If the vertical tile displacement is \(rW\), these \(l\)'s
are \(rX\) and \(rX\pm X/2\). The central gap vanishes
for \(r=0\). Averaged over ordered pairs, the sum of the
three \(g\)'s is at most \(X(2+\log_2 J)\) by counting
differences divisible by each power of two. Bound each
count by \((4gW/P+1)(W/D+1)\). Relative to \(B_0\),
their averaged contribution is at most
\[
 (1+D/W)\{4X(2+\log_2 J)+3P/W\}/X^2
 \le 2^{30}(P/W+PD/W^2).
\]
In total,
\[
 \frac{\mathbb E Z(Z-1)}{\mu^2}
    \le 1+2^{80}PD/W^2+2^{32}P/W.                           \tag{13}
\]
Each added term is at most \(2^{-176}\) in the table.
Equation (10) has an even smaller error. Apply Markov
to \((Z-\mu)^2\), using (10), (13) and the diagonal
\(\mathbb E Z\). This gives
\[
                       \Pr(Z<2^{143})<2^{-141}.
\]
Thus for each position the expected fraction of bad classes
is below \(2^{-141}\). Markov at \(2^{-50}\), then a union
over fewer than \(2^{27}\) branch-position choices across
both packets and at most four settings, costs less than
\(2^{-60}\). This statement concerns each choice's fraction
of exceptional addresses, with no need for a common exceptional
set. It prices visiting each group that passes this modular
and partial real test. The exact high-bin predicate and a
scalar calculation across different addresses are stronger
operations.

## Replay, cost and decision

Replay on one low-priority Apple M4 thread from the project root.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_groups.py
~~~

* All 528 seed-176 groups agreed with the independent two-branch
  affine scan. It covered 5,520 children and 456,320 branch,
  row and ordinate steps. Both algorithms returned the same
  1,555 parent hits and hence the same 276 integer sites,
  including all 264 plants. Omitting curvature from the first
  strip lost 236 parent hits, of which 113 were exact sites.
* The single-vector path used 2,016 prefix counts and 21,313
  grid indices. Its 10,825 root visits gave 8,922 distinct
  child-row pairs and 3,698 distinct children. Exact projection
  left 7,180 child-row pairs on 3,271 children. The 3,271
  reductions took 26,773 swaps. All were weak at these small
  parameters. Rounding alone lost 1,070 parent hits, so the
  exact fallback matters. The earlier [larger panels](prime_norm_half_lottery_orbits.md)
  separately exercised the strong case.
* The two-vector reader handled 1,634,245 raw pairs, 25,336
  compatible. In these deliberately small moduli the windows
  often wrap many times. The pair count is an observed cost.
  The bounds at \(d=50\) come from the physical dimensions,
  without extrapolating these small ratios.
* The complete small lists contained 20,596 nonzero multipliers,
  including 94 with fractional grid spacing. All gap and
  nearest-child inequalities held, with 78 separating
  multipliers on the first-row tests. All 2,496 affine values
  agreed. Of 17,664 triples, 5,760 had the predicted obstruction.
* For the moment checks take \((m,n,W,D)\) equal to
  \((32,2,512,256),(128,1,1024,2048),(128,4,2048,8192)\)
  and \((128,8,2048,16384)\). Use target residues 13 and
  116, each branch, and one or three squares with bottom
  \(-783+jW\) and left endpoints \(123,-663,123\).
  The 32 panels contained 221,184 bins, 196,524 empty,
  and 36,910 sites. All 46,208 ordered off-diagonal pairs
  agreed gap by gap, including 28,160 between different
  squares. The 22,112 eligible gaps included 352 large ones
  and 8,482 nonempty gaps. All 3,840 triangular sums and
  160,856 rotation terms agreed, including 504 split rotations
  and 6,224 empty progressions. A separate prime-researcher
  implementation checked 82 ordered matches, 48 across tiles,
  on shifted squares at \(m=128,n=8,W=2048,D=32768\).
  This extra local check uses the even quadratic coefficient
  for first-moment linearization at \(D=2m^2\). The table's
  proof uses the simpler \(D\le m^2\).
* Two component runs and the full replay used **7.24 M4 CPU
  seconds** and 8.84 summed wall seconds, with 60,014,592
  bytes peak RSS. The full replay took 2.77 CPU and 2.91 wall
  seconds. The agents' small independent checks in memory
  were untimed. No GPU, Colab or physical-size search.

For the two-vector reader, each packet still needs
\(2^{110730940}\) root lifts, inversions, Gauss reductions
and initial prefix counts, with \(O(k)\)-bit operands. Stream
the indices. In expectation each group adds fewer than
40 further prefix counts, four first-strip iterations and
\(1/64\) raw joint pairs. Charge exact divisions, quadratic
checks, coordinate recovery, the integer residual, slot
bounds and bitmap toggles at their respective stages.
Capping the sum of first-strip iterations and raw pairs
at \(2^{15}\) times the total group count over both packets
would cost less than \(2^{-12}\) in failure probability by
Markov. Uncapped enumeration gives exact coverage. Even
granting a complete group per nanosecond would leave more
than \(2^{110730885}\) years for both packets.

The gain over a single fine-address scan meets the stipulated
40-bit test. The [earlier rotation scan](prime_norm_half_lottery_lifts.md)
already uses \(2^{110730937}\) initial low coordinates.
The [nonlinear grouped reader](prime_norm_half_lottery_runs.md)
uses \(2^{99657858}\) initial calls per unguarded packet.
The [high-order method](prime_norm_half_lottery_sharing.md)
has effective depth 83,048,199 at order \(2^{21}\) with
large per-label matrices. These counts have different
per-call costs. None gives affordable bitmap acquisition.

Retain two independent packets, possible overlap between
packets, 1,024 rows of 32,767 distinct slots each and zero
prior exclusions. An optional screen charges generation
through \(2^{22}+1\), reductions, 2,048 row starts per
prime and all strikes. The geometry bounds describe the
unscreened population. A screen changing the target set
requires costing which groups can actually be skipped.

Under Dirichlet GRH, eligible prime starts at fixed slope
and position exceed \(2^{221461753}\) or \(2^{166096735}\).
The .52667404 and .52470821 conditional floors assume exact
bitmap acquisition within budget, before any work cap.
Use 110,730,897 or 83,048,388 input bytes at 16–80 seconds
per 41,524,201 bytes rounded up, 10,800 setup seconds,
four .001-second actions per position, the reusable
4,194,176-byte bitmap, selection, output, 75 reserve days,
a deterministic proof and independent signed replay. Each
proof path uses 553,654,609 or 498,289,591 squares and
996,578,221 or 830,483,167 linear steps at .0066899224
and 0–.001 T4 seconds. The remaining 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds must cover all acquisition,
memory traffic, retries and handoffs.

There is no measured prime enrichment. The [direct model](prime_near_precision.md)
gives **139,017–159,354 calendar years for 50%** on one M4
thread and one T4 with pilot prices and independent final
survivors. No qualifying prime was discovered. The December
20 [EFF listing](https://www.eff.org/awards/coop) and
[official rules](https://www.eff.org/awards/coop/rules)
review in the [earlier note](prime_norm_half_lottery_balls.md)
applies. The $150,000 tier requires at least 100 million
decimal digits. Priority uses the earliest verifiable UTC
deterministic proof of a distinct integer. Include open code
and methods, hardware and timing details, unrestricted
redistribution, independent verification and a published
citation after EFF-approved refereed review.

### Next experiment

Test the **actual** rounded high bins uniformly over fine
splits and grouping depths. The partial band (8) stops short
of this requirement. The [nearby prime construction](prime_norm_half_lottery_orbits.md)
supplies genuine modular sites at particular splits. Try a
common sequence of positive offsets for a block of
\(\rho=L_0-h\) values, with spacing divisible by the largest
\(G\) in that block. Require an inward integer move that
stays in the same bin at every split. To bound the number
sharing one address, first remove a charged set with a short
coarse planar vector, then bound the remaining lattice count
in the thin annulus by smoothing the two disks. Test the
predicted capacity against exact small histograms. Include
row, branch, slot, overlap and two-packet losses. Compare
a direct signed sum with the number of occupied groups.
A bound on explicit addresses alone leaves a scalar method
open.
