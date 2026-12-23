# Choosing a direction before the dyadic norm class

## Protocol · 2026-12-19

Continue the [curved experiment](prime_norm_curved.md) at a
fixed slot, slope, complete block and supplied passing residue.
Compare two ways of retaining the exact linear quotient.

* **Ordinary classes.** At \(r=14000000,\ q=41690024\)
  keep the linear congruence in both raw offsets and choose
  an integer lattice basis. On a clipped line the remaining
  congruence is quadratic in one integer variable. Test
  whether finding all roots in one call and counting their
  repetitions by floor differences beats the previous
  \(2^{20845011}\) affine branches. Include the possibility
  of choosing the best section direction after seeing the
  instance. Compare costs for counting and for locating
  a point. Charge every empty section that is examined.
* **Chosen classes.** First choose the odd part of the
  coarse pair. Reduce only the odd kernel. Pick a short
  odd-odd direction primitive in that lattice. Choose the
  dyadic slope to set the valuation of its directional
  derivative to exactly \(h=q-2\). Keep both odd
  nonunit-coordinate cases. The new quadratic on each
  line should have an even leading coefficient and odd
  linear coefficient after division by \(2^h z\).
  Test if it gives one point per full period along the
  line by a precision-doubling solve. Check that the
  chosen line family meets **every** requested progression
  in every full tile once the odd basis passes its size
  test. Require a finite draw bound, account for the law
  on coarse classes and output points, and compare it
  with the previous sampler for arbitrary prescribed
  residues and the sampler for co-generated residues.

Use all of \(z=W/3\) and compare \((q,r)\) equal to
\((41690024,14000000),(41777000,14000000)\),
\((41777000,14250000),(41777993,14263908)\).
Test a separate dyadic-only prescription at
\(q=55530000,\ r=55000000\), retaining both guards
by acceptance. Count the unresolved high completions
and the inverse probability of an independent exact
label match. Do not treat an occupied label as a prime.

### Controls fixed before the arithmetic runs

1. For \(z=1,5,7,11,35,55,385\) and \(N=31,127\),
   enumerate every odd conic point. Check the reduced
   basis by the determinant, both congruences and an
   independent shortest-vector count in a small square.
   Test primitive versus nonprimitive in the ambient plane
   and in the kernel. Include zero coordinates. Compare
   projective direction counts for divisors of \(z\)
   and a few small radii with the claimed upper bound.
2. Compare the full clipped section result against
   direct norm substitution for \(W=3,15,21,105\),
   \(N=31,127\), and \((w,q,r)=(10,4,2),(12,5,3),
   (13,5,3),(14,6,4)\). Use the first eight odd base
   pairs in sorted order and a pair with both original
   derivatives nonunits where available. Use both
   allowed dyadic slope lifts and one of the two projected
   roots per lift in alternation. Take tiles of side \(m/4\)
   at \((0,0),(1,3)\) in tile units. Test the full odd
   prescription and the dyadic-only version on suffixes
   0, 1 and the first two occupied suffixes. Include
   empty boxes, negative line indices, forced residues,
   determinant orientation, exact endpoints, floor count,
   rank selection and the cell sampler. Deliberately drop
   the linear carry, omit the quadratic part, use the
   wrong slope bit and remove the last included endpoint.
   Check the zero and odd derivative cases of an arbitrary
   section independently by small enumeration.
3. Exercise an entire large-scale-shaped tile on small
   integers where the two cell dimensions are tiny
   compared with the box. Use \(w=72,96,160\), \(q\)
   near \(w/3\), \(r=2,4\), \(W=15,105,1155\),
   \(N=31,127\) when coprime, and side \(m/16\).
   Check the first and last prescriptions, a middle one
   and a reproducibly random one. Use the center cell,
   corners of the enclosing index rectangle and random
   cells. Validate every resulting hit by the original
   integer equation. Use a fixed seed 20261219.
4. On the [small full wheels](prime_norm_wheel.py)
   compare the proportion of prime labels under uniform
   passing labels, uniform passing points and a restriction
   to passing points in the chosen orientation. Use both
   full blocks per slope at all slots. Keep every physical
   positive point, remove the two forbidden classes per
   guard, classify primes by deterministic FLINT and
   compare total counts with the progression character
   formula. Take \(q=4,5\) with \(2F\mid m\).
   These small panels test selection bias. There is no
   fitted model or inference from them to physical sizes.
5. For a physical upper bound under uniform draws inside
   a chosen class, try the Selberg square on split primes
   with two roots on the long progression. Charge every
   short section, primes lost to a degenerate direction
   or intercept, the wheel, guards, retries and the
   cost of testing and independently proving the final
   label. Verify the local root counts on small split
   primes and keep an explicit degenerate control.
   Compare independent draws with a 50% deadline and a
   fixed-year cap. Reject standalone selection on any
   settings where even free generation and perfect
   execution fail the calendar comparison. A biased
   point sampler needs separate pricing for any
   proposed further screening or parity method.

### Extension to random prescriptions before measuring

Compare each fixed-prescription bound with uniform passing
\(c\bmod 2^r z\) chosen independently of the tile and
aligned coarse class. Here the direction and the chosen
coarse representative must be functions of the unlifted
base data. Estimate the total variation cost of forgetting
the \(r\) dyadic bits by summing the admissible cells.
At fixed odd prescription the union is the identical
linear lattice and a quadratic with shorter period. Test
this equality on the entire small suffix panel by histogram
and check the ratio of class probabilities over dyadic
completions, retaining empty completions in the small
examples. Include one-root reductions in the split-prime
sieve. Compare the resulting per-primary and calendar
ceilings, giving every proposal free setup for an optimistic
bound. Use rational bounds in the physical checks.

Add a second implementation for general quadratic sections.
After removing common factors of two, reduce to at most
four arithmetic progressions by completing the square
when needed. Check every coefficient triple through modulus
32, including constant maps and zero discriminants, against
the direct integer predicate and the first lifting replay.
Test counts on a translated interval with negative endpoints.
For the dyadic-only construction, check both guard restrictions
along a line at \(5,11,17\) on the small full wheels.
Include the control of a direction whose index increment
vanishes at one guard. For the split-prime estimate use
\(7,13,19\), all nonzero directions, all intercept pairs
and all residues. Use one low-priority M4 thread, offline
dependencies and no physical search.

### Follow-up on the shortest longitudinal margin

The first fixed prescription ceiling at \(r=14263908\)
was .562 and inconclusive. Try the same construction on
larger full tiles of side \(m/2^{480}\). This changes
the point law. Tighten the odd minimum estimate with
\(s=56\) and prime cutoff 64, using the spacing of distinct
odd primes. Set the largest integer \(q\) with conservative
\(\log_2(K\|H\|_\infty/S)>10\). Check the new tile proposal
rate, both cell margins, guards and the number of Newton
steps. Tighten the outside Euler-product split from
\(2^{32}\) to \(2^{28}\). Try \(y=425\) for this design,
then require the optimistic five-primary annual ceiling
to fall below .5 at the original largest \(r\).
Keep the limitation of the original fixed class visible.

For the dyadic-only case also estimate the prime ceiling
before the guards at \(y=260000\), then charge the guard
acceptance. On reduced examples compare the selected
row's exact hit by Newton lifting with a fresh solve
using a different line origin and both reversed basis
directions. Use only the existing larger tile panel.

### Individual-label query before the final run

An aligned box can be made much narrower in the transverse
direction. Choose \(q\) after seeing \(H\), taking the largest
integer with \(KV/S\ge4\), \(V=\|H\|_\infty\), retaining
the original \(m/2^{640}\) tile and the \(s=256\) vector
bound. Aim for at most 81 rows. For an arbitrary **full**
address in the same complete block solve on those rows
modulo \(mG\). Require an exact count inside that tile and
coarse pair, including zero. For independent validation
use real line intersections by an integer discriminant
and direct substitution. Compare at \(w=24,28,32\),
\(W=3,15,21,105\), \(N=31,127\) with toy tile side
\(m/4\), the first eight odd pairs, two tile origins as
above, and a block of \(G=m/96\) addresses beginning
at each stated \(N\). Test first, middle, last and a
known occupied address where present. Use the full
clipped box including the real shell restriction for
the full-label query. Price the remaining point mass
and the missing orientations. Do not infer global parity
from a count inside the chosen class.

Repeat the bounded-row query on the **entire positive
coordinate square** by allowing arbitrary first and last
coarse indices, rounding the lengths up to a common multiple
of four. Use the common length \(J\) with \(FJ\ge2^k\)
and up to four offsets of padding, then check the final
square and exact norm. On the small examples use the square
through \(m\) (it contains the entire model shell).
Rechoose \(q\) for this larger square. Test whether one
can also plant a point on an interior section without
relying on a full tile lying inside the shell.

Add a whole-shell sampler test with \(U\) the least power
of two covering \(\sqrt{N+mG}\), using the largest \(q\)
with \(UV/(4FS)\ge64\). This allows more sections in
return for a guaranteed long chord. Round the square up
to a multiple of \(4F\), intersect each section with
the shell by exact discriminants and compare the sum
of floor differences with a direct full-address query
on selected hits. On the larger input panel \(w=72,96,160\)
use \(N=31\) or \(127\) plus a multiple of \(m\) near
\(m^2 2^{18}\), with \(r=2,4\). For the physical
exponent bound take \(s=256\). Try \(r=14263908\) and
\(r=14264900\). Require an upper bound on the number
of sections independent of the number of digits. Check
how many bits beyond the common odd prescription the
single long chord supports, and whether the sieve ceiling
still applies to a uniform point in the whole chosen class.

For the toy analogues with very small \(z\), the largest
geometric \(q\) can exceed the range of the residual
integer modulus. Cap it at \(\lfloor(w+r-1)/2\rfloor\)
and record any affected cases separately. On the larger
panel choose the first two odd points at each input,
and count the complete block at the first and last
suffix. For \(w=24\) also enumerate the first-coordinate
progression independently and test the second-coordinate
square. Use an independent axis enumeration on the
other small inputs when the interval has at most 4,096
first coordinates.

At the end of the covered range the absolute variation
estimate for coarsening becomes trivial. Test instead the
ratio between the equal-suffix law and equal-point law
using the guaranteed minimum number of hits and the
maximum difference between any two completion counts.
Measure the implied calendar lower bound at
\(r=14265245\), and how much bias toward favorable
suffixes the mixed-law rejection can tolerate. Check the
ratio on all earlier small odd-union histograms with no
empty completions. An observation of an exact primality
outcome is outside this model.

## Retaining the linear quotient

At fixed slot and complete block use \(Q(x,y)=4x^2+3y^2\),
\(N\) the first label, \(m=2^wW,\ W=3z,\ w=111070072\),
\(G=m/96\). A point needs \(N\le Q<N+mG\).
The requested block offset is \(c\bmod 2^r z_0\) with
\(z_0=z\) for all odd bits or \(z_0=1\) for dyadic bits
alone. Put \(F=2^qW,\ T=2^{q-2},\ S=Tz_0\).
A full tile of side \(m/2^\eta\) has offset lengths
\(J=2^{w-q-\eta},\ K=J/4\) after the forced low residue.
Take the same [coarse congruence](prime_norm_curved.md)
modulo \(2F\), and write \(X,Y\) for its translated
coordinate representatives after forcing the second offset
modulo four. The desired points are \((X+Fu,Y+4Fv)\) with
\[
 \begin{aligned}
 0&\le u<J,\quad 0\le v<K,\\
 f(u,v)&=Xu+3Yv+(F/2)(u^2+12v^2)-c_1=0\bmod S D,\\
 c_1&=(N+mc-Q(X,Y))/(8F),\qquad D=2^{w+r-2q-1}.
 \end{aligned}                                                \tag{1}
\]
In fact \(8FSD=m2^rz_0\) and \(F/(2S)=6z/z_0\).
The residual quadratic can have arbitrary nonzero square.
This permits a direct test of the quotient without relying
on the square-zero identity used for the earlier graph.

Modulo \(S\), solve the linear part. For \(d=(3Y,S)\)
take the least \(u_0=c_1/X\bmod d\) and then
\(v_0=((c_1-Xu_0)/d)/(3Y/d)\bmod S/d\). Both divisions
inside residue rings are by units, with the trivial ring
contributing zero. Put \(O=(u_0,v_0)\). The homogeneous
lattice has determinant \(S\). With any basis \(H,B\)
of determinant \(S\), write the entire affine lattice
\[
        P_j+tH,\quad P_j=O+jB,\quad j,t\in\mathbb Z.
\]
The remaining equation is exactly
\(f(P_j+tH)/S=0\bmod D\). The **integer quotient** of
the linear term at \(P_j\) contributes to the constant.
It cannot be reconstructed by replacing its numerator
by a residue modulo \(S\).

For \(H=(a,b)\) and \(P_j=(x,y)\), the coefficients from
highest to lowest degree are
\[
 \frac{F}{2S}(a^2+12b^2),\quad
 \frac{Xa+3Yb+F(ax+12by)}S,\quad
 \frac{Xx+3Yy-c_1}S+\frac{F}{2S}(x^2+12y^2).                \tag{2}
\]
Clip \(t\) to the exact integer interval \([l,u]\) given
by both coordinates, reversing inequalities for negative
steps. A constant coordinate is either admissible or
excludes the whole row. One residue \(t_0\bmod d_0\)
contributes
\[
 \left\lfloor\frac{u-t_0}{d_0}\right\rfloor
       -\left\lfloor\frac{l-1-t_0}{d_0}\right\rfloor .
\]
Its first hit is \(l+((t_0-l)\bmod d_0)\). This counts
complete periods and both partial endpoints. The exact
row range follows by taking extrema of
\(\det(H,P-O)/S\) over the four included corners \(P\)
and rounding inwards.

### Arbitrary rows

A quadratic congruence on a power of two has at most
four progressions of solutions with possibly shorter
periods. Divide all coefficients and the modulus by
their common gcd. Modulus one admits every integer.
For odd linear and even leading coefficient the map is
a permutation by differences. When both are odd, an odd
constant rules out a solution. Otherwise split the
argument by parity, divide by two and solve a permutation
in each parity. If the two coefficients are even the
remaining odd constant gives no hit. For odd leading
and even linear coefficient, complete the square. A zero
target modulo \(2^e\) requires a multiple of
\(2^{\lceil e/2\rceil}\). A nonzero target of odd
valuation is impossible. For valuation \(2j\), take out
\(2^j\) from the variable and solve the odd square
modulo \(2^{e-2j}\). There are at most four roots and
the lifted period is \(2^{e-j}\). For precision at least
three, an odd square \(c\) needs \(c=1\bmod8\).
Use \(1+4u\), solving \(u+2u^2=(c-1)/8\), and take the
two signs and the high-bit translates.

For ordinary random coarse classes, the [direction proof](prime_norm_direction.md)
bounds every explicit line cover of the linear-stage
points at \(q=41690024,\eta=640\) from below by
\(2^{21021191}\) lines except with probability below
\(2^{-506}\). This applies even to a mixture of line
directions. Enumerating those rows is more expensive
than the old affine split. A method that implicitly sums
many rows or chooses one good row directly escapes this
particular counting argument.

## Prescribing an exceptional direction

1. Draw the odd coarse coordinates uniformly on the
   unit conic modulo \(W\). At \(z_0=z\) construct a
   short odd-odd \(H=(a,b)\) and a complement \(B_0\) of
   determinant \(z\) by the [odd-kernel algorithm](prime_norm_direction.md).
   Use the specified length cutoff. In the dyadic-only
   case choose \(H=(1,1)\) and a determinant-one
   complement instead. In either case write
   \(V=\max(|a|,|b|)\).
2. Choose the coarse dyadic ratio \(\rho=X/Y\bmod2^q\)
   among the two lifts of
   \[
                     \rho=(T-3b)/a\bmod 2T .
   \]
   This is odd. Draw one of the two projected roots
   of \(Y^2=N/(4\rho^2+3)\bmod 2^{q+1}\) as in the
   [original sampler](prime_norm_wheel_sampler.md).
   Combine with the odd coordinates by CRT. Translation
   by \(F\) and the forced-low change preserve these
   ratios. Since \(Y\) is odd,
   \(Xa+3Yb=T\bmod 2T\). Its odd divisibility by \(z_0\)
   is already ensured. Thus \((Xa+3Yb)/S\) is odd.
3. Use \(B=TB_0\), subtracting the nearest multiple of
   \(H\) along its Euclidean projection. The pair \(H,B\)
   is a basis of the linear kernel since both satisfy
   the congruence and its determinant is \(S\). Notice
   that primitivity in the odd lattice is enough. A
   direction may have a common divisor of its coordinates
   in the original plane.
4. On **every** row the first coefficient of (2) is even
   and the second is odd. If \(g(t)\) denotes that
   quadratic, its value difference is the argument
   difference times an odd integer. Starting with a
   root modulo two, update \(t\) by
   \(t-g(t)/g'(t)\bmod 2^{\min(2j,\log_2 D)}\)
   at precision \(j\). The derivative is a unit and the
   remaining error is a multiple of \(2^{2j}\).
   This gives exactly one residue \(\tau_j\bmod D\)
   on each row, with the index on \(\tau\) now denoting
   the row.

At fixed odd class with the specified deterministic
direction, this choice retains exactly \(2^{-(q-2)}\)
of the possible dyadic coarse pairs. Its distribution
on all points can be extremely biased even though the
conditional point sampler below is uniform. Replacing
the ratio bit by the other one makes the linear
coefficient even.

### Returning one point or a uniform point

The cells with corners \(O+iDH+jB\) and basis
\(DH,B\) contain exactly one hit each, at
\(O+(iD+\tau_j)H+jB\) in the half-open cell. The
center cell of the rectangle is found by flooring
\[
 \frac{\det(P-O,B)}{DS},\qquad
 \frac{\det(H,P-O)}{S}
\]
at \(P=(J/2,K/2)\). For the physical cases below
\[
   K/(DV)>2^E,\quad KV/S>2^{10},\quad
   V^2/S<2^{-1000},\quad E\ge240 .
\]
Projection reduction gives \(\|B\|_\infty\le S/V+V\).
Thus the coordinate diameter of a cell is at most
\(DV+S/V+V<K/512\). The center cell gives a point
deterministically after an admissible odd draw.
For a full tile in the positive shell it automatically
supplies a valid address.

For uniform selection in this box, draw a uniform integer
pair from the enclosing index rectangle. Floor the first
coordinate at both extremes and round the second inwards
at both extremes. Try the cell's one solution and reject
if it is outside the box. Every point occurs exactly once.
The proposal count is at most
\[
 \left(\frac{5K}{DV}(1+V^2/S)+2\right)
                       (5KV/S+1).
\]
The inset rectangle of side lengths at least
\(J-2K/512,K-2K/512\) is covered by cells with a hit
inside the original rectangle. Dividing its area by
\(DS\) gives more than \(.99 JK/(DS)\) successful cells.
Consequently fewer than seven proposals are needed on
average. This samples points uniformly within the fixed
tile and coarse pair. The center rule by itself does
not have this distribution.

### The whole shell and a full address

The [whole-shell construction](prime_norm_section_shell.md)
chooses \(q\) after seeing the odd direction, so there
are at most **1,282 rows across the entire positive
shell**. Integer discriminants give at most two clips
on each row. The count is exact in the selected coarse
class and rank selection is uniform in that class.
At every passing \(c\bmod 2^r z\) through
\(r=14265245\), the interval proof gives at least two
hits. Neither the choice of direction nor the choice
of \(q\) needs to depend on \(c\). This is a supplied
residue guarantee. The [earlier Fourier method](prime_norm_curved_fourier.md)
reached more bits for a co-generated residue.

For one full address, each row needs only one integer
discriminant test, including integrality and positivity
checks on the roots. At most one point can occur per row.
The shorter tile-only query can instead use the largest
\(q\) with \(KV/S\ge4\). Then \(KV/S<16\) and there
are at most 81 rows. Its exact count is local to the tile.

The missing classes impose a strong cost on random probing.
For a fixed target in the block any positive point requires
one specific odd coarse pair modulo \(W\). There are
\(6z\mathcal G\) such pairs before the length test,
\(\mathcal G=2\sqrt3\mu/\pi>1\). Even allowing a factor
two for conditioning, a prime's sole positive point lies
in a chosen odd class with probability below \(2^{-55025889}\).
For any target in the interior all its prime divisors
exceed \(2^{21}\), and the target is less than
\(2^{332192840}\). Its number of prime factors counted
with multiplicity is at most 15,818,706. Its divisor
count bounds its positive norm multiplicity by the
[Eisenstein formula](prime_norm_budget.md), so even for
composites the probability is below \(2^{-39207182}\).
These bounds permit every compatible dyadic lift at the
chosen odd class. They concern an independently sampled
odd class for an already supplied label. Summing the
answers at all relevant classes remains necessary for
this direct partition to give the global parity.

## Costs and probability ceilings

The [sieve proof](prime_norm_sections_sieve.md) controls
uniform point draws in an aligned class, even at fixed
passing odd residue. For the original \(m/2^{640}\) tiles,
the fixed-request upper bounds at the four registered
settings are .000685, .000448, .00925 and .562. The
last bound is inconclusive. For a uniformly drawn dyadic
request, independent of the coarse class and tile,
all four are below .00000831 after the change of law.
Both guards are fixed by the odd request.

For the larger \(m/2^{480}\) tiles the area lost to
the boundary in the [tile proof](prime_norm_wheel_sampler.md)
is below \(2^{15+457-480}=2^{-8}\).
The scaled squared-radius difference is now within two
of \(2^{960}/96\) and the outer radius in tile units
is below \(2^{939}\). Hence the same two-axis proposal
uses fewer than twenty tries on average, by comparing
\(4D_{\rm tile}+6S_{\rm tile}\) proposals with at least
\((1-2^{-8})\pi 2^{960}/(768\sqrt3)\) full tiles.

For these tiles revise the [odd minimum bound](prime_norm_direction.md).
Use \(s=56\) and
\(2^{\omega(l)}\le2^{17}(z'/R^2)^{1/6}\) since
only sixteen primes at least five are below 64, and
one omitted prime was charged separately. The divisor
sum is now at most
\(\exp(6\cdot2^{-5/6}\,2252760^{1/6})<2^{56}\)
using \(p_i>2i\). Thus failure is below
\(2^{7+17+56-5s/3}<2^{-13}\). At \(q=41778290\)
and \(r=14263908\) the longitudinal and transverse
logarithms exceed 897.5 and 10.5. There are 26 precision
doublings for the 41,777,399-bit residual modulus.
The [tighter Euler loss](prime_norm_section_shell.md)
is below 1.40. Using \(y=425\) gives a prime fraction
below .125. This changes both the tile and coarse law.

For the dyadic-only draw \(z_0=1,\eta=640,\ q=55530000,
r=55000000\), the two logarithms are 529,359 and 9,432.
Choose the odd conic point subject to \(X+3Y\ne0\bmod p\)
at every guard. The excluded probability at each is
at most \(2/(p+1)\), so the full odd draw succeeds with
probability above .78. Along the clipped progression
the address changes modulo \(p\) by the unit
\(8FD(X+3Y)/m\) per step, interpreted after cancelling
the odd wheel factor. Indeed \(F^2D^2/m\) is a multiple
of each guard in the odd local ring. Thus at most
\(2/p\) plus two endpoint errors per line are rejected.
The total relative endpoint debit is below \(2^{-100}\)
by (1) of the sieve proof, giving point acceptance above
.779. Here the selected direction has \(a=b=1\);
all other local root and Euler loss bounds still apply.
Before conditioning use \(y=260000\), then divide by
.779 for an upper rate below .00029. There are more
than \(2^{111095955}\) passing label completions.
The guard rejection is included for this law, distinct
from the prescribed full odd component.

### The last guaranteed whole-shell requests

For uniform points of the whole selected class at
\(r=14263908\), the [long-section proof](prime_norm_section_shell.md)
gives \(E=1325\). Taking \(y=640\) improves the
fixed-request upper bound to .083. At \(r=14264336\)
the upper is .125, and at \(r=14264900\) it is .357.
For all \(r\le14264900\), choosing the dyadic request
uniformly independently of the class gives a ceiling
below .00000751 using \(y=7000000\) on the union and
adding \(2^{-333}\). Up to \(2^{14}\) times the uniform
probability per dyadic request would still give a ceiling
below .125 for the same within-request draw.

For \(r\le14265245\), let \(B_j\) count all points in
the class at dyadic choice \(j\). The long segment gives
\(B_j\ge2\), and all counts differ by at most 2,564
because the clips are fixed and each contributes a range
of at most one. Compared with the uniform law on their
union, the law choosing \(j\) uniformly then a uniform
point in that request has density ratio
\[
                 \frac{\operatorname{mean}_i B_i}{B_j}
                        \le 1+2564/2=1283.
\]
The same sieve on the union with \(y=7000000\) therefore
gives a ceiling below .00964 even at the very last
guaranteed request size. This does not bound the prime
yield inside every individual exceptional suffix.

### Full-test calendar

Use independent draws with replacement at each indicated
ceiling \(p\). A lower bound on the required number of
tests is \(\lceil\log(2)/(-\log(1-p))\rceil\), evaluated
conservatively by the [rational replay](prime_norm_sections_price.py).
Assume free generation and perfect execution, then charge
each primary and one independent signed replay at
553,315,605 squares and 774,438,373 linear operations.
Use .0066899224 projected T4 seconds per square and
zero or .001 per linear step. Include 75 reserve days,
two setup hours and 12 or 60 seconds for proof inputs.
The 365-day cap fits five or four primaries.

| Whole-shell sampling law | Prime ceiling | Required tests at least | Years at the two prices, rounded down |
| --- | ---: | ---: | ---: |
| Fixed at 14,263,908 bits | .083 | 8 | 1.26–1.48 |
| Fixed at 14,264,336 bits | .125 | 6 | 1.02–1.19 |
| Uniform dyadic through 14,264,900 | .00000751 | 92,297 | 10,826–13,091 |
| Uniform dyadic through 14,265,245 | .00964 | 72 | 8.76–10.55 |

These are lower bounds for the specified full-test
schedules. They are too weak to predict a discovery time.
The fixed .125 ceiling gives at most 48.710% or 41.382%
in a year. The final mixed .00964 ceiling gives at most
4.728% or 3.801%. The maximum prescription still leaves
\(2^{96804822}\) complete label choices. An independent
uniform completion matches a generated point with
probability exactly \(2^{-96804822}\).

For actual sampling also charge generation of the odd
coarse class, at most 5,631,900 expected small-prime
proposals per fresh unconditioned draw, CRT, reduction
of a lattice of determinant \(z\), recentering, a large
dyadic root and the linear particular solution. The
[reusable conic seed](prime_norm_wheel_sampler.md) can
replace repeated small-prime root draws at one slot.
Each shell query needs the row clips, at most 2,564
integer sublevel roots, at most 1,282 residual solves
of 26 precision doublings for these suffixes, rank
selection and a final norm and exact division. For an
individual full address use the direct equality test.
The rows may be streamed or revisited to save storage.
No physical-size timings are inferred from reduced inputs.

## Measured controls

The [section replay](prime_norm_sections.py) checked
1,130 odd lattices, 15,748 projective bounds and 264
directions with nontrivial ambient gcd. Two independent
solvers agreed with direct substitution on all 37,448
quadratics through modulus 32. Of these 1,584 needed
four progressions in the second solver. In 4,848 clipped
boxes, 17,104 rows gave 6,887 points with no count,
rank or cell disagreements. Of 124 boxes with neither
derivative a unit, 65 actual points were recovered.
The missing carry changed 16,128 row roots, omitting
curvature changed 11,972 and dropping included endpoints
lost 935 points. The wrong slope bit failed the valuation
test in all 896 trials. All 14,144 odd unions and 605
nonempty density-ratio checks passed. All 144 larger
centers yielded points. The 3,024 proposals included
deliberate corner misses and 1,295 hits. Reversing both
basis vectors and moving the origin recovered each
point of the same infinite grid.

The [shell replay](prime_norm_section_shell.py) compared
67,518 single-line equality tests with the lifted root
and performed 680 independent axis enumerations. It
found 357 positive full queries and 1,674 empty ones.
The larger panel recovered all 144 supplied suffixes
and every returned full address. Six toy classes used
the exponent cap, with up to 1,420 rows. The uncapped
maximum was 803. Every one of the additional 65,082
line equality comparisons passed.

The [price replay](prime_norm_sections_price.py) checked
124,986 unit guard increments and 14,614 constant ones.
At the split primes 24,840 cases gave one root,
134,784 gave two and 1,080 gave the whole residue field.
On 88 actual reduced full blocks with repeated cases
the prime proportions were 5,745/24,888 under uniform
passing labels, 5,745/28,200 under uniform passing points,
1,509/7,104 under the \(q=4\) orientation restriction and
713/3,512 under \(q=5\). Both orientation rates were
below uniform labels. The sample is an arithmetic check
with overlapping populations. It supplies no prime
density model at the target size.

Run the three linked scripts separately at SCRIPT below.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B SCRIPT
~~~










