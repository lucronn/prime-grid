# Trading angular precision for low digits on the two circles

## Protocol · 2026-12-18

Use the [same accepted blocks](quadratic_single.md), [previous
coefficient solver](quadratic_middle.md) and deterministic
control points. The gain to measure is the change in total
work to cover both angles and the missing seed digits. Charge
generation, empty cells, recovery, verification and all fallback.

1. Center the circle separately in each real embedding, with
   tangent coordinate \(T\) and inward distance \(J\).
   For angular error at most \(\eta\), the tangent coordinate
   costs at most \(L\eta\) and the inward distance costs at
   most \(L\eta^2/2\) at radius \(L\). Compare the reduction
   in the coefficient determinant to the cost of specifying
   both intervals. Require a strict integral-norm certificate.
   Test degree two with interval enclosures, using the old
   affine lift on all unresolved prefixes.
2. At \(k=16,24,32\) in the previous planted controls, remove
   two bits of the sufficient degree-two precision. Use this
   parent of 16 possible prefixes. Compare all 16 old solves
   with complete angular grids of sizes \(1\times1,4\times4,
   16\times1,1\times16\). Also try four more missing bits
   at \(k=24\) on just the correct cell and adjacent cells at
   equal and unequal widths. Charge the unvisited space by
   the full product. Require every reported point to agree
   with the independent full lift or a planted witness plus
   complete higher-precision control. Test roots on cell
   boundaries and both signs. Measure separately the effect
   of taking the union of cells covered by the same row.
3. Bound the product of angular area and fraction of the
   dyadic tree for one shared polynomial, with variable
   divisibility thresholds and arbitrarily chosen subsets.
   Check both real embeddings and the four-coordinate case.
   Reject explicit covers if the number of distinct relations
   alone exceeds the one-year budget. Seek an independent
   bound on inferring the occupied angles from restricted
   inputs, allowing the predictor to use an actual seed.
   Distinguish the product-space bound from the distribution
   of genuine points.
4. Use one low-priority CPU thread and only small arithmetic.
   Keep all prime prediction holdouts closed. No target wheel,
   GPU, Colab or prize-size inputs.

### Follow-up after the complete grids

The \(1\times1\) control certified all three inputs after
two bits were removed. Test the original and reweighted
full-circle checks at that exact precision and with six
bits removed. At \(k=24\) add eight signed points with
less regular angles, using a deterministic seeded draw
of four 73-bit signed coordinates, normalized modulo eight.
These test circle algebra, without imposing the full wheel
or block law. Compare both full-circle methods with the
single supplied correct cell of each of the three 4,096-cell
grids. Verify every returned point by the exact equations
and compare planted hits with the original higher-precision
solver. Charge the cost of supplying the cell separately
and retain all failures. For the asymptotic estimates check
finite powers and constants, and test the mixed determinant
on small downward-closed supports and the right-kernel
density on odd prime powers. Preserve the first grid timings.

### Follow-up on actual angular prediction

The first upper-bound calculation suggests a stronger test on
the distribution of real solutions. On incidences weighted
by representation count, compare any event in the full
canonical seed, admissible right kernel and two 100,000-bit
angle grids with the uniform product law, at each fixed
input signature. Target total variation below \(2^{-201000}\)
so even one angle-cell pair can be resolved in relative terms.
Check the signed expansion for eliminating common primes at
a product cutoff, clipping the first crossing before adding
the wheel sieve. Test the identity and its upper and lower
bounds by direct enumeration on reduced prime sets. Use
integer inequalities for target parameters, including the
large common-prime remainder. Restrict this claim to the
specified incidence law unless a separate argument applies.

## Findings

* At degree two the correct cell of a 4,096-cell angular
  grid restored recovery when six low bits per coordinate
  were removed from the old sufficient precision. All 11
  controls succeeded on each of three grids. Both full-circle
  checks failed on these prefixes. The grid index takes 12
  bits, exactly the number of free dyadic digits removed.
* Even with the threshold and the angular sets allowed to
  change at every leaf, a universal cover requires more
  than \(2^{83048150}\) distinct single-circle polynomials.
  For arbitrary four-coordinate polynomials the bound is
  \(2^{41524065}\). These count distinct certificates, so
  sharing a row across all its valid cells is already allowed.
* For genuine representations with the restricted input
  data of [the reverse calculation](quadratic_reverse.md),
  the full seed, admissible right kernel and both 100,000-bit
  angular cells have joint total variation below \(2^{-201000}\)
  from their uniform product law. This is an average over
  incidences at a given slope. It gives an upper bound of
  **39.735%** for hitting any solution in the entire block
  by predicting 25 angular bits per slope using those data,
  even when the rule sees the hidden seed and right kernel.
* Sieving the absolute norm inside this same incidence
  calculation gives a prime-specific upper bound of
  **24.272%** for one of 4,096 angular cells per slope.
  At 11 unrevealed bits the upper bound is **48.544%**.
  The bounds allow the rule its own slope's signature.

Use \(N_s=A^2-2z^2>2^{2n-27}\), \(n=166096422\),
\(R_\pm=\sqrt{A\pm\sqrt2z}\) and \(L_\pm=2R_\pm\).
The dyadic seed tree and orientation are those of
[the intermediate solver](quadratic_middle.md). The tree
has depth \(H-K\) in four-child steps, with \(H=55365475\),
\(K=2\) for all seeds or \(K=27682739\) for one supplied
short seed. Put \(q=2^\ell\) for the supplied prefix modulus.

## Construction and expense of an angular cell

In each embedding take coordinates \(t=2\Re\lambda\),
\(u=2\Im\lambda\), radius \(L\), and arc center \(\theta_0\).
Write \(c=\cos\theta_0,\ s_0=\sin\theta_0\). Rotate and
translate by
\[
 T=cu-s_0t,\qquad J=L-ct-s_0u,\qquad T^2=2LJ-J^2.
\]
At angular distance at most \(\eta\le\pi/2\),
\(|T|\le L\sin\eta\) and \(0\le J\le L(1-\cos\eta)\).
For a full turn omit the translation and bound both
coordinates by \(L\). Use as a degree-\(j\) pair
\(TJ^{j-1},J^j\). The change of basis has determinant of
modulus one. It is triangular by degree and on the top
part substituting \(u=it\) gives a complex rotation and
a possible reflection.

For the [original integer coefficient lattice](quadratic_middle.md)
use both real embeddings as separate column blocks. Write
\(a_\pm=\sin\eta_\pm,\ b_\pm=1-\cos\eta_\pm\) for subdivided
circles and \(a=b=1\) on a full circle. Weight each column
by its monomial bound. For degree \(d\), put \(w=2d+1\).
The resulting real determinant is
\[
 q^{2dw}(2\sqrt2)^w (L_+L_-)^{d(d+1)}
 (a_+a_-)^d (b_+b_-)^{d^2}.
\]
Indeed the two angular powers in the degree-\(j\) pair
are \(a b^{j-1}, b^j\) and the embedding matrix for each
coefficient has determinant of modulus \(2\sqrt2\).
A row of norm \(U\) gives a product of suprema at most
\(wU^2/2\), by Cauchy–Schwarz in each block and the
arithmetic-geometric mean inequality. The exact integer
row certifies zero if this product is below \(q^{4d}\).

For the ideal real lattice, the LLL bound thus suffices
when
\[
 2\ell>
 \frac{d+1}{w}\log_2(L_+L_-)
 +\frac{\log_2(a_+a_-)+d\log_2(b_+b_-)}{w}
 +\frac{\log_2(w/2)+(2w-1)/2+3/2}{d}.
\]
For \(m_\pm\ge2\) equally spaced cells on a circle take
\(\eta_\pm=\pi/m_\pm\). The angular term differs from
\(-\log_2(m_+m_-)\) by a bounded constant, since
\(2/m\le\sin(\pi/m)\le\pi/m\) and
\(2/m^2\le1-\cos(\pi/m)\le\pi^2/(2m^2)\). The same leading
tradeoff holds when one circle is unrestricted. Each bit
saved in \(\ell\) costs two angular bits. The direct product
has \(q^2m_+m_-/16\) cells, or \((q/2^K)^2m_+m_-\) given
the shorter seed. Consequently the determinant guarantee
does not improve the leading count at a fixed degree.
The explicit-cover argument below also charges rows chosen
for favorable shapes, rather than assuming that every cell
requires its own reduction.

### Computation

The [implementation](quadratic_arcs.py) transforms the five
monomials \(1,u,t,ut,t^2\) at degree two and uses outward
rounded Arb balls. For the initial LLL proposal multiply
the weighted matrix by \(q^4\) and round each midpoint down.
Use the resulting unimodular transformation on the **original**
integer HNF. Verify the product of the two sums of absolute
weighted coefficients with interval arithmetic, strictly
below \(q^8\). This independent step handles all effects of
rounding in the proposal. For a certified row factor the
integer eliminant as in the earlier solver. A recovered
point counts in every cell whose radial test includes it,
with ambiguous boundaries accepted on both sides and exact
outputs deduplicated. Any uncovered cells in a complete
grid trigger the full affine fallback for the prefix.

A shared run tries previously certified rows in discovery
order with fresh interval enclosures, using cached roots
whenever a row passes. The cost of evaluating the reuse
condition is included. These tests concern the old weighted
lattice with new real coordinates, so no change to the
necessary dyadic conditions is assumed.

### Natural products involving both angles

A possible enlargement takes products of the old \(E_l\)
system in the two embeddings, keeping a downward-closed
set of complete degree pairs \((i,j)\). Each nonzero
degree \(i\) in one axis contributes two rows of orders
\(2i-1,2i\), with a single order zero at degree zero.
Orders add across axes. Let \(S\) be the sum of total
degrees over rows, \(W\) the sum of the orders. Along
any one slice of length \(D+1\) the degree and order
sums in its varying axis are \(D(D+1)\) and \(D(2D+1)\)
per copy. If the maximum per-axis degree is \(d\),
summing both directions gives
\[
 S/W\ge(d+1)/(2d+1)\qquad(W>0).
\]
The two embeddings exchange the radii and angular widths,
so the determinant's radial cost per unit of dyadic order
is at least the single-axis ratio. For the triangular
support \(i+j\le d\) the sums are
\(S=2d(d+1)(2d+1)/3\) and \(W=(8d^3+6d^2+4d)/3\).
The ratio is strictly worse for \(d>1\). This is a
comparison of these monomial weights and their guaranteed
orders. A mixed equation also needs a method to isolate
points on the two-dimensional real torus.

## Angular coverage by one shared relation

Use product probability on uniform dyadic leaves and
independent uniform real angles. Here the angles are
continuous. This is a measure for charging a cover, with
a separate calculation below for genuine representations.
For each nonzero polynomial allow a different threshold
\(b\) at every triple of leaf and angles. Count it as
covered when some exact local norm solution on that leaf
has polynomial valuation at least \(b\), and the product
of absolute values at the two real embeddings is below
\(2^{2b}\) at those angles. This includes any certificate
based on suprema over arcs and any unions of those arcs.
As before, coefficients are integral away from two and
the actual harmonic degree satisfies \(1\le d<2^{99}\).

### Single-circle polynomials

Use the degree-\(2d\) polynomial obtained after replacing
\(\bar\lambda\) by \(\alpha/\lambda\) and multiplying by
\(\lambda^d\). Its leading coefficient \(C\) can be chosen
nonzero by interchanging conjugates. As in the
[full-circle proof](quadratic_middle.md), discard at most
\(2d\) leaves where some local root is closer than \(2^{-H}\).
For each dyadic root \(\rho_j\) write
\[
 D_j=2\big(\sup_{\lambda\ {\rm on\ leaf}}v(\lambda-\rho_j)-K\big)^+.
\]
Set these losses to zero on discarded leaves. The binary
split at half-valuations gives
\(\Pr(D_j>u)\le2^{-\lfloor u\rfloor-1}\le2^{-u}\)
for \(u\ge0\), using the truncation at \(H\).

Factor the polynomial separately in each real embedding.
Dividing its roots by \(R_\pm\) gives \(a_{\pm j}\) and
\[
 |F_\pm|=|C_\pm|R_\pm^d
       \prod_{j=1}^{2d}|e^{i\theta_\pm}-a_{\pm j}|.
\]
Put \(L_{\pm j}=\log_2^+(1/|e^{i\theta_\pm}-a_{\pm j}|)\).
For \(0<r<1\) the fraction of a unit circle within distance
\(r\) of any point is at most \(\arcsin(r)/\pi\le r/2\),
by the tangent rays or by projecting onto the perpendicular
diameter. Each \(L_{\pm j}\) therefore has tail at most
\(2^{-u}/2\). Since
\(|C_+C_-|\ge2^{2v(C)}\), eliminating the threshold \(b\)
gives a necessary condition for a covered regular triple,
\[
 \frac1{2d}\sum_{j=1}^{2d}(D_j+L_{+j}+L_{-j})>
 J_0=\tfrac14\log_2 N_s-2K.
\]
The three places are independent under the cover measure.
No independence between roots at one place is required.

For \(t=J_0-1/\ln2>0\) apply Jensen to \((x-t)^+\)
and average over triples. Each summand inside the mean
is dominated by the sum of one base-two exponential and
two independent variables each equal to zero or a base-two
exponential with probability one half each. The resulting
Erlang orders are \(1,2,3\) with weights \(1/4,1/2,1/4\).
Integrating their survival functions from \(t\) to infinity
and dividing by \(J_0-t\) gives the total coverage upper bound
\[
 \boxed{e\,2^{-J_0}(2+v+v^2/8)+2d\,4^{K-H},\qquad
        v=J_0\ln2-1.}
\]
The root pairing in the sum is arbitrary. The proof permits
different thresholds for every point sharing a row.

### Four-coordinate polynomials

For a trigonometric polynomial of degree \(m\ge1\) with
any coefficient of modulus \(B_0>0\), the fraction \(p\)
where its modulus is at most \(u\) satisfies
\[
 p\le4(u/B_0)^{1/(2m)}.
\]
To prove this, multiply by \(z^m\) and factor the result
with leading coefficient \(c\) and \(r\le2m\) roots.
Every coefficient has modulus at most
\(2^r|c|\prod\max(1,|\rho|)\). On the unit circle the
normalized distance \(D=|z-\rho|/\max(1,|\rho|)\)
reduces to an ordinary distance by inversion. Its negative
logarithm has positive tail at most \(e^{-t}/2\). On any
set of measure \(p\), the mean of \(\ln D\) is at least
\(-\int_0^\infty\min(1,e^{-t}/(2p))dt\ge\ln p-1/2\).
Apply this to the factored polynomial, using \(2\sqrt e<4\).
Constant polynomials satisfy the same estimate whenever
the sublevel set is nonempty.

On a two-angle torus choose an extreme coefficient of
modulus \(B_0\) with frequencies \((a,c)\),
\(|a|+|c|=d\). Swap axes so \(|a|\ge|c|\).
At fixed second angle, the coefficient \(f\) of the
first frequency \(a\) has degree at most \(d-|a|\le d/2\)
in the other angle and has a coefficient of modulus \(B_0\).
The preceding estimate implies
\(E[(B_0/|f|)^{1/(2d)}]\le\int_0^\infty\min(1,4x^{-2})dx=4\).
Apply the one-angle estimate at fixed second angle and
integrate to get \(16(u/B_0)^{1/(2d)}\).

The corresponding extreme sizes at the two embeddings have
product at least \(2^{2v(C)}N_s^{d/2}\).
Use the [mixed dyadic box proof](quadratic_middle.md)
with leaf content \(V\). For a regular leaf every local
value has valuation \(V\). A product below \(2^{2V}\)
forces one normalized real value below
\(2^{V-v(C)}N_s^{-d/4}\). Thus the joint angular fraction
on that leaf is at most
\[
 \min(1,32\,2^{(V-v(C))/(2d)}N_s^{-1/8}).
\]
For every real \(t\) the fraction of regular leaves with
\((V-v(C))/(2d)\ge t\) is at most \(2^{K+9/2-t}\) by
the content growth estimate. Integrate the last display
using that tail, then restore all exceptional leaves.
For \(\delta=2^{K+19/2}N_s^{-1/8}<1\) this gives
\[
 \boxed{\delta(1+\ln(1/\delta))+4d\,2^{K-H}.}
\]
The two real sublevel sets may be fully dependent. The
union bound handles both.

Applying the strict target norm lower bound yields the
following strict lower bounds on log base two of the
distinct rows needed for universal coverage.

| Polynomial class | All leaves | One supplied short seed |
|---|---:|---:|
| Single circle | 83,048,150 | 27,682,679 |
| All four coordinates | 41,524,065 | 13,841,329 |

These bounds include unequal widths, overlap and arbitrary
reuse. They apply to explicit coverage. A method that
computes parity implicitly or locates the actual integral
points by a different criterion could avoid that work.

## What can be inferred about the occupied angles?

The product-space argument alone would allow all actual
solutions to concentrate on a tiny predictable set. Here we
count them on the [original accepted law](quadratic_reverse.md).
Fix one signed slope of magnitude \(m\), put \(J_{\rm odd}=Lm\)
where \(L\) is the split primorial, and use any admissible
signature from that proof. It specifies a leading 100,000-bit
bin in each sampling interval and the residues of the two
input multipliers modulo \(2^{100000}m\). Do not fix a left
column class.

Choose uniformly among all incidences consisting of a start
in this signature and one of its normalized integral solutions.
Thus a start with \(j\) solutions has weight proportional to
\(j\). Record the following observations.

* The full canonical seed modulo \(h\).
* The projective right kernel of the two-row matrix modulo
  \(J_{\rm odd}\). Retain exactly the directions whose
  perpendicular vector \(w\) has \(w_1^2+w_2^2\) a unit.
* The two angle indices in equal grids of \(2^{100000}\)
  cells per circle. Use half-open intervals with any fixed
  origins.

**Claim.** The joint distribution is within \(2^{-201000}\)
in total variation of the product of the four uniform laws
on these sets. This is uniform over the stated slopes and
signatures. The incidence law includes composite candidates.
There is no claim of uniformity after restricting to primes
or conditioning further on an individual seed and kernel.

### Main term and smoothing

Use the affine lattices \(\Lambda_{r,v}\) of determinant
\(H_0J_{\rm odd}^2\) in the [reverse proof](quadratic_reverse.md),
\(H_0=h/2\). Their volumes and dyadic signature densities
agree for every canonical seed. At an odd prime dividing
the kernel modulus the matrix is \(u w^t\). Fixing its
right kernel fixes a primitive representative \(w\) up to
a unit, and \(Q=q_2(u)q_1(w)\) with \(q_j(x)=x_1^2+jx_2^2\).
For \(p^e\parallel m\), each prescribed unit \(Q\bmod p^e\)
has \(p^{e-1}(p-\chi_{-2}(p))\) choices of \(u\), independent
of the direction. Lift the remaining zero determinant digits
with the same fixed kernel, then the prescribed determinant
digits using a unit cofactor. At \(p\mid J_{\rm odd}\) outside
\(m\), admissibility only forces the first norm \(q_1(w)\)
to be a unit. The wheel must still exclude the zeros of
\(q_2(u)\). This density too is independent of \(w\).
The main weights before and after sieving are therefore
constant across the retained pairs \((r,v)\).

For an arbitrary event on the four observations, select
its union of angle cells separately for each pair. In the
two orthogonal polar planes the independent angle measures
multiply the annulus volume exactly. Use the original eight
cube convolutions, now with radius \(T2^{-302000}\), where
\(T=\sqrt X/h\). Expand the \(Q,D\) boundaries by
\(X2^{-301990}\). An embedding changes by at most
\(32\sqrt X\,2^{-302000}\), and both original magnitudes
exceed \(2^{-14}\sqrt X\). Expand each selected angular
cell by \(2^{-301975}\) turns on either side. These
enlargements cover every convolution displacement. Even
summing expanded cells separately, their relative area
increase is below \(2^{-201970}\). The shortest radial
interval is at least \(X2^{-100055}\), giving relative
radial error below \(2^{-201930}\). For the lower bound
on the total use the contracted radial intervals with
both complete circles. The same smoothing function per
pair is used for each signed sieve term.

### A stopped inclusion-exclusion for the common primes

Keep the actual nonnegative wheel survivor indicator \(W\)
while expanding the product of \(1-I_p\) over
\(B<p\le Y=2^{205000}\), where \(B=2^{25}\) and \(I_p\)
denotes \(Q=D=0\bmod p\). For these primes this is exactly
the unwanted common-prime condition. The local density is
at most \(4/p^2\) by the four-plane argument in the reverse
proof. Order the primes increasingly, stop a branch the
first time its squarefree product exceeds \(D_0=2^{225000}\),
and leave the remaining factors on that branch unexpanded.
All retained terms have \(d\le D_0\) and coefficient
\(\mu(d)\). The absolute remainder is bounded by the sum
of the bad-event intersections at first crossings,
\(D_0<d\le D_0Y\), since \(0\le W\le1\). These crossing
terms require no wheel expansion. In the independent main
term the tail, also bounding the omitted part of the
Euler product, is at most
\[
 \sum_{d>D_0}4^{\omega(d)}d^{-2}
 \ \le\ \sum_{d>D_0}d^{-2+2/25}
 \ \le\ (25/23)D_0^{-23/25}<2^{-206999},
\]
where the first sum is restricted to products of primes
above \(B\).

Only now bound \(W\) on each retained term. Use the two
Bonferroni truncations of orders 20,200 and 20,201, reversing
the bound for a negative term. Include all odd wheel primes
outside \(m\), including the remaining unit test at divisors
of \(J_{\rm odd}\). Their bad densities sum to less than
\(2\ln16<6\). The truncation gap is at most
\(6^{20201}/20201!<2^{-202010}\) by \(6e<18\).
The absolute independent sum of the retained common-prime
weights is below two. For \(Y<p\le2^{700000}\) the union
bound, again dropping the wheel, costs at most
\(4/Y=2^{-204998}\) in the main term. All these comparisons
are relative to the signature and admissible-pair main
mass before the wheel. Joint wheel and common-prime survival
is above \((1-4/B)/256>2^{-9}\).

### Uniform error for arbitrary events

The retained intersections have at most
\(20202\,2^{505025+225000}\) terms, the first crossings
at most \(2^{430000}\), and the extra union at most
\(2^{700000}\). The total is below \(2^{730041}\).
The auxiliary multiplier on the lattice is bounded by
\(2^{100025+730025}\) including the signature. Thus the
[mean dual count](quadratic_reverse.md) is used up to
\(S=2^{1132051+j}\) on Fourier shell \(j\). Its original
scale was \(2^{703651+j}\), so use the old bound with
\(j'=428400+j\). The sum
\(\sum_{j\ge0}(428401+j)2^{-4j}\) is below \(2^{20}\).
The total absolute Poisson error exponent is at most
\[
 -6046256+4(1132051)+100+20+730041+400100=-387791.
\]
The last charge includes conditioning, projective factors
and the wheel. This estimate uses the full annulus for the
absolute errors even if the chosen cells vary with both
the seed and kernel.

For the lower bound on the total count, handle primes above
\(2^{700000}\) by the same resultant argument as in the
reverse proof. Set \(T_0=T2^{-850000}\). The discarded
short-dual fraction is below \(2^{-2646000}\) before
conditioning. The retained parameter boxes have widths
above \(2^{849990}\), and \(6n/700000<2^{20}\). The
resultant and exceptional leading coefficient cost below
\(2^{30-700000}\) of these boxes. Even the previous full
box, volume, signature and wheel charges give exponent
\(40+86+30-700000+400079+10=-299755\).

Let \(M_0\) be the main total including the common independent
Euler factors through \(Y\). If the ideal product probability
of the event is \(p\), the smoothed upper count is at most
\((p+2^{-201900})M_0\), and the total count is at least
\((1-2^{-201900})M_0\) by the margins above. The accepted
start normalizer cancels on dividing. Taking the supremum
over events proves the claimed total variation bound.

### Prediction consequence

A deterministic rule supplied with the input signature, seed
and right kernel that predicts one pair of complete angle
indices has success
\[
 (1\pm 2^{-1000})\,2^{-200000}
\]
under the incidence law, by applying the bound to its graph.
For one balanced \(b\)-bit signature of the two angle indices,
the success is at most \(2^{-b}+2^{-201000}\). A rule also
using \(a\) arbitrary bits of undisclosed input can union all
\(2^a\) possible replies first, giving
\(\min(1,2^{a-b})+2^{-201000}\). Randomized choices follow by
averaging. For an original uniform accepted start, multiply
by the [mean representation bound](quadratic_reverse.md)
of 1.00004 per slope and sum over the 13,332,059 slopes.
At \(b-a=25\) even one match anywhere has probability below
0.39735. At \(b-a=100000\) it is below \(2^{-99976}\).
The calculation permits the prediction rule to vary with
the slope, signature and supplied hidden local data.

A separate upper-only calculation extends the 25-bit test
to balanced selections on grids through 1,299,900 bits per
axis. Use smoothing \(T2^{-1300400}\), angular expansion
\(2^{-1300375}\) turns, the old radial expansion, and the
original order-128 upper wheel sieve. Omit common-prime
deletions from the upper numerator. For a uniform bound on
area per pair, each Fourier modulus carries that area factor.
The adjusted scale is \(2^{1403651+j}\), giving exponent
\(-28199\) after conditioning. Each selected cell expands
by at most \((1+2^{-74})^2\). The earlier 1.00004 upper
margin thus suffices with this enlargement. A set smaller
than a cell must be charged by its enlarged area.

## Replay, independent checks and costs

Use the [one-core command](quadratic_middle.md) with
[quadratic_arcs.py](quadratic_arcs.py) followed by
[quadratic_arc_controls.py](quadratic_arc_controls.py).
The latter's signed sieve and margin checks were run
separately after the initial comparison. All measurements
used Python 3.12 and python-flint 0.9.0 on one low-priority
M4 CPU thread.

The three congruent planted points used the earlier
\(k=16,24,32\) construction. Removing two bits per
coordinate left 32, 47 and 61 bits respectively. The
full lifts made 64, 256 and 4,096 translations, finding
one point at each size. All 48 old higher-precision
solves certified. In each of the nine 16-cell grids
there was one occupied cell and 15 certified empty cells.
Every output agreed with the full affine lift.

| \(k\) | Full lift s | 16 higher prefixes s | One full-circle solve s | Reductions with reuse on \(4\times4,16\times1,1\times16\) |
|---:|---:|---:|---:|---:|
| 16 | 0.02820 | 0.07035 | 0.00676 | 2, 2, 4 |
| 24 | 0.16776 | 0.12290 | 0.01003 | 1, 1, 1 |
| 32 | 3.32126 | 0.14743 | 0.01112 | 3, 2, 3 |

The nine independent grids used 144 reductions. Sharing
used 19 reductions and 179 reuse checks, with all 144
cells visited. These direct comparisons are single CPU
timings. The full-circle control already solved all
three cases at this precision.

Six missing bits gave a different result. At \(k=24\)
the supplied 43-bit prefix and each correct 4,096-cell
grid index recovered the point. The 11 tested center and
neighbor cells used three reductions and eight reuses.
The other cells were not swept. For the same-precision
comparison, use all three planted points plus eight
signed points from Python Random seed 61723 normalized
modulo eight. At two missing bits the original unshifted
method certified two of three planted cases. At six
missing bits it certified zero of 11, as did the full
real-embedding grid. Each of the \(64\times64,\ 4096\times1,
1\times4096\) supplied-cell versions certified all 11.
The three sets of oracle-assisted solves took approximately
0.089, 0.090 and 0.086 CPU seconds, respectively. Computing
the 33 indices from already known points took 0.00279 CPU
seconds. That operation assumes the desired answers. The
complete grid has 4,096 visits per prefix before sharing.

The checks included 1,860 basis comparisons, six double
boundaries, 4,698 downward-closed supports, 664 right-kernel
unit classes, 12 isotropic exclusions and 12,288 signed
sieve tests. Independent prime-researcher work checked
240 further coordinate identities and 64 interior choices,
and separately audited the shared-row and distribution
arguments. The three recorded local invocations used
9.70 CPU seconds and 16.39 wall seconds, peak 61,390,848
bytes. A failed interface pilot and independent checks
were additional. No GPU, Colab, new predictive holdout or
large target arithmetic.

The [one-layer cost model](quadratic_single.md) still gives
400,722 T4-years for a 50% chance under its unmeasured
equal-rate assumptions and replay. Charging the location
of occupied cells remains necessary to meet the 233.276-day
selection budget. No end-to-end enrichment is credited.

## Further protocol · target only prime incidences

The preceding prediction bound charges every represented
slot. Test a stronger bound specifically for true primes by
applying a Selberg square to the absolute norm in the four
coordinates of the original lattice. Use \(Y=2^{480000}\)
and the original 100,000-bit input and angular grids.
Allow the predictor the actual seed and right kernel and
the same input signature. Aim to put the probability of
hitting any prime in the block below 0.32 even with only
12 unrevealed angular bits. Require a finite lower bound on
the square normalization including all excluded wheel primes.
Check the local norm-zero counts directly, the four-character
Euler coefficients, character partial sums, exact majorants
and all target error constants. No assumption about uniform
angles at primes. Use only small finite controls.

The first cutoff passed at 12 bits and gave a bound above
one half at 11 bits. For a second pass charge the fraction
of occupied residue cosets for each squarefree least common
multiple instead of the whole lattice. Test the absolute
weighted mass inequality and a cutoff of \(2^{600000}\).
Require a bound below one half at 11 bits and report the
10-bit result too.

## A stronger limit for identifying a prime by its angles

A prime in this block supplies one normalized incidence.
In the reverse count the candidate is exactly the absolute
norm of \(\lambda\) in \(\mathbb Z[\zeta_8]\). This permits
an upper sieve on prime incidences **before** conditioning
on which angle cells are occupied. Keep the original
100,000-bit input bins and residues at each separate slope.
Allow a balanced guess of the two angular indices with
\(b\) bits, given the seed, admissible right kernel and
that slope's signature. The angular indices can each have
up to 100,000 bits. All guesses may use independent random
coins. Extra information equivalent to a list of \(2^a\)
answers is charged by replacing \(b\) with \(b-a\).

For \(p>B\) the lattice is unrestricted modulo \(p\).
The polynomial \(x^4+1\) splits into four linear factors
when \(p=1\bmod8\) and two irreducible quadratics otherwise,
by the order of \(p\) modulo eight. In the product of finite
fields the norm is zero just when a component is zero.
Thus the forbidden local density is
\[
 a_p=\begin{cases}1-(1-1/p)^4,&p=1\bmod8,\\
 1-(1-1/p^2)^2,&p=3,5,7\bmod8.\end{cases}
\]
Take the [Selberg square](quadratic_fiber.md) over all these
primes through \(Y\) with squarefree support \(d\le Y\).
Every prime target exceeds \(Y\). For
\(g(p)=a_p/(1-a_p)\), \(G=\sum_{d\le Y}g(d)\) on the support,
its mean at the independent local densities is \(1/G\)
and its coefficients before squaring have absolute value
at most one. The square majorizes the prime indicator.
Multiply it by the nonnegative order-128 Bonferroni upper
wheel polynomial before expanding. Omit the second gcd
from the upper numerator. Under the signature and fixed
right direction the new primes are independent of all
earlier conditions in the main term by CRT.

### Normalization from the four characters

On odd integers put
\[
 f=\mathbf1_{\rm odd}*\chi_{-1}*\chi_2*\chi_{-2}.
\]
Its prime-power series is \((1-t)^{-4}\) for class one
and \((1-t^2)^{-2}\) otherwise, so \(f\ge0\).
At a prime above the wheel the total positive-exponent
weight in \(\sum f(j)/j\) is exactly \(g(p)\). Replace
each positive exponent there by one and strip all small
primes, which can only decrease the integer. Therefore
\[
 \sum_{j\le Y}\frac{f(j)}j\le G\,
 \zeta_{\rm odd}(2)^2 P_1^2,\qquad
 P_1=\prod_{\substack{p\le B\\p=1\bmod8}}\frac{p+1}{p-1}.
\]
The [wheel log certificate](quadratic_support.md) and
the odd-square sum give overhead below 8.395796.

For the triple convolution \(c=\chi_{-1}*\chi_2*\chi_{-2}\)
we have \(|\sum_{j\le u}c(j)|\le24u^{2/3}\). Order the three
indices, breaking ties by position, and sum the character
of the largest over its interval, of absolute sum at most
two. With other indices \(y\le x\) we have
\(y\le u^{1/3},\ x\le\sqrt{u/y}\), at most \(2u^{2/3}\)
pairs in each of six orders. Partial summation gives a
tail at most \(96u^{-1/3}\) for \(\sum c(j)/j\).
The series at one equals the product of the three \(L\)
values by taking the limit from above with this uniform
tail bound. On convolving with the remaining odd harmonic
sum the error is at most
\(96Y^{-1/3}\sum_{a\le Y}a^{-2/3}\le288\). Hence
\[
 G\ge\frac{
 \tfrac12(0.785)(0.623)(1.110)\log Y-288}
 {\zeta_{\rm odd}(2)^2P_1^2}.
\]
All numerical character bounds come from the same
[finite sums](quadratic_support.md).

### Charging only the occupied cosets

With \(y=\log_2Y\), restore the earlier smoothing with
exponent 100,400. A pair \(d,e\) from the square contributes
the modulus \(l=[d,e]\le Y^2\) and raises the Fourier scale
exponent to at most \(100401+100025+3225+2y\).
Initially charge all \(Y^2\) pairs at full cost.
For \(y=480000\) the total absolute error exponent after
conditioning is at most
\[
 -6046256+120+4(1163651)+963233+400100=-28199.
\]

The improvement is to count the cosets used by each pair.
In the Poisson bound, a multiplier \(l\) contributes
\(l^4\) possible cosets, each with the common factor
\(l^{-4}\). By CRT only \(a(l)l^4\) contribute, where
\(a(l)=\prod_{p\mid l}a_p\). This fraction applies to
every old coset, independently of the angular choice.
The absolute weight to charge for the square is at most
\[
 \sum_{d,e\le Y} a([d,e])
 \le\prod_{B<p\le Y}(1+3a_p)
 \le\exp(12\sum_{p\le Y}1/p)
 \le(1+\log Y)^{36}.
\]
For the last step take \(\sigma=1+1/\log Y\).
Then \(\sum_{p\le Y}1/p\le e\log\zeta(\sigma)
\le e\log(1+\log Y)\). With \(y=600000\) the charge is
below \(2^{684}\), and the total error exponent is
\(-6046256+120+4(1403651)+3917+400100=-27515\).
In both bounds the selected angular area multiplies the
Fourier modulus as well as the main term when the rule has
the same area budget at every pair.

Apply the existing pre-gcd upper numerator and accepted
start denominator from [the reverse proof](quadratic_reverse.md).
Their ratio before the norm sieve is below 1.00004 per
slope. The angular padding, sieve discrepancy and smoothing
fit inside an extra relative \(2^{-80}\). Thus the chance
of **any prime-bearing angular match** is at most
\[
 \frac{1.00004(1+2^{-80})\,13332059}{2^{b-a}G}.
\]
Condition on each slope's own signature, average over
its values, then sum over slopes. The proof does not
give simultaneous access to all slope-dependent residues
inside a single prediction rule. It needs neither an
assumed prime distribution nor independence between slopes.

| Cutoff bits | \(G\) lower | Unrevealed angular bits | Block probability upper |
|---:|---:|---:|---:|
| 480,000 | 10,721.70 | 12 | 30.360% |
| 480,000 | 10,721.70 | 11 | 60.719% |
| 600,000 | 13,410.70 | 12 | 24.272% |
| 600,000 | 13,410.70 | 11 | 48.544% |
| 600,000 | 13,410.70 | 10 | 97.088% |

The last row leaves the 50% question open at ten bits.
For the 4,096-cell trials this bound concerns predicting
the cell containing a prime's solution. A solver that
incidentally recovers roots outside its predicted cell
needs to account for those separately.

Run [quadratic_arc_primes.py](quadratic_arc_primes.py)
with the same one-core command. It checked 86,628 local
norm tuples, 192 character intervals, 4,096 partial sums,
2,048 Euler coefficients, three weighted coset sums
and 192 exact majorants. The final run took 0.35 CPU
seconds, 0.37 seconds wall and 57,573,376 bytes peak.
The first cutoff pilot was extra. The prime-researcher
audit independently checked the local factors, hyperbola
estimate and first-cutoff error terms.








