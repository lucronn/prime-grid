# Two coprime tangent scores on the same prime window

## Protocol · 2026-12-20

Keep the [previous law](prime_norm_window_ternary.md),
with 15 words, the TF25 wheel, zero prior exclusions
and one proof plus independent replay for a hit.
Use \(C=3^e\) as before. Add \(c=-D=-13^v\) for
the largest \(v=1\bmod4\) with \(D\le M\). Test
whether two cheap scores can share work and whether
their joint ranking helps identify a prime.

* Enclose \(D/M\), the two raw periods and the
  range of a high multiplier \(R\) with about half
  the digits of both periods. Try a single root
  lift per prime per window and an affine modular
  walk in the slot. Test each against digit lifting,
  fresh roots and direct signed counts. Check CRT
  recovery of a word, collisions for shorter inputs,
  both endpoints and erroneous reuse with insufficient
  precision. Reject an identity on one discrepancy.
* Try to read the signs of the clips with bounded
  precision. Charge ambiguous cases, preparations,
  all candidate visits and independent proof. Check
  that the change of high multiplier preserves
  candidate supply and the true norm projection.
* Shift all words together by \(Cx+(D/13)y\) with
  two independent uniform 256-bit indices. Freeze
  each view in its own direction. Bound changes
  of the output lists including wraps, then test
  the four-corner prime bound for sparse intersections
  of arbitrary within-view flags. Compare larger
  complete bipartite moments up to eight rows and
  columns. Charge collisions and repeated coordinates.
  Try arbitrary real score comparisons with nested
  accepted sets. Seek a five-proposal upper below
  .01 before charging any proof. Test inequalities
  on small grids including non-nested controls.
* Finding the first of many intersections is a
  different question. On the doubly amortized
  spacing try to exhibit a box of phases forcing
  both scores odd. Use the actual distribution of
  both walk increments, including their dependence
  on the initial phases. Try a Fourier minorant
  and an unconditional first-five upper below .05
  for uniform random tie breaking.

### Fresh prediction panels before computing labels

Use the pairs \((e,v)=(41,17),(49,21),(57,25)\)
for development and \((69,29),(77,33),(85,37)\)
for transfer. Reserve \((97,41),(105,45),(113,49)\)
for confirmation. The earlier ternary confirmation
at \(e=29\) stays sealed. Each band fixes
\(M_s=4\lfloor25000 C/33965\rfloor\),
\(B_s=2^{\lfloor\log_2 C\rfloor+4}\),
\(h_s=\lfloor(\log_2 M_s)/3\rfloor\),
\(L_s=1365\cdot2^{h_s}\). Take \(T=-1\bmod2^{h_s}\),
\(N=32T+31\) equal to 1, 2, 3 and 1 at 3, 5, 7
and 13 respectively. Begin at the first such \(T\)
at or above \(M_s^2/4\). Use 16 slots with multiplier
\(B_s\) in law zero and the least dyadic multiple
of \(3^{(e-1)/2}13^{(v-1)/2}\) at least \(B_s\)
in law one. Begin law one just beyond the reserved
band of law zero. Verify all band inequalities
before labeling. The varying ratio of the two
tangent lengths is a transfer stress test.

Draw low words without replacement by rejection,
64 per development band and law and 384 per
transfer band and law. Seed Python Random with
\(231000+10e+\) law for words and tie orders.
Use seed plus 10000 for one within-window label
permutation per draw. Derive both signed tangent
parities exactly. Rank by their sum descending,
ties by the random order. Take one proposal.
Compare with the first tie, the exact uniform
expectation and the first survivor of further
sieving through 97. Also test the same joint
ranking restricted to these survivors against
the first survivor. Fall back to the first tie
on an empty survivor list. Record rank-one recall,
prime yield, misses of the intersection as a
screen, the two individual ranks, shuffled controls
and CPU. No training or tuning. Use FLINT proven
primality and check strong witnesses through base
17 on every label. Keep any discrepancy unresolved.

Resample whole windows within each transfer band,
pooling three strata per law in each of 8,192
paired bootstrap draws, NumPy seed 231 plus law.
Use two-sided 99.167% percentile intervals
(Bonferroni for six comparisons at nominal 95%).
Require ratios above 1.10 with lower endpoints
above one for joint versus randomized, joint
versus extra sieve, and joint after extra sieve
versus extra sieve on both laws before opening
confirmation. No target labels, GPU or Colab.
Use one low-priority offline M4 thread.

### Additional theoretical test

An independent researcher proposed a stronger
test for the shared spacing. On the fiber of a
low word modulo
\(S=3^{(e-1)/2}13^{(v-1)/2}\), the two normal
increments are fixed. Find one small multiple
of \(S\) making both phase increments nearly
zero by simultaneous Dirichlet approximation.
Rotate each fiber by that multiple times a
hidden index. Check joint stability of all
masks and coarse phase bins and bound arbitrary
selection by a high prime moment. Charge
every possible multiplier just once for the
word under test. Try 32 or more hidden bits,
64 or more digits of phase accuracy in base
two, and orders through 192. Check the fiber
permutations, boundary losses, prime moments
and cost of choosing a shift from the input
on miniature laws. This test concerns the
full joint observation before making proposals.
It uses no measured prime yields.

### Conventional sieve after the joint masks

The first shift replay charged .002956 at
32 hidden bits and five proposals, above
the exploratory .0021 software check. The
four initial energy bins dominate that charge.
The second replay used the same distributions
with a .003 check, and included the agent's
25-bit shifts at 149 and 174 bits of precision
and a combined grant at 20 and 156. The
25-bit variants were independently calculated
using higher orders. Keep the larger first
result in the comparison.

The transfer gate failed. The small panels
had more rank-one wins after applying the
score to further sieve survivors than the
extra sieve alone. Test the physical upside
of such a combination analytically without
opening any further labels. Give away the
whole pair of signed masks and the residues
modulo \(S\), fix an arbitrary ranking, skip
any composites struck by TF68 and allow five
attempts. For the prefix prime count use the
Dirichlet test. For too few survivors try a
second coupling from the prime-researcher,
a triangular difference of uniform shifts
weighted by two periodic tents. Test Fourier
orthogonality of the increment grids, adaptive
choice of prefix, CRT rounding, wraps, and the
mixed survival score from the ternary report.
Try \(2^{374}\) shifts, tent radius \(2^{-48}\),
splits at 40 and 41 and prefixes of 250 and 350.
Aim below .10. Check normalization, residue
discrepancy and the need for averaging on small
finite grids. Account for both couplings on
the original law.

At TF40 and 250 positions the conservative
90-fold CRT charge alone was .017559 in the
second moment, giving a .313787 combined
upper. Keep the initial tests including any
vacuous bounds. Add TF39 and a longer
\(2^{384}\) triangular shift. The latter
divides CRT rounding by 1024 and charges
more wraps. Require a combined value below
.10 for a useful case.

The longer shift gave .057091 at TF40. For
the ranker using masks and slopes, drop the
96-bit bins also in the prime-prefix argument.
Check the agent's smaller Dirichlet precision
70 or 71, radius \(2^{-47}\) for the survival
coupling and split TF41. Keep the 90-fold
CRT charge. Compare 250 and 350 positions,
with .04 as the exploratory target.

At 350 positions the first result was
.040002087. Check the agent's translated-box
identity for the largest residue discrepancy.
If it passes, use a 31-fold charge, including
adaptive row choices.

### Information in the strike labels

Investigate the further observation needed to
escape the preceding argument. The agent predicts
that the list of pairs (prime, struck position)
through TF68 suffices to recover every input with
failure below .000000356 using a fourth moment.
Test the transition at TF64 and TF65 by partial
summation of the log wheel product, also using
a sixth moment. Check exact recovery, ambiguity
of position bits and a small-product case on
short independent words. Price access separately
from prime selection.

## Results

The two approximate counts need **795 precision
doublings** to initialize 15 shared walks. They
still require a pass over all slots. The joint
ranker failed the transfer criterion. For any
selection from the shared masks and the specified
initial reader state, even five proposals give
success below **.000625** on this draw. For an
arbitrary ranking from the masks and increments,
followed by free composite skips through TF68,
the first five survivors give success below
**.039454**. Both bounds are unconditional and
grant free primality decisions on the final list.

### Geometry and shared evaluation

Use the [independent window origin](prime_norm_window_batch.md)
in target units, \(N_*=32A_*+31\), with the
[repeated TF25 wheel](prime_norm_cyclic_guards.md).
Put \(k=166096420,\ m=k-18,\ M=2^m,\ B=2^{396}M\).
The independent words \(0\le a_i<B\) give
\[
 T_{ij}=A_*+L(a_i+Rj),\quad N_{ij}=32T_{ij}+31,
 \quad 0\le i<15,\quad 0\le j<P=2^{22},\quad J=15P .
\]
Here \(2^{k-463}\le L<2^{k-461}\). Both 3 and 13
occur exactly once in \(L\), and \(N=1\) locally
at each. The origin is less than \(64L\) beyond
\(2^{2k-33}\) in label units. For \(B\le R<2B\)
the added target range is at most \(2LBP<M^2/2^{24}\).
Thus \(M^2/4\le T<.250001 M^2\). Every distinct
slot has a disjoint band. Different words collide
with probability at most \(\binom{15}2/B\) in total.

Write \(G(r)=2r^2+r,\ F(t)=24t^2+9t\) on centered
half-open signed axes of lengths \(M,M/2\).
Use the [tangent identity](prime_norm_window_ternary.md)
with \(t_0=(c-3)/16,\ d=|3c|\). A normal index
satisfies
\[
 (8r+2)^2=N\bmod d,\qquad
 t=(T-G(r)+24t_0^2)/(3c).
\]
Keep it when the integer \(t\) lies on the free
axis. The two slopes use \(c=C=3^e\) and
\(c=-D=-13^v\). The [integer checks](prime_norm_window_rectangles.py)
bound \(\log 13=4\log 2-\log(16/13)\) by the
odd series at \(3/29\). Together with the previous
ternary bounds they give
\[
\begin{aligned}
 e&=104795161,& .3396<C/M&<.3397,\\
 v&=44885585,& .71005<D/M&<.71006,\\
 S&=3^{(e-1)/2}13^{(v-1)/2},& .0786<S/M&<.079 .
\end{aligned}
\]
Both exponents are maximal in their prescribed
classes. Use \(R=2^{400}S\) for sharing.
The alternative \(R=B\) is the original law.
Both multipliers have only wheel prime factors.
Put \(W=D/13\). The actual raw periods \(C,W\)
are coprime and \(CW>B\). Fixing a root for
each slope fixes \(a_i\) modulo both periods at
a known slot. Together those residues determine
the entire word by CRT. No admissible spacing in
this band can hold both roots fixed.

For \(p^b=3C,D\), lift the inverse square root
\(y=1\bmod p\) by \(y\gets y(3-Ny^2)/2\).
The new error is \((1-Ny^2)^2(4-Ny^2)/4\).
With \(z=Ny\bmod p^b\) and \(\Delta=32LR\),
the shared spacing gives \(p^b\mid\Delta^2\)
for both powers. Thus the two normal classes
at slot \(j\) are exactly
\[
         (\pm z-2)/8 \ \pm j\,\Delta y/16 \pmod {p^b}.
\]
Squaring verifies both signs. For \(D\), combine
each with 0 or 1 modulo three for the intercept,
and zero for the increment. The other two roots
under reflection have phase \(1/2-u-1/(2d)\)
modulo one if the first has phase \(u=r/d\).
Both moduli exceed \(M\).

For the negative slope every on-axis normal
passes the free clip by the above bounds on
\(T,D\). Each reflected pair gives at most one
normal since the absolute sum of two members
would be at least \((3D-1)/2>M\). At least one
of the four classes occurs. Indeed each sign
modulo \(D\) occurs in the box. If both chosen
representatives were 2 modulo three, their sum
would be 1 there. The only possible sums are
\((D-1)/2,-(D+1)/2\), respectively 0 and 2
modulo three. For the positive slope only the
upper free endpoint matters. A normal passes if
\[
 G(r)\ge T+24t_0^2-3C(M/4-1),
\]
whose right side divided by \(M^2\) lies in
\((.006037,.006120)\). In particular
\(|G'|>.2M\) near the cut.

### Fixed precision and the cost of reading

The two normalized roots use 27 and 26 precision
doublings per word, versus 3,334,471,680 separate
stages. Charge construction of both powers and
all intermediate moduli, reductions of the label,
up to \(3\cdot795+30=2415\) modular products
through the two roots per word, then 30 modular
products for increments, small-unit divisions
and the CRT lifts. The exact reference loops over
at most \(6J=377487360\) classes with signed
clipping. Initial values, increments and the
free endpoints also admit small fixed-point reads.

Let \(Q=2^{96}\). Store the floors of the initial
phase and increment times \(Q\), and accumulate
modulo \(Q\). Error at slot \(j\) is forward by
less than \(j+1\) bin units. Fall back on a
possible crossing of the centered cut. For the
centered bin \(X\), take
\(x=\lfloor X\lfloor Qd/M\rfloor/Q\rfloor\).
Then \(|x-Qr/M|\le E=3(j+1)+2\). Decide axis
membership with that margin. For a definite
on-axis site, approximate \(QG/M^2\) by
\(\lfloor2x^2/Q\rfloor+\lfloor x/M\rfloor\)
within \(4E+2\). The two endpoint floors at
slot zero plus \(j\lfloor QLR/M^2\rfloor\)
underestimate the true scaled thresholds by
less than \(j+1\). Decide separated ranges
directly and check overlaps exactly.

Over all slots, even the probability of needing
a full fallback is below \(2^{-35}\). For a
fixed normal \(r\) the required congruence costs
at most \(1/C+2^{64}/B\) or \(1/W+2^{64}/B\)
after conditioning on the top 64 word bits.
Phase and axis ambiguities lie in four bands
of radius below \(2^{-71}M\) per slope, with
fewer than \(2^{-67}M\) integers in their union
per slope. A free ambiguity places \(G\) within
\(2^{-69}M^2\) of the active boundary. Within
the conditioning cell the threshold range has
width below \(2^{-111}M^2\). The two inverse
branches together cover at most
\(10(2^{-68}+2^{-111})M+2<2^{-64}M\) integers.
Thus a union bound is \(J(22\cdot2^{-67}+3\cdot2^{-64})\).
Every setup division, six phase updates and
tests per slot, ranking, fallback and final
proof must still be paid. No target-size timing
was inferred from the stage count.

### Fresh whole-window transfer

The development panels contained 6,144 labels
at 137, 162 and 187 bits. The two transfer laws
used 36,864 more at 225, 251 and 276 bits. The
bands were disjoint. All FLINT proofs or
composite decisions agreed with the independent
strong checks. The latter are a check only.
No positives depended on a probable-prime pass.

| Law and pair | Primes | Joint | Random | Sieve | Joint after sieve |
|---|---:|---:|---:|---:|---:|
| Original 41,17 | 49 | 4 | 2 | 4 | 7 |
| Original 49,21 | 37 | 1 | 2 | 3 | 1 |
| Original 57,25 | 41 | 6 | 3 | 4 | 7 |
| Shared 41,17 | 46 | 4 | 4 | 10 | 7 |
| Shared 49,21 | 32 | 3 | 1 | 3 | 4 |
| Shared 57,25 | 26 | 3 | 1 | 2 | 3 |
| Original 69,29 | 178 | 9 | 10 | 16 | 15 |
| Original 77,33 | 163 | 9 | 8 | 14 | 15 |
| Original 85,37 | 149 | 12 | 8 | 16 | 23 |
| Shared 69,29 | 196 | 7 | 10 | 18 | 26 |
| Shared 77,33 | 158 | 10 | 13 | 22 | 17 |
| Shared 85,37 | 132 | 16 | 6 | 13 | 20 |

Each transfer column below uses 1,152 proposals.
Intervals are the registered paired bootstrap
percentiles. The unequal ratios \(D/M_s\) mean
these are tests of transfer across geometry,
with no target-size rate extrapolation.

| Transfer metric | Original | Shared |
|---|---:|---:|
| Pool positives | 490 | 486 |
| Joint wins and recall | 30, 6.12% | 33, 6.79% |
| Joint after sieve wins and recall | 53, 10.82% | 63, 12.96% |
| Single positive and negative slope wins | 29, 34 | 35, 28 |
| Joint and post-sieve shuffled wins | 19, 19 | 27, 33 |
| Both odd positions | 1,727 | 1,774 |
| Primes there and missed elsewhere | 39, 451 | 60, 426 |
| Both odd enrichment | .849 | 1.283 |
| Joint versus exact uniform expectation | .980 | 1.086 |
| Joint versus random | 1.154 [.653, 2.124] | 1.138 [.639, 2.076] |
| Joint versus extra sieve | .652 [.369, 1.087] | .623 [.362, .980] |
| Joint after sieve versus extra sieve | 1.152 [.750, 1.783] | 1.189 [.806, 1.739] |

The gate failed on both laws. The confirmation
panels remain untouched. The extra sieve here
stops at 97 after the miniature initial wheel.
The physical combination below starts above
the TF25 wheel.

## Selection limits on the physical draw

For all the prime bounds set
\(\beta=30.865/(83048000\cdot.69314718)\),
\(Y=2^{25}\), \(Z=2^{83048000}\). For \(s\)
distinct raw shifts, let \(\nu_p\) count the
distinct residues at prime \(p>Y\). Use the
[additive large sieve](prime_norm_prefix_message.md)
over a complete length \(B\) raw word, extending
any nonwrapping domain in the count. All the
extended labels used here exceed \(Z\). The
simultaneous prime fraction is at most
\[
 (1+2^{-700})s!\beta^s
    \exp\left(\sum_{p>Y}\frac{s-\nu_p}{p-1}\right).       \tag{1}
\]
Indeed \(Z^2/B<2^{-700}\). In the
[restricted harmonic sum](prime_norm_hidden_window.md)
over \(s\) factors of product at most \(Z\), exclude
the wheel primes from all factors and each \(p>Y\)
from \(s-\nu_p\) factors. Removing the latter
prime parts costs at most the exponential in
(1). The unrestricted local sum after grouping
by radical is at most
\((1-1/p)^{-\nu_p}-1\le\nu_p/(p-\nu_p)\).
This argument applies at every order below.

### Separate views, even with exact root data

Give each view every word modulo its own period,
all its roots and accepted normal indices, and
all differences between the words. Allow unlimited
within-view computation. Translate the 15 words
together by \(Cx+Wy\bmod B\) with \(x,y\)
independent uniform below \(H=2^{256}\).
This preserves the actual law. Freeze the first
view at \(x=0\) and the second at \(y=0\).

For a fixed other coordinate the intermediate
words are uniform. On a residue chain, each
normal has an affine free coordinate with at most
two clip boundaries. There are at most two and
four normals per slot. A chain boundary can
change the answer from at most \(H\) starting
indices. Including wraps, the mismatch at a
random vertex is bounded by
\[
       \ell=15\cdot2^{-140}(2+12P)<2^{-110}.
\]
Charge wraps also when evaluating prime labels.
For fixed initial words and coins an intersection
of separate flags at slot \(j\) is now a rectangle
in \(x,y\). Let \(P_j(x,y)\) be its unwrapped
prime indicator, \(m_j\) the rectangle area
in probability units and \(p_j\) its prime mass.
Write \(t_r(P_j)\) for the chance that every
entry of an independently sampled \(r\)-by-\(r\)
submatrix is prime, with replacement. Jensen
twice on the rectangle gives
\[
        p_j^{r^2}\le m_j^{r(r-1)} t_r(P_j).
\]
Indeed the conditional density to the power
\(r^2\) is bounded by the conditional complete
grid probability, and all rows and columns
land in the rectangle with probability \(m_j^r\).
If expected actual flags are at most \(g\), then
the frozen count has mean at most \(g'=g+J\ell\).
Hölder over bases and slots gives the upper
\[
 \ell+(g')^{1-1/r} J^{1/r}\eta_{r^2}^{1/r^2},\qquad
 \eta_{r^2}=1.062\,(r^2)!\beta^{r^2},\quad 2\le r\le8.       \tag{2}
\]
This grants any further choice among flagged
positions, even after seeing the truth there.

To verify the moment in (2), partition each
coordinate tuple by equalities. Suppose there
are \(a,b\) distinct values. All \(s=ab\) shifts
are distinct by coprimality and \(H<\min(C,W)\).
For each equality pattern, bound the sum over
distinct representatives by dropping distinctness
only after imposing nonzero gaps in the singular
sum. Equivalently, draw the representatives
independently and put zero integrand on collisions.
Each gap has at most \(m+257\) bits. For primes
above \(2^{40}\) the log charge in (1) is at most
\(\binom{64}2(m+257)/(40(2^{40}-1))<.007614\).
From \(Y\) through \(2^{40}\) the reciprocal
sum of \(1/(p-1)\) is below .474 by the
[product bounds](quadratic_line_radius_strip_square_budget.md).
The small-prime log charge is at most \(63\cdot.474\).
If it exceeds .05, one of the at most 2,016
gaps has at least 800 distinct such divisors.
For six chosen primes their product \(d\le2^{240}\)
divides a gap with probability at most
\((1+2^{-16})/d\) by varying one representative
with unit coefficient. Thus the exceptional
probability is at most
\[
      2016(1+2^{-16}) .474^6/(800)_6<8.89\cdot10^{-17}
\]
using a falling factorial. Average inflation
is below 1.061 even after the large-prime charge.
Losing \(q=2r-a-b>0\) coordinates costs
\(H^{-q}\), with factorial and rate ratio at most
\(\beta^{-8q}<2^{168q}\). There are at most
\(8^{16}\) patterns. This proves the stated 1.062
including coincidences and sieve rounding.

For a comparison \(f_j(y)\ge g_j(x)\), sort the
\(y\)'s so each row accepts a prefix of measure
\(\mu(x)\). Write \(p(x)\) for its prime mass.
Apply weighted Jensen with
\(w(x)=\max(\mu(x),\tau)\) to obtain
\((E p)^r\le(Ew)^{r-1}E[p(x)^r w(x)^{1-r}]\).
Expand the last power over \(r\) column ranks.
On admitted tuples \(w\) dominates the maximum
of \(\tau\) and the normalized ranks. Discard
the admission condition and use Hölder over
the columns. The \(r\)-th moment of the mean
prime product is \(t_r\). The other integral
is at most \(1+r\log(1/\tau)\) by integrating
the maximum rank to power \(-r\) with the cutoff.
Discrete right sums are bounded by that integral.
Thus replace \(g'\) in (2) by \(g'+J\tau\) and
multiply its second term by
\((1+r\log(1/\tau))^{(r-1)/r^2}\).

| Expected list | \(r\) | Rectangle upper | Comparison upper | \(-\log_2\tau\) |
|---:|---:|---:|---:|---:|
| 1 | 2 | .009556 | .025079 | 33 |
| 1 | 8 | .000124970 | .000222480 | 33 |
| 5 | 2 | .021368 | .055186 | 31 |
| 5 | 8 | .000510980 | .000902366 | 31 |
| 100 | 8 | .007028 | .012213 | 26 |
| 17,846 | 5 | .499995 | .981574 | 18 |

These ceilings concern the expected count of
eligible positions. Joint maximization over
many scores can violate the rectangle assumption.
For example on a square integer grid, maximizing
\(2jx+2jy-j^2\) over \(0\le j\le2n-2\) gives
\(j=x+y\). Winning sets are anti-diagonals.
For a diagonal of width one in \(n\) rows, the
density and accepted mass are both \(1/n\)
and the four-corner density is \(1/n^3\),
contradicting the rectangle inequality if
applied to that winning set.

### A direct check on dense ties

For the shared spacing the full signed masks
are dense enough to limit random tie breaking
directly. Use a positive-sign ternary phase \(u\)
and the positive-sign phase \(v_0\) at \(D\)
with normal zero modulo three. All phases are
modulo one. Four disjoint intervals around
\(0,\frac12\), at distances .012 through .052
to either side, force the ternary count odd.
The near-zero member of the reflected pair fails
the energy cut, the member near \(1/2\) passes
and fits the axis. At \(D\), place four intervals
of radius .014 at \(1/4,3/4\) and those centers
minus \(1/3\). One reflected pair misses the box
since \(.236\cdot3D>M/2\), the other contributes
once. The \(1/(2d)\) reflection offset fits
strictly within the stated margins.

Along the slots the two phase increments are
determined by the two inverse roots. With a
uniform residue modulo \(S\) these increments
are independent translated grids of sizes
\(3^{(e-1)/2}\) and \(13^{(v-3)/2}\). Indeed
the derivative requires the normalized inverse
root modulo \(3^{(e+1)/2}\) and \(13^{(v-1)/2}\)
respectively. As the underlying label varies
uniformly through \(1\bmod p\) in each modulus,
the map \(y\mapsto y^{-2}\) permutes these units
by unique lifting. The remaining multipliers
are units after taking out the fixed prime powers.
The actual distribution of the residue differs
from uniform by at most \(S/B<2^{-399}\).

On each of the 16 boxes take the product of
unit-height linear tents. Its integral is
\(.020\cdot.014\) and the Fourier coefficients
have absolute sum one by the triangular
autocorrelation formula. For a nonconstant
frequency pair of maximum size through \(2^{100}\)
the projected increment still has a translated
mesh of more than \(2^{1000}\) points. The
normalized geometric sum is bounded in magnitude
by \(\min(1,1/(2P\|z\|))\), with integral
\((1+\log P)/P\). The mesh error is below
\(2^{-990}\) by bounded variation. Higher
frequencies cost below \(2^{-85}\) in total
including mesh and residue errors, using the
one-dimensional tail bound \(2/(aK)\) at
radius \(a\) and cutoff \(K\). Absolute values
allow the starting phases to depend on the
increments.

Markov on the summed discrepancy gives probability
below .027673 per word of fewer than 9,395
both-odd slots, half the tent mass rounded down.
Six or more deficient words cost below .000002248
by independence. Otherwise a uniform tie order
admits each prime among the first five with
probability at most \(5/(10\cdot9395)\). By
(1) at \(s=1\) the overall success is below
.001798. The next argument allows arbitrary
processing of both masks together.

### Arbitrary joint proposals on the shared spacing

Write each word as \(q+Sy\) with \(q\) fixed
modulo \(S\). Grant all the \(q\)'s, exact slopes
and both complete signed masks. Also consider
three extra grants of 96-bit floors of phases
and of the four scaled free endpoints as indicated
below. Coins are free. The two raw root residues
in combination would exceed these grants.

Within each fiber the normal motions per unit
change in \(y\) are affine by the same square
identity as for slot motion, now with \(\Delta=32LS\).
Their increments are fixed by \(q\), independent
of \(j\). For their two phases \(\theta_3,\theta_{13}\),
pigeonhole the first \(2^{2t}+1\) multiples in
a square grid of side \(2^t\). Choose \(h(q)\)
between 1 and \(2^{2t}\) with both distances
to an integer below \(2^{-t}\). All other
motions have the same or opposite sign.

For uniform \(x<A\) rotate \(y\) by \(xh(q)\)
modulo its actual fiber length. This is a
permutation for each fixed \(x\), including
the shorter last fibers. A shared \(x\) suffices.
Set
\[
 \epsilon=A2^{-t},\qquad
 \sigma=.079 A2^{2t-396},\qquad \lambda=2^{-47}\sigma .
\]
Wrap loss is at most \(15\sigma\). Away from
wraps, phases move by less than \(\epsilon\)
and target energies by at most \(\lambda M^2\).

Here are the boundary charges used in the replay.

* For a fixed normal \(r\) under either slope,
  count the necessary congruence in \(a\) as
  in the fixed-point estimate. The ternary
  normal has two allowed classes modulo 3, the
  other has four modulo 39. For a phase edge
  at a fixed slot the two costs together are
  bounded by
  \[
   2(2\epsilon\,3C/3+2)(1/C+2^{64}/B)
   +4(2\epsilon\,3D/39+2)(1/W+2^{64}/B)
   <13\epsilon.
  \]
  This counts the possible integer normals
  over both signs. Multiply by \(2^{96}\)
  and either 15 or \(J\) for the requested bins.
* The four initial scaled endpoint floors each
  have at most \(2^{49}+1\) transitions over
  a word because \(LB/M^2<2^{-47}\). Each
  transition costs at most \(\sigma\), since
  even the maximum translation covers less
  than \(\sigma B\) integer inputs.
* For the exact masks two normal axis boundaries
  cost at most \(26\epsilon\) per slot. The
  active positive energy cut can change only
  within \((2.1\epsilon+\lambda)M^2\) by the
  derivative of \(G\). Condition on the top
  64 bits to fix this boundary within an extra
  \(2^{-111}M^2\). Inverting both branches
  as before and charging \(3/M\) per integer
  gives a combined mask debit bounded by
  \(J(300\epsilon+60\lambda+2^{-99})\).

Freeze the entire policy at the starting words.
For every position let \(Y_j\) count prime
labels over the \(A\) unwrapped shifts at its
own multiplier. Grant \(g\) choices even along
the all-failure path. The success upper is the
boundary losses plus the expected sum of the
selected \(Y_j/A\). For the \(s\)-th binomial
moment summed over all positions use
\[
 M_s=\frac{J\,2^{2t}\binom As s!\,\beta^s(1+2^{-700})}
              {1-\delta_s},\quad
 \delta_s=\frac{(s-1)2t+
      {\bf1}_{A>Y}\binom s2\log_2 A}{25(Y-1)} .
\]
In (1) each prime divisor of the multiplier
above \(Y\) costs at most \(s-1\) missing
classes. Other collisions require a divisor
of a nonzero index gap. Use \(e^u\le1/(1-u)\).
Summing fixed-multiplier moments over all
possible \(h\) pays for adaptive choice of
\(h(q)\) once per position. No choice of the
other 14 multipliers affects that position.

For each order take the largest \(n\) with
\(g\binom ns\le M_s\). By discrete convexity,
the sum of the selected probabilities is at most
\[
       \frac{gn+(M_s-g\binom ns)/\binom n{s-1}}{A}.
\]
This is the [binomial envelope](prime_norm_hidden_window.md).
The table includes boundary debits and gives
outward rounded uppers. Initial energies refer
to the four endpoints for each word.

| \(\log_2 A,t\) | Extra floors | One proposal | Five | 3,500 |
|---|---|---:|---:|---:|
| 32,152 | Initial phases and energies | .002454 | .002956 | .428203 |
| 25,149 | Initial phases and energies | .000126685 | .000624943 | .424095 |
| 25,174 | All phases | .000145042 | .000719834 | .491066 |
| 20,156 | All phases and initial energies | .001110 | .001987 | .748721 |

For the second row the order and pivot at
five are 220 and 4,187. Orders 192, 214, 217,
220 and 222 exclude 4,129 proposals at .499934.
At 4,130 the same bound exceeds .50. The small
fallback probability can be added if a reader
preserves extra data on exact fallback. Unlimited
joint use of the full input during setup falls
outside these observation bounds.

### Free sieving after a fixed joint ranking

Use the complete masks and exact \(q\)'s and
increments. Fix a list of distinct slots before
sieve observations. Allow arbitrary skips of
struck composites through \(2^{68}\) and any
choice among the first five remaining positions.
For a prefix of \(n\) entries the success event
requires a prime in that prefix or fewer than
five completely unstruck entries. Bound each
event under its own law-preserving shift. This
allows the best shift for each question.

For the prime event use the preceding bound.
For the survival event use independent signed
shifts \(x=u-v\) on each fiber, initially with
\(u,v\) independent uniform below \(N_s=2^b\).
Reweight each difference by
\[
 W(x)=\prod_{i=3,13}(1-\|x\theta_i\|/\epsilon)_+,
 \qquad \epsilon=2^{-t}.
\]
Normalize separately for each \(q\). The
distribution depends only on \(q\), so the
fiber rotations preserve the law. Charge the
mask and wrap estimates above with
\(\sigma=.079\,2^{b-396}\). Use unwrapped
affine labels for the strike calculation.

For a CRT modulus \(d\) let \(D_d(q)\) be the
maximum absolute discrepancy from \(1/d\) over
residues of \(x\). The required bound averages
over the possible \(q\)'s, allowing the selected
residue to depend on the full input. Two
arguments give it.

1. The tent coefficients are nonnegative,
   sum to one and have constant term \(\epsilon^2\)
   in two dimensions. The difference law has
   nonnegative Fourier transform
   \(\left|N_s^{-1}\sum_{u<N_s}e^{2\pi iuz}\right|^2\).
   Thus the normalizer is at least \(\epsilon^2\).
   Use the nonzero CRT frequencies and the
   triangle inequality. For any nonzero tent
   frequency of maximum size through \(2^{512}\),
   averaging the shifted transform over the
   uniform phase grids gives \(1/N_s\) by
   orthogonality. Every nonzero difference times
   a nonzero frequency is smaller than the
   corresponding grid size. The tail costs at
   most \(4/(\epsilon 2^{512})<1/N_s\).
   The constant mode costs at most its weight
   times \(1/N_s\) by counting equal residues
   of \(u,v\). Even allowing the true density
   ratio \(1+S/B\), this gives
   \(E D_d\le3/(N_s\epsilon^2)\).
2. For a sharper proof translate an
   \(\epsilon\)-by-\(\epsilon\) square uniformly
   on the phase torus. Let \(n_j\) count
   \(u<N_s\) inside it in residue \(j\bmod d\)
   and \(n_0^*=\sum_j n_j\). Joint inclusion
   probability is \(\epsilon^2 W(u-v)\). Hence
   the probability of residue \(c\) is
   \(E\sum_j n_j n_{j-c}/E(n_0^*)^2\), where
   the denominator denotes the mean of the
   square. Jensen gives the same normalization
   lower bound. Center at \(n_0^*/d\) and use
   Cauchy. The largest absolute discrepancy is
   the excess at zero. Average its unnormalized
   numerator \(E_{u,v}W(x)({\bf1}_{d\mid x}-1/d)\)
   over uniform \(q\). At \(x=0\) the weight
   is one. For \(x\ne0\) multiplication by \(x\)
   leaves independent translated grids of size
   at least \(G/N_s\), with \(G\) the smaller
   initial grid. Each tent has variation two,
   so the mean product differs from \(\epsilon^2\)
   by at most \(4N_s/G\). The ordinary collision
   excess is at most \(1/N_s\). The numerator
   is thus bounded by
   \(\epsilon^2/N_s+(1-\epsilon^2)/N_s+4N_s/G\).
   Including the true density ratio gives
   \(E D_d\le(1+2^{-300})/(N_s\epsilon^2)\).

For each position count strikes \(y,h'\) in
the bands \(25\) through the split and above
the split through 68, excluding the initial
wheel. Use the [mixed survival minorant](prime_norm_window_ternary.md)
\[
 Z_0=1-y+\binom y2-\binom y3-h'(1-y+\binom y2).
\]
It is at most the clean indicator. In the model
of independent uniform residues at different
primes the previous binomial calculation supplies
a lower mean \(m_0\) and upper variance \(V\).
Two distinct slots in a word forbid different
residues at every such prime since \(R\) is
wheel-supported and the gap is below \(Y\).
The covariance is nonpositive by conditioning
first on the low band. The high penalties have
the same sign, and the low conditional mean
decreases since the high reciprocal sum is
less than one. Different words are independent
in the ideal model.

Let \(W_0\) be the absolute centered coefficient
bound in the previous calculation. A fixed pair
of monomials either vanishes by incompatibility
or prescribes one CRT residue per involved word.
The modulus for each assignment is fixed by
the prime indices even when the slot is adaptive.
For different words, the product error is at
most the sum of their discrepancies. Charge
the maximum over word choices by the sum over
15 words for each of at most two factors.
Thus the centered second moment of the prefix
average costs at most
\(V/n+cW_0^2/(N_s\epsilon^2)\), with \(c=90\)
or 31 by the second proof. Divide by
\((m_0-4/n)^2\) for the shortage probability.

| \(b,t\) | Split | Prefix | Prime upper | Survival shortage | Wrap and mask | Combined upper |
|---|---:|---:|---:|---:|---:|---:|
| 374,48 | 40 | 250 | .030658 | .283061 | .000068 | .313787 |
| 374,48 | 41 | 250 | .030658 | vacuous | .000068 | 1 |
| 374,48 | 39 | 250 | .030658 | .047054 | .000068 | .077779 |
| 384,48 | 40 | 250 | .030658 | .026077 | .000357 | .057091 |
| 384,47 | 41 | 350 | .022207 | .017373 | .000424 | .040003 |
| 384,47, box proof | 41 | 350 | .022207 | .016824 | .000424 | **.039454** |

The first four prime bounds even grant the
initial 96-bit floors. The last two use
\(A=2^{25}\), Dirichlet precision 70 and
orders 109 through 111 for the masks alone.
At split 41 the estimates are \(m_0>.283968\)
and \(V<.429878\). This calculation constrains
the rank-then-skip procedure. Giving the ranker
the entire strike table first changes the test.

### What labeled strikes reveal

If a sieve supplies the prime and the position
for every strike in a word, each such \(p>Y\)
strikes at most one position. It determines
\(a_i=-N_*(32L)^{-1}-Rj\bmod p\). A product
of distinct reported primes at least \(B\)
therefore recovers the word exactly by CRT.

For cutoff \(2^b\), let \(X\) be the sum of
\(\log_2 p\) over reporting primes for one word.
The ideal model has independent reporting
probabilities \(P/p\). To bound its mean \(\mu\),
take the logarithm of the
[Rosser–Schoenfeld product bounds](quadratic_line_radius_strip_square_budget.md).
After removing the higher powers the reciprocal
sum through \(2^t\) is \(\log t\) plus a fixed
constant with error at most \(1.05/t^2\) for
\(t\ge25\). Indeed the log error is at most
\(\eta/(1-\eta)\), \(\eta=1/(2(t\log 2)^2)\),
and the remaining prime-power tail is at most
\(2^{-t}\) by summing \(1/(n(n-1))\).
Partial summation of the reciprocal sum against
\(t\) gives
\[
        |\mu/P-(b-25)|\le 2.1/25=.084 .
\]
Both endpoints and the integrated error are
included. Let \(V=bP(b-25+.084)\). The fourth
and sixth moments about the ideal mean are at
most \(3V^2+b^2V+1\) and
\(15V^3+25 b^2V^2+b^4V+1\). In the independent
expansion only blocks of at least two survive.
Each higher centered moment in absolute value
is at most its variance times \(b^{r-2}\).
The final one pays for transfer to actual
uniform words. Each product at up to six
distinct primes has probability error at most
\(P^6/B\) by CRT. The entire sixth expansion
costs at most \(2^6 b^6 2^{6b} P^6/B<1\),
and the fourth costs less.

| Cutoff | Ideal mean bits, lower to upper | Exceptional event over 15 words | Sixth moment upper |
|---|---:|---|---:|
| TF64 | 163,225,534–163,930,178 | Any product reaches \(B\) | .000002512 |
| TF65 | 167,419,838–168,124,482 | Any product below \(B\) | .000054750 |
| TF68 | 180,002,750–180,707,394 | Any product below \(B\) | \(5.774\cdot10^{-11}\) |

These are union bounds about the 166,096,798-bit
log threshold. The fourth-moment TF68 check
gives .000000182. This is a sufficient test
using positive strike records alone. An absent
strike can impose further restrictions. A
Boolean survivor map omits the reporting prime.
The original input is already available to an
unrestricted search. Obtaining another copy
of it this way gives no prime-selection credit.
Enumerating all primes through the cutoff and
processing their hits would itself have to be
priced in a proposed algorithm.

### Checks, costs and open question

Replay on one low-priority Apple M4 thread with
Python 3.12, python-flint 0.9.0 and NumPy 2.5.5.
Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and
VECLIB_MAXIMUM_THREADS to one. Run this command
once with no argument, then with development
and transfer in turn.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_rectangles.py
~~~

* The parent replay checked 480 lifts, 1,776
  normal sets, 1,179,648 direct sites, 40
  boundary cases, 600 CRT reconstructions and
  1,440 bin reads. There were 82 and nine
  ambiguous reads at 12 and 96 bits on these
  small cases. Exact fallback and direct counts
  agreed. Holding the normal sets fixed failed
  1,355 times. The reduced-precision slope
  control failed at both prime powers as required.
* The independent prime-researcher used the
  normalized root \(N^{(p^{b-1}+1)/2}\bmod p^b\)
  for \(N=1\bmod p\). The exponent works since
  \(N^{p^{b-1}}=1\bmod p^b\). Seed 93851,
  118 windows, 3,048 root sets, 9,144 class
  comparisons and 310,976 direct sites passed.
  Of 78 fallbacks all occurred at 12 bits.
  Holding the first root set fixed failed on
  2,554 comparisons. The independent small
  arithmetic run took .864 CPU seconds, .876
  wall and 17,006,592 bytes peak RSS.
* Exact grid tests included 3,072 rectangles,
  4,096 nested masks and 64 additive maxima.
  Checks on the actual rotations included
  192 fiber permutations, 6,966 phase comparisons,
  3,884 changed bins, 189 wraps and three
  variable-multiplier moment tests. Weighted
  shifts on 4,757 small grids across 63 CRT
  classes gave worst average discrepancy .12034
  below .29540. An individual grid reached
  .75040. The zero class attained the maximum
  absolute discrepancy on every grid. Of 256
  short strike examples, 154 had sufficient
  product, 140 shared position masks with
  earlier recovered words, and 100 had multiple
  possible lifts from the positive congruences.
* Transfer CPU seconds were .33002 for separate
  roots and .15844 for the shared walk, .04225
  for both full extra-sieve passes, .00208
  for the two survivor selections and 11.34439
  for labeling and cross-checking. Eleven timed
  parent runs including range checks, two missed
  exploratory targets and refinements used
  19.50 CPU seconds, 20.08 summed wall seconds
  and 79,478,784 peak bytes. Agent checks separate.
  No GPU, cloud or target-size label was used.

The [independent-window GRH floor](prime_norm_window_batch.md)
retains over \(2^{k+355}\) proof-eligible words
per position for either spacing. All slot gaps
have only wheel factors, so the within-window
factorial bounds, prime density calculation
and false-mark charge still apply. The .50252594
floor includes the .002002 execution loss and
requires reading the **true** norm parity.
With .002 extra reader loss this would give
.50052594. The two surrogate masks cannot
supply this access in the tested models.

Charge 311,431,497 packed input bytes, one
524,288-byte reusable bitmap, 75 reserve days,
three setup hours, 20 seconds per input, two
per handoff and four .001-second actions per
slot. The [trace-three proof and separate
signed replay](prime_cube_compact.md) each
cost up to 553,440,983 T4 squares at .0066899224
seconds and 774,689,161 linear steps at zero
to .001 seconds. After one proof and replay
there are 15,838,878–17,388,257 seconds left
for acquisition, all extra work and retries.
With acquisition free there is room for four
or five full primary tests plus a replay.
The bounds concern one fixed draw with that
many attempts, before extra costs. Repeated
fresh draws would need their own timing and
probability calculation.

The [direct pilot](prime_near_stream_order.md)
still projects 138,830–159,129 years at 50%
under independence, or [150,971–173,427](prime_near_affine_trials.md)
with assumed global density and arbitrary
clustering. No qualifying discovery. The
December 20 [award](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
check still applies.

The next test is whether an inexpensive
curvature correction can exploit more than
the affine masks. For a tangent root motion,
keep the exact omitted \(24(t-t_0)^2\) on
short residue classes and derive the corrected
normal conditions before summing the class.
Seek a way to process the corrections by shared
slot increments without a pass over the
individual free coordinates. Check whether
each corrected mask still depends on only a
few phase increments. If so, extend the
simultaneous shift test before pricing a search.
