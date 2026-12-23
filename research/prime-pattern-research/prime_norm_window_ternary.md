# Ternary tangents on the full prime window

## Protocol · 2026-12-20

Continue the [two-axis experiment](prime_norm_window_arcs.md)
with a genuinely cheap approximate coefficient.
Keep the fixed TF25 progression, signed axes
and first-proposal proof price. Compare its
original spacing with an aligned spacing that
can share a root across the window. The two
hypotheses are that exact tangent counts can
be produced at low cost and that these counts
can enrich prime labels after ordinary wheel
screening. Test the latter independently of cost.

### Exact tests and forecast

* Use \(G(r)=2r^2+r,\ F(t)=24t^2+9t\).
  Replace \(F\) by its tangent at \(t_0\) with
  \(c=16t_0+3=3^e,\ e=1\bmod4\). Start from
  one inverse square root at three and lift
  with doubling precision. Recover both normal
  residues and clip by the signed box, finite
  free interval, and optionally the original
  smaller-energy tests. Compare a second digit
  lift, direct integer counts, both signs,
  endpoints, nonaligned targets and a near-tip
  clip. Also test \(c=-13\cdot3^{4i}\) for a
  negative center, with the extra local congruence.
  Require failures for dropping a root, omitting
  a finite endpoint and reusing a root at a
  misaligned slot.
* At \(M=2^{166096402}\) choose the largest
  \(e=1\bmod4\) with \(3^e\le M\). Enclose
  it using rational logarithms. Check the
  predicted \(e=104795161,\ 3^e/M\in(.3396,.3397)\).
  Compare \(B=2^{k+378}\) with high multiplier
  \(B'=3^e2^{398}\), keeping the low word
  uniform below \(B\). Price the root, clipping,
  simultaneous endpoint queries, selection
  and proof for all 15 windows. Verify supply,
  collisions, density, distance, composite
  charge, proof and independent replay under
  the revised law as well as the original.
  Include the cost of each operation even if
  an entire array need never be materialized.
* Seek an unconditional ceiling below 100
  times the single prime rate under Dirichlet
  GRH for **any** one proposal using a complete
  tangent bank. Grant the low words modulo
  the shared power of three, every normal root,
  all accepted normal indices and unrestricted
  processing of those observations. Cover a
  long band of macroscopic slopes. Extend to
  all smaller scales using local free intervals
  of length at most 16 times the absolute slope.
  Test small-scale rarity by counting congruent
  pairs before charging clipping. Include
  scaled slopes with odd extra part dividing
  the wheel, charging their root multiplicity.
* For the TF25 ceiling try a raw shift by the
  common ternary period times a uniform hidden
  index below \(2^{32}\). Split at
  \(|3c|=M2^{-205}\), with total weighted
  complexity \(2^{67}\) per address. Count
  all boundaries of each accepted normal
  index, including at the tips. Test polynomial
  comparisons changing only a bounded number
  of times along that shift. Use the additive
  sieve and the [factorial moment envelope](prime_norm_hidden_window.md),
  allowing single guesses and lists at equal
  information. Compare 25 and 32 hidden bits
  and check both adjacent list thresholds.
  Test all claims on small complete words
  including wraps, changing inputs and explicit
  feedback. Give no enrichment credit for raw
  data revealed by a computed coordinate.

### Frozen ranking and transfer

Make three independent scaled panels in each
of development and transfer. Use \(e=5,9,13\)
and \(17,21,25\), respectively. Hold \(e=29\)
unused for confirmation if all transfer tests
pass. Let \(C=3^e,\ M=3C\) so the tangent step
is exactly \(M\). Use centered integer boxes
of widths \(M,M/2\) rounded outwards at the
negative end. Let \(h=\lfloor\log_2 M/3\rfloor\),
\(L=2^h\Omega\) where \(\Omega=3\) at 5,
\(15\) at 9 and \(105\) thereafter. Enforce
\(N=31\bmod96\), two at five and three at
seven when on the wheel, with
\(T=-1\bmod2^h\). These miniature residue
laws are for prediction tests, with no
certificate requirement. Take targets in
\([M^2/4,M^2/2)\). Fit disjoint windows of
16 addresses with independent consecutive
low indices and either dyadic or aligned
spacing. If a full window does not fit,
reduce its width or use it only for arithmetic.
Before seeing any labels verify that the
ranges allow both spacings and set the
sample sizes and low lengths below.

For each window use the parity of the full
signed tangent count as the **sole** binary
score. Rank one candidate, preferring an odd
count, ties by a fixed seeded random order.
Evaluate holdout primes by deterministic
integer primality with independent checks.
Measure total positives, rank-one yield and
recall, enrichment versus a uniform pick and
versus the first survivor of further ordinary
sieving through 97 in the same tie order.
All policies receive the same initial wheel.
Use a paired resampling interval over entire
windows and a within-window shuffled-label
control. No training or timing selection.
Require enrichment above 1.10 and a lower
simultaneous confidence bound above one
against both controls on both transfer laws
before using confirmation. An arithmetic
disagreement rejects the identity regardless
of prediction quality. Use one offline
low-priority M4 thread, no GPU, Colab or
target-size prime labels.

### Sampling constants before labeling

Integer range checks allow width 8 at \(e=5\)
and 16 at the other depths. Set the low length
\(B_s=2^{\lfloor\log_2 C\rfloor}\) at each
depth and use high multipliers \(B_s,C\) on
disjoint bands. Start the first band at the
first allowed target at or above \(M^2/4\),
the second just after the reserved dyadic band.
Draw 64, 128 and 128 windows per law in
development and 512 per depth and law in
transfer, sampling low words without replacement.
Reserve all confirmation words. Seeds are
\(230000+10e+\) the alignment flag for draws
and tie orders, plus 10000 for label shuffling.
Use FLINT proven primality and check every
label independently by strong probable-prime
witnesses through base 17, recording discrepancies.
No probable-prime-only positive labels.
Record exact odd-flag counts, missed positives,
the random tie-first pick, the expected uniform
yield from the whole pool, the further sieve
and one within-window permutation per draw.
If the ordinary sieve has no survivor, use the
first tie, already known composite.

Pool the three equal-size transfer strata per
law, resampling whole windows within each depth.
Use 8,192 paired bootstrap draws with seed 230
plus alignment. Report two-sided 98.75% ratio
intervals against the randomized tie-first
and the further sieve. This gives four
Bonferroni-adjusted comparisons at nominal
95% family coverage. Compare the exact
uniform expectation as a sensitivity. Record
the proportion of windows on which the
tangent varies. A degenerate ratio interval
for identical picks describes the observed
sample only. Also give a simultaneous upper
confidence bound on the switching probability
if no score variation occurs on a transfer
law. Count the preprocessing and outcome
checks separately where practical.

### Scope before the first replay

Take \(c=u3^e\) with signed \(u\) prime to
three, \(|u|\mid\Omega\), legal center in
the box and \(c=3\bmod16\). For each slope
charge at least one unit and upper-bound its
normal root multiplicity by \(2^{1+\omega(|u|)}\)
on this law. Use deterministic enclosing
intervals on the small side. On the large
side allow interval tests conditional on all
shared root data, as well as arbitrary extra
comparisons with at most \(2^{300}\) total
switches on a joint shift line. Do not assume
the actual free coordinate stays fixed. Test
a broad short-period example where revealing
extra information defeats the observation
model. Also evaluate the simpler conditional
cell bound from the prime-researcher.

### Follow-up after rejection on transfer

The tangent scored 149 primes versus 136
random and 251 after extra sieving on ordinary
spacing. On aligned spacing it tied random
at 138 and the sieve picked 246. Keep the
confirmation panel untouched. Analyze a
separate policy on the physical population
without fitting another predictor. Use the
macroscopic tangent and any stable ordering
then skip labels caught by any subset of
sieve primes up to \(2^{68}\), free of charge.
Give the policy five primary attempts.

Shift each of the 15 words independently by
\(3^{104795161}\) times an integer below
\(2^{350}\). Freeze the order before the shift.
Use the previous factorial cap on the first
1,024 labels of that order, and charge any
change by counting boundaries. To bound the
chance of fewer than five survivors in this
prefix use
\[
       Z=1-y+\binom y2-\binom y3-h,
\]
where \(y,h\) count strikes in the two bands
from TF25 through TF55 and above TF55 through
TF68. Compare splits at TF54 and TF55, plus
a shorter and a longer terminal sieve. Use
a centered second moment with CRT rounding,
negative pair covariance in the independent
residue model and explicit prime reciprocal
sum bounds. Target a combined **upper**
below .03. Check the pointwise inequality,
binomial square, covariance, selection after
skips and incomplete intervals on small
moduli, including the failure of a shared
shift on coincident forbidden classes. Do
not treat a whole observed sieve bitmap as
equivalent to skipping its composites.

One reviewer proposed a second lower statistic
before the combination replay. Include
\(P(y)=1-y+\binom y2\) and subtract \(hP(y)\)
in place of \(h\). Compare TF50 and TF51
splits when the largest monomial fits the
shift length, retaining the first calculation.
Check the exact binomial coefficients of
each square and mixed term. Price a second
implementation using an explicit Hölder
bound for the prime list as a check on the
tangent. Use independent row shifts for
all post-sieve results.

The mixed penalty can increase between
\(y=0\) and \(1\) when \(h>1\). Include
this counterexample. Bound its covariance
directly by charging all pairs of monomials
with a shared prime. Use the explicit prime
count upper in the CRT rounding to test two
additional splits at TF61 for the first
statistic and TF58 for the mixed one.

### Further consequences after the combination replay

The independent-shift estimates passed. Test
a sensitivity granting the entire differences
between the 15 raw words using one shared
shift. Exclude a pair of slots with at least
32 coincident sieve primes by direct counting.
Bound other covariances by changing one
prime's joint law at a time. Test 1,024
fixed prefix positions and any choice among
the first five survivors. Also check 3,500
positions and selection from the first 700
survivors with the TF55 mixed penalty. Price
the boundary cost of revealing the free
coordinate modulo \(L/3\) and 24 leading
bin bits. Compare full-axis and near-tip
variation of the actual aligned score across
slots. Verify the ordering and translation
claims on small exhaustive residues together
with a test where all row shifts coincide.

Also check a reviewer's exploratory refinement
at \(n=720\), TF56 and independent shifts.
Use a 1-to-9 mixture of the original cubic
and \((1-y)(y-3)(y-4)/12\), and a 2-to-3
mixture of the quadratic penalty and
\((y-2)(y-3)/6\). Charge absolute covariance
by shared monomials. This is a theoretical
sensitivity chosen from the estimates. It
uses no more empirical data.

### Tightening the shared-shift check

The direct shared-prime charge gave .030374
for 700 survivors. Check the independent
reviewer's refinement by expanding in centered
strike indicators. Bound each expected mixed
difference by one in magnitude for both mixed
polynomials. Keep the 32-prime exclusion,
recheck the same numerical endpoints and
compare the covariance bounds on every small
gap. Add a finite-sample switching bound for
the six observed varying aligned windows.

## Result

One normal root per window suffices for the
aligned tangent. At \(2^{22}\) slots this
reduces a separate calculation of 1,698,693,120
precision doublings across the 15 words to
**405**. The aligned score is almost constant.
Its probability of changing anywhere within a
physical window is below **.000001756** for
the full signed clip.

The rank-one experiment failed the transfer
criterion. The ordinary and aligned rankings
picked 149 and 138 primes respectively in
1,536 windows each. The ordinary sieve picked
251 and 246. With the actual large-number
population, the full observation class defined
below has an unconditional one-proposal
upper of **.000010931**. For the macroscopic
tangent even granting free sieving through
\(2^{68}\), the probability of any prime
among the first five survivors is below
**.009931**. This last result includes
nonlinear use of all root data and some
additional data about the free coordinate.
It requires a ranking fixed by the specified
observations before skipping composites.

## The exact surrogate

Use \(N=32T+31\) and write \(c=16t_0+3\).
The tangent is \(F_0(t)=3ct-24t_0^2\).
Completing squares gives the identity
\[
 32(G(r)+F_0(t))+31=(8r+2)^2+
                           3c(2(16t+3)-c).
\]
Put \(d=|3c|\). An integer \(r\) admits an
integer free coordinate exactly when
\[
     (8r+2)^2=N\bmod d,\qquad
     t=(T-G(r)+24t_0^2)/(3c).
\]
The formula includes signed coordinates and
either slope orientation. The division is
exact because 32 is a unit modulo \(d\).

For \(c=3^e\) the two roots modulo three
lift uniquely since \(N=1\bmod3\). Compute
the normalized root by starting at \(y=1\)
and updating \(y'=y(3-Ny^2)/2\) in odd
moduli, doubling the number of ternary digits
through \(e+1\). The identity
\[
      1-N(y')^2=(1-Ny^2)^2(4-Ny^2)/4
\]
justifies every step. Then \(z=Ny\bmod d\)
is one square root and the two normal classes
are \(r=(\pm z-2)/8\bmod d\). Extra fixed
odd factors of \(c\) use their local classes
by CRT. For a negative center use, for example,
\(c=-13\cdot3^{4i}\). Here the imposed unit
at 13 gives two extra local classes. No
negative pure power is three modulo 16.

### Two physical spacings

Keep the [TF25 law and signed chart](prime_norm_window_arcs.md)
with \(k=166096420,\ m=k-18,\ M=2^m,\)
\(B=2^{k+378}=2^{396}M,\ L=2^h\Omega\).
The wheel has one factor three, odd support
through \(2^{25}\), and \(2^{k-463}\le L<2^{k-461}\).
Use 15 independent \(a_i\) uniform below
\(B\), \(P=2^{22}\), \(J=15P\) and
\[
       T_{ij}=A_*+La_i+LRj,\qquad 0\le j<P.
\]
Take \(R=B\) originally. Choose the largest
\(e=1\bmod4\) with \(C=3^e\le M\). The
[rational logarithm bounds](quadratic_line_radius_strip_ternary_line.py)
give
\[
 e=104795161,\qquad .3396<C/M<.3397,\qquad
 d=3C>M,\qquad B\le B'=2^{398}C<2B .
\]
The aligned draw takes \(R=B'\). The label
spread is below \(32L(2B)P<2^{2k-55}\).
The same origin leaves all labels inside
\((2^{2k-33},2^{2k-32})\), above the required
decimal cutoff. Distinct slots have disjoint
bands. Repeated labels between two windows
require identical low words, an event of
probability at most \(\binom{15}2/B\) over
the draw. Independence with replacement
already includes these collisions.

Since \(d\mid LB'\), one lift serves all
slots of a window. There are at most two
normal indices over the entire signed axis
of length \(M\). For each, \(t_j\) is affine
with increment \(LB'/(3c)\). Intersect the
slot range with the finite free interval
and, if requested, \(2F(t_j)\le T_{ij}\)
and \(T_{ij}\le2G(r)\). These are linear or
convex quadratic clips. Integer square roots
and directed divisions give a single interval
per normal. Toggle its two endpoints to read
the parity and locate the first odd slot by
sorting at most four endpoints. The general
method handles a negative increment by
reversing the endpoint divisions. On the
original spacing separate lifts give an
upper cost, since \(d\) need not divide \(LB\).

The aligned evaluation needs one shared
power construction, one label reduction
per word and 27 precision levels per word.
At a level, reduce the label and use up
to three modular products including one
square, a subtraction and exact modular
halving. One further product gives \(z\).
Thus the 15 roots use at most 1,230 modular
products in this schedule. Charge the
precision moduli and reductions as well.
There are at most 30 normal evaluations,
including formation of \(G\), exact division
and endpoint operations. General ranking
still pays for all its own feature reads
and decisions. The procedure streams
\(O(k)\)-bit operands. The arithmetic count
does not provide a measured physical time
per product.

### Why a shared score barely varies

On aligned spacing the accepted normal
residues are fixed as \(j\) varies. A change
at a free endpoint \(v\) requires \(G(r)\)
to lie in a fixed energy interval about
\(A_*-F_0(v)\) of width at most
\(E=PLB'<2^{2k-60}=M^2/2^{24}\). This
includes the whole low-word band. For each
such \(r\), the necessary congruence fixes
\(a_i\bmod C\), costing at most \(1/C+1/B\).
For any interval of width \(E\), completing
the square bounds the number of normal indices
by \(\sqrt{2E}+2\), even at the tip. The
per-endpoint upper is below .00102.

For the full signed free axis
\([-M/4,M/4)\), the lower boundary would
need \(G(r)>M^2/2+M/2\), beyond the rectangle.
At the other boundary \(G(r)>.005M^2\)
by the ratio bounds on \(C\) and
\(24t_0^2=24(C-3)^2/256\). Thus
\(|G'|>.2M\) and there are at most
\(10E/M+2\) integers over both signs.
Multiplication by the congruence cost gives
the stated .000001756 upper. This is a
variation bound for the aligned full clip,
before using any prime labels.

## Transfer on smaller untrained windows

The [replay](prime_norm_window_ternary.py)
uses disjoint exponent bands and separate
positions for the two laws. FLINT's proven
primality test supplies the labels. The
seven-base strong tests agreed on all 58,368
labels, including 49,152 in transfer. No
unknowns were imputed. The same low-word
wheel was applied before the three ranking
rules. The extra sieve knows divisibility
by every prime through 97. The shuffled
control permutes labels within each window.

| \(e\) | Spacing | Primes in pool | Tangent wins | Random wins | Extra sieve wins | Shuffled wins | Varying windows |
|---:|---|---:|---:|---:|---:|---:|---:|
| 5 | Original | 93 | 14 | 14 | 29 | 14 | 64 |
| 9 | Original | 319 | 20 | 20 | 50 | 11 | 128 |
| 13 | Original | 287 | 15 | 17 | 30 | 16 | 128 |
| 5 | Aligned | 90 | 13 | 12 | 30 | 11 | 18 |
| 9 | Aligned | 328 | 15 | 16 | 42 | 23 | 27 |
| 13 | Aligned | 286 | 19 | 18 | 40 | 18 | 12 |
| 17 | Original | 846 | 55 | 65 | 106 | 56 | 510 |
| 21 | Original | 676 | 50 | 41 | 87 | 45 | 510 |
| 25 | Original | 603 | 44 | 30 | 58 | 41 | 508 |
| 17 | Aligned | 897 | 65 | 65 | 105 | 64 | 5 |
| 21 | Aligned | 683 | 39 | 39 | 74 | 50 | 1 |
| 25 | Aligned | 548 | 34 | 34 | 67 | 36 | 0 |

At \(e=5\) each law uses 64 windows of
eight, then 128 windows of 16 at \(9,13\).
Each transfer row uses 512 windows of 16.
The transfer results per 24,576 addresses
are as follows. Intervals are the registered
paired bootstrap percentiles.

| Metric | Original | Aligned |
|---|---:|---:|
| Prime labels | 2,125 | 2,128 |
| Odd flags | 7,141 | 7,188 |
| Primes under odd flags | 660 | 629 |
| Primes missed by using odd as a screen | 1,465 | 1,499 |
| Odd-flag enrichment | 1.069 | 1.011 |
| Rank-one wins / 1,536 | 149 | 138 |
| Rank-one recall | 7.012% | 6.485% |
| Ratio to exact uniform expectation | 1.122 | 1.038 |
| Ratio to seeded random, 98.75% interval | 1.096 [0.870, 1.400] | 1.000 [1.000, 1.000] |
| Ratio to extra sieve, 98.75% interval | 0.594 [0.480, 0.723] | 0.561 [0.477, 0.639] |

The aligned score varied in six windows.
Only three selected indices changed and
all three changes preserved the binary win.
This explains the degenerate paired interval.
For a separate sampling check, let \(X\)
count varying windows and \(p\) be the average
population fraction across the equal strata.
Sampling without replacement in each stratum
gives \(E3^{-X}\le(1-2p/3)^{1536}\), by the
elementary symmetric mean inequality and
then the arithmetic-geometric mean inequality.
At \(p=.011\), \(3^6(1-2p/3)^{1536}<.025\).
Thus a conservative upper on this switching
fraction is 1.1% at 97.5% confidence. The
empirical gate failed. The \(e=29\) panel
remains unused.

In the final transfer replay the two score
and selection passes took .06846 and .00827
M4 CPU seconds. The extra sieve took .00520
seconds jointly and the labels with checks
.58573 seconds. Input generation, tie orders,
verification of shared against individual
lifts, bootstrapping and startup are charged
in the total below. Both timings and prime
rates depend on scale.

## A bound for a bank of tangent predictions

Here the score may be any function of the
permitted observations, even chosen to favor
a particular slot. The calculation bounds the
chance of finding **any prime** in a list of
specified size. Omit proof cost and execution
errors for this upper. The argument uses
neither Dirichlet GRH nor independence of
prime indicators.

### What remains fixed under translation

Allow centers in the signed free box with
\(c=u3^e,\ 3\nmid u,\ |u|\mid\Omega,\)
\(c=3\bmod16\). Then
\[
  d=3|c|,\qquad g=(d,L)=3|u|,\qquad
  d/g=3^e,\qquad R_*=\max 3^e\le5M .
\]
All roots modulo \(d\) and modulo \(g\)
are simple at the wheel units, with at most
\(w=2^{1+\omega(|u|)}\) classes. Charge \(w\)
per interval, with total at most \(2^{67}\)
per address. Fix the slope bank independently
of the words. Grant every word modulo \(R_*\),
all inter-word differences, all normal root
classes and the actual lists of accepted
normal indices, including which tests pass.
For the differences one may use either
ordinary integers or reduction modulo \(B\).
Raw differences are preserved away from wraps.

Translate the 15 words together modulo \(B\)
by \(R_*x\) with \(0\le x<A=2^b\) uniform.
The translated vector has the original uniform
law. Without wraps the root data stay fixed
because \(d\mid LR_*\) for every slope.
Partition the word cube into maximal unwrapped
chains with this common positive step. A
chain starts when some coordinate is below
\(R_*\). There are at most \(15R_*B^{14}\)
chains. A boundary between consecutive
chain sites can be crossed from at most
\(A\) starting sites. Wraps cost at most
\(15R_*A/B\).

For \(|3c|>M2^{-205}\) the allowed support
of each normal root on the signed interval
contains at most \(2^{205}+1\) indices.
For each such index the eligible sites on
a chain must be one interval per charged test.
This includes fixed finite clips and
intersections with \(2F(t)\le T\) and
\(2G(r)\ge T\) by convexity and linearity.
Parameters may depend on the invariant data.
The argument needs no derivative bound or
tip exception. Permit additional observations
with at most \(2^{300}\) joint changes per
chain. This includes, for example, prescribed
polynomial sign comparisons whose total
number of sign transitions obeys this limit.

For smaller slopes require a **fixed enclosing
interval** of at most \(16d\) free sites per
test. For each normal index the equation
\(G(r)+3ct-24t_0^2=A_*+L(a_i+Rj)\)
requires a congruence modulo \(g\). Thus
at most \(w(M/g+1)\) indices need be considered.
For each there is at most one class of \(t\)
modulo \(L/g\), and each \(t\) fixes \(a_i\).
For an interval of length \(l\) the probability
of any hit is at most
\[
 \frac{w(M/g+1)(1+gl/L)}{B}
 \le2w\left(2^{-396}+\frac{Ml}{LB}\right).
\]
The comparison predictor treats these lists
as empty and retains all their invariant
root classes. Only the **translated** input
needs to have no small-scale hits. The bound
allows further restrictions inside the fixed
interval. Having a short interval whose
location moves arbitrarily with the input
would require a different count.

Write \(K=J2^{67},\ \delta=15\cdot5A/2^{396}\).
Since \(M^2/(LB)\le2^{49}\), the entire
exception probability is at most
\[
  E_b=2K(2^{-396}+16\cdot2^{49-205})
       +\delta(1+2K(2^{205}+1)+2^{300}).
\]
It is below \(2^{-53}\) at \(b=25,32\).
Outside this event the translated choice
can be computed from the base vector alone,
including arbitrary nonlinear postprocessing
and independent random coins. In contrast,
knowing an actual hit's exact \(r,t\) gives
the target by substitution and hence its
word. The controls explicitly invert this
extra observation.

### Averaging the hidden index

For a fixed base vector and position \(j\)
let \(Y_j\) count hidden indices that give
a prime there using the unwrapped formula.
Extend the formulas past endpoints for this
upper. All resulting labels exceed the sieve
level. For \(2\le s\le32\) use the
[additive large sieve](prime_norm_prefix_message.md)
at \(2^{83048000}\) and the
[singular gap adjustment](prime_norm_window_floors.md).
With \(\beta=30.865/(83048000\cdot.69314718)\),
\[
 \begin{aligned}
 x_s&=0\quad(b\le25),\qquad
 x_s=\binom s2 b/(25(2^{25}-1))\quad(b>25),\\
 E\sum_j\binom{Y_j}s &\le
        M_s=J\binom As s!\beta^s(1+2^{-700})/(1-x_s).
 \end{aligned}
\]
Indeed every tuple is evaluated on \(B\)
consecutive base indices. Outside the wheel
the hidden displacement coefficient is a
unit. Coincident forbidden classes can occur
only at primes dividing a multiplier gap
less than \(2^b\). For each repeated residue
exclude that prime in the corresponding
harmonic variable of the sieve denominator.
There are at most \(b/25\) such primes per
pair, costing a log factor at most \(x_s\)
altogether. Use \(\exp(x_s)\le1/(1-x_s)\).
The square of the level divided by \(B\)
is below \(2^{-700}\).

A list of size \(q\) based on the unshifted
input succeeds with probability at most
\[
 E_b+\min_{s,n}\frac1A
    \left[q\left(n-\frac{\binom ns}{\binom n{s-1}}\right)
                +\frac{M_s}{\binom n{s-1}}\right].
\]
This follows by applying the discrete
[binomial supporting line](prime_norm_hidden_window.md)
at \(n,n+1\), \(n\ge s-1\), to each selected
\(Y_j\) and charging the entire moment.
An adaptive method receiving only success
or failure of prior prime proposals has
the same all-failure list up to its first
prime. The argument also permits arbitrary
choice among a list after it has been fixed.

| Hidden bits | One proposal | Order and pivot | Largest \(q\) below half | At \(q\) | At \(q+1\) |
|---:|---:|---:|---:|---:|---:|
| 25 | .000011209 | 19, 376 | 109,378 | .499998301 | .500002317 |
| 32 | .000010931 | 20, 46,946 | 112,288 | .499996344 | .500000241 |

The table gives upper bounds, with the
adjacent values rounded to nearest. At 32
bits four and five proposals cost at most
.000040683 and .000050227 in probability.
Under Dirichlet GRH the single-slot prime
rate is at least \(.2811038975/2^{21}\).
Thus even the one-proposal upper is below
81.55 times this rate.

For an independent check with just the
positive macroscopic tangent, condition on
each \(a_i\bmod C\). For one word let
\(K_u\) be the number of constant transcript
intervals along the lifts of \(u\).
For each \(r\) the two interval endpoints
in real \(T\) lie in at most two slot bands
altogether, since the bands are disjoint.
Each endpoint and slot determines one class
of \(a_i\bmod C\) by the congruence. Thus
\(\sum_u K_u\le C+2M\) for one fixed clip.
Given the 15 cells a selected slot sees
an arithmetic progression whose step has
the same prime support. The one-dimensional
additive sieve at \(2^{190}\), averaged over
cell lengths, gives
\[
 \frac{30.865}{190\log 2}
       (1+15\cdot2^{380}(C+2M)/B)<.235.
\]
Here the average reciprocal cell length per
word is \(\sum_u K_u/B\), and summing over
the words accounts for choosing the word
adaptively.

## Combining the rank with a public sieve

This test gives the macroscopic tangent more
information and grants the entire additional
sieve up to TF68 for free. It applies to a
fixed total order based on the tangent roots
and its clipped normal lists with one interval
per normal, plus the extensions below. Skip
any labels eliminated by any subset of the
additional sieve primes. An algorithm may
make an arbitrary final choice among the first
\(s\) survivors. This also covers fixed
priority groups if the accessible groups fit
in that many survivors. The order must be
determined before using the additional sieve.
Changing the order based on the whole pattern
of strikes is a separate question.

For this section \(A=2^{350}\) and the shift
unit is \(C=3^{104795161}\). First let the
15 words shift independently. Then test a
common shift to retain all their differences.
Fix an unshifted prefix of \(n\) positions.
If the order is preserved and at least \(s\)
of these \(n\) positions survive **every**
prime in the band, all first \(s\) survivors
of any allowed weaker screen lie in the prefix.
Failure of this implication costs at most the
stability loss plus the lower tail of the full
survivor count. Any prime in the prefix is
already charged by the previous moment bound
with \(b=350,\ q=n\), omitting \(E_b\) since
the new stability price replaces it. The
moment argument uses one marginal shift per
address and works for either shift law.

### Stability with more precision

For the original clip each slot has at most
two normal indices with at most two changes
apiece on a root fiber. Charge
\(15AC(1+4P)/B<.000001215\) including wraps.
One can do better across slots using the cell
argument. Along each fiber the free index
changes by \(L/3\) per unit of shift. Grant
its residue modulo \(L/3\) at every accepted
hit and divide the signed free interval into
\(2^{24}\) equal consecutive bins. For fixed
\(r\), each bin boundary fixes one real
threshold in \(T\), so lies in at most one
slot band and fixes a single low-word class.
Including the two clip boundaries and wraps
gives loss at most
\[
          15 A (2^{24}+4)/2^{396}
                  <.000003577 .
\]
Here the clip and bins are fixed functions
of \(T,r\), common to the slots. In the
common-shift version the ordinary differences
of the words can enter the ranking as well.

### A signed lower bound for survival

For each of the first \(n\) positions let
\(y\) count prime strikes above \(2^{25}\)
through \(2^a\) and let \(h'\) count the rest
through \(2^b\) in this paragraph, with
\(b=68\) in the main comparison. Define
\[
     L_0(y)=1-y+\binom y2-\binom y3,\qquad
     P_0(y)=1-y+\binom y2 .
\]
Use \(Z=L_0(y)-h'\) or
\(Z=L_0(y)-h'P_0(y)\). For nonnegative
integer \(y\), \(L_0=(1-y)(2-y)(3-y)/6\)
is nonpositive if \(y>0\), and \(P_0\ge0\).
At \(y=0\) either score equals \(1-h'\).
Both scores are therefore at most the clean
indicator. For the exploratory TF56 comparison
use \(Z=L_1-h'P_1\), where
\[
 \begin{aligned}
 L_1&=1-y+\tfrac{17}{20}\binom y2-\tfrac{11}{20}\binom y3,\\
 P_1&=1-\tfrac45 y+\tfrac35\binom y2.
 \end{aligned}
\]
These have the same sign properties by the
convex mixtures in the protocol.

First take ideal independent uniform residues
of the hidden index at different primes. For
each position there is exactly one forbidden
residue per prime. For different slots within
a word, the two residues at \(p\) are distinct
because the slot gap has no prime divisor
above the wheel. Write \(\lambda,\nu\) for
the sums of reciprocals in the two bands.
The [two-sided product bounds](quadratic_line_radius_strip_square_budget.md)
enclose the sum on \((2^a,2^b]\) by
\(\log(b/a)\) with error at most
\(\sum_{j=a,b}\eta_j/(1-\eta_j)+2^{-a}\),
\(\eta_j=1/(2(j\log 2)^2)\). The last term
accounts for the higher prime powers in
the logarithm. Use outward rational rounding.
The independent low-band factorial moments
satisfy
\[
 \lambda^j-\binom j2\lambda^{j-1}/2^{25}
      \ \le\ j! E\binom yj\ \le\ \lambda^j
\]
by removing repeated primes from ordered
tuples. Expand each polynomial in this basis
by forward differences. For example
\(L_0^2=L_0+2\binom y4+10\binom y5+20\binom y6\).
The independent high band has \(E h'=\nu\)
and \(E(h')^2\le\nu+\nu^2\).
For \(Z=L_i-h'P_i\) these give a lower
\(m_0\) for \(E Z=E L_i-\nu E P_i\) and
an upper \(V\) for its variance by
\[
        E L_i^2-2\nu E(L_iP_i)
                   +(\nu+\nu^2)E P_i^2-m_0^2 .
\]
Use \(P_i=1\) for the first variant.

For independent row shifts, cross-row
covariance is zero in the ideal model.
Within a row different positions have
mutually exclusive strikes at a given prime.
For coordinatewise decreasing functions
the covariance is nonpositive. For one
prime it is \(-p^{-2}\) times the product
of the two response differences. Condition
on all other primes and induct using the
conditional means to extend this argument.

The mixed statistic with \(P_0\) can increase
from \(y=0\) to 1 at \(h'>1\). Condition first
on the low band. Given it, the high-band
contributions have nonpositive covariance
since \(P_0\ge0\). The conditional mean
\(L_0(y)-\nu P_0(y)\) has forward difference
\(-(y-1)((y-2)/2+\nu)\), nonpositive on the
integers for \(\nu<1\). This proves the
required covariance sign. For the exploratory
mixture a sufficient absolute covariance bound
is \(9/2^{25}\). Only monomials with a prime
in common contribute. Their joint product
vanishes for distinct positions in a row.
All absolute binomial coefficients are at most
one, so the total absolute expectation of
monomials containing \(p\) is at most
\((1+\lambda+\nu+(\lambda+\nu)^2/2)/p<3/p\).
Sum the squares over the primes.

### Returning to consecutive shifts

Let \(l_0,l_1\) be prime-count uppers at the
split and the last cutoff from the
[Rosser–Schoenfeld bound](prime_near_enumerate.md).
The sum of absolute expanded coefficients
of one ideally centered score is at most
\[
 W=2+\sum_{i=1}^3\binom{l_0}i
                +l_1\sum_{i=0}^2\binom{l_0}i ,
\]
with the final sum replaced by one for the
plain penalty. This includes the centering
constant, of magnitude at most one. Every
monomial in a pair of scores is incompatible
or specifies one CRT class per participating
word. In one word its average error on the
\(A\) consecutive indices is at most \(1/A\)
regardless of the product size. Across
independent words the centered product has
error at most \(W^2/A^2\) since the ideal
centered means vanish. Use the coarser
\(W^2/A\) for every pair.

With \(\delta_{\rm cov}\) an upper on off-diagonal
ideal covariance, the lower-tail charge is
\[
       \Pr(\text{fewer than }s\text{ clean in the prefix})
       \le \frac{V/n+\delta_{\rm cov}+W^2/A}
                    {(m_0-(s-1)/n)^2}
\]
when the denominator before squaring is
positive. The event forces the sum of the
scores to be at most \(s-1\). Center at the
true ideal mean and apply the second moment
without assuming independent primality.

At \(n=1024,\ s=5\) the prime-in-prefix bound
is .007267103 rounded up, at order 13.
As an independent check,
\(Y\le12+(13!\binom{Y}{13})^{1/13}\)
and Hölder give a bound below .007268.
Adding the first stability price gives
these unconditioned uppers for independent
row shifts, rounded up.

| Split | End | Penalty | \(m_0\) rounded down | \(V\) rounded up | Combined upper |
|---:|---:|---|---:|---:|---:|
| 54 | 60 | Plain | .340113 | .421004 | .010906 |
| 54 | 68 | Plain | .215013 | .545989 | .019233 |
| 55 | 68 | Plain | .223715 | .533179 | .018045 |
| 61 | 68 | Plain | .273945 | .470133 | .013582 |
| 55 | 80 | Plain | .061258 | .695527 | .213764 |
| 50 | 68 | Mixed | .317888 | .397223 | .011204 |
| 51 | 68 | Mixed | .319679 | .398095 | .011168 |
| 55 | 68 | Mixed | .324560 | .405424 | .011120 |
| 58 | 68 | Mixed | .326486 | .412742 | .011567 |

### Granting all differences between the words

Under a common shift, different rows can forbid
the same residue at some primes. Exclude any
pair of positions sharing at least 32 such
primes. For a fixed pair from different rows
the base words are independent. Any product
\(d\) of 32 primes in the band is at most
\(2^{2176}\), so the probability of coincidence
at all of them is at most \(1/d+1/B\le2/d\).
The union over all pairs before choosing an
order costs at most
\(2J^2(1.01)^{32}/32!\), since
\(\lambda+\nu<1.01\) at TF68.

For a first comparison telescope the joint
law of the two strike vectors one prime at
a time against the independent law. A common
prime in both monomials costs at most
\(1/p^2\) at distinct residues and \(1/p\)
at the at most 31 coincident ones. Other
primes contribute a product at most
\(\exp(2\cdot1.01+32/2^{25})<8\) by expanding
absolute weights and dropping degree cutoffs.
This gives \(8\cdot32/2^{25}\) for the
covariance. It yields .030374 with 700
accessible survivors.

A tighter calculation expands in products of
centered strike indicators \(I_p-1/p\).
Each coefficient is the expectation of the
corresponding mixed forward difference over
the remaining primes, by expanding each
multilinear monomial. For the two mixed
scores write
\[
 L_i=1-y+a_2\binom y2-a_3\binom y3,\qquad
 P_i=1-b_1y+b_2\binom y2 .
\]
All nonconstant centered coefficients have
magnitude at most one. With \(l,v\) the
remaining low and high reciprocal sums, the
coefficients with low differences only are
\[
 -1+a_2 l-a_3 E\binom y2+v(b_1-b_2 l),
 \qquad a_2-a_3 l-vb_2,\qquad -a_3 .
\]
Use \(l,v<1,\ l+v<1.01,\ E\binom y2\le l^2/2\)
and the stated coefficients. With one high
difference the possible values are
\(-E P_i,b_1-b_2l,-b_2\), all within the same
bound. Two high differences give zero.
Only matching nonempty prime subsets survive
in covariance since different primes are
independent in the ideal model. Therefore
\[
   |\operatorname{Cov}|\le
       \prod_p(1+|\operatorname{Cov}_p|)-1
       \le\exp(32/2^{25})-1<33/2^{25}.
\]
For the common shift every compatible
product is again one CRT class so the same
rounding estimate applies.

The next uppers include the expanded free
coordinate observations. The last row uses
the exploratory mixture. Its independent
tail charge before covariance is .00466664,
the prime-list charge .00525002 and the
stability charge .00000358 rounded up.
All rows include every address when forming
the prime moment, even when the prefix is
much shorter.

| Prefix | Accessible survivors | Split | Independent shifts | Common shift with differences |
|---:|---:|---:|---:|---:|
| 1,024 | 5 | 55 | .011122 | .011132 |
| 3,500 | 700 | 55 | .029885 | .029948 |
| 720 | 5 | 56 | .009924 | .009931 |

These are ceilings for any prime among the
permitted positions. The value at 700 grants
arbitrary choice from the survivors, even
perfect recognition after constructing the
list. It makes no assumption that 700 full
proofs fit in the calendar.

## Physical cost and reproducibility

The [fourth-moment calculation](prime_norm_window_batch.md)
still applies at both high spacings. Each
fixed slot samples \(B\) consecutive indices
in the same unit progression and every
within-window gap has prime support within
the wheel since both multipliers only use
two and three. Under Dirichlet GRH there
are over \(2^{k+355}\) proof-eligible words
per slot. The cofactor exclusion bound for
a false ordinary norm mark uses the same
endpoints and wheel. The odd cofactor of
\(N+1\) is still uniform over odd residues
at the proof depth since the low word law
is unchanged and \(3(h+4)-2k\ge641047\).
There are zero prior exclusions. The
benchmark .50252594 after false marks,
distance and .002002 execution loss requires
timely exact **true norm** acquisition.
Another .002 joint reader loss leaves
.50052594. The tangent cannot use this
benchmark as its own success probability.

Charge one M4 thread and one T4 for 365 days,
75 days reserve, three setup hours, 20 seconds
per independent input and two per handoff,
311,431,497 packed input bytes, a reusable
524,288-byte bitmap and four .001-second
actions per position. A [trace-three primary
and independent signed replay](prime_cube_compact.md)
each use up to 553,440,983 squares at
.0066899224 seconds and 774,689,161 linear
steps at zero to .001 seconds. A full path
costs 3,702,477–4,477,167 seconds rounded
outwards. After one primary and replay
the reader has 15,838,878–17,388,257 seconds.
Even with the reader free, reserving a replay
leaves four or five full primaries. In the
tangent bank model without further screen,
budgeting 112,289 full primaries and one
replay would take about 13,184–15,942 T4
years. This is a necessary list-length
comparison under the specified observation
model. The sieve upper first reaches half
there and provides no positive forecast.
The earlier direct 50% estimates still use
[138,830–159,129 years](prime_near_stream_order.md)
under independence or [150,971–173,427](prime_near_affine_trials.md)
under global density with clustering.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_ternary.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_ternary.py development
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_ternary.py transfer
~~~

* All 180 digit and doubling lifts and 3,240
  address comparisons agreed, including 20
  tip starts, 543 multiple-hit addresses and
  498 with negative slope and a hit. Dropping
  roots lost hits on 919 addresses. A wrong
  endpoint changed 20 cases and the unaligned
  reuse control changed 171 root lists.
  A prime-researcher independently compared
  2,880,000 normal sites on 9,600 miniature
  labels and confirmed the aligned calculation.
* The translation tests counted 1,233 cells,
  2,620 unwrapped comparisons with 828 changes,
  5,060 wraps and 1,444 joint vertices. Returning
  the free index enabled 996 exact word inversions.
  The bin test observed 900 transitions.
* All 512 basic minorant checks, 400 mixture
  checks, ten covariance comparisons, 30
  incomplete intervals, 210 skip decisions
  and 385 shared gaps passed. The mixed
  statistic increased 14 times in the simple
  monotonicity test. There were 145 positive
  covariances over the shared gaps, which
  explains the separate treatment of
  coincident strikes. Both prime-researcher
  reviews supplied independent derivations,
  numerical checks and stronger variants.
* Eight low-priority M4 runs took **10.55 CPU
  seconds**, 11.04 summed wall seconds and
  67,272,704 bytes peak RSS, including the
  transfer replay and the unchanged final
  arithmetic replay. No GPU, cloud or physical
  prime tests. Agent checks are separate.
