# Sanity checks for the thirteen-field price and supply

## Protocol before replay · December 21, 2026

The [first comparison](gfn_discovery_thirteen.md#costs-and-decision)
projects a 2.662% improvement at the optimized depth and a loss
at fixed depth. Check two reasons that gain might disappear.
Use one low-priority CPU thread offline. Keep the reserved
42-bit candidate outcomes sealed.

* Reproduce the central prices and solve for the arithmetic
  price that ties the optimized control, holding the previous
  fees fixed. Isolate four additive maps separated by central
  products and pointwise squares in the mixed-radix graph.
  Count determinants using exact local matrices and sector
  multiplicities. Check the projection selectors, parity Walsh
  blocks and transposes. Bound the information needed to keep
  each region in one 32-bit word by a volume argument. Allow
  arbitrary input representatives in a single word, free wrapping,
  free central reductions and the support loss at **both**
  inverse cuts. Compare a full-word exit with a centered exit.
  Assume fixed schedules with independent per-field and per-region
  correction charges. Test 2, 3, 5, 6 and 9 choices per extra
  half-price addition and the five-way full-product fold.
  Reject a particular accounting scenario if its lower price
  exceeds the tie price. Repeat with the control's 3.5 extra
  dot sums. Check explicit folds already in the control.
  Report the timing and unhidden traffic equivalent of the
  margin separately. No timing credit for a price model.
* Reproduce the 32-bit population for the broader set through
  witness 61. Group by power-of-two exponent gcd g and parity
  of the three primitive odd exponents. Backtest the fixed-sign
  model on the already screened 28-to-32-bit interval, both
  pooled and by g. Treat discrepancies as diagnostics. For the
  projection past 32 bits, use exact progression-prime signs
  through 38 bits, then sample only progression primes and
  quadratic signs through 79 bits. Use 2^22 proposals with
  seed 20261221990 and Chernoff exponent 27. Bound the mean
  conservatively by Jensen and the variance using the gcd of
  minors for pairs of primitive directions. Compare the mean,
  with and without independent 10% thinning, to 1,667,243 jobs.
  Report a conditional shortfall bound. Require a positive
  reserve and a one-sided shortfall chance below 5% for a
  provisional supply pass. Model sensitivity and the actual
  probability of a prime after screening are separate questions.

An independent desk calculation anticipated 14.637 correction
bits per field word in the relaxed case. Two independent reviews
checked the covariance argument. The data contain no full-length
timing or new deep survival labels.

### Follow-up before recomputing the variance

The first cap, 19,761,064,263, missed both risk thresholds.
Its treatment of large divisors allowed a full contribution
from every unrelated pair. Keep the same observations, mean,
quota, thinning, sign assumptions and risk gates. For fixed
primitive direction f, exponent gcd b and divisor d, all
admissible primitive h parallel to f modulo d lie in a lattice.
If the h span dimension t, project to t independent coordinate
axes, adjoin zero, and triangulate using all points. Test a
bound of t−1 plus the containing simplex determinant divided
by \(d^{t-1}\). Use the maximum across ranks, capped by the
population, then also take the earlier simplex bound. Sum the
divisor contributions directly, first allowing every k, then
restricting to actual progression primes below \(k=2^{18}\).
Cover the remaining infinite tail by its first term and an
integral. Check against exact counts on a small synthetic
strip allowing nonprime d and against an independent numerical
implementation. No new candidate outcomes or sign draws.

## Decision

Keep [98,766.185452 T4-years at 50.008871% nominal delivery](gfn_discovery_parity_depth.md#matched-cost-results).
The current thirteen-field graph loses its modeled advantage
when it pays a half-price addition per five-way correction
and uses the centered output required by its binary exit.
The result changes if the parity dot additions cost extra.
A matched compiled comparison is needed before assigning a
speedup. The broader candidate pool passes the conditional
supply checks. Its actual yield of primes remains unknown.

## Signed additions and corrections

The [price and determinant replay](gfn_discovery_thirteen_corrections.py)
uses the [four-difference projections and outer DC links](gfn_discovery_thirteen.md#moving-the-dc-terms).
In one field and one binary frequency let P take the opposite
sums and differences, keeping coordinate zero. E is the direct
sum over signed sectors of the signed index permutations,
ordinary two-point butterflies and projective trit and quint
maps. L adds the selected DC terms by triangular shears.
W performs the real and imaginary sign recombinations on
the retained half spectrum. Move the powers of −3 to the
central constants. The four integer regions used here are

\[
 A=LEP,\qquad B=WE^{\mathsf T}L^{\mathsf T},
 \qquad B^{\mathsf T},\qquad A^{\mathsf T}.
\]

The model gives the central products, final negative binary
split, pointwise square, spectral division and associated
scalings free range corrections. The boundaries require one
word per residue. Each additive region uses a static schedule
with fixed signs, additions, subtractions, optional word wraps
and a separate budget of data-dependent additive offsets.
The estimate concerns routines required to work for arbitrary
per-field input residues. It allows arbitrary sharing of
intermediate sums **within** a region. Joint encodings, fused
corrections, boundary scalings, adaptive selection among linear
maps and restricted input supports require their own analyses.

### Determinants and domains

On one axis the pair map has absolute determinant
\(2^{(\ell-1)/2}\). A frequency with t active axes has two
Walsh blocks of width \(2^{t-1}\), each with Gram matrix
\(2^{t-1}I\). Multiplicities give 1,192,456 and 959,724
bits of log determinant for P and W. Every shear has
determinant one.

In an elementary projection on \(n=d^a\) coordinates there
are \(J=(n-1)/(d-1)\) directions. The all-ones row contributes
n to the Gram determinant. Rows of distinct directions have
zero inner product because the two coordinates are jointly
uniform and the rows sum to zero. Within a direction the
block is \((n/d)DD^{\mathsf T}\), where D gives the d−1
edges of a spanning tree on d vertices. Each maximal minor
of D has magnitude one by leaf elimination. The Gram determinant
of D is d. Thus the local squared determinant is
\(n[(n/d)^{d-1}d]^J\). With the ordinary binary butterflies
and sector multiplicities,

\[
 |\det E|=2^{243474}3^{529980}5^{273000}.
\]

Exact integer matrices checked all elementary determinants,
the Walsh Gram identities, 45 marginal selector identities and
the linked projections for four two-axis subgroups.
The log determinants of A and B are 2,909,814.796036 and
2,677,082.796036 bits. Maximum absolute row and column sums
are bounded by 11,059,200 and 5,529,600, respectively for
the two maps. Use 64 for P, 32 for W, 2,700 for E and
\(2^6\) for L since each axis uses disjoint selector shears.

Take \(V=2^{32}\) and field prime p. Fix the trace of every
offset choice in an integer region with matrix G. The vector
\(y-Gx\) is fixed modulo V even with wrapping, and is zero
modulo p. In each coordinate its possible span is below
\(V(1+\|G_i\|_1)<Vp\). Coprimality gives one exact offset
vector for the entire trace. Place a unit cube at each
distinct integer input for that trace. The images have
disjoint interiors since G is nonsingular, with volume
\(|\det G|\) each. They fit in a box of side lengths
\(B_i+\|G_i\|_1\) when the output intervals have widths
at most \(B_i\). Therefore a region with N distinct inputs
requires at least

\[
 \log_2|\det G|+\log_2 N-\sum_i\log_2(B_i+\|G_i\|_1)
\]

bits of offset choices. Use \(B_i=V\), or \(B_i=p\) at
the final centered exit. Adding these bounds uses fixed
separate budgets for the regions and planes. It does not
assume independence of the two occurrences of a field value.

Both forward regions have \(p^r\) possible inputs under the
generic routine contract. Binary evaluation and the full odd
map are invertible, as are the additive factors modulo p.
The compressed spectrum is one scalar and \((r-1)/2\)
quadratic field elements. The square map on a field of
odd size q has \((q+1)/2\) distinct values. Multiplication
by each nonzero division constant preserves that count.
Use the smaller input count

\[
 \frac{p+1}{2}\left(\frac{p^2+1}{2}\right)^{(r-1)/2}
\]

at **each** inverse region. This costs almost one bit per
word across the pair. The resulting lower bounds per field
word are **14.637003** bits for a full-word exit and
**16.714358** bits for a centered exit, rounded down.

### What the price can absorb

The original continuous-depth calculation reproduced
96,134.300 versus 98,763.376 T4-years and a loss of
1,476.292 at fixed 80.773 bits. The arithmetic prices are
2,536,858,534 and 2,696,019,968. The new graph can spend
2,610,257,106.57 before the optimized totals tie. At half
an ordinary product per sum, let d and c count additional
charges in sums per respective new and control field words.
The tie line is \(d=6.064950+0.922768c\). Holding screening
fixed as a function of depth and scaling all nonscreen work
by reciprocal yield, a 2.713% decline in yield alone also
erases the original saving.

A separate correction with m possible additive offsets
provides at most \(\log_2 m\) bits. The following changes in
optimized T4-years price the **lower bounds** on the required
corrections at half a product each. Negative entries leave
room in that model. They give no construction meeting the
bound. The last column charges the parity control an extra
3.5 dot sums per word. A separate .001-bit scan confirmed
the optimized central prices within .001 year.

| Choices | Full-word exit | Centered exit | Centered, control dots charged |
| ---: | ---: | ---: | ---: |
| 2 | +3,713.725 | +4,613.341 | +3,167.224 |
| 3 | +1,373.635 | +1,941.483 | +534.114 |
| 5 | +103.518 | +491.230 | −895.106 |
| 6 | −174.475 | +173.803 | −1,207.929 |
| 9 | −627.352 | −343.317 | −1,717.550 |

Five choices require at least 6.303814 or 7.198483 sums
per word to the shown precision. Charging the full product
of a five-way shift fold at the centered exit raises the
gap to +3,609.765 or +2,178.202 with control dots charged.
The parity [reference folds](gfn_skip_scale_split.md#product-accounting)
already include 72 forward, 80 inverse and 24 terminal fold
products per 16 words with the [shifted exit](gfn_discovery_parity_transform.py).
The 36 butterfly sums per word omit shift formation, rounding
and separate bias costs where they survive compiler fusion.
An extra 1.228405 sums per control word erases the centered
five-way rejection. Source-level omissions on both sides
limit the inference from operation prices.

### Traffic sensitivity

At the [conservative step proxies](gfn_discovery_ordinary_stress.py)
of 5.451384 / 5.423939 ms, the new graph would need at most
5.277970 / 5.251399 ms at the same mix and other prices.
The original projection leaves 148.41 / 147.67 µs.
At 160, 240 and 320 GB/s this allows roughly 23.6, 35.4
or 47.3 MB per square of additional traffic exposed on the
critical path. One extra write and read of 24,204,180 words
moves 193.633 MB, costing at least 605 µs at 320 GB/s if
fully exposed.

A materialized schedule storing one set per odd residue
uses 81 varying 32-bit coefficients for the [output dots](gfn_discovery_thirteen_precision.py)
across seven long and six short rows, totaling 150.811 MB.
A precombined 64-bit pair correction per field adds 48.408 MB.
Four multiplier and reciprocal pairs per quartet and field
for the [binary exit](gfn_discovery_thirteen_binary.py)
take 193.633 MB. These are optional table sizes. Reuse,
generation and overlap determine incremental traffic versus
the control. The traffic sensitivity is separate from the
arithmetic charge.

## Candidate dependence

The [survival replay](gfn_discovery_thirteen_supply.py)
confirmed the 5,006,526 distinct 32-bit survivors with witnesses
through 61 and reproduced the earlier mask digest. Among those
survivors the counts for gcd 1, 2, 4, 8 and 16 were 4,668,125,
316,591, 20,461, 1,280 and 69. The older 90% multiplier applied
to \(32/b\) was an assumption. At 78.475241 bits that estimate
leaves 33,555 extra inputs for primitive bases through witness
31, or 170,126 for the broad population, against a proxy quota
of 1,667,243. The new calculation uses the broad population.

### Fixed signs and conditional mean

For a progression prime \(q=1+2^{20}k\) encode the quadratic
signs of 2,3,5,7 by s, using one for a negative sign. The
first component is always zero. Model the four higher residue
coordinates modulo \(2k\) as \(s+2u\) with u uniform modulo
k and independent across q. For an exponent row \(g f\) with
g a power of two and f primitive, the exclusion condition
is \(g f\cdot(s+2u)=k\bmod 2k\). It requires \(g\mid k\)
and \(f\cdot s=k/g\bmod2\). When these hold, one primitive
linear equation modulo \(n=k/g\) gives probability \(1/n\).
Only eight primitive odd parity masks per g are needed for
the marginal model.

From 28 through 32 bits the 368 progression primes give
5,033,862 predicted versus 5,006,526 observed, **0.543%
below prediction**. The primitive class was 0.553% below.
This retrospective check uses already observed outcomes.
It gives limited evidence about later survival and supplies
no direct evidence about eventual primality.

For \(4096\le k<2^{18}\) take all 20,311 progression primes
and sum the negative log survival by class using signs only.
The population average is 0.170758256. For larger k, choose
a class proportionally to its count, then one of the 41
dyadic bands j from 18 to 58 uniformly. Draw n uniformly on
\([a,2a)\) for \(a=2^j/g\) and retain with probability a/n.
Test probable primality of \(1+2^{20}gn\) and sign agreement.
Each admissible n contributes \(1/(41n)\) conditional on the
class, including the band choice. Extra probable primes can
only increase the estimated cost. The first 64 passing the
prime gate were checked by proof and direct sign evaluation.

Of 4,194,304 proposals 149,973 passed the prime gate and
74,997 matched. For observed count h, the first integer v
with \(v-h-h\log(v/h)\ge27\) above h is 77,028. The lower-tail
Chernoff inequality gives a one-sided sampling error at most
\(e^{-27}\) under independent draws. Since \(n\ge16384\),
the average negative log contribution is at most
\(41(v/4194304)(16384/16383)=0.753007119\) rounded up.
Jensen's inequality gives a conditional expected count of
at least **1,987,697** through 79 bits. This covers the
shallower price optimum. The calculation reads support signs
without testing any candidate beyond the 32-bit cut.

### Dependence of two survivors

For primitive rows f and h with gcd multipliers g and b let
D be the gcd of their six two-by-two minors. Put \(B=\max(g,b)\).
Distinct rows have D positive. A shared primitive direction
would require a ratio of distinct powers of two between log
heights in a strip of ratio below two. Both can be struck
only at \(B\mid k\). Condition on the equation with larger
modulus and change integer basis to put its primitive row
first. The gcd of the other three entries in the second row
is D by invariance of the minors. The joint probability is
zero or
\[
 \frac{gb}{k^2}\gcd(D,k/B).
\]
The covariance of survival indicators at a single q equals
that of exclusion. Telescoping the products over q bounds
total pair covariance above by the sum of positive excesses
over independent hits. Expand \(\gcd(D,k/B)-1\) as the sum
of \(\varphi(d)\) over common divisors \(d>1\).

Let \(w=(1,\log_2 3,\log_2 5,\log_2 7)\), \(U=333192839/2^{19}\)
and \(W=w_2+w_3+w_4\) with indices starting at one. Then
\(D\le U^2/(gbw_2)\). Fix f. For \(d\mid D\), h must be a
unit multiple of f modulo d by primitivity and Bézout, even
for composite d. For each of the at most \(\varphi(d)\)
classes, write the three odd coordinates as positive least
residues plus d times nonnegative integers. The binary
coordinate is unique in that class given the other three,
since the log strip width is less than \(2\le bd\).
Enclosing the corresponding unit cubes in an enlarged
three-dimensional simplex gives the first bound
\[
 M_b(d)\le
 \varphi(d)\frac{((U/b-1-W)/d+W)^3}{6 w_2w_3w_4}.
\]
Here \(M_b(d)\) counts possible neighbors per fixed f.
Always cap it by the observed population \(n_b\).

An initial bound used every integer k from 4096 onward,
bounding the reciprocal square sum over multiples of Bd
by \(\zeta(2)/(4096Bd)\). Group successive terms from
\(m=\lceil4096/(Bd)\rceil\) in blocks of m indices.
Pairing large divisors of D with their small complements
charges at most one for the complement of 1 and at most
\(1+\varphi(d)/d\) per small divisor \(d>1\), after extracting
the common factor. Adding \(n/4\) for the diagonal gave
variance at most 19,761,064,263. That bound missed both
shortfall gates.

### Counting neighbors by dimension

For fixed f, b and d, suppose the N parallel residues h
span dimension t over the rationals. At rank one there is
at most one positive primitive vector. At higher ranks
project to t coordinate axes injective on their span.
Adjoin the origin and triangulate the convex hull using
every point, subdividing faces as needed. The first simplex
uses \(t+1\) vertices and each face-adjacent simplex adds
at most one. Connectivity gives at least \(N+1-t\) full
simplices. Each edge is a multiple of the same vector
modulo d. Multilinearity of the determinant makes every
nonzero edge determinant a multiple of \(d^{t-1}\) since
terms with two copies of that vector vanish. The containing
positive simplex has volume at most \((U/b)^t/(t!\prod_{i=1}^t w_i)\).
Consequently
\[
 N\le t-1+\frac{(U/b)^t}{d^{t-1}\prod_{i=1}^t w_i}.
\]
Maximize over ranks, take the minimum with both earlier
caps, then round down. The [integer implementation](gfn_discovery_thirteen_neighbors.py)
bounds the logarithms outward on a \(2^{-40}\) grid and
the reciprocal square sums upward on a \(2^{-72}\) grid.
All 1,008 nontrivial modular classes on 195 short-strip
vectors passed at ranks 2, 3 and 4.

Sum directly over ordered gcd classes and all divisors from
2 to \(\lfloor U^2/(gbw_2)\rfloor\), at most 254,819. Each
term is bounded by
\[
 gb\varphi(d)\min(n_gM_b(d),n_bM_g(d))
 \sum_{\substack{k\ge4096\\Bd\mid k}}\frac1{k^2}.
\]
Use actual progression-prime membership below \(k=2^{18}\)
and every multiple thereafter. With \(m=\lceil2^{18}/(Bd)\rceil\)
the tail is at most \((m^{-2}+m^{-1})/(Bd)^2\). A further
midpoint integral for convex \(x^{-2}\) gives the tighter
\(1/((m-1/2)(Bd)^2)\).

| Variance bound including diagonal | Rounded up |
| --- | ---: |
| Both caps, all k, first term plus integral | 2,827,650,124 |
| Rank cap and population, prime prefix | 9,022,781,438 |
| Both caps, prime prefix | 312,734,394 |
| Both caps, prime prefix, midpoint tail | **311,578,386** |

Independent numerical summation gave 311,578,385.46721
versus 311,578,385.46728 with outward rounding. This
improvement tightens an uncertainty bound. It saves no
primality tests by itself.

### Shortfall at the quoted quota

With retention a applied independently to each surviving
row, use mean floor \(a\mu\) and variance ceiling
\(V'=a^2V+a(1-a)n\). For excess \(e=a\mu-1667243>0\)
use Cantelli's \(V'/(V'+e^2)\) for shortfall probability
and \((\sqrt{V'+e^2}-e)/2\) for expected missing jobs by
Cauchy–Schwarz. The first-term-plus-integral version passes
both 5% gates at 0.304% and 1.685%. The midpoint version
gives the following conservative rounded values.

| Retention | Expected count floor | Shortfall risk ceiling | Expected missing ceiling |
| ---: | ---: | ---: | ---: |
| 100% | 1,987,697 | 0.303% | 243 |
| 90% | 1,788,927 | 1.679% | 518 |

These are conditional on uniform higher residues after
fixing signs, independence across progression primes, and
the sampling event. Independent thinning is a sensitivity.
Correlated misspecification can produce a different result.
The 1,667,243 quota still comes from a rescaled earlier
price. A separate test of post-screen prime density, proof
witness behavior, retries and independent verification is
needed to establish a matched discovery probability.

## Reproduction

Run the three linked scripts with assertions enabled in the
existing offline Python 3.12 environment using python-flint
0.9.0, gmpy2 2.3.2 and NumPy 2.5.5. On one low-priority M4
thread the final correction, neighbor and supply replays used
1.09, 2.66 and 12.81 CPU seconds. Peak RSS was 244,187,136
bytes. Supply recomputes the large neighbor sum, while the
standalone neighbor script also exercises the short strip.
The next cost test is to compare the two compiled range
schedules with the same counting rules, including shifts,
dot fusion and any required round trip through memory.
No device or Colab allocation was used.
