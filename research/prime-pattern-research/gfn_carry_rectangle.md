# Can one terminal square survive a carry using the same table?

## Protocol · December 21, 2026

Use the existing [scaled invariant](gfn_skip_scale_split.md#scaled-invariant)
and eleven fields. On the last five, test copying the
transformed square into the next transformed input after
the ordinary multiplier and division by S. Grant an
arbitrary nonzero field scalar, a power of X, and a fixed
additive correction. Include a version with a fixed linear
function of both input and output bits on either side of
the identity. Count the probability that any of the
\(n/8\) terminal octets works on any clean internal step
of the larger quota. The two states use **the same**
independent 14-bit draws by coordinate, with arbitrary
legal errors depending on the entire table. No random
model of the true residues or primality labels.

* Try a mixed second difference on two disjoint groups
  of coordinates. A square produces a product of two
  incoming differences. The output bits of a reused
  table are part of each group, so their contribution
  cancels. Prove the bound for any degree m projection
  by contiguous intervals and then for actual terminal
  images by splitting the Fourier sums in every fiber.
  Include the zero divisors of a reducible target.
* Assume at least five eighths of each incoming fiber
  in [1/64,63/64]. At widths 8 and 16 allow each inverse
  state up to \(n/128\) coordinates within the certified
  error of a midpoint. Require a bound below 1/1,000
  at width eight and below \(2^{-105}\) at sixteen for
  the union over all scalar and monomial choices.
  Also test literal reuse with no change of scalar or
  shift. For whole fields seek a bound without any
  ambiguity count premise. Report the available fraction
  of the matched price under each assumption.
* Reproduce the fields and the split estimate by integer
  inequalities. Exhaust a toy with a split polynomial
  and a field, all joint bit choices, every slope on a
  small subpanel, and a deterministic shared table.
  Compare the codegree bound to true success, including
  a constructed singular difference, a constant input,
  and a control using the wrong count of allowed pairs.
  Demonstrate a failure for a freely chosen correction.
* For scaled applicability take the actual [two timing
  inputs](gfn_grid_t4.py), the original W at each point
  and \(L=4n\). Check 12 consecutive transitions starting
  **16 positions after** the first modular reduction,
  separate from the earlier [prefix panel](gfn_axis_convolution.md).
  Use n = 128 and 256 on shift four for development.
  Reserve shift one at the same lengths and both inputs
  at 512 for confirmation. Confirm every last prefix
  independently. A missed premise rejects automatic use
  there. Require exact arithmetic for proximity to a draw,
  a sparse negative control and a comparison of the
  ordinary and direct inverse-fraction methods.
* Use one low-priority M4 thread, no device or cloud,
  no target powers. Larger speedups require an actual
  construction with paid selection, arithmetic, transfers,
  recovery, proof and independent replay.

## A bound for the actual terminal images

For qualifying clean states on the five T fields the probability
of even one literal square carried through to a subsequent
octet is below **\(2.220\cdot10^{-14}\)** over the entire
larger list. Allowing all nonzero field scalars and powers
of X gives **.000190032**. This includes two consecutive
steps with the very same random table. It is conditional
on the stated fraction and midpoint premises. The result
covers the internal transitions with a common table, with
a separate [dictionary bound](gfn_axis_convolution.md)
for independent draws.

Use the [scaled arithmetic](gfn_skip_scale_split.md#scaled-invariant),
\(H=C-X,\ X^n=-1,\ n=2^{21}\). If a carried word
is \(e=ad-Hh\) with \(x^2=Hk+Sd\), then
\(ax^2-Se=H(ak+Sh)\). Thus raw reuse requires a zero
correction in the chosen projection. Remove the known
invertible orientation and weights before comparison. At
a fixed clean state the [inverse fractions](gfn_axis_convolution.md#from-digits-to-a-weighted-bernoulli-sum)
of the two true residues fix vectors b and d' with
\[
 x=b-Hu,\qquad e=d'-Hw.
\]
The binary vectors u and w are produced by adding the same
14-bit midpoints to their two respective fraction vectors,
with error at most \(2.457\cdot10^{-8}\) before flooring.
All prior table uses may influence those errors.

### A product measure that allows adaptive errors

At each site give each pair of bits the fraction of draws
on which some legal errors would permit the pair. Divide
by their sum to obtain a probability law. At most one draw
per fraction admits two answers. The total weight at this
site exceeds one by at most \(1/16384\) for each ambiguous
threshold and another \(1/16384\) if both can be ambiguous
on the same draw. All four pairs can then occur, as the
literal tie control verifies. Independent site draws and
a union over all compatible pairs bound any event by its
probability in the product of the normalized pair laws
times the product of the normalization factors.

Write J and J' for the counts of fractions that could be
ambiguous. With each at most \(n/128\) this product is at
most \(\exp((J+J'+\min(J,J'))/16384)\le e^3<21\).
Even in the absence of these counts it is below
\(\exp(384)<2^{554}\). The preliminary loose upper bound
2.719 for Euler's number failed the last numerical test.
A rational Taylor bound below 2.718282 suffices.
At any incoming central site both u probabilities are at
least \((16384/64-1/2)/(16384+3)>1/65\) by counting
nominal answers. No assumption on conditional independence
of u and w within a site enters the calculation.

### Two groups of coordinates

Work modulo a degree m divisor of \(X^n+1\) in a T field.
A fixed match condition has form
\[
 K x^2=L(u,w)
\]
where K is a unit and L is any fixed affine function
into this quotient. Literal reuse has \(K=a/S\) and
\(L=e\). A prespecified offset or linear correction
is included. A separately chosen map costs an additional
menu entry. Partition sites into A and B, optionally
fixing all others. Use two independent A samples and
one B sample from the normalized law. If the match
probability is s, Cauchy–Schwarz bounds \(s^2\) by
the probability of both A samples succeeding on this
same B. For fixed A draws and any two successful B
neighbors, subtract the four identities. All affine
terms cancel, leaving
\[
 2KH^2 (u_A-u'_A)(u_B-u'_B)=0.
\]
The two and H are units in every physical projection.
The latter follows since a field root of \(X^n+1\)
would have order \(2n\) and \(2n\nmid q-1\).
The conclusion holds even for identical incoming
and outgoing thresholds.

### Balanced folded sums at widths eight and sixteen

Use \(X^m=\omega\), with \(\omega\) of order \(2N\)
and \(N=n/m\). For every fiber of N sites and every
nonzero frequency j, the [subgroup estimate](gfn_axis_convolution.md#a-prescribed-folded-image)
gives
\[
 \sum_{\text{central }h}\sin^2(\pi j\omega^h/q)
 \ge N/8-\sqrt q/4>8000.
\]
The contribution of the omitted sites is at most \(3N/8\).
A fair independent partition of sites retains a sum of
at least 3000 on each side simultaneously for all fibers
and frequencies with positive probability. Indeed, for
total weight D the squared weights sum to at most D.
Hoeffding's inequality gives failure at most
\(2\exp(-2(D/2-3000)^2/D)\le2e^{-250}\) per test.
There are fewer than \(16q\) tests. Fix such a partition
before drawing the table.

For normalized Bernoulli parameter p at a central input,
\(2p(1-p)>1/34\). Each side's Fourier magnitude at a
nonzero frequency is at most \(\exp(-3000/34)\).
Fourier inversion bounds each prescribed fiber value by
\((1+2^{-94})/q\). Different fibers are independent
under the normalized law, so each A or B folded input
has maximum atom below \(D_0/q^m\), \(D_0=1+2^{-88}\).

Let the quotient split into f fields of dimensions
\(d_i\). For \(v=u_A-u'_A\), the successful B images
are in one coset of the kernel of multiplication by v.
The maximum atom of v is also at most \(D_0/q^m\).
In one field the sum of kernel sizes over v is
\(2q^{d_i}-1\), since only zero has a nontrivial
kernel. Therefore
\[
 s^2\le (D_0/q^m)^2\prod_i(2q^{d_i}-1),\qquad
 s<D_0\,2^{f/2}q^{-m/2}.
\]
This is the normalized probability before the factor 21.
All roots have exact order \(2n\), so the component
degrees are the order of q modulo \(2n\) by Frobenius.
In T-field order, f is (2,1,1,1,2) for octets and
(4,2,2,2,4) at sixteen.

### Campaign union and larger projections

The [larger allocation](gfn_wave_bisect_price.md#matched-costs)
has at most 529,148,558,888,699 primary and retry slots.
Within each draw, fix the mathematical trajectory and
count all its clean steps without conditioning on earlier
successful guards. Condition only on the history up to
the draw. Union over transitions, fields, \(n/m\) roots,
and optionally \(m(q-1)\) monomials per root since
\(X^m=\omega\). Rounding \(2^{f/2}\) up to the next
power of two when f is odd gives these upper bounds.

| Width | Literal | All scalars and shifts |
| ---: | ---: | ---: |
| 8 | 2.220 × 10⁻¹⁴ | 1.90032 × 10⁻⁴ |
| 16 | 1.191 × 10⁻⁵⁰ | 2.037 × 10⁻⁴⁰ |

A second proof dispenses with all midpoint counts for
large images. For a prescribed projection of degree m,
a cyclic interval of m sites contains at least
\(k=\lceil mK_0/n\rceil\) of the \(K_0\) central
incoming sites by averaging. Split it so the first
part contains \(\lfloor k/3\rfloor\) such sites.
After dividing out the two starting monomials, a
product of two nonzero difference polynomials has
degree at most \(m-2\), hence cannot vanish in the
projection. If the A strings differ, all successful
B neighbors have the same incoming string. Otherwise
the double success is bounded by the probability of
one success times the largest A atom. Thus
\(s^2\le M_A s+M_B\) and \(s\le M_A+\sqrt{M_B}\).
Each central site has maximum incoming probability at
most \(64/65<2^{-1/45}\). This gives
\(s<2^{1-\lfloor k/3\rfloor/45}\).

Charge 554 bits for unrestricted ambiguities, 49 for
slots, 3 for fields, 21 for shifts and 31 for scalars.
One projection per field is fixed here. Each arbitrary
coefficient edit can use a 21-bit coordinate and a
31-bit value, including zero for padding.

| Degree m | Minimum central sites on full state | Campaign bound | Edits still leaving bound below one |
| ---: | ---: | ---: | ---: |
| 2,097,152 | 131,072 | \(2^{-311}\) | 5 |
| 262,144 | 1,310,720 | \(2^{-554}\) | 10 |
| 2,097,152 | 1,310,720 | \(2^{-9050}\) | 174 |

## Verification and cost

The [replay](gfn_carry_rectangle.py) checked 800 fixed
slope, shift and offset cases over the quadratic field
modulo \(X^2-2\) at q = 5, and 36,992 modulo
\(X^2-4\) at q = 17. It enumerated all four-site paired
bit outcomes for four laws including identical bits,
asymmetric probabilities and a fixed input. The split
ring had 32 multipliers with kernel size 17, 256 units
and the zero multiplier. Every exact offset mass passed
the common-neighbor test. The fixed input can always
match one offset. Choosing a new offset after observing
the result succeeds with certainty on all other laws.
The coincident midpoint control totals 16,387 compatible
pairs across 16,384 draws.

The independent review checked 192,916 interval products,
10,752 direct mixed differences and 2,340 small graphs
without four-cycles. The interval endpoint is substantive.
Over the field of three elements,
\((X^4-X^2-1)X(X^4+X^2-1)=0\bmod (X^8+1)\),
with disjoint nonzero positions but intervals of combined
length ten. The reviewer supplied the weighted neighbor
argument and the simultaneous partition test.

Use exact inverse fractions from successive radix
multiplications and check four positions of each state
by direct powers. The 12 incoming positions at each
length start 16 bits after the first modular reduction.
Each final prefix matched independent powering.

| Shift | n | First reduction | Minimum central per octet fiber | Per width-16 fiber | Max near | Passed pairs at both widths |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 128 | 15 | 13 | 5 | 1 | 12/12 |
| 4 | 256 | 15 | 28 | 13 | 1 | 12/12 |
| 1 | 128 | 14 | 13 | 6 | 1 | 12/12 |
| 1 | 256 | 15 | 29 | 14 | 2 | 12/12 |
| 1 | 512 | 16 | 57 | 27 | 2 | 12/12 |
| 4 | 512 | 16 | 57 | 25 | 2 | 12/12 |

All 48 held-out pairs met the premises, and each sparse
seed failed. These short related prefixes leave physical
coverage open. The numerical Fourier estimate is for the
physical length only. Run the checker with the [one-thread
offline command](gfn_wave_bisect_price.md#reproduction).
The stopped loose-constant check and complete replay
used 1.78 CPU seconds, 1.97 elapsed, peak 72,663,040
bytes on M4. The separate interval review used .70 CPU,
.72 elapsed and peak 20,987,904 bytes. No accelerator
or cloud use.

Even giving one match a full free step, the expected
saving in fast-price equivalents on qualifying steps is
bounded by the union sum times the step price. The
all-monomial octet sum would save below .00000124 seconds
on that basis. In a separate equal-instruction sensitivity,
one of eleven fields' proportional share of the
[forward work](gfn_skip_direct_counts.md) is 1.57448% /
1.57477% of the two full bills. Saving one percent this
way would require at least 63.5130% / 63.5013% coverage
even at zero carry-through cost. Keep the [full matched
lists and charges](gfn_branch_window.md#reproduction-and-scope)
at 0% credited reduction and 1× speedup. New selection
costs, memory transfers and checking would erode that
allowance.
