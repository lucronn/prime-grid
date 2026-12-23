# Six moments for an ordinary binary affine scan

## Protocol · 2026-12-18

Can the [new prime majorant](quadratic_line_walsh.md)
pay for the lost independence when replacing every
[field tag](quadratic_line_bch.md) by just the 21
address bits? Use a uniform binary affine map to
the \(D=83388608\) raw bits, fresh per scan. Keep
the sieve, the model \(1.10\le 2^{23}p\le1.30\)
for the true prime fraction, the ordinary positive
mark and the .000387 contamination allowance per
\(2^{23}\) slots. Count repeated outputs with
multiplicity.

* Bound the probability of four hits on a parallelogram
  by \(.000028p^3\) using the positive majorant. Classify
  dependencies among at most six distinct addresses.
  Test the sixth-order odd floor with debit
  \[
  .000028\left[x^3/3+(2/45)(16x^5+15x^4)\right],
  \qquad x=np .
  \]
  Refine using cancellation of fourth-, fifth- and
  sixth-order errors if the proof permits. Verify
  the domain of the density minimum and compare to
  using opposite endpoints in the clean and debit terms.
* Enumerate subsets through six addresses in four bits
  by binary rank and common differences. On the full
  three-bit address cube and prefixes check affine
  images by exhaustive seeds and compare true factorial
  moments, the Fourier and pair-correlation formulas,
  the bound and independent placement. Use fixed
  equal-density clustered and irregular controls,
  including a case showing why the prime bound needs
  extra information. Verify Gray walks and bisection
  recovery including repeated outputs. Use no fresh
  holdout data.
* Use exact rational arithmetic to price the 23-query
  balanced six-block schedule, six million positions,
  and full dyadic blocks of lengths \(2^{21},2^{21},
  2^{20},2^{20}\). Compare to six-wise and independent
  draws, count all seed and access costs, proof and
  independent replay. Require a lower bound above
  .50 with at most 100 extra slots over the six-wise
  result to retain this sample design. The remaining
  test is an affordable exact group parity. A full
  affine block has just the local constant coefficient,
  which still requires acquisition.

Use the [one-thread environment](quadratic_line_supply.md),
small local arrays and one independent derivation.

### Refinement before enumeration

The prime-researcher derived a centered cubic
remainder by combining all four-circuit contributions.
Test that cancellation and use the prime majorant
again on the centered pair correlation. Compare
simple ceilings with exact counts on prefixes.
Compute the numbers of four- and six-circuits
from fourth and sixth unnormalized address moments,
and count rank-four six-sets as triples of disjoint
pairs with one common difference. Require agreement
with literal binary rank for every prefix of a
four-bit field. Verify the fifth- and sixth-order
correction on full seed laws. Check both neighbors
of each reported threshold.

## A small loss for using affine addresses

Keep the [original line](quadratic_line_cubes.md), its
split wheel through \(2^{25}\) and all \(R=2^{83388608}\)
distinct positive norms. For the true prime indicator
\(f\) let \(p=\mathbb E f\) and suppose
\(1.10\le Wp\le1.30,\ W=2^{23}\). This density
hypothesis remains unverified. No independence
assumption on the pattern of primes is needed.

For each block take fresh independent uniform binary
columns \(M_j\) and an independent intercept \(a\),
each \(D=83388608\) bits. The index at \(v\) is
\(a+Mv\) over the binary field. Distinct addresses
can map to the same index. Their flags enter with
multiplicity. Any independent set of augmented
addresses \((1,v)\) gives independent uniform outputs.
The probability of any repeated index in \(W\)
positions is at most \(\binom W2/R\) by pairwise
independence.

### Parallelograms

Use normalized Walsh coefficients throughout.
Put \(c(d)=\mathbb E_x f(x)f(x+d)\),
\(r(d)=c(d)-p^2\), and
\[
 \alpha=\mathbb E_d c(d)^2=\sum_\gamma\widehat f(\gamma)^4,
 \quad \beta=\sum_\gamma\widehat f(\gamma)^6,\quad
 \Delta_4=\alpha-p^4,\quad \Delta_6=\beta-p^6 .
\]
The first two quantities are the probabilities of
all hits on four or six uniform words conditioned on
their XOR being zero. In particular
\(0\le\Delta_6\le p^2\Delta_4\).
Use the [positive prime majorant](quadratic_line_walsh.md)
\(\nu\ge f\), with
\(|\widehat\nu(\gamma)-\mu[\,\gamma=0\,]|
\le\mu 2^{-1800}\), \(\mu<.000027895\).
Replacing the fourth prime by the majorant gives
\[
 \alpha\le\mathbb E f(x)f(y)f(z)\nu(x+y+z)
 \le\mu(p^3+2^{-1800}p^2)<\eta p^3,\qquad
 \eta=.000028 .
\]
Indeed \(\sum|\widehat f|^3\le p\sum\widehat f^2=p^2\).

For the cubic remainder use \(\mathbb E r^2=\Delta_4\).
The Walsh coefficients of \(r\) are the nonconstant
squares of those of \(f\), with zero DC. Those of
\(r^2\) are therefore nonnegative and sum to
\((p-p^2)^2\). Replacing \(f(x+d)\) by \(\nu(x+d)\)
against the nonnegative weight \(f(x)r(d)^2\) gives
\[
 0\le\mathbb E r^3
 \le(\widehat\nu(0)p-p^2)\Delta_4+
          2^{-1800}\mu p^3 <\eta^2p^4.
\]
Nonnegativity follows by multiplying spectra.
The gap from \(\mu\) to \(\eta\) absorbs both errors
at the stated minimum \(p\).

### Classifying the six moments

For any \(n\) distinct addresses let \(P,L,T\) count
respectively four-sets of XOR zero, six-sets of XOR
zero and six-sets of augmented rank four. Relations
have even weight at least four. A rank-\(j\) augmented
space contains at most \(2^{j-1}\) addresses. Thus
there are no dependencies through three addresses.
Four dependent addresses give one parallelogram.
A dependent five-set has one such relation and
one independent address.

At size six the rank-five case has either one
four-relation or a six-relation. In rank four
there are three nonzero relations. A six-relation
with any four-relation would imply a two-relation.
Hence all three have weight four. Two intersect
in two points and partition the six into three
pairs with equal XOR \(d\), which is also the XOR
of the full set. Their images are three independent
uniform starts with an independent common difference,
so the all-hit probability is \(\mathbb E c^3\).
The number of five-sets with a relation is \(P(n-4)\).
The number of rank-five six-sets with a four-relation
is \(P\binom{n-4}2-3T\), counting each rank-four
set three times before subtraction.

Write \(C\) for the count of prime flags in the
block. Use the [pointwise sixth truncation](quadratic_line_bch.md)
to lower bound \(\Pr(C\text{ odd})\) by the expectation
of \((1-B_6(C,1))/2\), where
\(B_6(n,p)=\sum_{j=0}^6\binom nj(-2p)^j\).
The exact loss relative to the independent moment
bound \((1-B_6(n,p))/2\) is
\[
 8P A_n\Delta_4+32L\Delta_6+32T\mathbb E r^3,\quad
 A_n=1-2(n-4)p+4\binom{n-4}2p^2 .
\]
Use only terms with enough addresses. The centered
cube comes from \(\mathbb E c^3-p^6-3p^2\Delta_4\).
By counting ordered choices,
\(P\le n^3/24,\ L\le n^5/720\).
For each nonzero \(d\), let \(m_d\) count pairs
of difference \(d\). Then
\(T=\sum_d\binom{m_d}3\le n^4/48\), since
\(m_d\le n/2\) and \(\sum m_d=\binom n2\).

The initial protocol also works without centering.
Ignore the favorable fifth-order excess. At most
\(16n^5\) ordered six-tuples have rank five by the
16 possible relations. Their hit probabilities
are at most \(p^2\alpha\). At most \(15n^4\)
have rank four by the possible pairings, with
probability at most \(p\alpha\). This gives the
larger debit in the protocol.

### Counting exact Gray prefixes

Use the first \(n\) addresses \(v=j\oplus(j\gg1)\).
This linear change of basis preserves all XOR counts.
Let \(Z_k(n)\) count ordered \(k\)-tuples in the
prefix with XOR zero, repetitions allowed. With
\(h\) the largest power of two through \(n\), split
according to the even number of entries above the
leading-bit boundary. If any entries come from the
full lower half, one such entry is forced. Thus
\[
 Z_k(n)=Z_k(n-h)+
   \sum_{\substack{0\le i<k\\i\ {\rm even}}}
      \binom ki (n-h)^i h^{k-i-1}.
\]
For \(k=4,6\) this gives
\[
 P=\frac{Z_4-3n^2+2n}{24},\qquad
 L=\frac{Z_6-15n^3+30n^2-16n-(360n-960)P}{720}.
\]
For the last correction a four-point odd support
has either one tripled point or an extra doubled
point elsewhere, giving \(4\cdot120+360(n-4)\)
possibilities. For each of the \(h\) differences
with highest bit \(h\), the pair count in the plain
prefix is \(\lfloor n/(2h)\rfloor h+
\max(0,n\bmod(2h)-h)\). Sum its third binomial over
all powers \(h\) through \(n\) for \(T\).

### Density, allocations and prices

Insert \(\eta p^3,\eta p^5,\eta^2p^4\) for the
three excess terms. Use the resulting upper miss
factor in each independent block. Charge
\(.000387\sum_i n_i/W\) once against the total
success probability for every possible
[false mark](quadratic_line_differences.md).
This includes all adaptive paths. Every marginal
is uniform.

For \(x=np\le.325\), the clean odd floor increases
in \(p\) at rate at least \(.178n\) by the
[six-wise calculation](quadratic_line_bch.md).
For \(n\ge4\), \(0<A_n\le1\) and its derivative in
\(p\) is nonpositive. Differentiating the remaining
powers and using the count ceilings gives an upper
derivative below \(.0001n\) for the debit. The same
inequality follows by direct differentiation for the
initial debit and for the continuous count ceilings
at \(n<4\) using the implemented zero binomial.
Hence the worst endpoint is \(Wp=1.10\).

For exact prefixes, adding one point creates at most
\(n^2/6,n^4/120,n^3/8\) new sets of the respective
types. For the last bound choose a partner for the
new point and two more pairs of that difference.
The factor \(A_n\) decreases with \(n\) for \(n\ge4\).
The added debit is below \(.0001p\), also true by
differentiation for the continuous count ceilings
and the original debit. Each other miss factor is
at least \((1-p)^{n_i}\), so the gain exceeds the
linear contamination cost. This justifies binary
search along the balanced allocations. We make no
optimality claim over all address sets.

The following are the first crossings on those
balanced schedules, with scan caps from the
[23-answer schedule](quadratic_line_fourth.md)
also limited to \(2^{21}\).

| Bound | Slots | Floor one earlier | Floor at crossing |
| --- | ---: | ---: | ---: |
| Initial debit at upper density, clean at lower | 5,844,836 | .49999997136 | .50000002106 |
| Initial debit at lower density | 5,844,831 | .49999995859 | .50000000829 |
| Centered, count ceilings | 5,844,828 | .49999998636 | .50000003606 |
| Centered, exact prefixes | 5,844,828 | .49999999788 | .50000004758 |
| [Compressed energy](quadratic_line_energy.md), exact prefixes | 5,844,827 | .49999997619 | .50000002589 |

The last schedule uses 1,873,838, 1,873,837,
1,048,576, 524,288, 262,144 and 262,144 positions.
It costs two positions beyond the six-wise threshold
and eighteen beyond independent sampling. The six
million schedule has centered floor .50760433796
or .50760436962 with compressed energy. Its equal
per-query allowance is about .00033062 under the
actual adaptive law. The four full dyadic blocks
give .51850313870 before the energy refinement.

Generate each scan in Gray order. Toggling direction
\(v_2(j)\) advances to rank \(j>0\) in one word XOR.
Start any bisection interval by applying at most 21
columns to the intercept. Query the smaller half and
use the complementary parity when needed. On an
odd length-\(n\) block the remaining visits including
reconstruction total at most \(n\) by induction.
The first five blocks can be queried in full, the
last is assumed odd if needed. In the worst case
total visits including failed blocks fit the slot
count for each schedule checked.

Charge one \(D\)-bit intercept and the necessary
columns per scan, filling each seed once. The six
scans use 1,282,099,848 seed bytes, with 250,165,824
bytes for one resident block and two buffers. With
two reads and a write per XOR, allowing all 24 starts
from scratch, modeled generation traffic at the
threshold is 182.79 TB or 31.274 GB/s for 1 ms
per position. The earlier six-wise schedule cost
360.32 TB under its access model. Neither number
includes the missing arithmetic to acquire the flags.

Two [proof paths](quadratic_line_cubes.md) of
25.722–42.454 T4-days each, 75 reserve days and the
1 ms allowance leave 8.914–10.369 days per answer
or 3.031–3.525 seconds per position at threshold.
At six million this falls to 2.952–3.434 seconds
per position. The underlying timings and prime
density need validation. Direct testing on the
line still costs a projected 364,394–601,461
T4-years for half odds. Computing a whole affine
parity within the budget remains open.

## Replay

Run [the program](quadratic_line_affine_moments.py)
in the [one-thread environment](quadratic_line_supply.md).
All 41,208 prefix subsets agreed with the rank
formulas. The four toy flag sets gave 131,072
prefixes with 57,344 repeated-image cases, 46,240
successful recoveries from odd intervals and 224
exact moment checks. Assuming independent placement
changed 14 probabilities and importing the target
energy bound to these structured sets failed 12
times. For two marks on eight words the full affine
cube always has even parity, against \(255/512\)
under independent placement.

The M4 run used .47 CPU seconds, .54 wall seconds
and 59,441,152 bytes peak RSS. The independent
prime-researcher derived the cancellation, checked
the prefix formulas and reproduced both simple
crossings in .06 CPU seconds. The further compression
and its controls are recorded in the
[energy study](quadratic_line_energy.md). No GPU,
cloud, target powers or new predictor labels.
