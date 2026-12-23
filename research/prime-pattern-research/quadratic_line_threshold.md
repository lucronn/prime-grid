# Nonlinear thresholds on the random offset

## Protocol · 2026-12-18

Use the [two-axis sieve](quadratic_line_rectangle.md)
for the original pre-sieved line and its common
uniform offset. At each of 23 adaptive questions
allow a threshold of a real score of rank \(r\)
as a matrix of low versus high offset words. Charge
the full error from replacing a threshold. Each
leaf selects a slot fixed by the transcript, the
nonconstant coefficients and the relative offsets.
No prime-density assumption.

* For a score globally in \([-1,1]\), smooth its
  positive step on \(x=\cos\theta\) with a normalized
  even power of the Dirichlet sum. Bound leakage
  for \(|x|\ge\gamma\) by .0005 per answer. Prove
  the result also when small margins can occur away
  from a reached branch and charge the probability
  that any encountered margin is too small. Compare
  with the bounded polynomial from majority voting.
  Try \(\gamma=.1,.01,.001,.0001\), and test
  rank \(2^{67}\) at .01. Price the complete
  polynomial expansion and control the sum of
  nuclear norms of all leaf weights. No unbounded
  extrapolation of a branch polynomial is allowed.
* Without a margin, bound the number of distinguishable
  threshold rows at error .0005 under the current
  uniform column measure. Construct a deterministic
  simulation on the current communication rectangle.
  Account for path selection, ties, previous mistakes
  and the total number of transcripts. Try to rule
  out rank 10,000, including arbitrarily precise scores.
  For a shared row embedding also test the choice
  of an argmax of up to \(2^{23}\) arbitrary column
  scores and a whole adaptive tree on the same row
  features. Bound the output packing directly.
* Check the polynomial against explicit convolution
  on short grids, repeated powers, rank and range.
  Check the growth of row patterns, ties and packing
  by direct enumeration on small binary feature spaces.
  Compare the adaptive simulation to exact outputs
  and individual mistakes. Require failures for
  unbounded scores and for ignoring the conditioned
  column set. Use all flags of a two-bit output and
  seeded controls with seed 20261218. One low-priority
  CPU thread. No fresh predictor labels, full target
  words, GPU or Colab.

A certified probability bound below .50 retires
only the stated classes of joint selectors. The
uncharged common-offset arithmetic, high-rank
operations and candidate acquisition remain part
of the [one-year price](quadratic_line_affine_moments.md).

### Refinement before the replay

Adapt the [banded frequency argument](quadratic_choice_selector.md)
to this full rectangular line with \(b=6500000\)
omitted bits and sieve level \(2^{17550000}\).
Use the logarithmic lower bound for the sieve
normalization, checked separately by summing one-
and two-prime contributions. Allow \(12999872\)
bits of communication or combined log rank over
the whole tree. Check the crossover for each
score model using this cap and compare the older
5,399,976-bit allowance. Test the prime-researcher's
weighted unit-edge packing argument on arbitrary
subclasses of a three-bit cube with repeated words.
For shared embeddings use simultaneous sampling
of columns and the linear sign growth bound. Count
all pairwise comparisons for an argmax. Verify the
norm estimate on miniature odd denominators, with
a nonunit axis step as a negative control.

## A banded sieve on the full offset

Use the [rectangle construction](quadratic_line_rectangle.md)
on the original \(2^{83388608}\) indices. Condition on the
directions, relative offsets and any independent coins.
The remaining common random offset is uniform on a product
of \(a=41694290\) low bits and \(41694318\) high bits.
A fixed slot is an XOR translation, acting separately on
rows and columns. At every leaf the selected slot must
be determined by the transcript and the conditioned data.
The probability bounds below allow arbitrary local work.

Use the positive Selberg square \(S\) on split primes
above \(2^b\) excluding the divisors of \(A\), with
\(b=6500000,\ w=17550000\) and \(Y=2^w\).
It majorizes primes. Its constant CRT coefficient is
\(\mu=1/G\), where \(G\) sums the multiplicative weights
\(g(q)=2/(q-2)\) on supported squarefree integers through
\(Y\). As in the [banded proof](quadratic_choice_selector.md),
a reduced nonconstant rational frequency of denominator
\(d\) satisfies
\[
 |c_{u/d}|\le \mu\,3^{\omega(d)}g(d)\le\mu d^{-1+3/b},
 \qquad 2^b<d\le 2^{2w}.
\]
Indeed each prime of the conductor can occur on either
side or both, and the common part outside the conductor
sums to at most \(G\).

Equip both axes with uniform probability measure. Up to
denominator \(Q\), the frequency lists on both axes are
\(Q^{-2}\)-separated as the column step \(2^a\) preserves
odd denominators. Apply the [additive large sieve](selector_sieve.md)
on both sides to bound each band by
\((1+Q^2/2^a)\max|c_{u/d}|\) in operator norm.
Up to \(2^{a/2}\) this costs at most \(2^{4-b}\mu\).
Above that point the band \(2^j<d\le2^{j+1}\)
costs at most \(2^{3+j-a+3j/b}\mu\).
Even at \(j=2w\) the exponent plus 26 is below
\(-b\), with fewer than \(2^{26}\) bands. Thus
\[
                 \|S-\mu\|_{\rm op}<2^{5-b}\mu .
\]

For a two-party protocol of at most \(C=12999872\)
bits, the transcript indicators are rank-one rectangles
and their nuclear norms sum to at most \(2^{C/2}\)
by Cauchy. Also allow up to 23 soft binary answers
with both branch weights in \([0,1]\) summing to one
and of real rank at most \(2^t\) at each node.
The product \(H\) along a leaf has rank at most
\(2^{23t}\) and \(\mathbb E H^2\le\mathbb E H\).
The leaf weights sum to one, so their nuclear norms
sum to at most \(2^{23(t+1)/2}\). Require
\(23(t+1)\le C\). Full-rectangle extensions are
needed for these rank estimates. Translate the sieve
separately on the two axes for each fixed output.
Operator/nuclear duality bounds the prime probability
in either model by
\[
                  (1+2^{-59})/G .
\]

### Two checks on the normalization

The [log-weighted delay inequality](quadratic_choice_selector.md)
applies with \(u=w/(b+2001/\log2)>2.69\).
Through 2.69 its comparison solution gives, for
\(z=.69\),
\[
 G\ge 1+\log(2.69)+\int_0^z\frac{\log(1+x)}{2+x}\,dx
 \ge 1+\log(2.69)+z^2/4-z^3/6+z^4/32>2.06085 .
\]
Use \((x-x^2/2)(1/2-x/4)\) inside the integral.
Keeping five positive terms of the atanh series for
the logarithm already gives a prime ceiling .48537.

Independently keep only one and two primes in \(G\)
with weights \(2/q\). For \(b\le l<r\le w\), the
[split-prime partial summation](quadratic_line_triple_sum.md)
bounds their single-prime mass on \((2^l,2^r]\)
below by \(\log(r/l)-\delta\), \(\delta=2^{-24}\).
Indeed with \(s=b\log2\) the error is at most
\((1/s+2/s^2)/40\), and omitting the divisors of
\(A\) costs below \(2^{-100}\). For ordered pairs
partition the first-prime log interval \([b,w-b]\)
into 64 equal pieces. For a piece \((l,r]\) use
partners in \((b,w-r]\), skipping the empty last
interval. Every product fits. Subtract \(2^{-100}\)
for the diagonal by summing \(4/q^2\) over all
integers above \(2^b\), then divide by two.
The finite sum gives \(G>2.07484377\) and a prime
probability **below .481965**. Adding .0115 for
all simulation errors still gives **below .493465**.
These are upper bounds without a prime-density premise.

## Smoothing a bounded score

For a real score matrix \(F\) of rank \(r\) with
\(|F|\le1\) everywhere, put \(x=\cos\theta\) and
convolve the step \([\cos\theta>0]\) on the circle
with the normalized kernel
\[
             \left|m^{-1}\sum_{j=0}^{m-1}e^{iju}\right|^{2k}.
\]
The result is even in the angle, hence a polynomial
in \(x\) of degree \(d=k(m-1)\), valued in \([0,1]\).
At \(|x|\ge\gamma\) the angular gap is at least
\(\gamma\). Before normalization the kernel is at
least \((23/24)^{2k}\) on \(|u|\le1/m\) by the
sine Taylor bound and at most \((\pi/(m|u|))^{2k}\)
for \(0<|u|\le\pi\). Integrating both tails gives
leakage at most
\[
 \frac{m\gamma}{2k-1}
       \left(\frac{24\pi}{23m\gamma}\right)^{2k}.
\]
Choose leakage at most \(\epsilon=.0005\). Couple
the soft answers to the true path through the first
disagreement. Add \(23\epsilon\) and the probability
of **any encountered** gap below \(\gamma\).
Small margins away from that path are harmless if
the global score range holds. Hence the bound is
.493465 plus this additional probability.

Expanding in the separated row features gives real
rank at most \(\binom{r+d}d\) for both outcomes,
including constants. Use the upper log estimate
\(r\log_2(1+d/r)+d\log_2(1+r/d)\).
As a control, majority on independent coins of
bias \((1+x)/2\) uses the next odd degree at least
\(2\log(2000)/\gamma^2\) by Hoeffding. The table
lists sufficient exponents \(j\) for rank \(r\le2^j\)
at \(t=565210\), and the kernel comparison using
the older 5,399,976-bit cap. All kernels used \(k=5\)
from the search through 24.

| Margin | \(m\) | Degree | Banded \(j\) | Majority \(j\) | Older kernel \(j\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .1 | 69 | 340 | 1,669 | 380 | 697 |
| .01 | 683 | 3,410 | 176 | 19 | 79 |
| .001 | 6,822 | 34,105 | 30 | 15 | 20 |
| .0001 | 68,215 | 341,070 | 17 | 15 | 15 |

In particular the .01 test covers rank \(2^{67}\).
A literal expansion at that rank and degree would
have at least \((2^{67}/3410)^{3410}>2^{187550}\)
monomials before cancellation. The simulation bounds
grant its cost for free.

## Arbitrary precision without a margin

For each test restrict the threshold rows to the
columns of the **current simulated transcript**.
Their VC dimension \(d\) is at most the real rank
of the score by homogeneous halfspaces. Fixed strict
or weak ties are allowed. Include an added affine
bias in the dimension. Take a maximal family of
\(M\) rows at pairwise disagreement above
\(\epsilon=.0005\) under these uniform columns.
The following packing bound suffices.
\[
                     M\le e(d+1)(2e/\epsilon)^d .
\]
For \(d=0\) use one row. Otherwise sample
\(n=\lceil2(d+1)/\epsilon\rceil\) columns with
replacement. Weight each distinct pattern by
multiplicity. Join patterns differing in one bit
with weight the smaller multiplicity. Total edge
weight is at most \(dM\). To see this first take
unit weights and split on one coordinate. The
union of projected classes has dimension at most
\(d\), the intersection at most \(d-1\). The
edges within halves are bounded by the edges of
these two classes combined, and the crossing edges
by the intersection size. Induction proves the
claim. Sum over positive integer weight levels
to get the weighted result.

By exchangeability the expected last-coordinate
edge weight is at most \(dM/n\). Fixing the first
\(n-1\) sampled columns, a class of size \(s\)
splits into \(h,s-h\) in the last column. Its
contribution is at least \(h(s-h)/s\), of expectation
at least \((s-1)\epsilon/2\) by separation. Thus
\(M\le(d+1)\mathbb E[\#\text{ patterns on }n-1
\text{ columns}]\). The Sauer bound
\((e(n-1)/d)^d\) yields the displayed estimate.

Alice sends the index of a covering representative
and Bob returns its bit. The inputs remain uniform
independent on each resulting rectangle. For each
simulated node the conditional error is at most
\(\epsilon\). A first divergence is a subset of these
mistakes, so a union bound works without conditioning
on all earlier answers having been correct.
With \(t\) bits per index and one return bit this
covers rank **42,151** for all 23 questions.

### Shared row features

When all tests use the same row embedding, pack the
output rows directly at error .0115. There are
\(H=2^{23}-1\) possible nodes, or
\(H=\binom{2^{23}}2\) comparisons for an argmax
of up to \(2^{23}\) scores with fixed tie priority.
For \(t=C-23\), if \(2^t+1\) output rows were
separated, sampling
\(n=\lceil(2(t+1)\cdot.694+1)/.0115\rceil\)
columns would distinguish them all with positive
probability by the union bound. On these columns
the pattern count is at most \((eHn/d)^d\) by
the sign growth bound. For ties on finite tables
one can perturb the individual hyperplanes by
tiny fixed offsets toward their designated sign.
The affine arrangement in the row space gives
the same bound. For \(d\log_2(eHn/d)<t\) this
is a contradiction. Alice can send the representative
in \(t\) bits and Bob can return the chosen slot in 23.

| Communication cap | Separate thresholds | Shared tree | Shared argmax |
| ---: | ---: | ---: | ---: |
| 5,399,976 | 17,508 | 147,742 | 91,143 |
| 12,999,872 | 42,151 | 355,675 | 219,419 |

## Replay and scope

Run [the program](quadratic_line_threshold.py) with the
[one-core command](quadratic_line_supply.md). The
replay covered 40,960 kernel values, 2,050 margins,
18 rank checks and five failures on unbounded inputs.
All twelve unit frames passed, while eight nonunit
frames broke the estimate. The growth checks covered
255 classes with 49 tight and 2,040 weighted edge
examples. On 24,576 adaptive inputs with 24,899
individual ties, the simulated path changed 3,044
times. Reusing an initial cover after a cut failed
the conditional error test in 455 cases. The final
M4 run took .56 CPU seconds, .59 wall seconds and
73,105,408 bytes peak RSS. The earlier run took
.55 CPU seconds. A prime-researcher independently
checked the band and packing inequalities.

These bounds address selection on the original
common offset. [Arbitrary comparisons](quadratic_line_compare.md)
admit a separate simulation. Full-word joint
operations such as the parity of a bitwise AND
can exceed these communication ranks at modest
local cost. The [affine search](quadratic_line_affine_moments.md)
still needs an acquisition method within 8.914–10.369
days per answer including its share of setup.
