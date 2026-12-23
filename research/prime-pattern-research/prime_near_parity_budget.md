# How many aggregate answers would suffice on the wrapped labels?

## Protocol · 2026-12-20

Work with the [wrapped near-square trials](prime_near_affine_trials.md),
their global lower prime fraction, zero prior exclusions,
arbitrary clustering and both T4 proof prices. The
observable is the parity of the total number of positive
primitive representations \(x^2+3y^2=N\) over a chosen
set of slots. The [pointwise identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
makes this exactly prime parity. Distinguish the number
of answers from the time to acquire them. Test three
hypotheses before further work on the arithmetic.

* In a comparison with hidden independent flags, a
  balanced parity descent should be optimal even among
  adaptive overlapping XOR queries with early proof
  attempts. Try a Walsh expansion on the all-even path,
  and transfer the bound to a fixed adversarial placement
  at or above the density floor by a tiny inflation of
  the Bernoulli probability. Test impossibility with
  19 parity replies and six proof attempts through TF47,
  or 18 arbitrary binary replies and ten attempts even
  through TF48. Price the corresponding complete sieve
  at the 6 µs wrapped rate. Spell out the scheduling
  assumptions needed for each comparison.
* For an attainable parity design, take four independent
  wrapped blocks of 13,000,000 raw slots at TF43. Cap
  their total survivors at \(C=7\cdot 2^{19}\), pad
  with zeros, shuffle uniformly and descend to seven
  guesses using 19 parity replies. Check every possible
  true density above the lower endpoint, including
  unexpectedly many primes. Require a floor above .50
  after all caps, randomization, execution and a
  positive reply-error allowance at both T4 prices.
  Compare 12,900,000 and 13,050,000 as sensitivity
  checks. Use the nominal .001 second per raw slot
  plus an extra .001 per padded slot for the permutation.
  Test a \(2^{12}\) times mean dispatch cap, with
  \(2^{16}\) as a timing control. Compare with the
  stronger yes/no question of whether any prime occurs
  in an interval. For that design use three blocks of
  15,000,000, cap each at \(2^{20}\) survivors chosen
  uniformly and allow six full proofs. Require enough
  money for one independent signed replay and the
  75-day reserve. Price a bounded number of erroneous
  prefix replies if feasible.
* Check the exact optimum by exhaustive decision trees
  on four and five positions with Bernoulli rates
  \(1/5,1/3,1/2\), arbitrary parity subsets and
  interleaved proofs. Enumerate all subsets on panels
  \((q,m)=(1,2),(2,2),(2,3),(3,1),(3,2),(4,1)\),
  compare the exact miss polynomial coefficient by
  coefficient and plant a failing fixed order. Test
  the moment inequality at every integer count through
  32 and every 1/32 point of the signed interval.
  Use exact rational integration and a separate
  numerical control. Check the difficulty with a
  tiny truth table having a correlated pair. Reject
  if any finite inequality fails or if the one-year
  cost omits screening or verification. No fitting,
  new candidate labels, GPU, cloud or dense tables.

### Structured split and bounded errors before the replay

Test a second, fixed matching rule from a prime-researcher.
Pair adjacent ranks and send exactly one member of each
pair to each child. Use the pair ID for the child rank.
At each visited level use a fresh random affine Boolean
function of this ID plus a bit of a random field
multiple of \(\beta^i\), for random \(\beta\) in the
field of size \(2^{22}\). Require at least two-thirds
success from every nonempty even node. Check all
marked sets on two to eight pairs using exact signed
bit histograms in the field of size sixteen. Include
a dependent four-set that defeats the affine part
alone. Verify an irreducible polynomial at degree 22
by Frobenius and gcd checks. Keep the full permutation
as a comparison. On the physical calculation charge
a complete scan at every visited node, including
the formation of the new order. Bound the mean by
the occupied and odd probabilities separately, and
check arbitrary density increases. For the prefix
OR control test 24, 28 and 32 answers against one,
two and three adversarial lies. Check the preceding
depth by the transcript volume bound. Use the exact
rounded weight recursion with a final list of six.

## Results

Nineteen *adaptive* parity answers and seven proof slots
suffice in the information model. The paired design gives
a **.50379322** lower bound with correct answers, the
uniform shuffle **.50494062**. Acquiring the answers is
the open arithmetic problem. These calculations give
time limits on that computation, with no observed
improvement in prime prediction.

### The optimal adaptive search for independent flags

Let the hidden positions have independent Bernoulli
flags of common rate \(0\le p\le1/2\), put \(r=1-2p\)
and allow \(q\) arbitrary binary linear queries and
\(m\) individual proof attempts, in any order. If
there are at least \(m2^q\) positions, optimum success is

\[
 U_{q,m}=1-(1-p)^m\prod_{i=0}^{q-1}
                      \frac{1+r^{m2^i}}2 .
\]

This is an upper bound on smaller populations too.
Fix all algorithmic coins. On a history of even answers
and failed proofs let \(H\) be the binary span of all
previous masks, including singleton failures. Write
\(D=\sum_{h\in H}r^{|h|}\). For a next mask \(T\), let
\(X=\sum_h r^{|T\oplus h|}\). Conditional odd probability
is \(g=(D-X)/(2D)\). This follows by expanding the
indicator of the homogeneous constraints as the average
of their Walsh characters, with \(0^0=1\).

In the odd subtree take the union \(A\) of all proof
attempts on paths where the proofs so far have failed.
Each successful attempt belongs to this union. There
are at most \(a=m2^{q-1}\) positions in it. Delete
\(A\) from the supports in both sums to get \(D_0,X_0\),
keeping multiplicities. Conditional probability of an
odd answer and any hit in \(A\) is

\[
 \frac{D-X-(1-p)^{|A|}(D_0-X_0)}{2D}.
\]

Here \(D_0-X_0\ge0\) by the same expansion on the
remaining positions, \(X\ge r^{|A|}X_0\), and
\(D_0\ge D\). Replacing \((1-p)^{|A|}\) by
\(r^{|A|}\) therefore bounds the expression by
\(c=(1-r^a)/2\). The even branch is another homogeneous
history. By induction the total is bounded by
\(\min(g,c)+(1-g)U_{q-1,m}\), maximized at \(g=c\).
This gives the formula. A singleton proof first has
success at most \(p\) since \(X\ge rD\). Its total is
at most \(p+(1-p)U_{q,m-1}\le U_{q,m}\), directly
from the product. With zero proof slots success is zero.
Without any parity queries the all-miss list avoids
marks with probability \((1-p)^{|A|}D_0/D\ge(1-p)^m\).

For equality, on \(m2^q\) positions query just the
left half, following it on odd and the right half on
even. Finish by testing the terminal \(m\). Once any
answer is odd, every subsequent node has odd count.
Failure is exactly the event that all disjoint left
siblings along the all-right path are even and its
terminal list is empty. Independence gives the product.

### Transfer to arbitrary fixed placements

For [this population](prime_near_affine_trials.md) of
\(R=2^{2040}\) labels assume a global prime fraction
at least \(\rho=3.6999/(332192808\log 2)\). Give
the complete public TF\(j\) survivor set for free.
Independently mark its members with probability
\[
 p=(1+10^{-12})\rho/(2.995/j-3\cdot10^{-18}).
\]
The [finite sieve bounds](prime_near_depth.py)
imply a mean at least \((1+10^{-12})\rho R\).
The probability of fewer than \(\lceil\rho R\rceil\)
marks is below \(2^{-1900}\) by the variance bound
and Chebyshev. Dividing the independent upper bound by
\(1-2^{-1900}\) thus bounds the conditional average
and some allowed fixed placement. This avoids assuming
that additional prime flags help a parity decoder.
For arbitrary binary answers the all-miss union alone
bounds success by \(1-(1-p)^{m2^q}\) before conditioning.

Even TF48 with 18 arbitrary answers and ten proofs
gives at most .49088704, as do 19 and five. Its
complete wrapped screen costs at least 27,346,552
seconds at the assumed rates, already exceeding
25,056,000 seconds after reserve. TF47 with 19 parity
answers and six proofs gives at most .49866121. At
TF48 that last upper bound is .50491337, inconclusive.
Completing TF47 before six proofs and a replay already
exceeds the year, with screening alone at least
13,958,657 seconds. These clock comparisons concern
a common prior complete screen at the specified prices.
They do not bound arbitrary arithmetic side information
or staggered partial screens.

### Attaining the guarantee without independent prime labels

Use four independent uniform starts and uniform odd
steps, \(n=13000000\) raw positions each, with all
[wrapped TF43 checks](prime_near_affine_trials.md).
Allow overlap, charging repetitions. Count the actual
prime slots \(Y\) in one block and write \(z=EY\).
Then \(z\ge z_0=n\rho=.2088900009\ldots\) and
\(E[Y(Y-1)]\le z^2\) for every fixed placement, by
the [pair inclusion lemma](quadratic_line_stride.md).
For \(-1\le u\le1\), put \(v=1-u\). The geometric
sum and Taylor's theorem with second derivative
bounded above by \(Y(Y-1)\) give
\[
  1-zv\le E u^Y\le Q(zv),\qquad Q(x)=1-x+x^2/2.
\]
Since \(1-x+Q(x)=(x-2)^2/2\), this also bounds
the absolute value by \(Q(zv)\). For \(z\le1/2\),
\(Q(zv)\le Q(z_0v)\). The other regime is treated below.

Pad all survivors to \(C=7\cdot2^{19}\) with known
zeros, debiting any overflow separately. Under a uniform
permutation and conditional on \(t\) marked slots,
the miss probability is the coefficient of \(x^t\) in
\[
 \frac{(1+x)^C-(1-x)^C}
      {2^{19}((1+x)^7-(1-x)^7)}
\]
divided by \(\binom Ct\). Indeed the empty terminal
contributes one, and multiplying the even-count
polynomials of the left siblings gives this telescoping
quotient. Odd coefficients vanish. On multiplying
back, keep only the positive leading denominator
term in degree \(t+1\) for even \(t\). The miss
probability is at most \((C-t)/(C(t+1))\), hence at
most \(\int_{-1}^1 u^t\,du/2\) for both parities.
Independence across blocks bounds the unconditional
miss before debits by \(\int_0^2 Q(z_0v)^4\,dv/2\).
The gross success floor is **.50984817557**.

For a simpler order, pair adjacent ranks at each
visited level. Send one member left and the other
right, with child rank equal to pair ID \(i\).
Use fresh orientation bits
\[
 e_i=\delta\oplus\langle c,i\rangle\oplus
                      \ell(\alpha\beta^i).
\]
Here \(\delta\) is one random bit, \(c\) a random
21-bit vector, and \(\alpha,\beta\) independent
uniform elements modulo \(X^{22}+X+1\) over the
binary field. Take the low coefficient for \(\ell\)
and \(0^0=1\). This uses 66 fresh bits per level.

A nonempty even node succeeds with probability at
least \(2/3\). If a pair has both members marked the
right child cannot be empty. Otherwise all \(t\)
marked pair IDs are distinct. The affine part makes
any three orientations independent since any three
distinct augmented binary vectors \((1,i)\) are
independent. With two marks, odd left has probability
\(1/2\) and empty right \(1/4\). With at least four
marks the empty-right probability is at most \(1/8\).
The nonzero polynomial \(\sum_{i\ {\rm marked}}X^i\)
has degree below \(2^{21}\), hence vanishes at fewer
than half the field elements. Otherwise the bit from
\(\alpha\) makes left parity fair. Thus odd left
has probability at least twice empty right. With
certain success on odd and inductive success at least
\(2/3\) on nonempty even, the claim follows.

Write \(T\) for the four-block sum. The paired floor
for \(z\le1/2\) is
\[
 \frac{2\Pr(T>0)+\Pr(T\ {\rm odd})}{3}
 \ \ge\ \frac{2(1-Q(z_0)^4)+(1-Q(2z_0)^4)/2}{3}
 =.50870077102\ldots .
\]
For \(z\ge1/2\), Cauchy gives
\(\Pr(Y>0)\ge z/(1+z)\ge1/3\). Both designs then
succeed with probability at least
\((2/3)(1-(2/3)^4)=.534979\ldots\) before debits.

### Costs, sensitivity and the stronger OR comparison

Total survivors have variance at most their mean,
bounded by \(\mu=4n(2.999/43+3\cdot10^{-18})\).
Cantelli charges \(\mu/(\mu+(C-\mu)^2)=.001928988\)
for overflow. Charge four dispatch aborts at \(2^{-12}\)
each by Markov, \(2^{-70}\) for random-key ties and
.002002 for execution. After these charges the paired
floor still exceeds .50 with an additional .00019
unconditional error per question on the ideal path,
by a union bound. The corresponding net floors before
reply errors at \(n=12900000,13000000,13050000\) are
.502809, .503793 and .502614 respectively.

Use the [wrapped CPU prices](prime_near_affine_trials.md)
including 10 ns per odd, 6 µs per active prime,
.25 µs per proposal, 1,060 seconds per block and
.0010003 second per raw slot. Cap each block at
171,328,213,451 proposals. Pay for four pairs of
2,040-bit words, a 128-bit key for every padded slot,
the split seeds, and .003 second per padded position
for ordering and scans. Visited node sizes sum to
less than \(2C\). Store 32-bit ranks and two 24-byte
ordering buffers within the earlier 4 GiB CPU allowance.
The arithmetic reader must price its own storage.
The modeled fixed CPU bill is **4,119,101.24 seconds**.
On one T4 charge seven full primaries and one independent
signed replay, each with 332,198,947 square equivalents
at .0066899224 seconds and respectively 332,200,996
and 332,211,232 linear operations at zero or 1 ms.
Allow two seconds per handoff including CPU service.
After 75 reserve days this leaves **3,157,801.35 or
500,183.14 seconds** for all 19 answers, including
acquisition, validation, extra storage and retries.
That averages **166,200 or 26,325 seconds per answer**.
At the former \(2^{16}\) dispatch multiplier the 1 ms
case misses the deadline by 2,069,740 seconds.

For comparison, prefix OR reveals whether the first
prime lies before a cut, conditional on a nonempty list.
Use three independent 15-million blocks thinned uniformly
to \(2^{20}\) slots each. The [expected truncation
debit](prime_near_affine_trials.md), dispatch, ties and
execution give a **.50801705** floor. For this monotone
event one may fix a subset at the minimum density.
To allow \(e\) erroneous answers, assign each still
possible first position with \(b\) lies remaining
weight \(V(r,b)=\sum_{j=0}^b\binom rj\) at \(r\)
remaining questions, zero when \(b<0\). Child weights
sum to the current \(W_r\). Sweep a prefix until the
signed difference changes sign. Each step changes it
by at most \(2A_r\), \(A_r=\max_{0\le b\le e}\binom{r-1}b\).
The closer cut gives
\[
 W_{r-1}\le\lfloor(W_r+A_r)/2\rfloor .
\]
Start at \(W_d=3\cdot2^{20}V(d,e)\). Equal-budget
runs need only \(d+1\) intervals. The rounded bound
ends at six guesses for \(d=19,24,28,32\) with
\(e=0,1,2,3\). One fewer question fails the necessary
transcript count \(3\cdot2^{20}V(d-1,e)\le6\cdot2^{d-1}\)
for guaranteed list recovery. With 32 replies, six
primaries, one replay, extra scans and 7,200 seconds
of tracking, average remaining seconds per answer
are 199,155 or 126,485. OR is a stronger hypothetical
operation with no known cheap implementation here.

### Checks

The [replay](prime_near_parity_budget.py) matched 24
optimal decision trees, 70 polynomial coefficients
on 135,696 subsets, 4,912 shifted orientation cases
and 2,145 signed moment tests. The integral was computed
as a rational number and checked by midpoint quadrature.
A fixed order missed 4,252 nonempty sets. With four
singleton states and the empty state equally likely,
two parity answers and a guess achieve .8, above the
independent optimum \(353/625\) at the same marginals.

One prime-researcher checked 32,160 Walsh cases in
67 subspaces on four bits, including 566 equalities.
Dropping the no-hit factor failed 9,392 cases. A second
checked 4,350 nonempty masks on 8-to-1 and 12-to-3
paired descents, minimum \(11/16\), with all odd
sets succeeding. With 16 slots, one guess and marks
at 0, 4, 8 and 12, affine orientation alone gave
\(5/8\), below the required \(2/3\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_parity_budget.py
~~~

One low-priority M4 run took .42 CPU and .56 wall
seconds, peak RSS 59,621,376 bytes. Auxiliary checks
untimed. No prize-size tests, GPU or cloud use.
The real prime density and sustained costs remain
unverified.
