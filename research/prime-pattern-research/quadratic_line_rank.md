# Individual ideal rows and the parity of their sum

## Protocol · 2026-12-18

Test whether the five-prime rows from the [ideal
calculation](quadratic_line_ideal.md) have private
screened inputs. In addition to the existing CRT
constraints exclude every other prime in the same
octave and class, at four roots each. Reuse the
degree-five lower and degree-four conditional
upper sieve. Require a strictly positive finite
margin on every row. Test the same conclusion
after grouping all conjugate choices by integer
norm. Try to transfer the rank to the actual
first query in the [screened tree](quadratic_line_stride.md),
including its upper capacity. At a fixed private
index use two consecutive windows with the same
odd step. Bound the chance of filling a window
to capacity by the degree-ten wheel on a dyadic
class. Bound occupation of the remote endpoint
by any of the rows using two simultaneous divisors.
Distinguish recovery of the vector of individual
parities from recovery of its single prescribed sum.

For a positive control try cancelling the sum of
all those rows directly by counting exact valuations
one in the new octave. Test fixed degree five,
orders zero through five and all squarefree subsets.
Check if every term lies below the norm cut.
Measure the impact on parity and the projection
after charging the extra screening and all repeats.
Require any purported signal to beat sieving the
same primes. Estimate the distinct effects of
unconditionally dropping the five-row term or
all degrees six and up on one random block. Include
the full finite CRT endpoints even in that estimate.

Check the logic on a complete short line with
\(k=12,14,16,18\) and both signs as in the
[finite supply](quadratic_line_supply.md) toy,
using new primes 79, 97, 113, 127 and 191 where
applicable, plus planted valuations zero, one and
two. Check joint roots by direct modular enumeration
and CRT and the XOR after index rotation. Include
an explicitly enumerated synthetic cyclic binary
matrix on periods 8 and 16 with every flag pattern
or a full specified set of rows. Test the rank
bound, private endpoints, capacity boundary and a
case where the scalar XOR is constant despite full
rank. Reject any lower bound on the fixed scalar
sum from vector rank alone. No new prime labels
for training, GPU or full powers.

### Pricing refinement before the census

Use the actual 455,472 class-15 primes first.
Then include class one in that octave, separately
checking both exceptional moduli before assigning
four roots. Bound the direct per-survivor rates
from the earlier outward-rounded endpoints by
explicitly multiplying the reciprocal of the new
wheel product. Use integer outward log bounds from
the linear and quadratic remainders. For finite
acceptance, combine the existing wheel product
bounds with the new product, then allow a
degree-11/10 Bonferroni error from the total mass,
all endpoint and primitive-gcd losses. Compare
the charge per drawn block and the new 50% test
count, including proof and replay, with no cost
credit for the rank identity. Recheck the first
query sizes on the new screened population. Retire
the extra wheel as a route to large improvements
if it fails even tenfold.

### Follow-up to the octave run

The measured upper wheel fractions 0.124235 and
0.121920 are both below one eighth. Compare the
four-block tree at the original 97% length with
the full lengths, charging a strike limit of 135
million on the former and 145 million on the latter.
For a direct full-length scan, recheck the risk
of obtaining fewer slots than the pessimistic
trial count by the same arbitrary-flag variance
bound. Compare with global independent replacement
sampling. Keep the global mean hypothesis common
and do not multiply it by the extra screening gain.
Record separate full-block prices and tail losses.

## Every row can be isolated

Use the original \(2^{26}\) wheel for the rank
test. Put \(P=455472,\ W=2^{26},\ R=2^{252}\).
The [five-prime construction](quadratic_line_ideal.md)
chooses five primes from class 15 in the next
octave and one of four roots at each. On one
of its arithmetic progressions require also that
**none** of the other \(P-5\) primes divide the
label. This makes any surviving index private
among those rows. With \(l,u,E_j,G\) as there,
subtract the additional loss
\[
 4(P-5)\left(\frac{u}{W}+\frac{1+E_4}{2^{117}}\right).
\]
Each new root gives a progression with step
coprime to the earlier wheel. The net private
fraction in each row is above 0.00063736.

### Keeping the first-query cap

Let \(B=\lfloor0.97\cdot2^{25}\rfloor\). Choose
a private \(x\) and a uniform independent odd \(s\)
modulo \(R\). Consider the length-\(B\) queries
starting at \(x\) and \(x+s\) with that same stride.
Their vector difference in characteristic two
contains only the two endpoints \(x,y=x+Bs\bmod R\).
We will ensure the far endpoint has no row and
both queries lie inside the permitted sizes.

For \(1\le i\le B\), the index \(x+is\bmod R\)
is uniform on a dyadic residue class of at least
\(2^{227}\) points. On this class the degree-ten
wheel upper bound is at most
\[
 \rho'=0.12652981+E_{10}/2^{227}<0.12653 .
\]
With \(C\) survivors in the first window,
Markov gives \(\Pr(C<2^{22})\ge
1-(1+(B-1)\rho')/2^{22}>0.01812845\).
This leaves one spare slot for the second
window. Occupancy of \(y\) in the rows requires
at least two of the new primes. Its probability
is bounded by \(16\binom P2(W^{-2}+2^{-227})
<0.00036852\) via CRT. An empty second list
would give the zero vector for free.

### Keeping the strike budget too

Return to \(x\) uniform among **all** lifts in
this row before the additional filters. The joint
probability of being private, fitting both lists
and avoiding a far hit exceeds 0.0000113196.
To impose the old 135 million strike budget,
use the following independent prime-researcher
argument. For \(L=B+1\) count all old wheel
strikes in the union of the windows, repeated
hits included. With a uniform unrestricted start
the [weighted variance bound](quadratic_line_stride.md)
gives
\[
 m_0=L(2.005+C_0/R),\qquad
 v_0=L(2.005+2.005^2+(C_0+C_0^2)/R)
\]
as upper bounds on the mean and variance, where
\(C_0=3957718\).

For fixed stride each product of two rank and
root indicators partitions the raw start range
at at most two wraps. On each piece it specifies
one CRT class or the empty set. Its modulus is
coprime to the row modulus. Counting the class
on a piece differs from length times density by
at most one for each starting law. The relative
length of that piece on the progression differs
from the full-range fraction by at most two
divided by the progression count. More sharply,
on a subinterval of length \(b\) the progression
count differs from \(b/q\) by at most one and
the full count from \(R/q\) by at most one.
With the extra period error \(1/R\), a bound
of \(9/2^{117}\) for all three pieces follows
also directly by counting a compatible intersection
as one class modulo \(qp\) or \(qpp'\) and
normalizing by the actual progression length.
These bounds include diagonal and incompatible
pairs. Thus the second moment about the original
mean increases by at most
\[
  9((LC_0)^2+2m_0 LC_0)/2^{117}<0.000001 .
\]
Choose the remaining three blocks with combined
strikes at most their mean by averaging. The
available first-block excess above its original
mean is over 4,483,327 strikes. The upper-tail
loss by the second moment is below 0.000009757.
The remaining joint probability exceeds
\(1.56\cdot10^{-6}\), so the required choices
exist for **every** row, including both budgets.

The two query vectors therefore differ just by
the chosen row's basis vector. Over the binary
field, the rank of the vector of first-query
answers restricted to these rows is exactly
\[
 4^5\binom{455472}5=167269822316495219352242405376.
\]
Merging every root choice at a fixed norm still
leaves rank \(\binom{455472}5>2^{87}\). This rules
out a smaller exact linear intermediate dimension
when the individual components must all be
recoverable. The argument requires every allowed
query. It gives no comparable lower bound for
the scalar XOR, approximate answers or expected
cost under random sampling.

## A cheap exact sum of the high-rank terms

At one screened label let \(r\) count primes in
this octave and class with valuation **exactly
one**. A squarefree product of these primes is
a unitary divisor. Every such product has fewer
than \(27P+1=12297745\) bits and lies below the
square-root cut. Each contributing divisor has
one root assignment by the two input gcds. Thus
the sum of all degree-\(j\) rows is \(\binom rj\)
at this label. At degree five the parity reads
just bits zero and two of \(r\), requiring both
one by the binomial theorem over \(\mathbb F_2\).
Over degrees zero through five use one for \(r=0\)
and \(\binom{r-1}{5}\bmod2\) otherwise. Over
**every** squarefree subset it is \([r=0]\),
since the count is \(2^r\). This sums a table of
\(5^P\) potential rows including all root choices.

Count \(r\) by ordinary sieving with one further
lift to exclude the \(p^2\) cases. That extra lift
is unnecessary when screening, since every strike
already proves compositeness. After the additional
ordinary sieve all positive-degree rows vanish
on survivors. Thus the exact aggregate has zero
incremental enrichment over the same wheel.

As another control, for a random first block the
probability of any label with at least \(j\) such
primes is at most
\[
 B\left(\frac{h^j}{j!}+\binom Pj 4^j/R\right),
 \qquad h=\sum_p 4/p.
\]
This uses the complete CRT main terms, one
endpoint per class and uniform marginal indices.
The upper bounds are 0.00064635 at degree five
and 0.000002032 at degree six. They bound errors
from omitting the five-prime term or the tail of
this specific squarefree sum in the first window.
They give no bound for omitted terms involving
other factors or for conditional queries chosen
in response to earlier answers.

## Next-octave measurements and prices

There are 455,836 primes in class one as well as
455,472 in class 15 between \(2^{26}\) and \(2^{27}\).
The [replay](quadratic_line_rank.py) checked \(A,D\)
by modular powers at all 911,308, with no divisors.
No other class is needed after both gcd filters.
The two classes supply 3,645,232 additional
forbidden residues. For each new prime round
\(2^{59}4/p\) down and up to integers. Summing
the lower bounds gives a lower log gain. For an
upper log gain multiply the upper mass by
\(W/(W-4)\), since
\(x\le-\log(1-x)\le x/(1-x)\). Exponentiate
with outward 112-bit ball arithmetic.

For an explicit finite supply bound write
\(g\) for the gain and \(m\) for 2.005 plus
the upper log gain. Substitute
\[
 l'=0.12651/g-m^{12}/12!,\qquad
 u'=0.12654/g+m^{11}/11!
\]
for the complete order-11 lower and order-10
upper fractions. The previous wheel product lies
between the quoted endpoints. Allow all original
large gcd losses again and use the [endpoint
charges](quadratic_line_window.md) with the new
root total. The wheel upper fraction uses only
the order-ten endpoint. The initial pilot applied
the larger combined lower-bound endpoint charge
to both sides, which lost the requested upper
rounding precision. The table uses separate
endpoint charges.

| Extra classes | Local gain | Finite accepted fraction | Tests for 50% | Projected T4-years |
|---|---:|---:|---:|---:|
| 15 | 1.01903379 | 0.1166727 to 0.124235 | 4,458,737 to 4,879,362 | 314,208 to 343,850 |
| 15 and 1 | 1.03844718 | 0.1144895 to 0.121920 | 4,375,383 to 4,788,144 | 308,334 to 337,421 |

The rates for the full octave are approximately
\(1.44763234\cdot10^{-7}\) to \(1.58419785\cdot10^{-7}\)
per screened candidate. These multiply the earlier
local estimates by the additional reciprocal product
once. For the **independent trial model** charge
the successful test among the trials, one additional
independent replay at [25.721604 days](quadratic_line_power.md)
per path, 75 days reserve and 1 ms per raw position
over \(2^{26}\). Uniform independent raw draws with
replacement have expected cost at most 41,821,687
proposals to obtain the pessimistic screened count.
A single affine window of \(2^{26}\) positions has
supply failure below \(8.58\cdot10^{-7}\) even at
that count by the arbitrary-flag variance bound.
Redraw a short block independently until supply
suffices. This costs under 1.000000859 expected
scans, less than 0.058 additional seconds at the
assumed per-slot price. The displayed rounded
years include the same value at this precision.
The independent rate model on a sufficiently
populated block, actual
global prime count, production sieve, retries and
throughput are unverified. The deeper ordinary
sieve improves the per-test rate about 3.84%.

For the **binary decision model** use the same
global 1.11 to 1.30 prime count per \(2^{26}\)
hypothesis as before. Only the survivor upper
bound, setup costs and strike probabilities change.
Repeat the [four-block calculation](quadratic_line_stride.md)
with \(m\) and the new number of root residues in
the strike bound and the stated upper fraction
in the capacity bound.

| Classes | Length | Strike cap | Conditional success floor |
|---|---:|---:|---:|
| 15 | 97% | 135 million | 0.52780269 |
| 15 | 100% | 145 million | 0.49961471 |
| Both | 97% | 135 million | 0.52827404 |
| Both | 100% | 145 million | 0.53120730 |

For class 15 alone this first bound misses 50%.
The two-group calculation below revises the bound.
With both classes and
full lengths, the strike loss is below 0.00000666,
the largest single capacity loss below 0.001344.
The 23 calls allow 10.33826 days each on average
including all parity work, after budgeting 1 ms
per raw slot, 75 days and the two proof paths.
The high-rank sum controls only small factors.
An affordable method to include the rest of the
prime bit is still missing.

## Verification

All 24 small binary ranks, 2,304 adjacent pairs
and 12 capacity cases agreed. For odd widths the
cyclic shifts of the indicator have full rank
since their polynomial is nonzero at one and the
period is a power of two. Yet every column has
scalar XOR one. There were 12 such cases.
For arbitrary width \(b\) the rank on a dyadic
period \(n\) is \(n-2^{v_2(b)}+1\), by taking the
gcd of the indicator polynomial with \((x+1)^n\).

The arithmetic checks included 1,458 planted
degree counts and 1,280 CRT roots. Among the
earlier 1,406 small survivors, 230 had a nonempty
exact-valuation list. The subset enumeration and
the aggregate agreed at all 16,872 rotated prefixes.
An independent prime-researcher audit used a
segmented odd sieve on intervals of width
\(2^{21}\) and scalar powers. It matched both
counts and all exceptional-prime checks. Integer
scale \(2^{80}\), two log terms and the remainder
\(x^3/(3(1-x))\) gave a joint gain of
1.0384471836406062. It reproduced the projected
years and 0.53120730477 at full length. Its cost
was 1.20 CPU seconds, 1.24 wall seconds and
21,479,424 bytes peak.

The first complete pricing run used 0.56 CPU seconds, 0.57 wall
seconds and 83,345,408 bytes peak on one low-priority
core. Two earlier passes used 1.13 CPU seconds.
Use the [one-core command](quadratic_line_supply.md)
with the filename for this replay. No target
powers, GPU, Colab or new prediction holdout.

### Recheck the failed full-length class-15 case

The 0.49961471 floor is sensitive to slack in
the accepted density. Test the independent
prime-researcher refinement using the old and
new wheels as separate groups. Use orders
\((10,9,8)\) for the old group on terms of
orders zero through two for the new group.
Verify domination on all small hit counts and
include the separate endpoint charges. Reprice
the full lengths if the ceiling improves. This
refinement changes no candidate or query.

With \(S,T\) old and new hits and
\(B_r(n)=\sum_{j=0}^r(-1)^j\binom nj\), use
\[
 B_{10}(S)-T B_9(S)+\binom T2 B_8(S).
\]
Every term is nonnegative for \(S>0\), while
at zero the sum is \(B_2(T)\), an upper bound.
This passed all 484 small pairs of hit counts.
Let \(L,U\) be the earlier bounds for the new
log gain, with \(L\) the lower bound on the
linear sum itself. Then the upper fraction is
\[
 0.12652981-L(0.12651-2.005^{10}/10!)
 +\frac{U^2}2(0.12654+2.005^9/9!)
 +\frac1R\sum_{j=0}^2\binom{C'}j E_{10-j},
\]
where \(C'\) counts new roots, \(E_i\) the old
order-\(i\) endpoint terms. The new first and
second symmetric sums enter with opposite signs.
The bound uses the lower first sum and upper
second sum, as well as a lower old order-nine
mean and upper old order-eight mean.

The finite upper fractions are below 0.12417268
and 0.12185903. At full lengths, the 23-query
success floors rise to **0.50452852** and
**0.53128616** respectively, including the
145 million strike limit. The independent check
used the looser rounded bounds 0.124173 and
0.121860 and obtained 0.50450606 and 0.53128493.
The refined replay used 0.55 CPU seconds, 0.58
wall seconds and 83,542,016 bytes peak. This
tightens the probability certificate without
changing the cost or solving parity acquisition.
