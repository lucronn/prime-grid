# How many additional sieve observations fit a deterministic bound?

## Protocol · December 20, 2026

The [exact-density calculation](prime_norm_window_wheel_quarticexactmass.md)
uses a full lcm through \(2^{21}\) to cover TF22.
For larger cutoffs use the support actually needed
by the periods \(p-1\) and include every prime
through 65,536. Retain \(W_0\) and an arbitrary
64-bit refining period. Uncapping the valuations
leaves a fixed core in the lower integral and
a product over distinct supported odd primes.
Verify a uniform sufficient product threshold
.0504 and the associated reciprocal sum bound
for primes up to \(2^{64}\).

Compare full histories at TF22, TF23, TF24 and
TF25. The agent's exploratory TF24 scan gave
156,981 odd bases before padding and an integral
near 1.7832 with a conservative auxiliary-period
charge. Verify this count by a separate sieve.
Check smaller instances by trial-prime factorization.
Report the largest passing depth on this grid,
including any failure. The target is a three-slot
ceiling below .50 under the same conditional model,
with no new claim about actual prime likelihoods.

After TF24 allow an adaptive sequence of extra prime
observations through TF61. One observation can read
all chosen offsets and rows at that prime. Each
answer must be a function of the exponent phase
modulo \(p-1\). Require a proof for each realized
transcript using a single fixed wheel on that path.
Try padding all primes through \(2^j\),
\(j=16,\ldots,21\). Bound the number of new odd
bases by the available bits and charge the smallest
missing primes first. Report the best guaranteed
number of additional probes per transcript and
distinguish sufficient budgets from rejection
of larger searches. Also test a per-prime-power
price that counts the cost of the actual bases.
Require upward and downward product controls near
the threshold and an independently checked lower
quota. Only deterministic integer tests, one
low-priority M4 thread, no GPU, cloud or new
labels. Target four CPU seconds.

### Refinement before the parent census

The independent census reports the first missing
odd base as 170,167 and 42,817 total extra bases
before the .0504 sufficient gate fails. This suggests
a further packing bound. Assign each new base to
the first query that adds it, after charging the
auxiliary period separately. No query can add four.
If \(t\) queries add three, the product of the
least \(3t\) missing primes must be below \(2^{60t}\).
Check this by exact product bit length and bound
the number of queries that can add three. Compare
the resulting transcript quota to the simple
padding guarantee. A second independent bound on
\(t\) counts the missing primes below \(2^{20}\),
since each triple must use at least one.

The initial run gave 17,036 probes with the exact
product. The agent proposed a stronger triple bound.
Clip the missing bases into the interval with endpoints
551,395 and 1,446,000 and check the product of
the first 25,665 clipped bases against \(2^{513300}\).
Verify clipping preserves the necessary product
inequality in each triple, with deliberately invalid
lower clip and reversed extremal choice as controls.
Test the load calculation on complete tiny adaptive
trees by comparing the actual leaf labels with full
residue classes of the periods visited on each path.
The clip is a post-census improvement.

## Result

Every TF24 history plus **17,130 arbitrarily chosen
extra primes below \(2^{61}\)** per realized path
has a conditional three-slot union ceiling of
**.49959315** under the field GRH and later
marginal model. Queries may depend on earlier
answers and inspect the entire translated panel
at each prime. Without additional probes the TF24
estimate is below .468782. These are upper bounds,
with no observed ranking lift. The price of testing
the primes is set to zero for this impossibility
test.

### A certificate from the observed prime bases

In the [large-sieve theorem](prime_norm_window_wheel_quarticexactmass.md)
replace its wheel by any \(V\) divisible by \(W_0\)
that contains all primes through 65,536 and has
no prime base above \(2^{64}\). Set
\[
 C_V=\prod_{\substack{q\mid V\\q>2}}\frac{q-2}{q-1}
\]
over primes. If \(C_V\ge .0504\), the sum of the
reciprocals \(1/(q-1)\) including two is at most
\(1-\log C_V<4\). This is all the inclusion bound
needs from the number of primes. The middle
large-sieve argument requires each prime factor
below its sieve limit and the same logarithmic
correction bound of 180. Both still hold. Neither
argument uses the size of the full \(V\).
Uncapping the valuations gives the old even sum
over \(d\le53488\), with every base present.

The earlier directed sum divided by an **upper**
bound on its normalizer gives an independent lower
bound of 34.1714 on this even sum before multiplying
by \(C_V\). Thus the benefit is at least
\(34.1714(.0504)=1.72223856\). With the same
.006 and .023 debits the multiplier is below
1,827,000, certified by a lower exponential
and lower log two. Three times this times
\(9.115\cdot10^{-8}\) gives .49959315.
In practice one can charge a transcript by the
actual product over newly encountered bases.
Each prime-power base is charged once, at its
first occurrence. Repeated exposure and further
powers on that base are free in this inequality.

### Prefix census

For each odd prime \(q<2^{24}\) find the first
prime \(p=1+2kq<2^{25}\), if any. This computes
the exact odd support for each \(p-1\) wheel in a
single census. Add missing primes through 65,536,
then allow any \(U\le2^{64}\) by multiplying the
lower bound by \(1-3/65536\). There are at most
three new bases above that threshold.

| History | Odd bases before padding | Padded | Product floor with \(U\) | Benefit floor | Three-slot estimate |
|---|---:|---:|---:|---:|---:|
| TF22 | 45,967 | 4 | .05757589 | 1.967449 | .390780 |
| TF23 | 84,660 | 0 | .05480995 | 1.872933 | .429517 |
| TF24 | 156,981 | 0 | .05225002 | 1.785456 | .468782 |
| TF25 | 290,602 | 0 | .04994933 | 1.706838 | .507123 |

The last column rounds up the floating evaluation
of this envelope. At TF25 even the unpadded product
before \(U\) is below .0504. The earlier independent
TF24 estimate used the weaker \(1-5/3832\) for \(U\).
Before \(U\) the product is .0522524192384167
and the first absent odd prime is 170,167. Four
smaller censuses matched direct factorization.

### Adaptive probes and the worst cost of their support

Fix the external randomness independently. Each
path of a decision tree specifies the actual primes
visited. Take the lcm of the early wheel, \(U\) and
all \(p-1\) for those primes. Any two exponents
agreeing modulo that lcm have the same starting
information. They choose the same next prime,
receive the same answer and therefore visit the
same path by induction. Conditioning on the path
is a mixture of full phase classes, with uniform
lifts on all unobserved digits as in the theorem.
Every output label on that path obeys the same
bound under the conditional rate assumption.
The count is for all distinct primes queried
on that path, aggregated across the selected
labels. Extra information about the unobserved
lifts needs separate control.

For a given number of new bases the least product
uses the smallest missing odd primes. With **42,817**
such primes it is at least .05040002447847.
Including the next prime gives an upper product
below .05039999833335. The last and next bases are
1,927,693 and 1,927,703. The bounds round in both
directions at \(10^{24}\). This is the capacity of
the sufficient product criterion in the worst
order, with no assertion about realizability of
that order by primes.

After padding through \(2^j\), \(U\) contributes
at most \(\lfloor63/j\rfloor\) new bases and
\(p-1\) at most \(\lfloor59/j\rfloor\), because
\(p-1\) is even and \(p<2^{61}\).
The simple quotas for \(j=16,\ldots,20\) are
14,271, 14,271, 14,265, 13,921 and 16,112.
Padding through \(2^{21}\) already exceeds the
worst-case base budget.

Assign each new base once after charging \(U\).
Every query contributes at most three because
\(170167^4>2^{64}\). Each triple includes a base
below \(2^{20}\), leaving at most 10,590 triples.
For \(t\) triples the product of the first \(3t\)
missing primes must be below \(2^{60t}\). The
bit lengths for \(t=8742,8743\) are 524,520
and 524,582. The geometric mean of the ordered
prefix is nondecreasing, so \(t\le8742\),
giving 17,036 queries.

For the agent's sharper bound put \(B=1446000\),
\(A=\lfloor2^{60}/B^2\rfloor=551395\) and
\(c(q)=\min(B,\max(A,q))\). In an actual triple,
if no base increases the clipped product is
already below \(2^{60}\). Otherwise one clipped
base equals \(A\) and the other two are at most
\(B\), giving at most \(AB^2\le2^{60}\).
Since \(c\) is increasing, 8,555 triples would
have clipped product at least the product of
the first 25,665 clipped missing primes. That
integer has 513,301 bits and exceeds \(2^{513300}\),
a contradiction. The preceding triple count passes
this necessary condition. Hence \(t\le8554\) and
\[
 3+2(17130)+8554=42817 .
\]
The lower and upper clips affect 1,268 and 2,554
of those 25,665 primes. Raising the lower clip
by one fails the per-triple inequality on the
integer control \((A-1,B,B)\). Taking the largest
available primes instead would incorrectly fail
the preceding count in the product test.

### Checks and price

The [replay](prime_norm_window_wheel_quarticsparsehistory.py)
agreed with the independent prime-researcher census,
both product thresholds and all three quota checks.
On 5,760 small adaptive inputs the period of each
realized path reproduced its full transcript.
Omitting the last query period changed all 5,760
transcripts under the prescribed shift.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticsparsehistory.py
~~~

The two M4 runs used 1.47 CPU and 1.52 wall seconds,
peak RSS 116,736,000 bytes. The initial independent
support estimate used .30 CPU seconds and the
packing checks .49 CPU seconds. No new GPU, cloud,
prime labels or proof launches. The [new field price](prime_norm_window_wheel_quarticlimb.md)
gives .500083251 at 290,324.77 projected years,
including builds, 40 maximum-length fallback slots
within the 2,181,282 reservations, concurrent M4
screening, independent proof and reserve. The
arithmetic change accounts for the improved clock.
The new support inequality contributes no direct
time saving. A different route to a large gain
would use information about actual prime outcomes
outside this high-prime product or reduce the work
per full power.
