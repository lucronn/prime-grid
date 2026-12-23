# Which deterministic sieve histories are covered?

## Protocol · December 20, 2026

The [random-lift bound](prime_norm_window_wheel_quarticentropy.md)
leaves the physical origin unresolved. Instead let
the ranker use **any** nonempty event on the complete
common exponent residues required for sieving through
a cutoff \(B\). The chosen event may be a single
realized phase. Keep only the earlier GRH and
conditional marginal model. Check whether the
information actually visible to these higher
marginals is small, without assuming density
of the event or a random original strip.

For \(W_0=\operatorname{lcm}_{3\le p<2^{17}}(p-1)\)
track the first prime \(p\) for which a new base
\(q\) occurs in
\(\operatorname{ord}_p(-2)/\gcd(W_0,\operatorname{ord}_p(-2))\).
Record also the looser support using \(p-1\).
Reproduce the TF18 and TF19 support counts 1,862
and 5,272. Independently verify the prime-power
criterion with small complete orbits, and at the
physical boundary by both orders and progressions.

At TF18, 19, 20, 21 and 22 report the worst charge
for revealing all touched coordinates, including
arbitrary functions of the full shift across all
633 rows, offsets, prior labels and subintervals.
Use the probability under the unit law of touching
one or more of these bases. Find the first new
base whose addition takes this **particular upper
estimate** above the three-attempt .50 gate.
Do not infer a positive effect at a failed gate.
Confirm a passing and failing boundary by rational
intervals or directed integer estimates. Investigate
whether the distribution of the original observed
phase needs to be modeled for this claim.

Hold the TF17 nominal rate and the proof costs
fixed. No actual high-prime ranking credit. Target
three additional CPU seconds on a low-priority M4
thread. No GPU, cloud, full powers or new labels.

### Additional test after the first support result

The first support-only crossing is 1,936,547.
Below it, can a complete deterministic history
be combined with another conditional selection on
the remaining TF61 digits? Keep the same horizon
and nominal rate. Use the certified squared exposure
sum from the [digit calculation](prime_norm_window_wheel_quarticentropy.md),
removing each fully charged coordinate. At TF18,
TF19 and TF20 determine which additional budgets
from 128, 256, 512, 1024, 2048, 4096, 8192,
16384 and 32768 bits still force the three-proposal
estimate below .50. Bound a selection distribution
by its relative entropy on the uncharged digits
only. Verify the threshold comparisons with integer
arithmetic. Use no new labels.

## Result

For **every** realized history through TF20, even
one fixed assignment of every needed exponent
residue, the conditional three-slot ceiling is below
**.452158**. An additional 4,096 bits of relative
entropy on the other coordinates leave it below
**.493597**. The full period through TF20 adds at
least 183,094 bits to the TF17 wheel, well beyond
the earlier 16,384-bit unrestricted event budget.
Only the information visible to higher-prime
marginals is charged. These are upper bounds on
the same model, with no measured prime enrichment.

### Deterministic observation

Use the [notation and hypotheses of the digit proof](prime_norm_window_wheel_quarticentropy.md).
The observations through \(B\) use a divisor of
the joint period
\[
 T=\operatorname{lcm}_{p\le B,\ p>2}
       \frac{\operatorname{ord}_p(-2)}
       {\gcd(\operatorname{ord}_p(-2),W)}
\]
in the common lift \(j\). Parity is already fixed.
Conditioning on \(j\bmod T\) at a specified value
leaves a uniform projection on one class modulo
\(\gcd(T,r)\) in \(j\bmod r\) for any \(r\mid M/W\).
Its total variation from uniform is
\(1-1/\gcd(T,r)\). Conditioning on any nonempty
set of possible observations mixes these classes.
Hence a projection can change only when a prime
divides both \(T\) and \(r\).

Let \(\mathcal H_B\) include all bases of \(T\)
when \(W=W_0\). Enlarging the wheel can only remove
bases. In the uniform unit calculation, seeing any
base in \(\mathcal H_B\) has probability at most
\[
 \delta_B=1-\prod_{q\in\mathcal H_B}
 \left(1-\frac1{q^{\nu_q(W_0)}(q-1)}\right).
\]
This uses independence of valuations of the unit,
without requiring independence of the actual
sieve primes. The projection loss in the good-prime
sum is thus at most \(2.512\delta_B\) plus the
previous negligible error. The resulting upper
estimate for three attempts is
\[
 Z(t)=3(9.115\cdot10^{-8})\,
   \frac{117000000}{17\log 2}\exp(-2.2144+2.512t),
 \qquad t=\delta_B .
\]
The theorem concerns conditional marginals formed
by averaging the unreported lift digits uniformly.
The observed phase can be specified explicitly,
including the current origin, without assigning
a probability distribution to that observation.
Fixing all the **unreported** TF61 digits as well
would change the assertion. The deduction for prime
probabilities uses the same additional modeling
assumptions as the earlier calculation.

### Exact support

For a new base \(q\), set \(Q=q^{1+\nu_q(W_0)}\).
Try primes \(p=1+kQ\) in order and let \(k'\)
be the part of \(k\) coprime to \(q\). The first
exposure is the first such prime satisfying
\[
 (-2)^{k' Q/q}\ne1\bmod p.
\]
The exponent in this test removes one more power
of \(q\) from \(p-1\) than occurs in \(k\). Thus the
test checks that the order really needs \(Q\).
Scanning \(p-1\) alone exposes 193 at 148,997
instead of 1,117,471 and seven at 168,071 instead
of 268,913. It exposes 19 at 3,648,989 although
the order never needs that new power through TF22.

| Cutoff | Exposed bases | Lower bound on new log₂ period | \(\delta_B\) | \(Z(\delta_B)\) |
|---|---:|---:|---:|---:|
| TF18 | 1,862 | 27,424 | .06192930 | .346457 |
| TF19 | 5,272 | 80,829 | .11941842 | .400283 |
| TF20 | 11,406 | 183,094 | .16792887 | .452157 |
| TF21 | 22,834 | 384,703 | .21277389 | .506073 |
| TF22 | 43,725 | 773,858 | .25242129 | .559070 |

The third column adds \(\lfloor\log_2 q\rfloor\)
once per base at \(W_0\). In both the exact and
the \(p-1\) versions the first crossing is the
21,163rd base, 968,273 at **1,936,547**. The
envelope rises from .499999114921 to .500000142310.
The [replay](prime_norm_window_wheel_quarticprefixlaw.py)
rounds both ways in the product at scale \(10^{24}\).
For the passing side it uses a lower log two and
a lower exponential at \(2.2144-2.512t\). For
the failing side it adds \(10^{-14}\) to the log
and bounds the exponential tail starting at term
65 by a geometric series of ratio \(x/66\).
An independent odd sieve traversed every trial
prime through the crossing and tested powers
removed from twice the order of four. Both complete
first-occurrence maps agreed. Five smaller wheels
matched direct orbits and 3,717 individual-phase
histograms matched the exact projection distance.

### Combining a known prefix and additional selection

Even if the distribution on all touched coordinates
is arbitrary, when \(R\) sees none of them the only
relevant law is the **marginal** on the untouched
coordinates. If that marginal has at most \(k\)
bits of relative entropy from uniform, the same
monotonicity argument and digit telescope give
\[
 t=\delta_B+(1-\delta_B)
 \min(1,\sqrt{k(\log 2)V_B/2}).
\]
Here \(V_B\) is the squared digit sum on bases
outside \(\mathcal H_B\). Start with the upper
bound \(8.552425\cdot10^{-6}\) on the infinite
series and subtract the corresponding infinite
sums on the charged bases rounded down. This
removes each paid coordinate once. Use the upper
and lower integer square roots in the replay.

| Known history | \(V_B\) upper | Largest passing bits on grid | Ceiling | Ceiling at twice the bits |
|---|---:|---:|---:|---:|
| TF18 | .000004561 | 8,192 | .453004 | .506218 |
| TF19 | .000002248 | 8,192 | .477650 | .513923 |
| TF20 | .000001240 | 4,096 | .493597 | .511855 |

The two ceiling columns are rounded up. Crossing
.50 here is a failure of this estimate to exclude
a gain. It gives no evidence of a successful ranker.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticprefixlaw.py
~~~

The census, independent period replay, one failed
syntax check on the additional function and the
corrected complete run used .97 CPU and 1.06 wall
seconds on one M4 thread, peak RSS 43,057,152 bytes.
No GPU, cloud or target powers. Keep the [shared
schedule](prime_norm_window_wheel_quarticcoalesce.md)
at 294,395.16 projected years for .500083251
including independent proof. Next estimate the
large-index loss with the enlarged wheel itself
using a sieve with exact gcd conditions.
