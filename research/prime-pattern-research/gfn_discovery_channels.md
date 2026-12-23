# Can separate summaries of the shared bases rank the winning cells?

## Protocol · December 21, 2026

The [neighbor study](gfn_discovery_neighbors.md) limits probes
that disclose specific related candidates. Try a different
selector. Let each odd prime seed send an arbitrary b-bit
summary of its own entire unused residue sequence. Allow
unlimited training and nonlinear joint processing at the
decoder. Compare the same policy with a fresh independent
copy supplying the summaries. Give both policies all public
information, the entire wider screening band, and binary
feedback on the selected jobs. Price the summaries at zero
for a ceiling on how much this route could save.

Use the prescribed-sign independent seed model and its
exact-floor calibration. The activations, cutoffs and
terminal probabilities are public and fixed before the
hidden columns. Each summary uses its own seed, the public
history and independent coins available before the summaries.
Test how conditioning on several winning cells changes the
joint law of all summaries. A scalar pilot with a truncated
inclusion-exclusion bound suggests a gain under .001 in
absolute probability even at one GiB per seed. Test that
threshold at both previous quotas, including the reduced
prime rate. Require less than .5% relative improvement for
the 14-job comparison at one Mibit per seed. Include
13 jobs plus independent replay, and a necessary message
capacity for a .5 hit probability. Keep the standing
campaign price until a measured advantage survives.

* Verify the actual seed weights and at least two distinct
  odd seeds on every eligible row. Allow nonunit coefficients.
  Derive the bound twice, by finite inclusion-exclusion with
  a remainder and by summing all orders. Check constants
  with interval arithmetic. Estimate the number of optimistic
  tests needed at equal gross odds including one replay.
* Test nonuniform conditional laws on tiny grids. Require
  an exact example with real selection gain and test
  negative controls for omitted conditions. Use an independent
  optimizer and independently check the channel argument.
  These are mathematical controls. No physical prime labels,
  large screen or accelerator work.

## Result

Under the specified model even **one GiB per odd seed** bounds
the absolute improvement in the full nominal list's discovery
probability by **0.08154 percentage points**. Smaller grids can
benefit substantially from a single bit. On the [separate
integer experiment](gfn_discovery_channels_labels.md), the
sixteen-bit rule loses its apparent advantage after controlling
for the same direct sieve. Retire this particular ranking.

### Model and disclosures

Use the [shift-four grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
with \(N=(16xy)^{2^{23}}+1\). Freeze the public history and
independent policy randomness. The [measured 46-bit population](gfn_discovery_neighbors.md#observation-law-and-matched-control)
of \(n=3,129,803\) is an upper limit on supply. Grant every
observation through the wider cut \(K=13\cdot 2^{56}\) and
all prescribed signs. Use the independent uniform odd-seed
lifts at every fresh \(q=1+2^{24}k\), \(k\ge K\), with fixed
finite cutoffs per row. This is stronger than a pairwise
strike bound alone. Active row i is struck when
\(v_i\cdot X_k=c_{ik}\bmod k\), where \(v_i\) is its vector
of odd exponents. Require no strike and a separate independent
terminal coin for a prime flag. Those coins remain hidden.

The [inventory check](gfn_discovery_channels.py) reproduces
both axis digests. There are 304 distinct odd prime seeds.
The two axes contribute at most seven and six odd factors
counting multiplicity. Each contributes at least one. A
single-seed product would therefore be a perfect power of
its odd prime, already removed by the primitive-vector
filter. All remaining rows have at least two distinct seeds,
weight at most 13 and primitive vectors. Distinct rows have
nonproportional vectors since their D values span less than
a factor of two. Hence each active strike has probability
\(1/k\) and a pair at most \(256/k^2\) by the [minor argument](gfn_discovery_neighbors.md#cross-pair-bounds).

Use the same exact-floor thinning, conditional on the three
archival mass events with their combined \(3\cdot10^{-9}\)
sampling allowance. Write \(c=1.781072417990198\cdot79\rho\)
for density \(\rho=1\) or .99. Each eligible row has marginal
between
\[
 l=c/333192839,\qquad
 u=\frac{c}{332192807}\exp\left(.11846039550956+
 \frac{1}{2(2^{55}-1)}\right).
\]
These are assumptions about a feasible law thinned to the
floors. They constrain what the stated model can guarantee.
Physical cross-column dependence and larger prime rates could
change the outcome.

Each seed independently supplies any one of at most \(2^b\)
messages, calculated from its complete future sequence and
the public data. Count lengths, silence and any timing signals.
All encoders are fixed before message disclosure. The decoder
may compute any global ordering or trained rule, consult all
messages, stop early and use binary outcomes. Run the policy
with synthetic misses to get its slate of at most t distinct
eligible rows. Real success equals a hit on this slate by
agreement through the first success. The matched control
uses an independent copy of the seed table for the messages
and the same policy. This preserves all correlations within
each message and the exact distribution of the chosen slate.

### From fixed rows to a selected list

For every fixed set S of r eligible rows let \(E_S\) be
the event that all are prime. Let \(M\) be the entire message
vector and \(A_S\) the event the synthetic slate includes S.
The [weighted channel proof](gfn_discovery_channels_audit.md#relative-entropy-and-joint-messages)
gives, in nats,
\[
 D(P_{M\mid E_S}\Vert P_M)\le D_r=
 \frac{13r\,b\log 2}{K-13r}
 +\frac{(13r)^2}{4(K-13r-1)} .
\]
For that proof take \(B\le13r,\ \sum_j A_j\le13r\)
in its pivot notation and sum \((k-B)^{-2}\) over **all**
integers k from K by the integral bound. Conditioning on
fixed successes preserves independent columns, whereas
conditioning first on the summaries could couple them.
Only sets of positive probability need to be considered.

Set \(p_S=P(A_S)\) and \(a_S=P(A_S\mid E_S)\).
Data processing bounds the binary divergence by \(D_r\).
Pinsker gives \(|a_S-p_S|\le\sqrt{D_r/2}\).
Also \(d(a\Vert p)\ge(a-p)^2/(2\max(a,p))\) by integrating
the second derivative \(1/[x(1-x)]\) between p and a.
Solving the quadratic and rounding upward gives
\(|a_S-p_S|\le\sqrt{2p_SD_r}+2D_r\). Add dummy positions
with zero selection probability to reach n. The mean of
\(p_S\) over r-sets is at most
\(v_r=\binom tr/\binom nr\), since each slate includes at
most \(\binom tr\) such sets. Consequently the average absolute
drift is bounded by
\[
 d_r=\min\{\sqrt{D_r/2},\sqrt{2v_rD_r}+2D_r\}.
\]

At one column the probability of no strike among m active
rows is at most \(1-m/k+256\binom m2/k^2\) by Bonferroni.
The product of marginal survivals is at least \(1-m/k\).
The ratio is therefore at most
\(\exp(256\binom r2/(k-r)^2)\). Multiply columns and the
independent terminal probabilities to get
\[
 P(E_S)\le u^r I_r,\qquad
 I_r=\exp(256\binom r2/(K-r-1)).
\]
The change in the r-th binomial moment of selected winners
is exactly \(\sum_S P(E_S)(a_S-p_S)\). Its absolute value
is at most \(\binom nr u^r I_r d_r\). This averages over
all possible choices, including data-dependent rankings.

For odd R=13, bound treatment success above by its first R
alternating terms and control success below by its first
R−1 terms. In the reverse direction use R terms for the
control and R−1 for treatment. The resulting absolute gain
ceiling is
\[
 \Delta_R(t)=\sum_{r=1}^{\min(t,R)}\binom nr u^r I_r d_r
 +\binom tR u^R I_R .
\]
The last term pays for the control R-th moment. If \(t<R\)
both expansions are already exact.

As a separate check sum every order. Put
\[
 d=\frac{13b\log 2}{K-13n}+\frac{169}{4(K-13n-1)},\quad
 x=nu,\quad z=\sqrt{nt}\,u.
\]
Use \(D_r\le r^2d,\ v_r\le(t/n)^r,\ I_r\le I_n\).
The exponential series then gives the alternative bound
\[
 I_n\min\{\sqrt{d/2}\,xe^x,\quad
   \sqrt{2d}\,ze^z+2dx(1+x)e^x\}.
\]
At 1,562,424 nominal jobs with b = \(2^{20}\) this gives
0.000013613 versus 0.000009000 for the finite bound.
At b = \(2^{33}\) it gives 0.001235 versus 0.0008154.
The all-order relaxation by itself misses the .001 gate.

### Conditional prices and limits

For a message-independent slate use the [one-column
replacement](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time).
If two or more jobs survive the other gates, losing all
of them at one column requires a particular pair of strikes.
With one or zero jobs the change is zero. This bounds the
difference from independent jobs by \(256/(K-1)\).
Thus an upper envelope on gross success is
\(1-(1-u)^t+256/(K-1)+\Delta_{13}(t)\).
The table reports the first integer where that envelope
permits half, checked on both sides. The lower cost uses
the [optimistic 332,192,433 steps](gfn_wave_queries.md#scope-of-the-ceiling)
at .00648008869930816857 seconds each plus one replay,
giving away the entire sieve, summaries, ranking, failures
and every other expense. Figures are rounded down in years.

| Density | b per seed | Max gain at prior quota, probability | First allowed t | Minimum T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 16 | 0.00000004390 | 1,453,652 | 99,157.93 |
| 1 | 64 | 0.00000007513 | 1,453,651 | 99,157.86 |
| 1 | 1,048,576 | 0.000009000 | 1,453,616 | 99,155.47 |
| 1 | 8,589,934,592 | 0.00081540 | 1,450,424 | 98,937.74 |
| .99 | 16 | 0.00000004324 | 1,468,335 | 100,159.50 |
| .99 | 64 | 0.00000007401 | 1,468,335 | 100,159.50 |
| .99 | 1,048,576 | 0.000008866 | 1,468,299 | 100,157.04 |
| .99 | 8,589,934,592 | 0.00080291 | 1,465,113 | 99,939.72 |

These necessary counts give every test the most favorable
marginal across the strip. They provide **zero** realized
or forecast time savings. The [full bounded retry budget](gfn_wave_grant_limit.md#result)
remains 112,535.807783 / 113,653.136004 T4-years for
1,562,424 / 1,578,221 primary jobs at roughly 50% modeled
discovery and proof probability, including independent replay.

At b = \(2^{20}\) the 14-job nominal absolute advantage is
below \(1.435\cdot10^{-8}\), less than .243% relative to a
filled control even at the lower marginal. The total gross
upper probability is .000668997% for 14 primaries and
.000621262% for 13 plus one independent replay. At one GiB
per seed those upper percentages are .000905846% and .000853475%.

A sharper necessary condition for a large gain follows
directly from singletons. A 50% chance requires
\(\sum_i a_i/n\ge.5/(nu)\) by the union bound. Since
\(\sum_i p_i/n\le t/n\), convexity and monotonicity imply
\[
 d\big(.5/(nu)\Vert t/n\big)\le D_1
 \quad\text{when }t/n<.5/(nu).
\]
Use dummy rows with \(p_i=a_i=0\) for any shortfall.
At t = 14 this requires a common alphabet cap b of at least
362,712,980,315,198,699 bits nominal, 366,807,859,190,569,732
at .99. This is a lower bound on the largest allowed message
capacity in the model. It does not require all seeds to send
payloads that long, or restrict an arbitrary joint computation.

### Matching the gain with ordinary tests

For **any** test budget \(t\le T\) up to the given campaign
quota, run the independent control and append h previously
unselected eligible rows in public order on its all-miss path.
If total supply is below \(t+h\), use every eligible row. Conditional on any
public history with at least \(t+h\) eligible jobs, the control
gain is at least
\[
 (1-u)^T[1-(1-l)^h]-512/(K-1).
\]
Indeed with independent labels the old list misses with
probability at least \((1-u)^T\) and the added list hits with
probability at least \(1-(1-l)^h\). Charge the replacement
error once per list comparison. The independent message copy
fixes both lists independently of real future outcomes.
On a history with fewer than \(t+h\) candidates the control
can test every eligible job within its budget, dominating
any ranking. Thus it suffices to exceed \(\Delta_{13}(T)\),
which is nondecreasing in the quota. The following h are
the first passing integers for that inequality.

| Bits per seed | Nominal extra tests | .99 extra tests |
| ---: | ---: | ---: |
| 16 | 1 | 1 |
| 64 | 1 | 1 |
| 1,048,576 | 45 | 45 |
| 8,589,934,592 | 4,071 | 4,049 |

One extra primary therefore matches the gross modeled hit
probability of even the best separate 64-bit summaries.
This compares worst-case primary counts. The proof and
recovery policies, ordering costs and lengths of any added
jobs would need separate pricing for an elapsed-time claim.

### Controls and reproduction

The [independent finite audit](gfn_discovery_channels_audit.md#exact-checks-and-counterexamples)
passed 12,288 joint message choices. It also found counterexamples
with a joint encoder, a single-seed row or correlated columns.
The [separate grid optimizer](gfn_discovery_channels_grid.md)
finds one-test success 16/64 without messages, 29/64 with
one bit per seed and 43/64 with full access in a four-cell
example. This motivates the [actual label comparison](gfn_discovery_channels_labels.md).
Its integer labels are separate from the hidden-table law.

Run gfn_discovery_channels.py with the [offline single-thread
prefix](gfn_direct_sass.md#reproduction). The 224-bit Arb
calculation used .61 M4 CPU seconds, .64 elapsed, peak
73,711,616 bytes. An earlier run used .58 CPU seconds.
A separate 80-digit decimal implementation
matched the two large b scenarios at both densities, all
four adjacent count tests and both 14-job bit thresholds in
.03 CPU and .05 elapsed seconds. It also checked both sides
of all eight extra-test thresholds. A repeat of the 224-bit
calculation used .71 CPU seconds and .74 elapsed. Small exploratory
arithmetic and inventory checks are additional. The finite audits report
their own costs. No accelerator or cloud allocation.
