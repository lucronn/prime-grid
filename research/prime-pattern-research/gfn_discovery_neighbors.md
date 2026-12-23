# Can cheaper prime labels guide the final search?

## Protocol · December 21, 2026

Extend the [binary feedback model](gfn_wave_queries.md#scope-of-the-ceiling)
to permit adaptive tests of external generalized Fermat numbers.
Give away every higher-prime strike and the terminal bit of
each queried neighbor, even if the actual label costs a full
test. Condition on the same sieve information for both policies.
Compare to a control where a second independent table supplies
the neighbor answers while preserving all neighbor correlations.
Use the exact-floor law to test what the assumptions guarantee.

* Bound the change in discovery probability by replacing
  one prime column at a time. Aim for a bound linear in
  the number of probes, valid for adaptive choices with
  arbitrary dependencies among the probes at a column.
  Include all earlier levels, shifted bases up to 64 binary
  places away and nonproportional primitive odd vectors
  of exponent weight at most 16. Exclude actual target
  duplicates. Charge exceptional shifts by their bit mass.
* Test the prediction that a billion free probes still
  give less than 0.001% gross discovery probability in
  one T4-year at 14 attempts. Repeat with 13 attempts,
  both prime densities and the full campaign quotas.
  Bound the probes needed for 50% and price their maximum
  possible average cost. Check even a 0.5% relative gain
  at a matched 50% starting probability.
* Enumerate adaptive tiny trees using exact counts on
  dependent and repeated side probes. Check a duplicate
  target negative control. Independently enumerate actual
  cyclic groups at several small exponents with fixed
  signs, keeping the largest powers for confirmation.
  Require the per-column pair and exception bounds on
  every instance. No fitting or physical label sampling.
  Use one low-priority CPU thread, targeting one second.

Before the finite controls, add a full-menu check. When
all probes draw their odd parts from the screened target
catalogue, use the [per-row minor count](gfn_shift_four.md#supply-beyond-40-bits)
instead of charging 256 per probe. Test whether disclosure
of every relative adds less than 0.5% of the one-year
control ceiling even at zero cost. Use Brun–Titchmarsh
on the discarded prime positions for both comparisons.

## Result

At 14 attempts, a billion adaptive free side probes give
at most **0.000675515%** gross discovery probability in the
nominal exact-floor model. Disclosing every earlier power
and allowed shift for every measured survivor adds at most
**\(2.424\cdot10^{-9}\)** to the success probability of a
matched control. This is below .04415% relative even at
13 jobs. The bounds apply to information conveyed by the
modeled incidence table. Dependence outside that table,
including shared terminal errors, remains open.

### Observation law and matched control

Use the [shift-four catalogue](gfn_shift_four.md#inventory-and-the-shared-calculation)
of \(N_i=(2^{s_i}d_i)^L+1\), with \(L=2^{23}\), odd
\(d_i\) and \(4\le s_i\le10\). The measured 46-bit pool
has \(n=3,129,803\) survivors among 3.6 million products.
Condition on the same 79-bit history, the signs, and the
whole wider cut through \(k<K=13\cdot2^{56}\) for
\(q=1+2Lk\) prime. Use the [exact-floor construction](gfn_wave_queries.md#scope-of-the-ceiling)
and the three archived harmonic mass events, with total
sampling risk at most \(3\cdot10^{-9}\) under their stated
sampling law. The bounds here are conditional on those
events. With \(c=1.781072417990198\cdot79\rho\), each
surviving target has prime marginal between
\[
 l=c/333192839,\qquad
 u=(c/332192807)\exp\left(.11846039550956+
                         1/[2(2^{55}-1)]\right).
\]
The construction thins a feasible joint model down to
the prescribed floors before the wider cut. This tests
what that model can guarantee. Actual prime densities
could be higher.

An external probe uses \(B=2^b E\) and returns the
incidences of \(B^{2^j}+1\), \(0\le j\le23\), and its
terminal coin. E has a nonzero primitive vector of odd
prime exponents of sum at most 16. For \(E=d_i\), require
\(|b-s_i|\le64\) and exclude the exact target. Other
prime positions and terminal randomness can be supplied
as independent auxiliary data, with arbitrary dependence
among those data. At each remaining q use independent
uniform lifts of fixed odd-seed signs, shared across
probes and targets, and the actual fixed power of two.
Different columns are independent. Cutoffs are fixed
given the initial public data. A prime label formed
from this transcript is a special case. The model
leaves arithmetic residues and other labels with extra
cross-row dependencies outside its scope.

The treatment consults the common table. The control
draws an independent copy for all side probes while
retaining their joint law and the same selection policy.
Permit stochastic adaptive probes interleaved with binary
primary outcomes. A synthetic run reporting every primary
as a miss constructs a slate whose success event agrees
with the policy up to its first success. Bound probe and
primary counts on every history, caching repeats. For
a fixed t-element control slate of eligible survivors
the [one-column comparison](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time)
places success between \(1-(1-l)^t-256H\) and
\(1-(1-u)^t+256H\), where \(H\) bounds the sum of
\(1/k^2\) below. Pad to t distinct eligible rows whenever
available for this relative comparison. The upper bound
alone also covers shortages and early stopping.

### Cross-pair bounds

Put \(h=23-j\). In a cyclic group of order \(2Lk\),
a side strike requires
\(\log B=2^h k\bmod 2^{h+1}k\).
With compatible signs, dividing out the parity gives a
linear congruence on uniform lift coordinates modulo
\(2^h k\), with probability \(1/(2^h k)\) by primitivity.
If q divides E the probe cannot strike there. Reduce
the congruence modulo k. For nonproportional odd vectors,
the two-row Smith invariants are 1 and the gcd g of the
two-row minors. The joint hit probability is at most
\(\gcd(g,k)/k^2\le g/k^2\le256/k^2\).

Proportional primitive vectors have \(E=d_i\). If both
rows strike, their L-th powers are \(-1\) for the
target and \((-1)^{2^h}\) for the probe. Equal shifts
at different levels are disjoint. For
\(r=|b-s_i|>0\), division forces
\(q\mid 2^{2rL}-1\). Across every level and shift
together, all exceptional q divide
\(\prod_{r=1}^{64}(2^{2rL}-1)\), strictly below
\(2^{64\cdot65L}\). Since \(q>2^{83}\), the sum of
\(1/k\) on these columns is at most
\[
 J=\lfloor64\cdot65L/83\rfloor/K
 <4.489\cdot10^{-10}.
\]

### Charging an adaptive sequence

Decouple one side column q at a time. Fix every other
column, all terminal coins and all policy randomness.
Let R contain the targets still alive ignoring q. Write
\(X_i\) for the strike on i at q. The synthetic slate
is now a decision tree consulting at most S side bits
from q. Its distribution agrees in both laws.

* If no member of R is selected, failure is certain.
* For each i in R let \(C_i\) be the event that i is
  the unique selected member of R. Its contribution to
  the failure difference is \(\operatorname{Cov}(1_{C_i},X_i)\).
  Choose \(C_i\) or its complement to exclude the
  all-zero branch of the decision tree. The chosen
  event requires a hit on one of the at most S fixed
  probes along that branch. Its joint mass with \(X_i\)
  and the product of the two marginal masses are both
  at most \(256 S/k^2\) off the exceptional columns.
  Indeed the union bound uses only target–probe pairs.
  The absolute covariance is bounded by the larger
  mass. On an exceptional column use \(1/k\) once.
* With at least two selected members of R, failure
  requires some pair in R to be struck. Under either
  law this contribution lies between zero and
  \(256\binom{|R|}{2}/k^2\).

The marginal law of R is unchanged in every hybrid.
Writing \(v=u/(1-1/K)\), its mean is at most \(M=nv\).
The expected pair count is at most
\(P=\binom n2 v^2\exp(255/(K-2))\), since each other
column multiplies a pair's survival ratio by at most
\(1+255/(k-1)^2\). This uses independent terminal
thinning. Apply [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
to \(q=1+2Lk\). For \(x\ge K\) there are at most
\(4(x+1/(2L))/\log x\) such primes up to k=x.
Integrating this against \(2/x^3\), bounding the log
by \(\log K\), yields
\[
 \sum_{q,\ k\ge K}k^{-2}
 \ \le H=\frac{8}{K\log K}\left(1+\frac1{4LK}\right)
 <2.064\cdot10^{-19}.
\]
Summing the replacements bounds the absolute change
in discovery probability by
\[
 \Delta(S)=MJ+256H(P+MS).
\]
This is linear in S, even for perfectly correlated or
duplicated probes. It holds for every fixed policy, so
training, model selection and repeated searches using
only this same budget are covered jointly.

For the full relative menu, restrict E to the n measured
odd parts. At most \(75\cdot24-1=1799\) probes per odd
part fit, since \(0\le b\le74\). For each target the
[summed minor bound](gfn_shift_four.md#supply-beyond-40-bits)
gives \(\sum_{a\ne i}(g_{ia}-1)\le .534\cdot65534<34996\).
This follows by multiplying the bound on the sum of
\((g-1)/(65535-g)\) by 65534. Nonexceptional same-part
strikes are disjoint, but the product mass can still be
positive. Charge one per such probe. Thus replace
\(256S\) by \(1799(n+34996)\) for the whole menu.

### Numerical limits and campaign costs

The whole menu contains at most 5,630,515,597 probes.
Its probability increment is bounded by \(2.423401\cdot
10^{-9}\) nominal and \(2.399167\cdot10^{-9}\) at .99
density. For unrestricted primitive probes, the nominal
bound is below \(6.699\cdot10^{-10}+7.885\cdot10^{-17} S\).
The table uses outward rounding on gross probabilities.
The final two rows assume enough eligible jobs to fill
the [priced quotas](gfn_wave_grant_limit.md#result).

| Density | Jobs | Matched lower | Matched upper | Billion-probe upper | Full relative menu upper |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 14 | .0000059120 | .0000066757 | .0000067552 | .0000066781 |
| .99 | 14 | .0000058529 | .0000066089 | .0000066876 | .0000066113 |
| 1 | 13 | .0000054897 | .0000061988 | .0000062784 | .0000062013 |
| .99 | 13 | .0000054348 | .0000061369 | .0000062156 | .0000061393 |
| 1 | 1,562,424 | .48304504 | .52527212 | .52527220 | .52527212 |
| .99 | 1,578,221 | .48304827 | .52527546 | .52527554 | .52527547 |

Even at 14 primary jobs, reaching .5 requires a worst-case
allowance of at least \(6.34129\cdot10^{15}\) unrestricted
probes nominal or \(6.40535\cdot10^{15}\) at .99. Use
the optimistic 332,192,433 steps per trial at .00648008869930816857
seconds per step. After 14 long chains, or 13 plus one
independent replay, the year leaves under 1,420,690
T4-seconds. If accounting per probe against that hard cap,
the whole process of generating probes, training, inference
and extracting labels must fit under .225 ns per probe
amortized. Even assigning the entire T4-year to probes
allows under 4.98 ns each at that cap. This calculation
gives away all other overhead. It bounds a fixed budget.
Early stopping can reduce actual
expenditure. Even adding .0025 to a matched .5 would
require a cap above \(3.17069\cdot10^{13}\) nominal
or \(3.20271\cdot10^{13}\) at .99.

Credit 0% savings and 1× speedup. The [existing full
budget and bounded retry prices](gfn_wave_grant_limit.md#result)
are 112,524.879600 / 113,642.206628 and 112,535.807783 /
113,653.136004 T4-years respectively at roughly 50%
modeled odds, including screening, retries, proof,
independent replay and audit. Those are conditional
projections with uncertain delivery, density and supply.

### Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_neighbors.py
~~~

The [checker](gfn_discovery_neighbors.py) uses uniform
\(x,y\bmod11\), target lines \(x=0,y=0,x+y=0\)
and five probes including a duplicate, a dependent triple
and parallel lines. For each of 125 adaptive two-probe
trees, maximizing and minimizing the four leaves separately
covers every slate assignment, 512,000 policies in all.
For the eight possible live masks the largest absolute
changes by live count 0 through 3 were 0, 1/121,
232/14641 and 2/121. Here all admissible pair constants
are one. Allowing a direct target copy and selecting
it only when unstruck gives advantage 10/121, violating
the two-probe singleton bound 2/121.

Direct modular powers and quadratic signs checked 17
exponent–prime positions at levels 2–3 and six more at
held-out levels 4–6, all progression primes through 257.
The 819 marginal, 2,412 shift and 1,092 pair checks passed.
There were 96 earlier-level and 1,128 same-level shifted
coincidences. Thirteen joint counts exceeded the unit
pair allowance, including four in the holdout. The
minor multiplier matters. These are exhaustive small
arithmetic controls. Independent replication of the
new adaptive argument and physical validation of the
joint model remain open. Two timed passes took .10 M4
CPU seconds and .12 elapsed combined, peak RSS 18,481,152
bytes. No GPU or cloud work.

A discriminating next test would require a source of
dependence outside these shared-prime incidences. For
example, fix a proposed common terminal variable, then
test its residual predictive value on disjoint, equally
sieved candidate groups before spending on larger labels.
