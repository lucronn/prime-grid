# A one-year ranking target on the odd generalized Fermat list

## Protocol · December 20, 2026

The [time model](gfn_depth_mix.md) assumes ordinary
conditional rates on a screened list. A predictor can
change the order, but the possible hit probability is
limited by the total chance there is a prime anywhere
in the list. How close does this supply come, and how
much information would the predictor need?

* Use the [odd fixed-shift inventory](gfn_bases.md)
  alone, with 4,025,755 actual survivors through 32.
  For every integer depth b from 32 to 72 use nominal
  mean supply \(4025755\cdot32/b\), conditional
  independent flags with equal probability
  \(e^\gamma b/H\), and the two extremal bit-length
  prices. Check a 50% target with and without the
  .0020021 family debit, and the earlier .500087571661
  comparison floor. Compute the rate and supply
  thresholds separately. Treat all these priors as
  modeling choices. Check the earlier 36 and 40
  samples and simultaneous intervals. Separate
  information about survival from a change of prior.
* Charge at least one wider independent confirmation
  at the [archived price](gfn_bases.md), plus 10%
  recovery allowance and fixed fees on primaries
  and replays. Compare zero, one and three further
  disputed replays, plus the full 41 and the full
  mixed reserve. Check both ends of the width
  interval. Give ranking and selection every
  remaining second. Compare free selection with
  the 60-second full-depth raw screen and the
  maximum charge for a scan of the whole inventory.
  An optimistic year is a necessary condition
  under those prices, never a new measured rate.
* For a feasible positive control, fix rate multipliers
  1.02 and 1.10 at depth 32 on the widest inputs.
  Measure necessary all-hit event recall, recall
  conditional on exactly one prime, selection rate,
  enrichment relative to random lists, minimum
  library of fixed lists, and a mutual information
  lower bound on any ranking data. Include the
  first-prime stopping rule with pass/fail feedback.
  Check the combinatorial bounds by exact enumeration
  on small independent populations. The positive
  controls are sensitivities only. No machine
  learning, new primality labels or large powers.

### Width check

Use the agent's convexity refinement on the recorded
sums of surviving D at depths 32, 36 and 40. Bracket
the true integral bit count between the continuous
logarithm and that logarithm plus one. Check the
result against endpoint prices, and hold all but
the 8,192 sampled records at their earlier depth
in a separate sensitivity.

## The full list is near the threshold

Under the stated independent prior, even perfect
knowledge of the hit locations in this particular
list gives at most **49.877436%** probability of a
hit, or **49.677226%** after the modeled execution
debit. A rate shift of order 1% changes the answer.
This is a property of a prior on one finite inventory.
The size of that inventory alone gives no such limit.

### Total hit probability

Let \(C=4025755,\ p_b=1.781072417990198b/H\).
At nominal supply \(S_b=C32/b\), the full-list
probability is \(U=1-(1-p_b)^{S_b}\). When
supply is random with this mean and the same
conditional rate, concavity makes the expression
an upper bound. For fixed H the exponent
\(-\log(1-p_b)/b\) increases by its positive
power series. The upper endpoint 72 and smallest
eligible bit length 332,192,807 therefore give
the most favorable case, even crediting the full
mean without a shortage deduction. At the largest
333,192,839 the net result is .495732117.

At depth 61 the nominal count is 2,111,871.48.
The [calculator](gfn_rank_budget.py) checked both
neighbors of each discrete crossing. The rate column
changes probability alone at fixed nominal supply.

| H | Gross requirement | Required candidates | Rate multiplier |
| ---: | ---: | ---: | ---: |
| 332192807 | .5 | 2,119,358 | 1.003545 |
| 332192807 | .5020021 | 2,131,626 | 1.009354 |
| 332192807 | .502089671661 | 2,132,163 | 1.009608 |
| 333192839 | .5 | 2,125,738 | 1.006566 |
| 333192839 | .5020021 | 2,138,043 | 1.012392 |
| 333192839 | .502089671661 | 2,138,582 | 1.012648 |

To check widths, use the [recorded sums](gfn_bases.md)
of surviving D. The function
\(-\log(1-c/x)\) is decreasing and convex on
\(x>c>0\). Compose with the positive concave
\(x=2^{22}(53+\log_2 D)\). Evaluate at the
mean D with one extra bit for a lower bound by
Jensen and interpolate the two endpoints with
zero extra bits for an upper bound by the secant.
For the actual 32-bit inventory this gives
**.49623017 to .49625242** net.

At 36 and 40 the [sample](gfn_bases.md) has 7,379 and
6,626 of 8,192 survivors. Transferring both the
observed survival and the observed mean D to the
whole cohort gives net .50083516–.50085750 and
.50004359–.50006592 respectively. These intervals
only account for width. The simultaneous 95% sampling
intervals for either fraction straddle the needed
fractions at both width limits. Repricing only the
observed sample, with everyone else still at depth
32, gives at most .496782 net.

Under any fixed prior deeper correct screening
cannot create a prime in the full list. With
survival fraction r a coherent marginal prior
would use \(p_{32}/r\) conditional on survival
because a prime necessarily survives. Plugging a
new r into the supply while retaining \(p_b\)
changes the assumed overall prime rate. This is
why the apparent crossing from the sample supplies
no evidence of ranking enrichment.

### Time available to any selector

The [checked rates](gfn_product.md) leave the previous
cost floors in force. At the two endpoint widths
a primary with 10% recovery and fees takes
2,292,195.99 to 2,298,973.90 seconds. An independent
32-day proof at the same overhead and fixed fee
costs 3,045,904 seconds. Grant a single GFN family,
365.25 days and zero preselection time at first.
Use the simple case of disjoint serial work on one
T4. No membership in the mixed campaign is presumed.

| Wide paths reserved | Primaries that fit | Remaining seconds at largest width |
| ---: | ---: | ---: |
| 1 | 12 | 924,009 |
| 2 | 11 | 177,079 |
| 4 | 8 | 982,193 |
| 41 | 0 | Over budget by 2.957 years |

The full mixed reserve alone is 100 years. The
12-test sensitivity includes a single independent
confirmation and can tolerate at most .2000 s per
raw base to scan all 4,620,694 serially at the
largest width. Screening every raw base at the
60 s price already costs 8.785 years. The projected
12 jobs use the arithmetic and proof resources
above. Restoring all the dispute paths exceeds the
year even with free main work.

### Required concentration on a larger prior

For positive controls only, suppose a rate multiplier
of 1.02 or 1.10 at depth 32 and maximum H. Let X
be the vector of independent prime flags and Z the
information used to select at most k = 12 positions
among the C entries. Previous binary miss feedback
adds no list capacity. Follow the all-miss branch
to form the chosen list, carrying any random seed
in Z. Richer information from the computation must
be counted if it changes the list.

Write \(q=.5020021,\ r=1-(1-p)^k\) and
\(U_1=Cp(1-p)^{C-1}\). Conditional on a hit
existing, success needs recall \(q/U\). When there
is exactly one prime, necessary recall is at least
\(1-(U-q)/U_1\), even with perfect recovery on
multiple hits. A library of M possible lists covers
at most Mk distinct indices. Its union must include
at least \(\lceil\log(1-q)/\log(1-p)\rceil\)
different positions under this prior. This count
concerns a library from which the selector may
choose after seeing information.

For a quantitative information check, condition on
the event E that any prime exists. The chain rule
gives \(I(X;Z)\ge U I(X;Z\mid E=1)\). Compare the
conditional joint law to the product of its marginals.
Under the latter law every list of at most k has
conditional hit probability at most \(r/U\).
Data processing to the binary hit event yields
\(I(X;Z)\ge U D_2(q/U\Vert r/U)\), with binary
relative entropy in bits.

| Assumed multiplier | 1.02 | 1.10 |
| --- | ---: | ---: |
| Full-cohort gross U | .504604 | .531157 |
| Required event recall | 99.4843% | 94.5110% |
| Required single-prime recall | 99.2522% | 91.7905% |
| Success ratio to a random 12 | 239,767× | 222,329× |
| Required log-failure ratio | 332,977× | 308,761× |
| Minimum library size | 332,978 | 308,761 |
| Information, bits at least | 8.9516 | 8.7946 |

A list covers .00029808% of the 32-bit pool. The
information bound averages over all outcomes,
including empty pools. It gives no construction of
a successful predictor. Retain the [mixed plan](gfn_depth_mix.md)
at 145,261.22 projected years in the fourfold case.
Increasing the eligible supply without changing the
primary arithmetic is the next test.

### Checks

The prime-researcher agent independently reproduced
the endpoint calculations, width argument and sample
sensitivity. Exact enumeration over all label vectors
in 44 small disjoint-list examples checked the union,
one-hit recall and information bounds against an
explicit selector. The first run rounded a logarithmic
quotient past an exact integer. Checking the adjacent
thresholds corrected it. Both low-priority M4 runs
took .44 CPU and .49 wall seconds combined, peak RSS
55,869,440 bytes. No new GPU or cloud use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rank_budget.py
~~~
