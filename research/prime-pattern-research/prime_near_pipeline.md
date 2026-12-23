# Pricing a CPU screen alongside T4 tests

## Protocol · 2026-12-19

Use exactly the [near-square family, costs and
physical sieve](prime_near_depth.md). At first
depth 43 generate the strike bitmap. At each
later integer cutoff through 63 extend the same
sieve. As soon as the M4 finishes a stage, let
the T4 use its list for the next available primary
test. Run primaries to completion and reserve the
alternate replay and 75 days as before. Charge a
full scan to the final depth once, including the
raw-slot overhead up front. Allow up to one second
of CPU time per T4 launch for sampling and
coordination, with one additional second of GPU
idle time per launch. Price the literal bitmap
and the cost of avoiding all attempted labels
when drawing a fresh slot. Charge a conservative
separate per-stage time for rebuilding a rank
index. Compare with the serial fixed-deadline
calculation at both linear prices.

Pick uniformly without replacement from the
deepest completed list, on a precomputed schedule
of nondecreasing depths, irrespective of earlier
strike identities. Use the final survivor list as
the population on which the independent prime
hypothesis is applied. Check the exact conditional
failure inequality by enumerating small nested
sets with exhaustive probabilities and the
same adaptive removal of earlier indices.
Compare with reuse of an index, multiplication
of unrelated marginal rates, and perfect
knowledge of the last list from the beginning.
Use the finite variance and mean bounds to remove
the conditioning. Prove a net lower bound even
on short scans by charging their probability.
Count one true primary and one replay in a win.
No forecasts based on independent sieve passes.

For long runs use \(2^{26}\) raw slots, final
depth 63, and check the minimum test count at
the two trial prices with the stated .002002
execution loss and one screen. Compare 20 and
50 ns per odd integer with 10. For one year use
\(2^{20}\) raw positions and determine how far
the sieve can go by the last primary launch,
including proof replay. Charge the conditional
probability of an inadequate list. Keep the
execution assumption explicit. Test the highest
rate at each integer endpoint from 43 that fits,
including one later initial launch if it changes
the number of tests or the best lower bound.

Define stages and sample order independently of
the realized prime labels, keeping all trial
assumptions from the direct comparison. Reject
any concealed full resieve, double sampling or
probability claim depending on independent
sieve flags. A lower calendar time is useful
only as a direct baseline. Continue to require
a separate shortcut to reach 50% in a year.

### Refinement before the first run

Use the [nested-draw lemma](prime_near_nested.md)
with its second-order correction. On a short
list still credit the first \(\min(M,X_D)\) tests.
Compare with dropping the draw entirely.
For each launch reserve one second on each
processor. In each CPU time upper bound include
all launch work in advance, 2,200,000 seconds
in the long plan or 16 seconds in the one-year
plan. Also include 60 seconds per completed
stage for transferring the bitmap and indexing.
Use two resumable residue streams. Cap the bit
rejection sampler at 128 trials per pick and
charge exhaustion. For the one-year schedule
allow the first primary to wait for any deeper
stage and, at each stage, consider delaying a
launch until the next improvement. Since every
primary has fixed cost, for given final deadline
and count start each as late as possible on
the all-failure schedule. This simultaneously
maximizes every available depth for that count.
Check every feasible count. For the long schedule
compare immediate launch with a backward schedule
at the first passing integer-day deadline.
Use the same upper active count and rate constants
as the fixed-deadline comparison.

### Independent bound and stress tests after the first run

Cross-check the product calculation with a simpler
inequality. On a good scan, conditional on the
nested survivor sets, every pick at stage \(j\)
is uniform marginally over its list, by permutation
symmetry. Use a secant of \((1-p)^h\) across
possible counts of final survivors. Integrate only
the expected number of early lost tests using
the ratio tangent. Charge a short scan in full.
For the two long schedules and the annual choices
require this separate bound to reproduce the order
of magnitude and check the exact impact of a more
conservative charge. Independently enumerate sets
and ordered picks in miniature to test the ratio
bound for nontrivial random list sizes and the
unconditional failure formula, including empty
initial and final cells. Test the false assumption
that a product of **mean** ratios is always an upper
bound on failure. Establish how many opportunities
a one-year strategy needs even if the final sieve
were free using the same marginal model.

## A shorter direct schedule with a common strike bitmap

On the same \(2^{26}\) near-square positions, the
one-pass TF63 schedule has a modeled half-odds price
of **145,492–167,219 calendar years** on a single M4
thread and T4 running concurrently. This saves
about 4,077–4,079 years compared with the preceding
[fixed sequential budget](prime_near_depth.md).
The two values vary the price of linear operations
from zero to .001 T4 seconds each. They assume the
historical .0066899224 seconds per square equivalent,
the near-square rate model on the final survivor list,
the prescribed screening throughput, no prior exclusions
and .002002 execution loss. They include proof and
independent replay. Actual production arithmetic on
this family has yet to be timed.

### Where the simultaneous work occurs

Let \(C_j\) be the earlier cumulative cost in
seconds for one TF\(j\) screen, using the **upper**
active count. Freeze publication times, relative to
the end of the reserve period, at
\[
 T_j=C_j+L+60(j-42),\quad j=43,\ldots,D .
\]
Here \(L=2200000\) seconds for the long schedule,
16 for a year. This charges a second of CPU work
for each allowed launch in advance. The GPU step
takes the primary time plus one second, including
selection and handoff. Allow one extra second for
replay as well. The aggregate 75-day reserve covers
setup, validation and retries. Overruns beyond the
model need separate treatment. Use a fixed schedule
regardless of which earlier picks later survive.

Maintain both [residue streams](prime_near_enumerate.md)
between stages, aligning their segments at the
power-of-two cutoffs. Each advances only on its
unseen range. The initial primes, activations,
range tests, strikes and raw positions are therefore
charged cumulatively once. Two paused rolling
schedules take under 2.8 GiB as specified there.
Store the current bitmap, one immutable snapshot
and the attempted bitmap. An extra 32 MiB suffices
for three 8 MiB bitmaps, counts of set bits per
64-bit word in a 32-bit Fenwick tree and scratch
for indexing. The T4 arithmetic workspace is separate.
The one-year bitmap uses 128 KiB per copy.

At each publication mask out every attempted
position and rebuild the word counts and prefix
tree. Charge 60 seconds per stage. For an available
count \(x>0\), draw a uniform rank with
\(\lceil\log_2 x\rceil\) bits, retrying when at
least \(x\). For \(x=1\) take zero directly.
Search the tree, select within the word and remove
the chosen bit from this index permanently. Keep
its attempted bit even if the label is screened
out later. The all-launch probability of exhausting
128 attempts is at most \(M2^{-128}\) by a union
bound. With zero positions left, no subsequent
depth can restore a position. A pending proof
runs to completion even on a later strike. Proof
replay uses the successful integer independently.

For primary step time \(P\) and last finish time
\(T\) before replay, the number of slots that can
launch at depth at least \(j\) is
\[
      \min(M,\max(0,\lfloor(T-T_j)/P\rfloor)).
\]
Differences give the per-depth counts. The
earliest-start price for \(M\) uses \(T=T_{43}+MP\).
For an integral day or annual deadline, start
each slot as late as possible before replay.
This attains all the depth capacities at once.

### Pricing early tests on a single population

Condition on the final sieve history. At depth
\(j\) use the remaining TF\(j\) list uniformly
without replacement. Only members of the final
TF\(D\) list get an independent modeled prime flag
with probability \(p=e^\gamma D/332192808\).
Other entries fail. The [conditional product
proof](prime_near_nested.md) uses the hypergeometric
count of earlier launches in that last list.
Its unconditional inequality (3) prices the
random ratios \(X_D/X_j\) with first and second
moments, allowing arbitrary correlations between
the sieve lists. Insert the physical
[mean and variance bounds](prime_near_supply.md)
at each stage. Use the smaller of the missing-slot
charge (2) and dropping the draw, with Cantelli
for the latter. The underlying policy still uses
all available tests.

For an independent calculation let \(a=M-b\)
be the early slots and \(b\) the final slots.
If \(X_D\ge M\), symmetry gives the expected
number of early nonfinal picks at fixed sieve
data as \(\sum_{j<D}m_j(1-X_D/X_j)\).
Its expectation multiplied by the good-scan
indicator is at most
\[
 U=\sum_{j<D}m_j\left(1-\frac{\mu_D}{\mu_j}
                        +\frac{\sigma_D\sigma_j}{\mu_j^2}\right)
\]
by the tangent argument. Let \(z=1-p\) and
\(\beta\) bound \(\Pr(X_D<M)\). Interpolate
the convex function \(z^{M-h}\) between zero
and \(a\) missed positions \(h\). This gives
the independent lower
\[
       (1-\beta)(1-z^M)-(z^b-z^M)U/a
\]
before execution and capped-sampler losses,
omitting the last term at \(a=0\). This calculation
needs no product estimate or Hessian. If a scan
is short it receives zero credit here.

The [replay](prime_near_pipeline.py) checked 330
nested schedules by enumerating the actual
without-replacement histories. Of the 70 with
full supply, the product bound was strict on 55.
All 260 short schedules satisfied the missing-entry
bound. The independent calculation on 405 mixtures
of two list sizes included empty lists. The ratio
tangent and second-order estimate held throughout.
Using the product at **mean ratios** directly
underestimated failure on 139 mixtures even with
at least two possible launches. For example, if
a four-entry initial list has either zero or four
final entries equiprobably, two distinct early
draws fail with probability
\((1+(1-p)^2)/2=(1-p/2)^2+p^2/4\). Reusing one
position likewise gives failure \(1-p\) even
when both launches are on the final list.

### Long-run results

| Linear ms | First passing immediate count in the checked bracket | Early tests | Final-depth tests | Expected early misses upper on good draws, weighted by their probability | Years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2,065,957 | 59,721 | 2,006,236 | 1,972.374 | 145,491.59 |
| 1 | 2,065,701 | 51,955 | 2,013,746 | 1,715.913 | 167,218.82 |

For the immediate schedules the early counts
are fixed throughout the 2–2.2 million bracket
because the screen completes earlier. One more
final test reduces the main failure term by at
least \(p(1-p)^{2200000}>.45p\). The increase
in the missing-test penalty is below .00003 times
\(p\) since the supply gap exceeds 990,000 and
the variance is below 68 million. The whole-draw
penalty is larger throughout the bracket. Thus
the adjacent checks certify the immediate crossing.
Below two million even an entirely final list
would be insufficient. The actual lower bounds
at these two counts are .500000069227 and
.500000148686 to 12 places.

In whole days the backward schedules pass at
53,140,804 and 61,076,658 days. The preceding
days yield .499999951837 and .499999999305.
The figures establish sufficient budgets on
this scheduling grid. The secant calculation
requires just 149 and 144 more final tests
on the immediate schedules, giving **145,502.08
and 167,230.48 years**. For a separate
sensitivity check on the second-order bound,
using the low local rate gives 145,568–167,307
years. Changing generation from 10 to 20 or
50 ns per odd integer gives 145,539–167,267
or 145,683–167,410 years. These scenarios assume
the other modeled hardware rates and timing
allowances. They do not give statistical
confidence intervals for the heuristic.

### Annual limit

On \(2^{20}\) raw positions the price calculation
compares all feasible final cutoffs starting at
43 and all feasible counts. The highest priced
yield at the common .70019531 µs root cost
uses final depth 50 in both cases.

| Linear ms | Tests | Depths by launch | Conditional percent | Secant percent |
| ---: | ---: | --- | ---: | ---: |
| 0 | 10 | 44, 47, 48, 48, 48, 49, 49, 49, 49, 50 | .000257611489 | .000257611478 |
| 1 | 8 | 46, 47, 48, 49, 49, 49, 49, 50 | .000207271638 | .000207271633 |

At .57958984 µs the corresponding probabilities
are .000259242195% and .000208367187%. All
annual figures assume successful execution.
Charging the absolute .002002 loss would leave
a zero guaranteed floor. At final-depth odds
even free TF50 and advance knowledge of which
positions will survive only give .000268077789%
or .000214462289% with those counts. Independent
TF50 tests need **2,585,617** opportunities for
half odds before other losses. Selecting ten
or eight would require about **249,804 or 309,596
times** that per-test probability. No measured
predictor supplies this enrichment.

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_pipeline.py
~~~
