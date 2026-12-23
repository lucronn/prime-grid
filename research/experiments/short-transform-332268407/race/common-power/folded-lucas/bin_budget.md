# Time budget for guessing a root bin only on selected inputs

A predictor answering **1% of draws at 95% precision** could meet the
one-year model for the 65,536-bin task if each draw averaged at most
**13.415 ms** and each shared seed and square fit the separate 10-second
allowance. At 20% coverage the draw allowance rises to 307.835 ms.
The model credits only the first two primes in one cohort. It charges
screening work for every position, including up to 16 primes.

These are price targets. The [bin experiments](bin_signal.md) test
actual predictors. The calculation here verifies stopping rules under
assumed prime accuracy, density and cost. [Replay](bin_budget.py) ·
[All schedules and probabilities](bin_budget.json)

## Choosing a schedule

Each cell below gives milliseconds per raw candidate draw, rounded
down. Coverage is the probability of giving an answer on a uniform
draw from a given prime. Precision is the probability the bin is
correct given that an answer was returned. Both columns specify
minimum rates on every prime searched. All 20 plans have modeled
success above 50.45% after the risk deductions below.

| Coverage | 256 bins, 95% | 65,536 bins, 95% | 256 bins, 100% | 65,536 bins, 100% |
| ---: | ---: | ---: | ---: | ---: |
| 1% | 4.077 | 13.415 | 6.817 | 16.962 |
| 2% | 19.069 | 27.591 | 25.101 | 34.833 |
| 5% | 63.599 | 70.959 | 80.351 | 89.190 |
| 10% | 139.239 | 146.520 | 174.840 | 182.716 |
| 20% | 299.626 | 307.835 | 374.486 | 386.281 |

The plans use a fixed predictor for each modulus. It receives only
\(n\) and the square residue. Fresh independent internal randomness is
allowed. For a uniform \(t\bmod n\), the sampler scores a prediction of
\[
 B_n(t)=\left\lfloor 2K\min(t,n-t)/n\right\rfloor
\]
for \(K=256\) or \(65536\) and canonical \(t\). On a composite in
the [30-bit Riesel list](paired_band.md) the [bin bound](bin_signal.md)
gives
\[
 \Pr(\text{correct})-\Pr(\text{wrong})\le\eta=1/K+2^{-43}.
\]
An abstention contributes zero. A model with low coverage can exploit
a subset of squares on which a reliable answer is easier to obtain.

## Drawing one shared seed at a time

Let \(m=332192808,\ b=m+31,\ n_i=k_i2^m-1\), where
\(k_i=2^{30}+1+6i\). Use the first \(N\) eligible positions in the
saved list. In each raw draw round generate a fresh uniform
\(2b+160=664385838\)-bit integer \(A\) and its ordinary square.
The live positions use
\[
 t_i=k_i^2 2^{m/2} A\bmod n_i,\qquad
 z_i=k_i^3 A^2\bmod n_i .
\]
Indeed \(k_i2^m=1\bmod n_i\), so \(z_i=t_i^2\bmod n_i\).
Only the sampler sees \(A,A^2,t_i\). In particular the predictor sees
the reduced label \(z_i\). The multiplier of \(A\) is invertible.

Every common divisor of two different moduli divides the nonzero
multiplier difference, whose magnitude is less than \(2^{30}\).
The completed sieve makes them coprime. Thus on any two positions
the root pair has total variation distance below \(2^{-160}\)
from independent uniform residues. To see this, reduce \(A\)
modulo \(n_i n_j<2^{2b}\). Each class count is a floor or ceiling
of the mean, and CRT and the two unit multipliers permute the pairs.
The same bound applies to one marginal. Before any stopping decisions,
generate conceptually the whole sequence of seeds. The distance to
two independent uniform sequences of \(kR\) draws is at most
\(\tau=kR\,2^{-160}\). The analysis uses this pairwise bound even
though many more positions share each seed.

For a single rank, a block ends at the first answer or after \(k\)
draws, whichever comes first. A correct answer passes the block.
A wrong answer or an entirely unanswered block fails. Start at score
zero, add one per pass and subtract \(L\) per failure. After the
update, reject at or below zero, advance at \(H\), and reject any
undecided candidate after \(R\) blocks. All live positions consume
exactly one common seed per raw round even when their block boundaries
differ. End on the first advance in round order, breaking ties by rank,
or on exhausting the cohort or total draw cap. An advance requires a
deterministic proof and independent verification.

The following parameters specify the 95% plans. The [results](bin_budget.json)
also give the 100% plans and all intermediate bounds. All 95% plans
use \(L=2\).

| Bins | Coverage | \(k\) | \(H\) | \(R\) | Ranks | Shared squares at most |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 1% | 198 | 544 | 1,600 | 10,750,000 | 316,800 |
| 256 | 2% | 112 | 296 | 768 | 8,400,000 | 86,016 |
| 256 | 5% | 47 | 240 | 576 | 7,700,000 | 27,072 |
| 256 | 10% | 24 | 224 | 512 | 7,300,000 | 12,288 |
| 256 | 20% | 12 | 216 | 480 | 6,900,000 | 5,760 |
| 65,536 | 1% | 258 | 216 | 480 | 7,100,000 | 123,840 |
| 65,536 | 2% | 125 | 216 | 512 | 7,300,000 | 64,000 |
| 65,536 | 5% | 49 | 216 | 512 | 7,350,000 | 25,088 |
| 65,536 | 10% | 24 | 216 | 512 | 7,300,000 | 12,288 |
| 65,536 | 20% | 12 | 216 | 480 | 6,900,000 | 5,760 |

## Block probability and actual draw cost

First use an ideal sequence of independent uniform draws at one
position. If the abstention probability is \(z\), the expected
length of a block is
\[
 D(z)=1+z+\cdots+z^{k-1}.
\]
The pass probability is \(\alpha=D(z)\Pr(\text{correct})\).
Thus for coverage at least \(c\) and precision at least \(r\)
on a prime, \(\alpha\ge r(1-(1-c)^k)\). On a composite,
\[
 \alpha\le \tfrac12(1-z^k+\eta D(z)).
\]
This uses the correct-minus-wrong constraint even if the predictor
answers many more or many fewer times on a composite.

For fixed \(z\) the ideal blocks are independent. The
[directed walk recurrence](shift_budget.md#finite-walks-with-directed-rounding)
at the lower prime endpoint gives retention \(v\) rounded down.
At the upper composite endpoint it gives a false advance bound \(f\)
and a second moment bound \(m_2\) for the number of blocks, charging
advances and timeouts the full \(R\). The same \(m_2\) bounds the
second moment of actual raw work divided by \(k\) before squaring,
because each individual block uses at most \(k\) draws.

### Bounding mean work when an answer ends a block

Charging \(k\) draws for every block overestimates the cost for
predictors that answer often. Extend the score walk on a composite
until it hits zero or below after at least one step. Drop the upper
and time barriers in this extension. Write \(T\) for that block count
and \(S_j\) for the unrestricted score. If \(0<x<1\) and
\[
                 \alpha+(1-\alpha)x^{L+1}\le x,                   \tag{1}
\]
then \(x^{-S_j}\) is a nonnegative supermartingale. The chance of
ever reaching height \(i>0\) is at most \(x^i\), by stopping at the
height or a finite horizon and then taking the limit.

By reversing the first \(j\) increments, \(\Pr(T>j)\) equals the
probability that \(j\) is a strict record high for the unrestricted
walk. The reason is that every reversed partial sum must be positive,
equivalently \(S_j>S_i\) for all \(0\le i<j\). Positive steps are
exactly one, so the total number of strict records after time zero
equals the maximum height. Therefore
\[
 \mathbb E T=1+\sum_{j\ge1}\Pr(T>j)\le1+\sum_{i\ge1}x^i=1/(1-x).
\]
Reaching a block depends only on preceding blocks. Summing expected
block lengths over this stopping time gives a raw mean at most
\(D(z)/(1-x)\), even though a block's length and result can be dependent.

The replay certifies a mean bound \(\mu\) in units of \(k\) draws.
It partitions \(1-z\) into 1,024 equal intervals through \(8/k\)
and one final interval through 1. In each resulting \(z\)-interval
\([l,u]\), it bounds \(D(z)\) above by \(D_+=D(u)\) and
\(\alpha\) above by \((1-l^k+\eta D_+)/2\). All endpoint estimates
round outwards on a grid of step \(2^{-80}\). It checks (1) by
integer arithmetic at \(x=1-D_+/(k\mu)\) and the cell's upper rate.
Increasing \(\mu\) preserves the inequality because the left side
minus \(x\) is convex and zero at one. Bisection finds a certified
\(\mu\) in thousandths. The maximum cell rate also supplies the
composite endpoint for the finite walk.

## Pairwise control of the campaign

Use the [independent rough-number model](paired_band.md#effect-on-the-search).
Each prime probability lies between \(d=160846852/10^{15}\) and
\(d_+=160846853/10^{15}\), using \(e^\gamma 30/\log_2 n_i\).
Let \(X\) be the number of primes. Conditional on their locations,
credit only the first two primes in rank order. The ideal probability
that one advances is bounded below after averaging by
\[
 v\Pr(X\ge1)+v(1-v)\Pr(X\ge2),
\]
with the probabilities evaluated at the smaller common density \(d\).
The joint tape error costs at most \(\tau\). Other primes can also
advance first. The chance that any composite advances costs at most
\(N(f+\tau)<2^{-110}\). The chance of more than 16 primes costs
at most \(\binom N{17}d_+^{17}\), by a union bound over 17-element subsets.

For the workload bound, imagine running every candidate to its own
stopping time. This dominates a run ending early. Charge \(16R\)
units of \(k\) draws for the primes when \(X\le16\). For each
composite let \(Y_i\) be actual draws divided by \(k\), in \([0,R]\),
and \(u_i\le\mu\) its ideal mean. Under ideal joint sampling,
distinct centered products have mean zero. The actual second moment
of \(\sum_i(Y_i-u_i)\) is at most
\[
                    N m_2+2N^2R^2\tau .
\]
Indeed a diagonal term ranges in \([0,R^2]\), and a cross product
in \([-R^2,R^2]\), so the joint tape distance bounds each change.
For a raw cap \(kC\) the overrun risk is thus at most
\[
              \frac{N m_2+2N^2R^2\tau}{(C-16R-N\mu)^2}.
\]
The program requires a positive margin. Subtracting all four risks
gives the reported campaign probability. No independence among those
risks is needed.

The [existing time allowance](screen_band.json) is 27,023,977 seconds
after the measured sieve and two proof slots priced at 2,256,001
seconds each using the Mersenne proxy. Reserve ten seconds for each
of the \(kR\) shared seeds and its ordinary square. Divide the
remaining time by \(kC\). That per-draw price must cover reductions,
sampling, bin prediction, tracking the live positions, communication
and all other overhead. Both the shared-operation allowance and the
candidate costs are conditional. The schedules compare feasible
parameter choices within the model and make no optimality claim.

For example the 65,536-bin, 1%-coverage, 95%-precision plan charges
1,238,400 shared seconds and at most 1,922,100,000 individual draws.
The composite block pass ceiling is 50.0245976% and prime retention is
at least 63.6818271%. The workload overrun bound is 0.1781846% and
the modeled success floor is 50.4938307%.

## Replay

The program independently enumerates 26,244 short tapes of correct,
wrong and abstaining draws for two distributions and two loss values.
It checks the exact advance rates against both directed recurrences
and verifies the finite work bounds. The first run took 0.72 seconds
on one low-priority CPU thread.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B bin_budget.py
