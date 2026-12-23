# A mirrored divisor score on confirmed Mersenne discoveries

Six of 12 historical winners ranked in the top tenth of their matched
groups by \(x(p)=\tau(p-1)/\tau(p+1)\), where \(\tau\) counts positive
divisors. Five did so even when given the worst rank in each tie.
The highest-ranked winner placed 111th of 6,820, or 1.63%. Selecting
13 of the 60,057 archived prize candidates reaches the top 0.02165%.

The older comparison gave two top-tenth placements in ten groups.
Both larger known winners fell outside their top tenths even with
favorable tie breaking. Alternative scores fit the twelve primary
cases at least as closely and picked different leaders. The evidence
leaves the extreme ranking unresolved. [Offline replay](grid_select_conditional.py)

## Populations and fixed score

The local GIMPS list has confirmed ordinals through \(p=82,589,933\)
and marks the ranking of \(p=136,279,841\) provisional. The primary
sample uses all 12 winners at \(10^7\le p<8\cdot10^7\), each in a
different million-wide band. The compressed source is
[primes.html.gz](../../ll-prefix/primes.html.gz). Decompressed SHA-256 is
9ee4a7cc913a887b376368fdc94a5d1d075d43dce266bb21292641ee996ca9c4.
[GIMPS list](https://www.mersenne.org/primes/)

For a winner in band j use all prime exponents in that band with its
residue modulo 24. The sieve rejects exponents if \(kp+1\) divides
\(2^p-1\) for any even \(2\le k\le38\). Every prime divisor has
this form for some even k by the order of two. A divisor below
\(40p+1\) must itself be prime, since \((2p+1)^2>40p+1\). It is
\(\pm1\bmod8\) by quadratic reciprocity. These facts allow inexpensive
prefilters before the modular checks.

The reference model conditions on one winner per matched group. Give
each remaining exponent weight \(w_p\) proportional to \(\log(40p)/p\)
and normalize each group to one. This is a rough-number heuristic
after the screen. Assume independent choices across groups. Rank by
decreasing x, breaking ties by increasing p. For a group with n
survivors sum the reference weights of the first \(\lfloor n/10\rfloor\)
to get its reference success probability. Convolution of these
Bernoulli distributions gives the upper tail for the recorded number
of successes.

For comparison the likelihood ratio of the actual winning positions
under a reweighting f against the reference is
\[
 \Lambda(f)=\prod_j
 \frac{f(p_j)}{\sum_{p\in j}w_p f(p)}.
\]
The published comparison transfers the [earlier parameter](proth_recent_research.md)
\(\theta=0.593255130346\) in \(1-\theta+\theta\tau(p-1)/\log p\).
All comparisons here are retrospective. The winner list and published
hypothesis were already available when the score was chosen. The
reference tails are specific to these rules and omit any adjustment
for the many previous selection experiments.

| Group | Before screen | After screen | Top tenth | Reference tail | Mirror likelihood ratio | Transferred published weight |
|---|---:|---:|---:|---:|---:|---:|
| Primary | 86,298 | 75,611 | 6/12 | 0.0005433 | 440.03 | 33.92 |
| Older, \(10^5\le p<10^7\) | 4,791 | 4,133 | 2/10 | 0.25538 | 0.1829 | 1.451 |
| Primary without residue matching | 690,605 | 600,432 | 5/12 | 0.004330 | 23.62 | 50.81 |

The older windows use the same first two decimal digits of p, giving
widths 10,000 and 100,000. As an additional sensitivity check, match
exactly on \(\tau(p-1)\) inside each group. The likelihood ratios for
the residual \(1/\tau(p+1)\) are then 11.70, 0.311 and 1.284 in the
same row order. One primary group has only two entries at its precise
divisor count.

## Can a different monotone score reach the first 14?

The [December 19 census](grid_census.md#one-year-of-direct-tests) puts
14 full tests inside an optimistic one-year budget. Take **any** score
depending on \(p,\tau(p-1),\tau(p+1)\) that weakly favors smaller p, more
divisors of \(p-1\) and fewer divisors of \(p+1\). Break ties by smaller p.
Even allowing a different score fitted after seeing each winner, **zero of
the 12 primary winners** can enter the first 14 within their respective
matched groups. The best possible ranks in order of increasing winner are

~~~
960  22  179  72  226  107  50  163  83  114  237  627
~~~

For a winner p, every smaller surviving exponent s in the group with
\(\tau(s-1)\ge\tau(p-1)\) and \(\tau(s+1)\le\tau(p+1)\) must precede it.
One plus this count is attainable. Give score one to every exponent meeting
both divisor thresholds and zero to the rest. Sorting by that score and
then by exponent reproduced all 12 counts. This winner-specific construction
measures what even perfect tuning could achieve on the recorded cases.

At the two larger exponents below the best possible ranks are 1,182
and 400. In the older sample, five of ten winners can reach the first
14, with group sizes of just 72 to 817. The primary group sizes are
5,630 to 6,820. These historical ranks do not give a probability for a
new exponent. Other features or different monotonicity assumptions would
require their own comparison.

## Sensitivity to the two larger known winners

Use the same residue, screen, raw score and increasing-p tie break in
the fixed bands \([82,83)\) million and \([136,137)\) million.

| Exponent | Before screen | After screen | \(x\) | Rank | All ranks tied at \(x\) | Raw likelihood ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 82,589,933 | 6,882 | 6,012 | 12/16 | 2,826 | 2,189–3,246 | 0.660718 |
| 136,279,841 | 6,672 | 5,841 | 24/16 | 2,060 | 2,002–2,183 | 0.843531 |

Their joint raw-score likelihood ratio is **0.557336**. The first
band extends past the last confirmed ordinal. The second contains the
provisionally ranked discovery. The archived GIMPS list flags incomplete
coverage between them. These positions are a sensitivity check only,
since the one-winner-per-band premise is uncertain here.

## Transfer to the 100-million-digit interval

For the [December 15 PrimeNet archive](../../../../prime-candidate-shortcut/20261215/effort-ranking.json)
reuse the rough weights \(b_p\) of the 60,057 screened entries. The
earlier calculation accounts for recorded trial depth and a survival
estimate. Its total expected prime count is 0.02485202. Preserve this
mass separately in each residue class \(r\bmod24\) since the primary
historical comparison conditioned on that class. Define
\[
 P_p(f)=b_p f(p)\frac{\sum_{i\in r}b_i}{\sum_{i\in r}b_i f(i)}.
\]
Taking a score measured on a much shallower screen to these survivors
is an additional assumption. Each column of probabilities assumes
independent full tests on the highest weights. The 12-slot plan
reserves one of the 13 annual T4 slots for another check.

| Score | Primary likelihood ratio | Leading exponent | Modeled 12 slots | Modeled 13 slots |
|---|---:|---:|---:|---:|
| Baseline archive weights | 1 | 335,064,503 | 0.000556% | 0.000602% |
| \(x\) | 440.03 | 333,178,301 | 0.01196% | 0.01273% |
| \(\min(x,24)\) | 655.79 | 333,996,251 | 0.00911% | 0.00974% |
| 9 for the top tenth, 1 elsewhere | 457.66 | 335,068,133 | 0.00278% | 0.00301% |

The last two rules are post hoc stress tests. Twenty-four is the
largest x of the twelve winners. The raw matched leader has x = 36.
With global normalization across classes, the raw ratio instead picks
335,134,801 with x = 240 and gives a 13-slot estimate of 0.02566%.
The unconditional historical comparison in the third row above is
the closer analogue for that extrapolation.

## A bound across all mirror powers in a likelihood range

For \(f=x^\alpha,\ \alpha\ge0\), the primary log likelihood ratio
is concave. Its maximum is at 1.00068. The upper solution of
\(\Lambda=1/20\) is 2.33527, with \(\Lambda(2.34)=0.047084\).
For fixed groups and the assumed model at a specific power,
\(1/\Lambda\) has expectation one under that power. Markov's inequality
therefore excludes the true power with probability at most 5% when
discarding powers below this likelihood threshold in a fixed test.
The retrospective choice of problem and transfer across screens limit
this interpretation to a model sensitivity calculation.

Consider every \(0\le\alpha\le2.34\), including values above the
likelihood cutoff. In each residue class, k selected entries have
baseline mass at most the sum of its k largest \(b_i\). Grant that
entire mass and allow it to be filled fractionally in descending x
order. For a given baseline mass this maximizes the reweighted mass,
by swapping any lower x for a higher x. The normalized mass of the
resulting upper tail is nondecreasing in \(\alpha\), because its
derivative is the covariance of its selection fraction and \(\log x\)
under the tilted distribution. Both increase with x. It suffices to
evaluate these fractional allocations at 2.34.

A dynamic program maximizes the sum of class bounds over all allocations
of slots. The resulting **union bounds are 0.18215% for 12 slots
and 0.19020% for 13** on this archive, assuming the proposed marginal
weights. This argument needs no independence between full tests.
It covers only the power family and the specified normalization.
The replay checked 2,695 choices on a smaller population and reduced
the zero-power calculation to the ordinary top 13. The single-thread
replay including both larger exponents used 7.424 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_select_conditional.py
~~~
