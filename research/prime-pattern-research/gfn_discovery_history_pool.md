# What can pooled prime reports support when the ranking varies?

## Protocol · December 23, 2026

The [fraction calculation](gfn_discovery_history_retention.md)
assumes a minimum retained share within every pool. Instead,
allow the ranking to be backwards in some pools. Ask whether
one can still choose an order that reduces the cost of discovery
and proof. Condition on the same supply model and keep the
same retry, confirmation, proof and scoring charges.

* Use the five-sixths split. First test the earlier hypothetical
  density 1.10 above and .50 below the split, giving 11/12 of
  all positive reports above it. Give the two groups a common
  hidden state. Put all conditional probability in one group
  per state. Check whether **any** order using only rank and
  earlier misses can certify the 5% target, even with the
  cheapest primary tariff and perfect recovery. Test integer
  allocations, a discrete proof and direct small decision trees.
* Test replacing highest first with a mixed order that hedges
  against the low group carrying every discovery. Exploratory
  fixed-stock calculations found a crossover near .877 retained
  share for the 1% budget. Test .85, .86, .877 and 11/12 with
  random stock, every recovery prefix, S up to four times the
  per-pool mean floor and no per-pool retention floor. Reconstruct
  the two important cases independently. A fixed-price decision
  needs an attained certificate for the proposed order and an
  explicit counterexample for the competing order.
* Allow retained primes to be reported up to 1.05, 1.10 and 1.25
  times as often. Test an additional constraint on the chance
  of missing a second positive in the same pool given a first
  missed positive. Find the crossing at 5% and assess the earlier
  [n=17 masks](gfn_discovery_history_support.md) via their 48
  published block summaries. These are retrospective diagnostics.
  They cannot establish the score or its transfer to prize size.
* Use integer quotas, charge a full extra day for ranking, and
  keep the original .500089126765061 delivered probability target.
  Run on one low-priority M4 thread, with no fresh outcomes,
  accelerator allocation or cloud work. Keep all reserved data
  sealed. Require direct enumeration and independent arithmetic
  for any improvement. Preserve the baseline until demonstrated
  performance on actual candidates supports a change.

### Follow-up before measuring the new quota

The previous 80% block summaries gave 59 misses from 309 for
the score. The fraction of second missed reports given a first
miss was .23826. Recompute the frozen n=16 weights and evaluate
at five sixths on n=17, retaining the first 30-bit ranking,
the two priority controls and the within-31-bit ranking, all
at the same absolute quota. Require a match to the old masks
at the old quota and an independent recount of the new selections
using the report scores as thresholds. Use each block's original
pool as denominator for the five-sixths experiment. Check what
remains after conditioning on the known extension.

This is a retrospective rejection check. To warrant a new
experiment require retention above .877 on the original list,
lift above 1.0524 within the extension (the same relative
improvement over uniform), a win over the matched direct control,
and have the 95% whole-block lower bootstrap percentile exceed
the relevant threshold on both. Use 16,383 PCG64 draws of 48
blocks with seed 20261223115. Compare the expected number of
reports included by the proposed 1% mix, highest first and uniform
ordering at the same number of test slots at nominal stock.
Use fractional draws for these descriptive expectations. No
re-use of these reports as fresh validation.

## Results

**Retire the score.** After matching the earlier trained weights
and 80% masks, the [new quota replay](gfn_discovery_history_pool_rank.py)
retained **255 of 309** n=17 prime reports. It needed at least
271 even for the .877 point estimate. The direct extension with
the old fixed priority kept 276 at the identical quota. Keep the
incumbent **93,490.705158 conditional T4-years** at modeled
probability .500089126765061 of discovery and proof.

The [mixed order](gfn_discovery_history_pool.py) does give a
stronger guarantee for a hypothetical score. In a model with
87.7% of probability in the highest five sixths *on average*,
take **1,415,430 high and 149,270 low** at the 1% budget if
both groups have enough. The delivered probability is at least
.500101594590307. In one allowed population, exhausting the
high group first gives only .500076562712876 under the same
accounting. Even with perfect recovery that order would miss
the target after the common debit.

### Historical transfer at five sixths

The n=16 training table used 33,808,658 survivors and 960
reports. Its digest matched the [prior run](gfn_discovery_history_support.md#frozen-before-the-n17-intersection).
The n=17 pools had 19,938,265 and 19,284,396 survivors at 30
and 31 bits, respectively. Each arm bought 16,615,199 positions
in 48 blocks, using the floor of five sixths of the original
30-bit count per block. For every report, counting all positions
ahead in its own group agreed with partition selection, including
priority tie breaks. The four masks in study order packed with
low-bit-first bytes per block and arm have SHA-256
`0316b777b8e5511cc01b5981ae82c99cd8af74337f2031db4d5d06510b9a7c1d`.

| Order | Reports | Uniform mean in own pool | Lift | 95% block interval | Upper p | Second miss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Priority | 267 | 257.500 | 1.03689 | .99113–1.07961 | .08213 | .13941 |
| Score | 255 | 257.500 | .99029 | .92765–1.05000 | .68124 | .22587 |
| Extension then priority | 276 | 266.229 | 1.03670 | .99735–1.07348 | .05966 | .09604 |
| Extension then score | 269 | 266.229 | 1.01041 | .95890–1.05776 | .36061 | .16427 |

The upper tails condition on each block's number of reports
and use a hypergeometric convolution. If a block has h reports,
of which j are missed, each missed report has $(j-1)/(h-1)$
chance of another omission on a uniform distinct second report.
Average this over first misses in blocks with at least two
reports. At the old quota the corresponding fractions were
.13587, .23826, .13617 and .22580. These estimates condition on
the reports observed. They can fluctuate below the population
minimum for independent draws, particularly in small blocks.

For the descriptive mix, set the total tested fraction to
1,564,700 / 1,723,754 and the high draws to 1,415,430 / 1,723,754
of each original block, correcting for the actual tier sizes.
For highest first, exhaust the top group and fill from below.
Uniform sampling expects 280.49 historical reports. In arm
order the mixed estimates are 284.91, 279.32, 289.11 and 285.84.
Highest first gives 285.75, 279.10, 290.73 and 286.85. A 31-bit
extension is a known screening advantage on this earlier pool.
Its effect cannot be added again after the target screen.

## A failure of the pooled interpretation

Use the [independent counterexample](gfn_discovery_history_pool_check.py)
with $C=1,723,758$ candidates, $f=5/6$, $H=fC=1,436,465$ and
$C-H=287,293$. Under the same whole-pool floor
$p=4.42003573679943\cdot10^{-7}$, fix two possible populations.
With probability q each high candidate has probability $a=p/f$
and each low candidate zero. Otherwise each low candidate
has probability $b_0=p/(1-f)$ and each high candidate zero.
Conditional on population the indicators are independent.
The ordering sees ranks and past hits or misses. It cannot
see which population occurred. Additional features revealing
the population would change this experiment.

For $q=11/12$ the pooled retention curve at **every** rank
fraction x on the list is $\min(1.10x,1-.5(1-x))$, exactly
the favorable curve from the earlier sample-size calculation.
For any rule with k trials fix its random choices and follow
the all-miss path. If it buys j distinct high candidates,
the chance of at least one discovery is

$$
1-q(1-a)^j-(1-q)(1-b_0)^{k-j}.
$$

Repeated tests cannot improve true discovery on this path.
The optimal prefixes merge the two decreasing sequences
$qa(1-a)^i$ and $(1-q)b_0(1-b_0)^i$ up to the corresponding
group sizes. This gives one order for all prefix lengths,
including for policies that adapt to previous misses.

For the 5% target the upper tariff funds 1,500,163 jobs.
Even taking the lower tariff allows only 1,502,588 under the
same grants, fees and ranking day. The best possible gross
probabilities are .501741925590251 and .502193103208667.
The pre-debit requirement is .503103347065061. With perfect
recovery the first passing count is 1,507,529, at least
89,102.225622 modeled T4-years. Thus pooled retention alone
cannot justify that 5% saving, regardless of rank cutoff.
This is a counterexample under the specified stock, pool and
price assumptions. It makes no assertion about the actual
prime flags.

In the fixed-stock, exact-total model the two-state law also
gives the worst case at the tested optimal prefixes. With U
the high probability share, independent uniform permutations
within each group give conditional miss probability at most
$g(U)=(1-aU)^j(1-b_0(1-U))^{k-j}$ by Maclaurin's inequality.
The checker verifies

$$
ja-(k-j)b_0/(1-b_0)>
\sqrt{j(a/(1-a))^2+(k-j)(b_0/(1-b_0))^2}
$$

for these prefixes. Thus $\log g$ has negative derivative
bounded away from zero by the left side, and the magnitude
of its second derivative is bounded by the square of the
right side. Hence g decreases and is convex, and its chord
between 0 and 1 bounds the mean miss probability when $EU\ge q$.
The example attains that chord.

### When one more observation matters

Put $V=1-U$. Write z for $1-q$. For fixed stock and total,
a second independent draw from the same pool after an omission
has miss probability $b=EV^2/EV$. To construct a specified b,
take $v=z(1-b)/(1-z)$ and set $V=1$ with probability
$(z-v)/(1-v)$ and $V=v$ otherwise. Use individual rates
$p(1-V)/f$ and $pV/(1-f)$. This leaves the entire pooled
retention curve unchanged. Failure is now a positive sum
of two exponential functions of j. The final forward difference
is negative in the following examples, so top-first is best.

At $q=11/12$ and $b=.839$ the best gross probability with
1,500,163 jobs is .503100815363846, below the requirement.
At $b=.890$ even the 1,502,588-job case gives .503098558313368.
The sufficient bound below reaches .781605 for the first
budget. The gap to .839 remains open.

## Mixed order with variable survivor counts

Use the original [screening and recovery costs](gfn_family_intervals.md)
with the [ranking allowance and tariffs](gfn_discovery_history_support_price.py).
Write $C\le R=3,591,155$ for the random stock after the 82.6875-bit
screen on the specified prefix. Assume $EC=\nu\ge\mu=1,723,754$
and $E(C-\nu)^4\le M=296685911231456280231719385/2199014866952$.
Conditional on the pool and scores, use independent indicators
with total expected hits $pCS$, $1\le S\le A=4$. This upper
bound is an additional assumption. The high share U may vary
arbitrarily and may be zero. Assume only

$$
E[CSV]\le(1-q)E[CS],\qquad E[CSV^2]\le b E[CSV].
$$

The first inequality weights pools by their total probability
of discovery. For the second, draw a typical positive from
this pooled population and then another independent draw
from the same pool's normalized probability distribution.
The conditional second miss is at most b. Setting $b=1$ requires
no pair evidence. Counting all pairs equally across pools
would instead favor pools with a large number of reports.

For each prefix k put $W=\mu-6000$ and choose a design share
$r>f$. Define

$$
\lambda=\frac1p\log\frac{r(1-f)}{f(1-r)},\quad
y_1=\min(W,k/f,k+(1-f)\lambda),\qquad
y_0=(k-fy_1)/(1-f).
$$

The unconstrained difference $\lambda$ equalizes marginal
returns in the exponential approximation to the two-state
law. The cap limits damage from random shortages. The
actual proposal takes $\lfloor fy_1\rfloor$ high jobs, clipped
between $\max(0,k-C+H)$ and $\min(k,H)$ when $k\le C$, with
$H=\lfloor f C\rfloor$. Take all jobs if $k>C$. Both planned
counts are nondecreasing with increments at most one, and
clipping to the group sizes preserves this property. Thus
one pair of independent random permutations and one merge
rule realize all the recovery prefixes.

### Rounding and stock charges

Let $F(x)=1-\exp(-px)$. If i labels one group, divide its
draw count by its actual fraction of the pool. The result is
at least $\min(C,y_i)-1/f_i$ for every nonempty group, with
$f_1=f$ and $f_0=1-f$. For high draws use $H\le fC$ and round
down once. For low draws before saturation use $C-H\le(1-f)C+1$
and $k-\lfloor f y_1\rfloor\ge(1-f)y_0$. Saturation gives
exactly C. The argument also covers a shortage of both groups.
With $x=y_1-(y_1-y_0)V$, the expected sum of probabilities
tested is at least $pS[\min(1,C/W)x-1/\min(f,1-f)]$.
Maclaurin within groups and $1-u\le\exp(-u)$ therefore give
a discovery lower bound from $F(Sx)$. By concavity at zero
and the slope bound, the total correction to subtract is at most

$$
J(6000)/W+Ap/\min(f,1-f),\qquad J(t)=27M/(256t^3).
$$

Here $E(\nu-C-t)_+\le J(t)$ follows by maximizing
$(y-t)_+/y^4$ over positive y. The correction is .000048959187.
We use p in the exponential because the tested mean can be
below the population mean. No extrapolation of a positive
lift to every pool is required.

### A bound using ordinary pooled reports

Sums below use the original nonnegative [recovery weights](gfn_prefix_recovery.py)
$w_k$ of total at most one. With $\delta=y_1-y_0$ varying
by k define

$$
\begin{aligned}
D_1&=\sum w_k F(y_1),&
d&=\sum w_k[F(y_1)-F(y_0)],\\
m&=\sum w_k p\delta\exp(-py_1),&
c&=\sum w_k[F(Ay_1)-F(y_1)]/(A-1).
\end{aligned}
$$

Put $\ell(V)=mV+(d-m)V^2$ and $L=(1-q)[m+(d-m)b]$.
At $S=1$ the loss from $D_1$ is at most $\ell(V)$ by
expanding $\exp(p\delta V)-1$ and using $V^j\le V^2$ for
$j\ge2$. The extra benefit for $S\ge1$ is at least
$c(S-1)U$. Indeed, $x\ge Uy_1$ and $x\le y_1$, so
$\exp(-px)[1-\exp(-p(S-1)x)]$ is at least U times the
same expression at $y_1$ by concavity of the bracket. Apply
the chord in S between 1 and A.

From the two pooled inequalities, $E[CS\ell]\le L E[CS]$.
If $L\le m$, then $L-\ell(V)\le LU$. Consequently

$$
E[C\ell]\le L\nu + L R\, E[(S-1)U].
$$

Take $t=4400$. Since $0\le\ell\le d$, we have
$(\nu-t)E\ell\le E[C\ell]+d J(t)$. Thus if
$c(\mu-t)\ge LR$, the benefit of higher-rate pools pays
the entire extra weighting term. Subtracting the common
debit and the stock and rounding charges gives the certificate

$$
D_1-\frac{\mu L+d J(t)}{\mu-t}
-\frac{J(6000)}W-\frac{Ap}{\min(f,1-f)}
-\mathrm{debit}.
$$

This allows C, S and U to depend on one another. It still
requires the stated joint model and the original incident
and proof assumptions. For $r=q=.877$ at the 1% price the
four constants $D_1,d,m,c$ are .527980741, .201082404,
.167507864 and .140789690. For $r=q=11/12$ at the 5% price
they are .531977397, .365416913, .270068089 and .140010796.

## Price and reporting sensitivity

The following schedules use $r=q$. Each row passes at the
reported integer and fails our sufficient bound one job lower.
These are witnesses under the selected cap and merge rule.
Integer retry grants may make individual thresholds irregular.

| Assumed q | Pair limit b | Primaries | High planned | Grants | Upper T4-years | Saving vs reference |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| .850 | 1 | 1,580,283 | 1,356,231 | 3,148,003 | 93,458.758 | .03417% |
| .860 | 1 | 1,576,405 | 1,378,354 | 3,140,296 | 93,234.045 | .27453% |
| .877 | 1 | 1,564,644 | 1,415,383 | 3,116,924 | 92,552.548 | 1.00348% |
| 11/12 | .5 | 1,484,830 | 1,431,461 | 2,958,309 | 87,927.683 | 5.95035% |

At .850 the fixed-stock example requires at least 1,588,836
top-first primaries even with perfect recovery. Its lower
tariff is 93,810.288 years, **351.53 years more** than the mixed
upper bound at that share. At .860 the corresponding difference
is 93,346.123 − 93,234.045 = 112.08 years. The comparisons
keep the funded grants and all other charges on both sides.
At .877 the job counts still separate but the tariff ranges
overlap. The potential savings are conditional on calibrated
scores that have yet to be found.

For the bias sensitivity keep the same design r and counts as
at the 1% and 5% budget caps. If r is an observed population
share and the aggregate reporting probability for a retained
positive is at most w times that of an omitted one, use
$q=r/[r+w(1-r)]$ in the certificate. The second miss bound
must still apply to the **true** distribution. The table gives
the largest sufficient b. A negative crossing means none.

| Relative reporting w | .877 observed, 1,564,700 jobs | 11/12 observed, 1,500,163 jobs |
| ---: | ---: | ---: |
| 1 | 1 | .781605 |
| 1.05 | .752768 | .623850 |
| 1.10 | .525274 | .480436 |
| 1.25 | none | .119033 |

At 11/12 and 1,500,163 the certificate is .498349377071097
without pair information and .502332411699602 with $b=.5$.
An independent 76-digit calculation found a sufficient crossing
at .7816050001784347034. The empirical fractions in the historical
table have sampling and transfer uncertainty. They cannot be
substituted for population bounds.

## Checks and reproduction

The [independent calculation](gfn_discovery_history_pool_check.py)
checked 2,916 allocations and 384 complete adaptive depth-three
trees. The primary computation checked 91,800 small integer
prefixes and 4,239 two-pool laws against direct products, 864
with a component below the average retention requirement.
The two calculations agreed on all four designated scores and
the pair threshold, using shared price and recovery inputs.

Run with the [pinned environment](gfn_discovery_history_support.md#reproduction).
Use the original frozen masks and ten-column C++ replay there
as inputs to the first and last commands.

~~~sh
python -B gfn_discovery_history_pool.py --blocks "$scratch/verified.txt"
python -B gfn_discovery_history_pool_check.py
python -B gfn_discovery_history_pool_rank.py "$scratch/lists.bin"
~~~

Final M4 CPU / elapsed seconds were 2.23 / 2.33, 1.13 / 1.17
and 16.91 / 18.19 respectively, one low-priority thread. Peak
resident memory was 435,240,960 bytes. Development runs are
additional. No GPU, paid compute, new full-size primality test
or reserved outcome was used.

## Separate timing control on archived T4 runs

A second hypothesis was that detecting the faster implementation
during warm-up might reduce the cost of the main repeated square.
Use the [two middle comparisons](gfn_family_column_middle.md)
and [two older column comparisons](gfn_family_column_review.py).
Check the four stored report digests. For each device run compare
its deployed arm with the previous arm, using GPU time in rounds
0 and 1 to select the arm for rounds 2 through 7. Each round is
1,584 steps on the d = 484 control. The middle trials call the
previous staged implementation K, whereas the older trials call
it R and use K for its predecessor.

| Trial | Deployed | Warm GPU ms, deployed / previous | Scored GPU ms, deployed / previous |
| --- | --- | ---: | ---: |
| Middle | B | 11,846.137 / 11,925.263 | 35,616.148 / 35,844.505 |
| Middle confirmation | B | 9,932.938 / 10,041.841 | 30,063.308 / 30,586.480 |
| Connected | R | 11,933.321 / 12,138.493 | 35,497.981 / 36,202.938 |
| Connected confirmation | R | 9,917.069 / 10,144.788 | 29,581.380 / 30,246.403 |

The rule always chose the deployed implementation. The same
choice minimized aggregate GPU and elapsed times on every run.
It saved zero before charging for warm-up. An exploratory
extension allowed even the failed N arm in the two middle
comparisons and picked the best recorded time separately at
every scored round with perfect hindsight. This saved just
2.843750 ms of 35,616.147949 on the first GPU clock and zero
elsewhere. Including publication and restore on the elapsed
clock gave 3.259943 ms of 35,728.368837 and zero elsewhere.
Changing implementations for free is optimistic. These are
empirical limits on this menu under the recorded conditions.

To reproduce from local receipts, under the race directory
in [the archive helper](mersenne_guarded_replay.py), read the
single report.json per run under cuda-gfn-family-column- with
suffix middle, middle-confirm, connected and confirm. Require a
final round 7 match at step 6,364 and eight BEGIN records of
width 1,584. In the trial text sum TIMED fields 4 and 5
(one-based) by round and arm for GPU and elapsed milliseconds.
For the inclusive comparison add BOUNDARY fields 4 and 5 to
elapsed before minimizing by arm. Redraw is common to the
arms and excluded from these denominators. Decimal replay
took .05 CPU / .07 elapsed seconds. No new assignment.
