# How many prime reports would justify a cheaper search?

## Design before model evaluation · December 23, 2026

The [preceding study](gfn_discovery_history_support.md) asked
whether a ranking beats uniform selection. Test the higher bar
of supporting a specific reduction in the projected cost of
discovery and proof. Work from public constants and aggregate
counts alone. Keep the n=18 reports and deeper target outcomes
sealed. Use one low-priority CPU thread and no paid compute.

* Keep the delivery target, retry schedule, proof, independent
  replay, maximum class tariffs and extra ranking day from the
  [80% calculation](gfn_discovery_history_support_price.py).
  For 1%, 5% and 10% savings, fix the primary count at the
  crossing of the upper tariff for that budget. Calculate a
  sufficient retention of total discovery probability for each
  selected fraction. Randomize order within both tiers and allow
  the actual survivor count to vary.
* For a hypothetical score, let the best fraction f retain
  $r(f)=\min(Kf,1-e(1-f))$ of the prime reports. Evaluate
  $(K,e)$ equal to (1.05, .5), (1.10, .5), (1.10, 0),
  (1.20, .25) and (1.20, .5). These optimistic envelopes specify
  power alternatives. Compare the fixed fraction .8 with a
  fraction chosen continuously in advance. Include a retrospective
  check of the earlier 30-to-31-bit screen.
* Assume independent, equally ascertained positive reports for
  this planning calculation. For one prespecified score, fraction,
  saving and sample size, require an integer upper-tail test of size
  strictly below .025 and power at least .80. Minimize the number
  of reports. Bound all smaller samples by a randomized test, then
  check integer cutoffs without assuming monotone deterministic
  power. Validate with direct finite sums, small exhaustive searches
  and heterogeneous probability panels.
* A viable design still needs an independently justified transfer
  to the target pool, pricing of the actual score and prospective
  evidence. None of these calculations trains a predictor.

## Results

For the hypothetical score with $K=1.10$ and $e=.5$, a study
aiming to support a **5% modeled cost reduction** needs 20,040
independent positive reports at the old 80% quota. Prespecifying
a quota near five sixths brings the minimum to **1,390**.
The score would need to retain at least 1,266 of those reports.
This is a 14.42-fold reduction in validation sample size. The
hypothesis about the score is still open. Keep the search estimate
at **93,490.705158 conditional T4-years** for modeled delivery
.500089126765061.

The [calculation](gfn_discovery_history_retention.py) uses 442,688,211,600
screening windows at 82.6875 bits, 3,591,155 shallow candidates and
the class capacities in the [existing price model](gfn_family_intervals.md).
Each row fixes one funded schedule. The next primary exceeds the
specified price cap under the same upper tariff.

| Saving | Primaries | Retry grants | Upper T4-years | Required share at 80% |
| ---: | ---: | ---: | ---: | ---: |
| 1% | 1,564,700 | 3,117,035 | 92,555.793 | .8221432924 |
| 5% | 1,500,163 | 2,988,780 | 88,816.162 | .8734794218 |
| 10% | 1,419,491 | 2,828,456 | 84,141.578 | .9070253946 |

In the table below each cell gives minimum positive reports
**at 80% / with a prespecified optimized fraction**. A dash means
the assumed alternative cannot clear the sufficient economic
threshold at that budget, even with unlimited reports. The minimum
is over deterministic upper-tail tests in this design.

| Top density K | Tail density e | 1% | 5% | 10% |
| ---: | ---: | ---: | ---: | ---: |
| 1.05 | .50 | 3,477 / 389 | — | — |
| 1.10 | .50 | 306 / 194 | 20,040 / 1,390 | — |
| 1.10 | 0 | 306 / 42 | 20,040 / 83 | — |
| 1.20 | .25 | 55 / 44 | 111 / 104 | 288 / 273 |
| 1.20 | .50 | 162 / 102 | 1,140 / 752 | — |

The full-precision fractions are in the DESIGN lines of the
replay. Each rounded entry below has power .80 at the unrounded
design. The lower bound allows randomization at a boundary count.

| Saving | K | e | Fraction f | Null limit q | Assumed r | Required hits / reports | Size | Lower bound |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1% | 1.05 | .50 | .90816943 | .91857226 | .95357790 | 368 / 389 | .024650 | 384 |
| 1% | 1.10 | .50 | .83273336 | .85125256 | .91600670 | 175 / 194 | .024928 | 194 |
| 1% | 1.10 | 0 | .90427377 | .91487901 | .99470115 | 42 / 42 | .023838 | 42 |
| 1% | 1.20 | .25 | .78947200 | .81278091 | .94736640 | 41 / 44 | .024407 | 44 |
| 1% | 1.20 | .50 | .71440617 | .74602608 | .85720308 | 85 / 102 | .024241 | 102 |
| 5% | 1.10 | .50 | .83331003 | .89455149 | .91664103 | 1,266 / 1,390 | .024908 | 1,389 |
| 5% | 1.10 | 0 | .90665012 | .95629704 | .99731513 | 83 / 83 | .024502 | 83 |
| 5% | 1.20 | .25 | .78833820 | .86610212 | .94600584 | 97 / 104 | .024795 | 103 |
| 5% | 1.20 | .50 | .71425184 | .81923483 | .85710220 | 637 / 752 | .024612 | 750 |
| 10% | 1.20 | .25 | .78926013 | .90203266 | .94711216 | 256 / 273 | .024586 | 272 |

### Why a few percentage points matter

At a 5% saving and 80% quota, the alternative .88 has just
.006521 of headroom over the threshold .873479. Near five
sixths the gap is .02209. For a sensitivity check suggested by
these results, mix 10% uniform reports into the (1.10, .5)
alternative. The 80% quota now gives .872, below the threshold.
The best test still works at 3,353 of 3,707 reports with
$f=.83335916$, size .024942 and power .80. In general, mixing
in a fraction t of uniform draws changes K to $1+(1-t)(K-1)$
and e to $1-(1-t)(1-e)$, preserving the intersection of the
two lines. The limiting dilution is $(r-q)/(r-f)$ at that
intersection, here 26.52% versus 8.15% at the fixed quota.

The earlier exact extension kept all 309 reports in a fraction
19,284,396 / 19,938,265 of the old pool. At this fraction the 1%
budget needs .97809081 share. Under the idealized null, keeping
all 309 has probability at most .00106455. Even perfect retention
here cannot meet the 5% or 10% thresholds. This is a retrospective
diagnostic. A 31-bit screen applied to a 30-bit pool does not give
the same increment after the target campaign's 82.6875-bit work.

## A bound allowing any retention fraction

For each realized pool of C survivors and its scores, assume
independent discovery indicators with mean across the pool at
least $p=1-\exp(-h)$, $h=4.420036713635514\cdot10^{-7}$.
The first $H=\lfloor fC\rfloor$ positions must hold at least
share $u\ge f$ of the total discovery probability when $H>0$.
This condition is stronger than a pooled average. Choose the
fraction before seeing outcomes. Require $fk\ge1$ for every
recovery prefix k so if $H=0$ the entire pool fits. Order the
two groups independently and uniformly within each.

Put $a=(u-f)/(1-f)$, $L=u/f$ and $m=\min(k,C)$. For $k\le H$
the expected sum of probabilities in the tested prefix is at
least $kpL$. For $k>H$ and $C>0$, put $v=H/C\le f$. The lower
bound is $p[m+(u-v)(C-m)/(1-v)]\ge p[m+a(C-m)]$. Thus an
exposure in units of p valid in all cases is

$$
g(C)=\min(C,(1-a)k+aC,Lk)
=(1-a)\min(k,C)+a\min(k/f,C).
$$

This uses the actual integer H without an extra rounding charge.
Maclaurin's inequality bounds the expected product of failure
probabilities for a sample without replacement by the corresponding
power of their mean. Combine both groups by weighted AM–GM. For
$m>0$ the failure bound is $(1-pg(C)/m)^m\le(1-p)^{g(C)}$
by $g(C)\ge m$ and Bernoulli's inequality. The bound is one
at zero stock. Write $F(x)=1-\exp(-hx)$.

### Random stock

Use the [previous stock assumptions](gfn_discovery_history_support.md)
with $\mu=1,723,754$ and fourth central moment bounded by
$M=296685911231456280231719385/2199014866952$. Replace C by
$X=C\mu/E[C]\le C$, with mean $\mu$ and fourth central moment
at most M. Set $z=M^{1/4}$. Either one-sided expected excess
of $X-\mu$ or $\mu-X$ beyond distance x is bounded by

$$
J(x)=
\begin{cases}
z/2-101x/256 & 0\le x\le z,\\
27M/(256x^3) & x>z.
\end{cases}
$$

At zero use half the expected absolute deviation. For positive x
maximize $(y-x)_+/y^4$ over positive y. On the first interval
take the chord between the two endpoint bounds, using convexity
of each expected excess. J is decreasing and convex, with slopes
$-101/256$ and $-81/256$ at the join.

Let $d=\mu-k>0$, $D=k(1-f)/f$ and $b=\min(d,D)$. A lower bound
for $E[F(g(C))]$, clipped below at zero, is

$$
B_k=F(k+ab)-h[(1-a)J(d)+aJ(|D-d|)]
-\tfrac12 h^2(ab/d)^2\sqrt M.
$$

For $D\ge d$ use the affine anchor $(1-a)k+aX$. It exceeds g
by $(1-a)(k-X)_+ + a(X-k-D)_+$. Apply the slope bound h to these
excesses and Taylor's inequality with $|F''|\le h^2$ and
$\mathrm{Var}(X)\le\sqrt M$ to the anchor. For $D<d$ the
constant anchor $Lk$ has excess $(1-a)(k-X)_+ + a(k+D-X)_+$.
The last, nonnegative charge in the formula is optional here.
Keeping it gives a continuous bound.

Weight the prefixes by the nonnegative differences in the
[recovery risks](gfn_prefix_recovery.py), subtract the common
debit .003014220300000002 and compare with .5000891267650605254.
All calculations use the original full-precision constants.

### Shape of the threshold

The bound increases weakly with L and a separately. To see this,
write $aD=k(L-1)$ and $s=101/256$. For every prefix checked,

$$
d(\exp(-h\mu)-s)-J(0)-h\sqrt M>9781.
$$

At fixed a with $D<d$, differentiating with respect to D gives
at least $ha[\exp(-h\mu)-s-h\sqrt M/d]$. Above d the tail charge
only decreases. At fixed L with $D\le d$ the anchor and curvature
are constant. The derivative in a of the excess term inside
brackets is $-J(d)+J(d-D)+DJ'(d-D)\le0$ by convexity. For
$D\ge d$ put $x=D-d$. Use $J(x)-xJ'(x)\le J(0)$ and
$-J'(x)\le s$ to lower-bound the derivative of $B_k$ by h
times the displayed positive margin. Continuity handles joins
and $a=0$ gives the unranked bound.

Let $q(f)$ be the least u that clears the budget's delivery
target. Assign q equal to one when the target is unattainable.
Increasing f at fixed u decreases both L and a. At fixed L it
increases a, and at fixed a it decreases L. Consequently
$q(f)$ is nondecreasing and both $q(f)/f$ and
$(1-q(f))/(1-f)$ are nonincreasing, including the capped region.

## Minimizing independent positive reports

The alternative $r(f)=\min(Kf,1-e(1-f))$ is the greatest
retention consistent with a continuous density of prime ranks
between e and K relative to uniform ranks. It is attained by
density K up to $f_*=(1-e)/(K-e)$, followed by density e.
For each f test the composite null of report retention at most
$q(f)$ against $r(f)$ with independent Bernoulli observations.
The null tail is largest at q.

At $f\le f_*$ independently keep each hit at the intersection
with probability $f/f_*$. At $f>f_*$ keep each miss with
probability $(1-f)/(1-f_*)$, changing the others to hits.
In both cases the simulated alternative has retention $r(f)$
and the simulated null has retention at most $q(f)$, by the two
ratio inequalities. Thus $r(f_*)\le q(f_*)$ rules out every
fraction. Otherwise the most powerful size-.025 randomized
test at the intersection bounds every design's power above.
This argument also applies to the fixed fraction on its own.

By the likelihood ratio the randomized test takes the highest
counts first, using the remaining size at the boundary count.
Its power is nondecreasing in sample size since it can ignore a
new observation. Locate the first possible sample size by doubling
and bisection. Then check **every** successive sample size until
an integer cutoff works. For example, the 5% fixed test with
$K=1.10,e=.5$ first reaches randomized power .80 at 20,007,
but the first deterministic success is 20,040.

### Two integer cutoffs suffice at each sample size

For N reports let $T_c(x)$ be the probability of at least c hits
with retention x. This is the CDF of $U_c\sim\mathrm{Beta}(c,N+1-c)$.
Solve $T_c(r_c)=.8$. By monotonicity of q the smallest size at
this power occurs at the smallest fraction reaching $r_c$.
It equals $r_c/K$ on the left branch and $1-(1-r_c)/e$ on the
right. Denote that fraction by $f_c$. Discard $q(f_c)\ge r_c$.
The best cutoffs on the two branches are adjacent to the
intersection, the largest c with $T_c(r(f_*))\ge.8$ and its
successor, restricted to $1,\ldots,N$. If $e=0$ only c=N is
needed. Allowing very small fractions in this optimization relaxes
the condition $fk\ge1$. Every reported witness meets that condition.

For a proof, $Y_c=-\log U_c$ is a sum of independent exponentials
of rates $c,\ldots,N$, from spacings of exponential order
statistics. Likewise $Z_c=-\log(1-U_c)$ has rates $N+1-c,\ldots,N$.
Both have log-concave density proportional to
$\exp(-jx)(1-\exp(-x))^{N-j}$ for the respective first rate j.
As c increases, Y loses an independent summand and Z gains one.

Adding independent noise to such a variable spreads its tails
at equal distances from matched quantiles. Indeed, for CDF G
with log-concave density, $G(G^{-1}(v)+t)$ is concave for
$t\ge0$ because the shifted density ratio is nonincreasing.
For shift $-t$ the function is convex, with an initial zero
interval. Condition on an independent summand W and apply Jensen
to $v=G(y'-W)$ where $E[v]=G(y)$. The new CDF at $y'+t$ is
at most $G(y+t)$, and at $y'-t$ at least $G(y-t)$. At the lower
support boundary use $G(x+t)\le G(t)$ for $x\le0$.

On the left branch the size is the upper tail of Y at distance
$\log(r_c/q(f_c))$ to the right of its .20 quantile. This distance
increases weakly with c while Y contracts. On the right branch
the size is the lower tail of Z at distance
$\log((1-q(f_c))/(1-r_c))$ to the left of its .80 quantile.
This distance decreases weakly with c while Z spreads. The
monotonicities follow from the two ratio inequalities above.
This proves the adjacent-cutoff rule including arms where only
part of the branch has $q<r$.

## Verification and limits

The [independent replay](gfn_discovery_history_retention_check.py)
checked 10,142 exact heterogeneous prefixes, 3,120 random-pool
cases and 2,130 individual cutoffs across 135 small designs.
Of the 22 feasible small designs, some required only the lower
neighbor, some only the upper, and others allowed both. It
reproduced 21 minima and 11 infeasible cases including the
sensitivity check. It recomputes the exposure and uses direct
binomial sums to check both sides of the randomized floor,
each intervening deterministic count and every final witness.
Both implementations use the same price and recovery inputs.

The main program uses 65-digit decimal arithmetic for delivery
and 192-bit Arb binomial tails, bracketing the power and price
crossings. The cross-check uses 72-digit decimals. These are
high-precision numerical checks of the stated model. A finite
rank list, ties and a weaker score can all reduce attainable power.

The report model needs independent, equally ascertained primes.
If a retained prime can be up to w times as likely to be reported
as an omitted prime, use $wq/(1-q+wq)$ for the observed null
limit. Clustering, repeated looks and choosing a score after
seeing labels also invalidate the single-test calculation.
Even unbiased pooled reports cannot by themselves establish
the assumed conditional share for every target pool. The next
check is to bound how much calibration may vary across pools
and still support the same price, using the stock moments and
an explicit bound on reporting bias.

Run in this directory with the [previous Python environment](gfn_discovery_history_support.md#reproduction)
and a temporary output path.

~~~sh
report=$(mktemp)
python -B gfn_discovery_history_retention.py > "$report"
python -B gfn_discovery_history_retention_check.py < "$report"
~~~

The final M4 runs used 5.71 CPU / 5.86 wall seconds for design
and 2.51 CPU / 2.59 wall seconds for replay. Peak resident memory
was 85,164,032 bytes. Development runs are additional. No GPU,
paid computation, full candidate tests or reserved labels were used.
