# How many complete tests could joint grid observations save?

## Protocol before the exact thresholds · December 24, 2026

The [joint observations](prime_thirteen_four_cross.md) barely
change expected screen survival in the 13 by 13 square. A change
in the expected number of passes does not control the chance of
at least one prime. Analyze that probability separately with the
[earlier all-miss path](prime_thirteen_survival.md#the-full-search-list)
and independent final draws. Assume calibrated, equal net rates
and enough candidates. Use all 4,093,353 rows for observation
even if fewer are available for testing.

* Give away all 224 shifted flags per row per prime in the
  moving square, or the entire grid with 2³⁰ shifts per row.
  Give away all exceptional-prime information as a second
  comparison. Allow adaptive decisions after binary misses.
  Establish a one-sided upper bound by replacing each prime
  with independent hits, keeping every observation available.
  Test the replacement inequality on small dependent inputs.
* Before each comparison tighten the exceptional-order mass by
  fourth-order inclusion-exclusion at the 65 primes from 5 to
  331. Use density 1/10 and boundary error 2²¹ if certified.
  Exploratory estimates suggest that this could resolve an
  integer threshold for uniform units.
* For both coordinate laws at the proposed 84.375- and 85-bit
  cuts, compute necessary numbers of tests at 50% and at
  .500089126765061 gross odds. Compare to the sufficient count
  on a fixed list. Also compare to the gross probability from
  the **same number** of tests as the funded quotas. Use Arb
  to bracket each integer crossing and check it separately
  with decimal logarithms. Give ideal execution, perfect
  supply and free observations to the selection algorithm.
  The campaign's costs and delivery margins require a separate
  calculation. No further target outcomes or accelerator use.

## Result

At the nominal 84.375-bit depth, **1,536,830 tests** are necessary
and sufficient for a gross 50% chance under this model with the
224 moving-square offsets. With all exceptional coordinates added,
the fixed-sign case could save at most **one** test, and uniform
units still require the same count. Moving all the way to the
2³⁰-offset menu and the exceptional coordinates allows at most
227 and 62 tests saved, respectively. These last values are
ceilings. No policy reaching them has been identified.

The [fourth-power budget](gfn_family_four_roots.md#would-the-lower-price-eliminate-tests)
prices 1,548,532 jobs at this cut, allowing for shortages,
execution faults, verification and the actual delivery target.
Use that *count* as a separate scale comparison. To match the
gross discovery probability guaranteed by that many fixed tests
in the idealized model, even giving the moving square all the
exceptional coordinates cannot remove a single test. This
comparison assigns no saving to the funded budget.

### Assumptions

Use the fresh shared-coordinate law and finite extension in the
[cross-row calculation](prime_thirteen_four_cross.md#information-and-comparator).
Write $n=dt$ with $d=1$ for prescribed signs and $d=2$ for uniform
units. Condition on an eligible list of adequate size. For each
row take a hidden independent final Bernoulli draw. Require that
this draw together with all central passes calibrates to the
same net probability

$$
p=1.781072417990198\,\log_2(X)/333192839
$$

at the inclusive physical cutoff X. This uses the nominal
[per-test law](gfn_family_four_even_order_check.py) as an
equality. Calibration requires that each row's modeled pass
probability through the chosen extension be at least p. The
model makes a probabilistic assumption about genuine prime
yield beyond that extension. It permits shared seed primes,
different active signs and dependencies in the local sieving.

Policy randomness is independent of the labels. Fix the policy
coins and all observations. Follow the path on which every
complete test misses. This gives a list of at most r distinct
eligible rows after removing repetitions. Discovery within the
budget is equivalent to at least one win on this list. This
argument allows adaptive choices using earlier binary results.
The proof covers the predeclared shifts and zero indicators.
Extra data from failed powers, ranking by other arithmetic,
and changes of the candidate inventory need separate analysis.

## Tightening the exceptional mass

Use the notation of the [order count](gfn_family_four_dyadic_cap.md#count-the-possible-orders).
For order $2^k$ put $L=\max(2^{24},2^k)$, $h=\lceil X/L\rceil$,
and $J=\lfloor 2^k/105\rfloor$. There are at most J possible
primes $q=1+Ls$ with $s\ge h$. For $k\ge24$, reciprocity permits
two residue classes of s modulo six. For $k<24$, three must be
a quadratic residue and $3\mid s$, again leaving two classes.

For each of the 65 primes from 5 through 331 one class is
forbidden by divisibility of q. For any consecutive l positions,
intersect either allowed class modulo six with a subset of the
forbidden classes. By the Chinese remainder theorem the result is
one class modulo six times the corresponding product, so its count
differs from length times density by at most one. Truncate
inclusion-exclusion after the positive terms of order four. The
upper density is one third times the sum through degree four in
$\prod_p(1-x/p)$ at $x=1$, which gives .099087164 rounded up.
The error is at most $2\sum_{j=0}^4 {65\choose j}=1445732$.
Thus the count is at most $l/10+D$ with $D=2^{21}$.

The $(D+1+i)$-th possible s is at least $h+10i$ for $i\ge0$.
Bounding the decreasing reciprocals by an integral gives

$$
 \sum_s 1/s \le
 \min\left\{\frac Jh,\ \frac2h+\frac{\ln(1+3J/h)}3,\
 \frac{D+1}{h}+\frac{\ln(1+10J/h)}{10}\right\}.
$$

Use the [earlier rational logarithm bounds](gfn_family_four_dyadic_cap.py)
and the same tail above order index 96. Multiply by $2^{24}/L$
and sum. The resulting upper estimates for the probability of
an exceptional strike on one row, before dividing by d, are
.483942344 ppm at 84.375 bits and .386033627 ppm at 85 bits,
rounded up. The arithmetic uses both physical cutoffs, including
the last whole window.

## Replacing the prime columns

With exceptional-coordinate access, give every row a free
pass at every exceptional prime. This can only enlarge the
winning set on the all-miss list. Those observations are now
independent of the winning set. Each row has marginal win
probability at most $p'=p/(1-e)$ where e is the exceptional
mass bound **after** dividing by d. For neighbors alone, keep
all columns and take $p'=p$.

Replace the central strikes at one remaining prime q by
independent Bernoulli strikes with their original marginal
probabilities, independent of that prime's observations Y.
Keep the entire joint law of Y. Fix the other prime columns,
terminal draws and policy randomness. Let R be the set of rows
that would win in the absence of this column. It is independent
of this column. The all-miss list can still depend on Y.

* For empty intersection with R there is no change.
* For intersection exactly $\{i\}$, write $D_i$ for the set of
  transcripts giving this intersection. In the original column
  the probability advantage over replacement is
  $\alpha_i[\Pr(D_i)-\Pr(D_i\mid C_i)]$, where $C_i$ is the
  central strike and $\alpha_i=\Pr(C_i)$. Inactive rows contribute
  zero. For an active row $\alpha_i=1/n$ and the bracket is at
  most $\operatorname{TV}(Y\mid C_i,Y)$. Average over other
  columns. Row i belongs to R with probability at most
  $p'n/(n-1)$, since all replacements preserve marginal rates.
  The averaged contribution is at most
  $p'\operatorname{TV}(Y\mid C_i^c,Y)$ by the mixture identity.
* For any intersection of size at least two, conditional on Y,
  replacement kills every member with probability at most
  $1/n^2$. The original column's improvement can be no greater.
  This one-sided charge applies once per prime regardless of
  the number of rows.

Sum over the columns. Put $T=X/2^{24}$ and
$B=1/[d^2(T-1)]$, bounding the sum of $1/n^2$ by telescoping.
Use the [incidence bounds](prime_thirteen_four_cross.md#progression-sum-and-expected-passes)
$\rho_i$ over the entire census, including the earlier full-grid
count of 1,242,678,180,362 for the sum of the coupling costs.
At the end of replacement, labels are independent of all
observations and of one another. Thus

$$
 \Pr(\text{discovery by }r)\le 1-(1-p')^r+p'\sum_i\rho_i+B .
$$

For the comparison list fixed independently of observations,
keep the original exceptional columns. Conditional on R, an
intersection with at least two rows can be killed only if
both of a predetermined pair are struck. Their joint probability
is at most $256/n^2$ under the [minor bound](prime_thirteen_four_cross.md#one-prime-with-shared-coordinates).
With no choice based on Y, a singleton changes nothing. Hence
each fixed list has probability within $256B$ of $1-(1-p)^r$.

## Integer thresholds

The following counts assume perfect execution. The last four
columns are **maximum possible reductions** from the fixed
count, including complete exceptional-prime access. The square
alone had zero reduction at every listed crossing. For a quota
comparison the threshold is the lower bound on gross probability
for that fixed list. Each other row uses the stated probability.

| Depth | Target | Fixed tests | Square, signs | Square, units | Full, signs | Full, units |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 84.375 | .5 | 1,536,830 | 1 | 0 | 227 | 62 |
| 84.375 | .500089126765061 | 1,537,225 | 1 | 0 | 227 | 62 |
| 84.375 | Quota | 1,548,532 | 0 | 0 | 228 | 62 |
| 85 | .5 | 1,525,530 | 1 | 1 | 148 | 41 |
| 85 | .500089126765061 | 1,525,922 | 1 | 0 | 147 | 40 |
| 85 | Quota | 1,537,119 | 0 | 0 | 148 | 40 |

For example, at 84.375 bits with uniform units and all
exceptional coordinates, the optimistic moving-square bound
at 1,536,829 tests is below .499999995279. At fixed signs
with just moving-square flags the bound at the same count is
below .499999911426. Both are short of one half.

## What changes if some rows are better bets?

In the [earlier held-out comparison](gfn_family_four_flags.md#held-out-height-blocks)
the best of three grid lookups retained 2,046,351 survivors in
2,271,257 picks, against 2,046,597.70 expected from matched
uniform picks. That outcome was survival to 40 bits. The following
sensitivity test concerns the later model of prime discovery.
It asks how much these shifted flags can add to a ranking that
already accounts for unequal prime probabilities.

Keep the same joint law, calibrated independent terminal draws
and binary feedback. At either depth, sort all eligible rows by
their true prior probabilities before the new observations.
For any $1\le K\le1565000$ assume $p_1\le9\cdot10^{-7}$ and
$p_K\ge10^{-9}$, as in the [earlier ranking comparison](gfn_family_four_gate_density.md).
Then **even one fewer test cannot match the gross discovery
probability of the top K** with the 224 moving-square flags.
Giving away the exceptional coordinates as well preserves this
conclusion for $p_1/p_K\le1.3d$, with d equal to one for fixed
signs and two for uniform units. This comparator assumes access
to the true ranks. It leaves the problem of estimating them open.

Indeed, set $r=K-1$, $F=\prod_{i\le r}(1-p_i)$ and $R=p_1/p_K$.
The independent probability loss from dropping the last row
is $F p_K$. Here $F>1/5$ since

$$
-\log F\le r p_1/(1-p_1)<2(2/3+(2/3)^3/3)<\log 5.
$$

Set e to zero for flags alone or to the exceptional mass bound
divided by d. In the independent replacement each row has
probability at most $p_i/(1-e)$. Even if individual ranks change,
the largest r upper bounds are the first r in the original order.
Their failure probability is at least

$$
F\prod_{i\le r}\left(1-\frac{e p_i}{(1-e)(1-p_i)}\right)
\ge F\left(1-\frac{r e p_1}{(1-e)(1-p_1)}\right).
$$

For the singleton terms above use $p_1/(1-e)$ throughout.
Including the two multiple-strike errors, the gain over the
independent r-row comparison plus the fixed K-row debit, in
units of the lost test, is at most

$$
 \frac{Rr e}{(1-e)(1-p_1)}
 +\frac{R\sum_i\rho_i/(1-e)+257B/p_K}{F}.
$$

Using the actual cutoff bounds, this is below .107 with just
the moving square even at $R=900$. It is below .985 with
exceptional information at $R=1.3d$. Both leave a strict gap
at equal list odds. A rounded target such as 50% can leave
slack in the last test, as the earlier integer table shows.

## Reproduction

The [threshold checker](prime_thirteen_four_trials.py) uses
224-bit Arb enclosures for both adjacent probabilities and
60-digit decimal logarithms for an independent count. The small
check uses four related rows, all 15 nonempty possible winner
sets and three moduli. For each of these 45 cases it maximizes
the gain over all subsets separately at every observed flag
pattern, comparing singleton charges to exact conditional
total variation and larger intersections to the one-sided
bound. All passed.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).
The optional argument recomputes the incidence sum from either
[released 40-bit inventory](gfn_family_four_even_census.md#replay).

~~~sh
probe prime_thirteen_four_trials.py live.bin
~~~

Both inventories produced identical probabilities and integer
counts. Each original run used 1.47 CPU / 1.49 elapsed seconds
on the M4, peak resident memory up to 323,715,072 bytes. The
unequal-prior extension repeated these counts with the first
inventory in 1.47 CPU / 1.49 elapsed seconds, peak 324,091,904
bytes. Additional development and replays are extra. No
accelerator or cloud use.
