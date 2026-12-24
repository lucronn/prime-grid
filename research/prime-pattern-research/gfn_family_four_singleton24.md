# When only one product is struck, how much does its identity matter?

## Protocol after the analytic pilot · December 24, 2026

Test whether a set of per-divisor measurements can rank
products before the first [temporal sign](gfn_family_four_prefixfloor24.md).
The selector may include its targets in the measurements.
Use the [deferred 84.5625-bit cut](gfn_family_four_deferred.md#equal-odds-cost-analysis).
Give away the whole screen, signal generation, ranking
and perfect decisions on reaching the first sign.
The primary comparison is the largest probability of any
proved success in one T4-year under these optimistic costs.

Take the shared-coordinate law with a finite set of remaining
prime positions and independent hidden terminal coins. Charge
all 4,093,353 public 40-bit products as possible contributors
to signal ambiguity. Use either this many selectable products
or the simultaneous 2,270,713 upper stock cap. Assume only a
**prior** success ceiling of $4.54\cdot10^{-7}$ per selectable
product conditional on the supplied inventory and public data.
Allow arbitrary order and choice of response function from
earlier gate replies. Finish the response at each gate before
starting another. Paid verdicts are binary. Class compatible
products by the entire response when that product alone is
struck. Test lower limits r = 1, 2, 3, 4, 8 and 16 on the
size of each target's class, including the target itself.

A preliminary Poisson calculation at r = 2 suggested an
upper bound near .393 for 1,287 jobs using the stock cap.
Require a certified upper bound below .5 to retire any
given class at this price. Check adjacent quotas at .5
and the prices of full tests, including an independent
replay on success. Compare to the relaxed pool. Test
the proof at all breakpoints on small exact examples with
dependent affine strikes, different partitions and gate
orders selected from prior responses, and mixed terminal
probabilities. Require a strict gain from signals in at
least one control. Challenge the assumption that separate
two-way groups always preserve two-way ambiguity. Check
whether the singleton case permits a successful abstract
oracle with all other assumptions in force. No actual
divisor outcomes beyond the public screen, labels, training,
cloud or accelerator. Use one low-priority CPU thread.

## Result

Suppose every active target has even **one other compatible
product with the same complete response to an isolated
strike** at every remaining divisor. At the modeled stock
cap, 1,287 ideal early decisions then have at most **39.253%**
chance of a verified discovery. Seventeen complete tests
give at most **6.420%**. The first count left open at 50%
is 2,870, even with free measurement and computation of the
ranking. These are ceilings in a conditional incidence model.

## Response and success law

Use $U=4093353$ distinct products available to the measurements.
Allow up to $M\le U$ selectable targets conditional on the
public screen and signs. After 405,946,879,917 windows the
remaining $q=1+2^{24}t$ have $t\ge T=1702664622223392768$.
Use any finite collection of distinct such t. Each gate is
independent of all the others. Within one gate active rows
have strike probability $1/t$, inactive rows zero, and any
two distinct rows strike jointly with probability at most
$B/t^2$ for $B=256$ by the [two-row minor calculation](gfn_family_four_twist.md#inventory-and-independence-checks).
Success requires surviving every gate and an independent
terminal coin with probability $c_i$. Assume
$\theta_i=c_i\prod_{t\text{ active for }i}(1-1/t)\le
p=4.54\cdot10^{-7}$ on each target. The probability ceiling
is a model assumption about the prior. Subsequent signals
can move a target's probability above p.

Fix the policy's independent random coins. At a fresh gate
choose a response map of its strike vector, using prior
answers. It can include adaptive questions **within** that
gate. Its entire transcript is the response. For each active
target i require at least r active rows j, including i,
whose isolated strike vectors $e_j$ give that same response
as $e_i$. Enforce this on every reached history. Counts,
ORs and linear measurements are allowed. For a matrix of
linear measurements the criterion concerns repeated columns
among active rows. Two separate pairings, 12|34 and 13|24,
each have class size two but their joint replies distinguish
all four singletons. A map that reveals the identity of
the only struck product can fail the criterion even if
that event has tiny probability. This approach allows the
unbounded posteriors omitted by the [capped signal model](gfn_family_four_adaptive_rank.md#synthetic-law-and-scope-of-adaptation).

Interleave queries with binary test outcomes by following
the policy with every test declared a miss. The resulting
at-most-k distinct names contain a success whenever the
real policy succeeds. Give unvisited gates constant responses
and complete them at the end. For a fixed transcript the
new choices are fixed, its likelihood factors over gates,
and each gate's posterior is the one immediately after its
reply. The terminal coins remain hidden. No conditioning
on the actual truth of the simulated misses is needed.

## A convex upper bound on one posterior

Let $Z_i$ be the posterior success probability given that
transcript. Consider a single active gate and write
$s_t=(1-B(U-1)/t)/t$. Each active singleton event has
probability at least $s_t$ by subtracting all possible
pair hits. For i, take r indistinguishable singletons,
including its own, and split off exactly $s_t$ mass from
each with an independent random split. Refine the response
by the bit indicating membership in this combined part.
This increases the expectation of any convex function of
the conditional survival probability, by Jensen. On the
combined part the probability of survival is $z=1-1/r$.
On its complement replace the probability by one for an
upper bound with any increasing convex function.

Thus a gate multiplier is bounded in increasing convex
order by $z^J$ for a Bernoulli variable J of mean $rs_t$,
using $0^0=1$. For each target the comparison uses its own
refinement. It bounds the true posterior separately and
requires no joint refinement across targets. By backward
induction on remaining gates, one can use the product of
**independent** comparison multipliers. Indeed averaging
$f(xV)$ over the independent remaining product V preserves
increasing convexity in x. The set of remaining active
indices after the next chosen gate is fixed at that step.
The product bound is independent of their order. On an
inactive gate the multiplier is identically one. On an
unvisited active gate the multiplier is fixed at $1-1/t$.
It is at most the mean $1-s_t$ of the comparison, so
Jensen applies even when fewer than r rows are active
there and the algorithm must skip the gate.

For increasing convex f and $a\ge0$, $f(az^j)$ is convex
as a sequence in $j\ge0$. Its line through 0 and 1 lies
below all subsequent points. Replacing each Bernoulli by a
Poisson count of equal mean therefore gives an upper bound.
For the active gates of i this gives

$$
 E f(Z_i)\le E f(c_i z^N),\qquad
 N\sim\operatorname{Poisson}\left(r\sum_t s_t\right).
$$

The case $c_i=0$ is immediate. Otherwise
$\sum_t s_t\ge\log(c_i/p)-\epsilon$ with
$\epsilon=(BU+1)/(T-1)<6.155\cdot10^{-10}$ since
$-\log(1-1/t)-1/t\le1/[t(t-1)]$. Take
$L=14.605168638\le\log(1/p)-\epsilon$. If $c_i\le e^{-L}$
use that constant as an upper bound. Otherwise decrease
the Poisson mean to $rx$, $x=L+\log c_i$. For a rate-r
Poisson process $N(x)$ the variable
$e^{x-L} z^{N(x)}$ is a martingale since
$E z^{N(h)}=e^{-h}$. In both cases Jensen at the later time
L yields the uniform comparison
$E f(Z_i)\le E f(Y)$, $Y=z^{N(L)}$.

## From probabilities to a cost threshold

For any $\tau\ge0$, sum the k selected probabilities,
charge each at most $\tau$ plus its excess above $\tau$,
then include the excess on every unselected target too.
The union bound and the previous comparison give

$$
 \Pr(\text{success})\le
 \min\{1,\ k\tau + M E[(Y-\tau)_+]\}.
$$

This needs no independence between posterior success events.
Take $\tau=z^j$ at the first j for which
$M\Pr(N(L)\le j)\ge k$. With $M=2270713$ add the
[seven-class stock risk](gfn_family_four_prefixfloor24.md#availability-of-cheap-prefixes)
of $2\cdot10^{-15}$ before clipping. For direct tests charge
332,192,639 steps at 5 ms each. For ideal prefixes allow all
rows the cheapest 4,194,300 steps, replacing the winner by
a full test. In either verified case add three terminal
copies and one independent replay only on success. These
charges permit 17 and 1,287 trials respectively. Waiving
verification and completion permits 18 and 1,504.

| r | 17 full | 18 gross | 1,287 early | 1,504 gross | First count left open at .5 | Full T4-years at least | Early T4-years at least |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 1 | 1 | 1 | .14504 | .14504 |
| 2 | .064198824 | .066151949 | .392522057 | .416675054 | 2,870 | 151.14839 | 2.05162 |
| 3 | .017059853 | .017736493 | .168765517 | .181656010 | 19,717 | 1,037.85229 | 13.24724 |
| 4 | .007376726 | .007631793 | .095844690 | .104925534 | 47,481 | 2,499.14789 | 31.69772 |
| 8 | .001309768 | .001368192 | .028390634 | .031482902 | 177,674 | 9,351.56320 | 118.21705 |
| 16 | .000346389 | .000362499 | .010633609 | .011961361 | 358,796 | 18,884.51171 | 238.58108 |

Allowing all 4,093,353 public products to remain eligible
changes the 1,287-choice ceiling to .581485378 for r = 2
and .230388290 for r = 3. The corresponding counts left
open at half are 868 and 7,212. The stock assumption matters.

## Counterexamples and replay

At r = 1 disclose all strikes. For an abstract control take
2,270,713 distinct five-subsets of 81 coordinates. Use
independent uniform coordinates modulo t and strike a row
when their sum on its subset vanishes. Different subsets
each have a private coordinate relative to the other, so
any pair is independent for every modulus. Use all integer
positions from T through $Q=\lceil(T-1)/p\rceil$ and
terminal coins equal to one. The marginal survival
$u=(T-1)/Q$ is at most p. For the number X of survivors,
$E[X]^2/E[X^2]=Mu/(1+(M-1)u)>.507608$. Thus the chance
of at least one survivor already exceeds half and a single
chosen trial suffices with all replies. This construction
uses synthetic positions and products. It checks the logic
of the incidence assumptions in isolation.

The [standard-library checker](gfn_family_four_singleton24.py)
enumerated dependent affine strikes from two uniform
coordinates modulo 5, 7 and 11. It reconstructed all 1,056
transcripts under 12 adaptive policies independently from
the terminal outcome counts and gate-specific probabilities.
The 514 exact convex comparisons include every breakpoint
of the finite posterior and Bernoulli bounds. The best
fixed pair won with probability $24048/29645$, the best
signal-informed pair with $274048/317625$. The control has
one zero terminal rate. The Poisson calculation brackets
the exponential by a rational Taylor sum and a geometric
tail. Integer recurrences round the probability and weighted
mass outward at scale $10^{180}$ and check adjacent quotas.

~~~sh
nice -n 19 python3 -B gfn_family_four_singleton24.py
~~~

One low-priority M4 thread used .16 CPU and .17 wall
seconds, peak RSS 19,333,120 bytes. No new device work
or labels. This is an upper bound on a selector's odds.
It credits zero savings and leaves the separate
[working campaign](gfn_family_intervals.md#recount-of-the-existing-schedule)
at 93,490.705158 conditional T4-years including proof,
retries and independent replay. A signal giving unique
singleton replies on enough of the active gates is the
next case to price.
