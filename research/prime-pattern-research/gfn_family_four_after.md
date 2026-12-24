# Can we shrink the grid after learning every later screen result?

## Protocol before new sign sampling · December 24, 2026

The [class exchange calculation](gfn_family_four_equal.md)
gives deterministic limits before the next screen. Now grant
perfect knowledge of later screening outcomes for free in the
[conditional stock model](gfn_family_four_twist.md#inventory-and-independence-checks).
Try to retain a list with the same primary charges as the
cheapest K later survivors of the full grid, at K = 1,548,532
and the [84.375-bit cutoff](gfn_family_join_height.md).
If fewer than K survive in total, no list qualifies.

A pilot counted singleton addresses in the public 40-bit grid.
The first 199 complete price classes contain 3,047,424 positions.
Every row has at least 15 unique products in this prefix,
but one column has only one. Use the row bound alone. If the
prefix runs short, all of its later survivors are indispensable.
A 2,672 square must then omit at least three rows whose unique
products have all failed. Smaller squares need more omissions.

* Remove the assumed half-mean ceiling. For each of 65,536
  uniform prefix members independently draw a Poisson count of
  mean 45 with upward rounded CDF thresholds and cap 160.
  Use the existing 45 harmonic proposal bands. Reject indices
  outside the requested width. Check primality of each accepted
  progression prime and evaluate sign compatibility by two
  arithmetic paths. Estimate mean survival from the proportion
  of samples with no compatible signs. Use the one-sided
  Hoeffding upper limit with exponent 36. Repeat with a second
  seed. Pool both at the same exponent. Use seeds 20261224411
  and 20261224412. Validate the Poisson thresholds independently.
* Within each row form a list of indispensable positions
  using only the 40-bit addresses and prices. Traverse columns
  in numeric order and the reverse order. Keep a position if
  some odd prime has valuation one in its product and zero in
  every earlier retained product. Prefer the longer list,
  breaking ties in favor of ascending order. Verify the
  triangular structure independently from the integers.
* Sample only sign exposures at 262,144 harmonic proposals
  with seed 20261224413. Keep the draws shared between rows,
  preserving repeated indices. Prove a simultaneous bound on
  mean exposure in each selected list using exponent 40 per
  row. Check the model variance calculation and the integer
  rounding of the final probability estimates. Compare the
  bound for any three omitted rows with 1%. Check also one,
  19 and 227 omissions. A small upper bound would retire
  equal-price substitution in this conditional model.
* Use one low-priority local thread and no accelerator. Read
  only the public 40-bit list. Generate sign samples separately
  from all earlier proposals. Keep every later divisibility
  result, holdout and actual primality outcome sealed. The
  calculations never test the prospective candidate at a
  new progression prime.

## Result

The chance of deleting at least three rows while preserving
the cheapest 1,548,532 survivors' exact price histogram is at
most **0.0603%** in the stated model. This covers every square
of side 2,672 or less, including choices made after seeing all
screen results. We even allow the full 2,675 columns. A policy
that [buys some higher-priced jobs](gfn_family_four_prune_price.md)
can still fill the quota. The bound is about preserving costs.
It gives no estimate of which inputs are prime.

The [calculation](gfn_family_four_after.py) uses the unpooled
width and terminal error scenario in the protocol. Let S count
later survivors in the first $c=3{,}047{,}424$ positions and
let $K=1{,}548{,}532$. The [price order](gfn_family_four_forced.md#reproduction)
digest agrees and there is a strict price increase at the end
of this prefix. If $S\le K$, every such survivor is mandatory
in any qualifying list. Each surviving product with a single
address forces its entire row to be retained. Therefore a
successful deletion of d rows requires either $S\ge K+1$ or at
least d rows with no surviving singleton from the prefix.

### Bounding the chance of excess supply

For $q=1+2^{24}t$, the [sign condition](gfn_family_four_twist.md#why-the-divisor-progression-works)
is $(z/q)=(-1)^t 2^{(q-1)/4}$ in the field. With $N=2^{21}$,
raising $4z^4$ to $Nt$ checks the same sign. Both tests leave
the actual higher coordinate unresolved. Sum $1/t$ over sign-
compatible primes with $65536\le t<1495154210583347200$ to
get $H_z$. Under the conditional model the survival probability
satisfies

$$
\exp(-65536 H_z/65535) \le p_z =
\prod_{\text{compatible } q}(1-1/t) \le \exp(-H_z).
$$

The lower inequality uses $-\log(1-u)\le u/(1-u)$.
Pick a band b uniformly from 16 to 60 inclusive, then t
uniformly in $[2^b,2^{b+1})$. Accept with probability $2^b/t$
inside the cutoff. Check progression primes with GMP and
prove those accepted with FLINT. Each compatible q occurs with
mass $1/(45t)$ per proposal. Holding z fixed, a Poisson(45)
count of independent proposals gives exactly $\exp(-H_z)$
chance of zero compatible hits. Rounding the count CDF up to
multiples of $2^{-64}$ and capping at 160 only increases this
zero-hit probability. A rational partial sum times an Arb
enclosure of $\exp(-45)$ confirmed every threshold.

Resample z uniformly between trials. For n trials add
$\sqrt{36/(2n)}$ to the zero-hit fraction by Hoeffding.
This gives an upper bound u on mean survival. With
$v=0.874092629$ from the [pair bound](gfn_family_four_depth.md),
recomputed for the 40-bit start, $\mathrm{Var}(S)\le vc$.
Cantelli gives $vc/(vc+(K+1-cu)^2)$ for the upper tail.
All three gaps are positive. This removes the previous
half-mean assumption.

| Seed | Zero hits / trials | Survival upper | Mean count upper | Excess probability upper |
| --- | ---: | ---: | ---: | ---: |
| 20261224411 | 31,045 / 65,536 | .490281921630 | 1,494,097 | .000898102768 |
| 20261224412 | 31,114 / 65,536 | .491334778075 | 1,497,306 | .001014008583 |
| Pooled | 62,159 / 131,072 | .485954284668 | 1,480,909 | .000582146810 |

### How many rows can lose every singleton?

The 2,675 selected lists have 151,883 positions altogether.
Their minimum, median and maximum lengths are 13, 58 and 65.
For each list, use the odd primes selected by the protocol as
columns of the valuation matrix. Direct divisibility checks
verify a unit lower triangular minor. It is invertible modulo
every t. Consequently each list has independent higher
coordinates within the row under the model, even for composite
t. This holds separately at each q after fixing signs and
the coordinate of two. Different rows may be dependent.

Use the 262,144 independent shared proposals, of which 8,553
gave proven primes, to bound the row-average H. Each proposal
scores the compatible fraction of the m positions in a row,
zero on a rejection. Signs from 81 odd inputs reproduce one
direct sign check per selected position. For observed score
sum h let U be the smallest integer above h with
$U-h-h\log(U/h)\ge40$. The multiplicative Chernoff lower-tail
inequality for independent scores in $[0,1]$ bounds their
expected sum by U except with probability at most $\exp(-40)$.
Check both adjacent integers. Hence mean H is at most
$45U/262144$. By Jensen, mean survival is at least

$$
a=\exp\left(-\frac{65536}{65535}\frac{45U}{262144}\right).
$$

Independence within a row and the arithmetic-geometric mean
inequality give a row miss bound $(1-a)^m$. Round each up to
$10^{-18}$ and sort the bounds $p_i$ in decreasing order. Let
the worst j rows fail for free. Markov on the rest gives
$\sum_{i>j}p_i/(d-j)$ for at least d failures. Minimize over
$0\le j<d$ and add the pooled excess bound before rounding.
This union bound needs neither conditional independence given
S nor independence between rows.

| Rows removed | Free misses | Row bound | Combined upper |
| ---: | ---: | ---: | ---: |
| 1 | 0 | .000798259685 | .001380406494 |
| 3 | 2 | .000020774823 | .000602921633 |
| 19 | 15 | .000000075242 | .000582222051 |
| 227 | 144 | .000000000001 | .000582146811 |

The separate simultaneous sampling error allowance is
$3e^{-36}+2675e^{-40}<1.3\times10^{-14}$ under independent
random sampling. The reproducible runs use seeded pseudorandom
draws. The allowance covers sampling uncertainty alone.
Independence of the higher coordinates is an assumption about
the later screen. Actual later outcomes remain unknown.

## Reproduction

Use the [public 40-bit input](gfn_family_four_even_census.md#replay)
with Python 3.12, gmpy2 2.3.2, python-flint 0.9.0 and NumPy
2.5.5. Run with assertions enabled.

~~~sh
nice -n 19 python -B gfn_family_four_after.py live.bin
~~~

One low-priority M4 thread used 9.73 CPU / 10.03 wall seconds
and 341,131,264 peak resident bytes. Pilots and replays extra.
No GPU, cloud, deeper candidate outcomes or primality labels.
