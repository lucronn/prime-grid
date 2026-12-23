# Equal-odds price of five shared fields in an eight-term square

## Protocol before pricing · December 21, 2026

Use the [five-field construction](gfn_aligned_octet_supply.md)
with \(B=512S\), S the product of five distinct transform
primes, \(n=2^{21}\), and \(N=1+B^n\). The disjoint
triple and pair axes contain 4,600 and 2,400 entries.
Charge screening of both full axes even though the product
interval clips some pairs. Use the 32-bit survivor count from
the supply study. No prime labels or model fitting.

* Test whether 3% or 5% less time for all mixed, plain and
  retry arithmetic beats the historical campaign at its
  matched modeled discovery and proof probability. Transfer
  both paired rates and the separate cooperative rates. Quote
  each against its own prior total and compare the cooperative
  scenario against the fastest historical reference as well.
  Require both nominal and .99 density comparisons. Treat any
  proxy as a diagnostic requiring native validation.
* Use the [prior aligned tariff](gfn_aligned_carry.md#matched-price-sensitivity)
  including retries, terminal checks, proof, audit, independent
  replay, startup, screen and three extra days. Keep all charges
  except the measured arithmetic terms fixed under the
  hypothetical speedup. Test adjusted depths \(j+\log_2(5/4)\)
  for j from 79 through 83. Multiply the screening fee by 1,
  1.25, 35/24 and 2. The primary comparison uses 35/24, the
  ratio of the total axis sizes to the old shift-four search.
  Compare the best of those five depths for each scenario.
  Report remaining setup headroom per job at the primary
  fee, since the variable primes require new tables.
* Use the same conditional .90 times 32/b mean assumption as
  the four-field study. Bound variance for distinct five-sets
  after fixing signs. Check the order certificate on small
  primes and composites, the terminal tree against direct
  powers even for nonunits, and the capacity of an independent
  set of ordinary replay fields. Verify the quota with adjacent
  scores and recompute the break-even price. Use one local
  CPU thread and no device work.

## Certificate and charges

Take \(M=N-1,\ F=2^{9n},\ W=S^2\) and compute
\(P=3^{M/(2W)}\bmod N\). Require \(P^W=-1\) and
\(P^{W/q^2}\ne-1\) for each of the five primes q in S.
For a prime N the full sign follows from \(N\equiv17\bmod24\).
A full sign with a failed side leaves the candidate unresolved.

To prove sufficiency, let \(O=\operatorname{ord}_N(3)\).
The sign gives \(O\mid M\) and forces F into the order
at every prime divisor of N. A side squares to one
exactly when \(q^2\mid M/O\). In that case its odd
\(q^2\)-th power equals itself, hence it is minus one.
Passing all sides therefore gives \(M/O\mid S\), with
\(S<\min(\sqrt N,F^2)\). For \(N=uv\) with u and v
prime, the order at either divides both predecessors
since \(\gcd(uv-1,v-1)=\gcd(u-1,v-1)\). A repeated
prime cannot add an order factor since \(\gcd(M,N)=1\).
Thus \(O\le\sqrt N-1\) for a semiprime. With at least
three prime factors counted with multiplicity, O divides
the lcm of their predecessors, at most their product
divided by \(F^2\), strictly below \(M/F^2\). Both
cases contradict the index bound.

In the [price driver](gfn_aligned_octet_price.py) the
756 reduced cases use exponents 2, 4 and 8 and every
five-subset of the primes from 5 through 37. Direct
modular powers and the tree agreed. FLINT classified
710 composites, 44 primes with complete proofs and two
primes with inconclusive sides. At physical size every
q exceeds \(2^{28}\). A uniform nonsquare at a prime
misses a side with probability at most \(5/2^{56}\)
by a union bound. The separate \(10^{-10}\) allowance
for the fixed witness three remains an assumption.

Recomputing the clipped extrema of S gives
\(2^{298}<W<2^{300}\). Directed logarithm intervals
give 100,000,000 to 100,169,824 decimal digits and
332,192,506 to 332,756,650 main steps. The exponent
\(2^{9n-1}S^{n-2}\) is increasing in S and ends in
18,874,367 plain steps. Charge at most 313,882,283
mixed steps. Keep the larger historical interval check
allowance. Power P once by each axis square to start
the opposite branch of the [side tree](gfn_symmetric_carry.py).
Finish the sign from the smallest triple-axis leaf.
Every axis tree agreed with direct powers for the
nonunit 7 modulo 77. The maximum weighted axis costs
are 6.108833028 and 2.725267429 seconds. Add ten
seconds, round up to 18.834101 seconds per copy and
pay for three copies on each primary, terminal retry
and independent replay.

For deterministic replay, the twelve largest primes
below \(2^{30}\) congruent to one modulo \(2^{22}\)
have a 356-bit product exceeding
\(2n(B+2^{24})^2\). They support a full negacyclic
transform and signed reconstruction at the prior digit
bound. The [12-bit window](gfn_window_replay.md)
needs 8,060,928 bytes since \(2\cdot3^{4095}<B^{41}\).
Charge 26,160,953 products including preparation,
all squares, three terminal copies, a 10% margin and
8,225 seconds of setup for 2,895,175.531248 seconds
per replay. This checks capacity. The physical replay,
conversion and primary arithmetic require fresh timings.

## Supply and quotas

The [supply census](gfn_aligned_octet_supply.md) gives
5,043,929 live products after 32 bits. Independent
enumeration of the fields with FLINT, row bitsets and
inversion by \(r^{p-2}\) gave the same 6,229,021 cells,
1,309,412 strike events and survivor count. At depths
above 32 bits every field prime is a unit. Conditional
on fixed signs in the [higher lift model](gfn_sign_prefix.md),
two distinct five-sets each have a private prime with
valuation one. The two corresponding columns form an
identity matrix, so compatible strike coordinates are
independent modulo every k. With fresh independent
lifts across positions the survival indicators are
pairwise independent conditional on the signs.

For \(b=j+\log_2(5/4)\), assume the conditional mean
is at least \(\mu=.90(32/b)\cdot5043929\). The count
variance is then at most \(V=5043929/4\) by the pair
argument. At quota \(m<\mu\) bound the expected shortage
by \(V/[4(\mu-m)]\) using
\((m-X)_+\le(X-\mu)^2/[4(\mu-m)]\) at the actual mean
and then reducing the mean to its lower bound. Deduct
the shortage bound divided by m from the fill factor.
The measured 32-to-36-bit survival of 1,851/2,048
supports that shallow step only. No deep survival or
target prime labels entered the choice of depth.

Use \(1.781072417990198\,b/333192839\) times the
density multiplier as the conditional prime floor
after earlier misses. Apply the original [prefix
recovery](gfn_prefix_recovery.md) pressures with
1.00000002 inflation, 5,000 extra starts at the slower
phase, 12,000 terminal retries, 41 recovery slots,
164 independent replays and the 100 T4-year proof
and audit reserve. Deduct .0030042202, .00001 and
\(10^{-10}\). Require the historical nominal and
stressed scores .500088250031 and .500088407582.
The driver checks one fewer job for every row.

| j | Density | Mean floor | Shortage cap | Jobs | Retry starts | Score |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 79 | 1 | 1,831,336 | 1.734 | 1,649,448 | 3,285,451 | .500088281181 |
| 80 | 1 | 1,808,536 | 1.756 | 1,628,912 | 3,244,641 | .500088395223 |
| 81 | 1 | 1,786,297 | 1.777 | 1,608,881 | 3,204,834 | .500088437471 |
| 82 | 1 | 1,764,598 | 1.799 | 1,589,336 | 3,165,993 | .500088292420 |
| 83 | 1 | 1,743,420 | 1.821 | 1,570,261 | 3,128,086 | .500088302870 |
| 79 | .99 | 1,831,336 | 1.908 | 1,666,112 | 3,318,565 | .500088592896 |
| 80 | .99 | 1,808,536 | 1.933 | 1,645,367 | 3,277,341 | .500088441499 |
| 81 | .99 | 1,786,297 | 1.957 | 1,625,134 | 3,237,133 | .500088602047 |
| 82 | .99 | 1,764,598 | 1.981 | 1,605,392 | 3,197,901 | .500088586032 |
| 83 | .99 | 1,743,420 | 2.005 | 1,586,124 | 3,159,610 | .500088555845 |

## Matched cost thresholds

Use the [paired and cooperative rates and control totals](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
At each depth let A be initial and retry arithmetic in
T4-years, C all remaining charges except screening, L the
screening fee and H the control total. For phase reduction
r and screening multiplier f the total is
\((1-r)A+C+fL\). The smallest required reduction is
the minimum of \(1-(H-C-fL)/A\) over the five depths.
Screen positions up to the exclusive \(5\cdot2^{j-24}\)
at 58.675 years for \(k<2^{48}\), then
\(1.25\cdot.278581776\) seconds per \(2^{22}\) positions.
Add three days to C. Primary and retry overheads are
51,811.511572 and 4,708.239229 seconds. Fixed charges
are 119.025917584 years. Feature extraction consists
of the exact axis generation and screening. Training
and inference cost zero here.

Required arithmetic reduction in percent against each
control, with the final row comparing V directly to the
fastest historical reference. The fee based on 7,000
versus 4,800 axis entries is the primary sensitivity.

| Rate and control | Density | f = 1 | f = 1.25 | f = 35/24 | f = 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Earlier paired | 1 | 2.591612 | 3.035578 | 3.387176 | 3.876313 |
| Earlier paired | .99 | 2.588667 | 3.028194 | 3.388618 | 3.872864 |
| Slower paired | 1 | 2.491468 | 2.885990 | 3.214758 | 3.767726 |
| Slower paired | .99 | 2.487863 | 2.878439 | 3.203919 | 3.763682 |
| V | 1 | 2.376709 | 2.817917 | 3.177415 | 3.663513 |
| V | .99 | 2.372863 | 2.809658 | 3.173655 | 3.659176 |
| V vs earlier | 1 | 3.196873 | 3.638081 | 3.987494 | 4.473591 |
| V vs earlier | .99 | 3.193947 | 3.630742 | 3.988927 | 4.470163 |

Best T4-years at the primary fee. The final three
columns use a hypothetical 5% arithmetic reduction.
Setup headroom is the whole remaining margin divided
by the number of primary jobs.

| Rate and control | Density | Unchanged | 3% cut | 5% cut | Saved | Speedup | Extra seconds/job |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Earlier paired | 1 | 116,100.151 | 112,784.868 | 110,557.227 | 1.599% | 1.016249× | 34,802 |
| Earlier paired | .99 | 117,242.987 | 113,908.154 | 111,658.010 | 1.598% | 1.016236× | 34,771 |
| Slower paired | 1 | 129,887.849 | 126,173.847 | 123,697.845 | 1.755% | 1.017867× | 43,350 |
| Slower paired | .99 | 131,169.968 | 127,418.447 | 124,917.433 | 1.766% | 1.017980× | 43,614 |
| V | 1 | 116,788.003 | 113,460.391 | 111,218.822 | 1.804% | 1.018367× | 39,574 |
| V | .99 | 117,937.788 | 114,583.232 | 112,326.288 | 1.803% | 1.018364× | 39,563 |
| V vs earlier | 1 | 116,788.003 | 113,460.391 | 111,218.822 | 1.010% | 1.010203× | 21,984 |
| V vs earlier | .99 | 117,937.788 | 114,583.232 | 112,326.288 | 1.009% | 1.010190× | 21,953 |

Unchanged arithmetic selects j = 81 throughout.
The 5% scenario selects j = 80 except for the slower
paired rates at j = 81. At j = 80 nominal earlier
paired, A = 111,382.052775, C = 3,277.478974 and
\(fL=1466.797646\) years. A separate scalar calculation
reproduced both paired totals at j = 80 for each density.
For a 3% cut to beat the earlier price under both
densities, f must be below 1.229966 on earlier paired
rates or .888447 on V. A 5% cut permits f up to
3.552387 or 2.586586 respectively before setup costs.

The 3% hypothesis fails all primary comparisons.
The 5% scenario passes conditionally. Even the smallest
of the five unscaled screening bills is 531.869 T4-years.
The new family earns zero measured time credit. First
test whether the variable fields and their carry support
the complete mixed and plain arithmetic at these rates,
including table changes. Measure the cost of constructing
and joining the two clipped axes with 139 reused prime
powers before accepting the geometry fee. The conditional
prime floor, deep mean and recovery law require separate
validation.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_price.py
~~~

The price driver used 1.54 M4 CPU / 1.69 wall seconds,
peak RSS 79,495,168 bytes. The independent field and
price pilot and shallow census used .78 / .93 and
3.55 / 3.82 seconds respectively. Total 5.87 CPU /
6.44 wall seconds. No GPU, cloud or target primality test.
