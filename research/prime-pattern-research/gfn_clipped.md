# Clipping products to keep a 32-bit odd multiplier

## Protocol · December 21, 2026

A complete two-axis rectangle wastes most of the
available width at shift 48. Permit products in a
strip cut out of a larger grid. A structural
count before any labels gives 7,342,047 pairs
in this strip. Check if enough distinct candidates
remain for the [rectangle model](gfn_rectangle.md)
and quantify the maximum affordable primary cost.

* Use \(L=2^{22}, B=2^{48}D\) and \(N=B^L+1\).
  Let D = xy for x in [52450,63550], y in
  [41810,50590], each coprime to six. Keep
  \(2468413344\le D\le2911999968\), deduplicate
  products and set aside every perfect power D
  of degree at least two. This last operation
  defines the study cohort and makes every odd
  exponent vector primitive. It asserts nothing
  about primality. Require at least 5.5 million
  distinct survivors of all 44 eligible primes
  below \(2^{32}\), ≥100 million digits each,
  the same base-three proof and no overlap with
  the prior shift-44 and shift-53 lists.
* Independently compare ascending uint32 D and
  first k arrays by full digests. Check repeated
  keys, product clipping and direct powers for
  every exclusion. Use 4,096 distinct uniform
  32-bit survivors in ascending D order via
  Random(20261221457). Check the two new bands
  through 36 and 40 bits with the same direct
  method and simultaneous 95% intervals as in
  the rectangle protocol. Require survival at
  least .90 times 32/b at each depth. Do not
  treat unresolved candidates as primes.
* With the factor two fixed and fresh independent
  uniform units per underlying odd prime, bound
  pair dependence on any earlier survivor graph.
  Count exceptional neighbors via proportional
  exponent vectors modulo small primes, then
  bound joint removal via their minors. Require
  variance at most 100 times the model mean.
  Check the finite-position sum by two methods.
  Preserve the original dispersion in prices.
* Recompute the [quota](gfn_rectangle.py) for
  b = 70 through 82 with two execution debits,
  the original fast floor and 0%, 1% and 2%
  full-slot premiums. Charge all 6,626 axis
  entries per position, with four units primary
  screening assumption and one and sixteen as
  sensitivities. Include the same checks, retries,
  generic powers, proof and independent replay,
  resizing the mixed and plain lengths. Stress
  the supply and rate as before. Compute the
  largest primary premium that beats 124,636.58
  at four units and the threshold for 5% saving
  against 129,761.73. Compare direct screening
  on exactly the same inputs. No credit until
  primary and shared throughput are measured.
* Require an unsigned 32-bit reciprocal divider
  using one correction for widths 26 and 27.
  Challenge naive signed packing with extreme
  controls. A later host run will need to test
  the full carry. Limit this study to inexpensive
  single-thread CPU checks.

## Supply and independent checks

For a complete rectangle with m and n entries
coprime to six, the diameters are at least
\(3m-4,3n-4\). If all products lie in [A,B]
the product of diameters is at most
\((\sqrt B-\sqrt A)^2\), by AM–GM on the two
cross terms. For our endpoints the leading
term in the bound on mn is only 2,035,207.14,
with a correction \(4(m+n)/3-16/9\). Thousands
of axes in a full box cannot provide the needed
supply. The clipped list uses 3,700 and 2,926
axes, and checks the bounds on every product.

The [driver](gfn_clipped.py) removed 282,191
duplicate representations from 7,342,047 clipped
pairs. Setting aside 70 perfect powers left
**7,059,786 eligible distinct D**, from
2,468,413,385 to 2,911,999,925. The numbers N
span 100,000,000 to 100,301,039 decimal digits,
332,192,807 to 333,192,839 bits, 130,866,214 to
131,866,246 mixed steps and 201,326,591 plain
steps. Every D is odd and coprime to six. The
[base-three proof](gfn_rectangle.md#census-and-proof)
applies with \(2^{48L}>\sqrt N\), and the 2-adic
valuation separates all three lists.

Batch inversion and joining at 44 primes took
.427 CPU seconds before validation in the first
run. There were 1,483,977 raw hits, 1,007,263
within the strip, 968,444 distinct eligible
(D,q) hits and **908,282 distinct exclusions**.
The histogram at multiplicities 0 through 5 was
6,151,504, 850,513, 55,445, 2,259, 61 and 4.
Direct uint64 squares checked every exclusion.
Two independent replays using a full outer
product with inverse powers and sorted key lists
matched both arrays, including repeated keys.

The [direct pilot](gfn_rectangle.cpp) and a
separate compensated FMA replay agreed on all
795 additional first strikes at 9,704 primes.
Python powers confirmed each. SHA-256 digests
below are for ascending D (uint32), first k
(uint32), sample D (uint64), and additional
first k (uint32), all little-endian, zero for
an unresolved row.

~~~text
4ade744e0d76b07976217be7e194abe23e637fbf781e4b5cea56f2389e49174e
d83c1ef4efd57d38223ffce5af9563e50f688d87372eafc6fea2df6cb8214b1d
13b03643ca01c15e3afb41d439a2406b4c3effa2145fa41a4669996e8b5cc7a3
eff8e184bcdc888b0f43adeff91ce2bf9059cc5e1285c4ccf38ce5d94bb35124
~~~

| Bits | Live of 4,096 | Observed | Local product | 32/b | Simultaneous 95% |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 3,681 | .898682 | .899179 | .888889 | [.875553, .921810] |
| 40 | 3,301 | .805908 | .809290 | .800000 | [.782780, .829036] |

Both lower endpoints clear the gate. The intervals
use the same simultaneous Hoeffding bound as
the rectangle. No prime label follows from these
survival counts.

## A bound for arbitrary subsets of the strip

Hold the factor two fixed. At each new prime
\(q=1+2Lk\) let each underlying odd prime have
a fresh independent uniform unit. This model
respects all product identities among D. It
still assumes randomness across q. A primitive
odd-prime exponent vector v gives a uniform
linear form in the cyclic quotient of order 2k,
so the removal probability is \(a=1/(2k)\).
For distinct eligible D the two nonnegative
primitive exponent vectors v,w cannot be
proportional over the rationals. Their coordinate
sums are at most 13 since \(5^{14}>B\), where
B here denotes the upper endpoint for D.

Let g be the gcd of all two-row minors. Then
\(1\le g\le169\) and the Smith factors are 1,g.
In the quotient the pair has uniform image of
index \(\gcd(g,2k)\). Joint removal is therefore
at most this index times \(a^2\), even with a
fixed translation from the power of two. Divide
joint survival by \((1-a)^2\) to bound its excess
over one by
\[
 \frac{\gcd(g,2k)-1}{(2k-1)^2}.
\]
Across future primes the log survival ratio
is bounded by the sum of these terms. For g = 1
the pair is independent.

For every divisor \(j>1\) of g, Bézout applied
to v gives \(w=cv\bmod j\) and primitivity of w
makes c a unit. Thus each c restricts the other
product to \(Rt^j\) with fixed jth-power-free
\(R\ge5\) and t coprime to six. Its t interval
has width at most \((B/5)^{1/j}-(A/5)^{1/j}\).
An integer diameter bound d gives at most
\(\lfloor(d+4)/3\rfloor\) entries. For primes
j above 13, any nonzero coordinate of v gives
at most 13 choices of c and t must be one.
A union over prime j up to 169 gives at most
1,136 exceptional neighbors per D.

The sum of \(1/(2k-1)^2\) at the 9,704 new primes
is .000036605956042414 rounded up. Including
the integral tail from \(k=131072\) gives
less than .000038514. The driver uses integer
ceilings in units of \(10^{-20}\), also checked
by floating summation. Independent progression
sieving and reverse primality checks matched.
Even .00006 in this bound gives dispersion at
most \(1+1136(\exp(168\cdot.00006)-1)<12.51\).

A tighter post-protocol check uses the actual
gcd at each k, bounding the infinite tail in
each residue class modulo g separately. If
\(u=2k_0-1\) for its first k at or above 131072,
use \(1/u^2+1/(2gu)\) for that class. For a log
bound z charge \(z/(1-z)\) for the excess.
For each g from 2 to 13 use the class counts
above with \(\varphi(g)\) possibilities minus
the input itself. Together they cost at most
.028958 in dispersion.

For g at least 14 the supports must agree,
since every nonzero coordinate is smaller than
g. Given all but the smallest prime's exponents,
that last exponent is unique because \(B/A<5\).
Replace the ordered primes by 5, 7, 11, 13, …
and the smallest exponent by one to upper-bound
the remaining positive exponent choices. At
support sizes 2 through 9 the counts are
10, 34, 64, 65, 35, 9, 1, 0. Thus at most 64
other inputs remain, with worst excess .00054626
at g = 120. Summing covariances for any earlier
subset gives **variance below 1.064 times the
model mean**. The independent audit obtained
1.063722 with tighter rounding. This controls
the specified model only. Retain V = 100 in
pricing and require separate deep-prime evidence.

## Arithmetic and price limits

For \(M=r2^w+x,\ w=26,27,\ r<D,\ x<2^w\),
use the high half of the 32-bit product
\[
 (r\mathbin{\gg}(29-w))\lfloor2^{61}/D\rfloor .
\]
Before flooring, the deficit is below
\(2^{29}/D+D2^{27}/2^{61}<.387\).
The provisional remainder is below
\(D+2^{29}+D^2/2^{34}<3942456933<2^{32}\).
So its exact value is available by unsigned
32-bit wrap and one correction suffices. All
108 transition cases passed with 60 corrections.
Naive signed addition overflowed its range in
72 of 441 controls. Recenter via signed 64-bit
sums or unsigned threshold comparisons. An
independent test checked 7,560 quotient, 3,969
recenter and 11,907 final packing cases.

The [same accounting](gfn_rectangle.md#matched-cost-results)
now charges 126 full mixed spans, 190 plain
and two plain tails. Checks cost 139,229.49 s
leaving 60,944.01 s per job for retries, against
12,265.20 s for each of the provisioned 3,848,014
retries. The 82 generic confirmations at
4,126,736.04 s each, 41 wide paths, 100 winning
years and one hour of generation total 114.68
years. Keep the old fast floor, incident model
and both debits. The screen pays for every
axis-position including clipped and repeated
products. Entries are modeled T4-years with
the minimizing depth in parentheses.

| Primary premium | 1 unit | 4 units | 16 units |
| ---: | ---: | ---: | ---: |
| 0% | 119,530 (78) | 122,625 (76) | 125,887 (74) |
| 1% | 120,706 (78) | 123,832 (76) | 127,127 (74) |
| 2% | 121,882 (78) | 125,039 (76) | 128,367 (74) |

At 1% and four units the first sufficient quota
is **1,726,551 tests**, .500087698387 versus
.500087496974 for one fewer. The total of
**123,831.96 T4-years** includes 121,929.09
primary, 1,788.19 screening and 114.68 fixed.
The uncapped direct screen on the same cohort
costs 537,077.75 at 76 bits or 138,978.89 at
the best grid point, 70 bits. The modeled
saving against the latter is 10.90%, or 1.1223×.
Combined stress (.80 supply, V = 200, .99 rate)
at 1% and four units gives 125,085.89 years with
1,744,307 tests at 76 bits.

Against the mixed plan the 1% case saves 8.03%
or 1.0873×. Against the pooled two-code plan it
saves 4.57% or 1.0479×. At four units the primary
premium must be below **1.66651%** to beat the
shift-44 scenario at 2%, and at most **.53752%**
to save 5% against the pooled price. At equal
2% premium the clipped plan loses to shift 44
by 402.60 years. Actual device timing would
decide this comparison.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_clipped.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rectangle.py
~~~

Three clipped runs including a memory refinement
and the original shift-44 regression used 17.17
CPU and 17.81 wall seconds on one low-priority
M4 thread. Peak RSS fell from 566,820,864 to
290,635,776 bytes by sorting in place and scanning
adjacent differences. All deterministic outputs
matched. Independent census and sample checks
took 1.64 and 1.22 CPU seconds, with .038 s of
preliminary arithmetic. No cloud or accelerator
runs. Next align the six CRT column starts to
the new 48-bit shift, check five 27-bit divisions
and validate ordinary, folded and lazy carries.
