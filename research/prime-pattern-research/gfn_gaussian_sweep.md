# Small split divisors on the whole Gaussian pivot inventory

## Protocol before compiling · December 21, 2026

The [retirement argument](gfn_gaussian_retire.md) needs an
upper-tail model for final survivors. Check a specific
source of dependence and try measuring enough of the
actual screen to dispense with it. Retain the same shell,
two signs, common-three exclusion, \(m=2^{22}\), h=53,
and \(q=1+4mk\). Use every such prime below \(2^{32}\)
and \(2^{36}\). Use split strikes only for upper bounds.
Treat every remaining label as unresolved.

* Test the pointwise conditional model in which all small
  powers are fixed and the two m-th power projections
  of each large split generator are independent uniform
  images among \(4k\) choices, fresh across q. Investigate
  exact pairwise independence in the largest cohort
  with one fixed generator of norm 457 and otherwise
  free factors. Include all free cofactor orientations
  and one fixed sign in the chosen orientation. Check
  first-prime target collisions at every actual q below
  32 bits and the whole survivor count through 36.
  Compare both physical orientations at each cutoff.
  Challenge the h=16 coloring hypothesis with an exact
  pair calculation. Keep model assumptions explicit.
* Screen all [zero, one and two large-factor rows](gfn_gaussian_pivots.md#counting-the-projected-patterns)
  up to the previous explicit cutoff 199,124. Include
  axis and diagonal classes for a conservative bound.
  Tail rows keep the old upper price 53. Form product
  joins via a bounded pair of dictionaries using the
  unique Gaussian prime decomposition. Compare the
  tiny endpoints to direct modular Gaussian recurrences,
  check the recorded 4,096 physical ranks wherever
  supported, and require exact agreement with the
  unscreened capacities at dimensions 391, 972, 1,083,
  1,776 and 2,494. Record both survivor counts per
  multiplicity class and hashes. Check all selected
  cases, including the minus sign and duplicate products.
* Price the resulting rank floors at the same quota
  and both full cost scenarios, with no random survival
  assumption. Test whether either 972 or 1,083 can
  be ruled out deterministically, and compare to the
  previous no-dependence floor of 391. Stop at 32 bits
  if the estimated local cost through 36 would exceed
  20 CPU seconds. No GPU, cloud or full primality tests.

## Complete split join on the explicit inventory

Use a Gaussian representative \(x+iy\), \(x>0,y\ge0\)
for each orbit under the four units. Attach the plus
label to that orientation. The opposite sign is the plus
label of the conjugate. In these coordinates conjugation
swaps x and y off the real axis. Units disappear on
taking the m-th power. For a chosen square root j of
minus one modulo q, put \(F=2^{53m/2}\). A match
\(F(\alpha\beta)^m=-j\) in the projection \(i\mapsto j\)
strikes the plus label of the product. A match to
\(+j\) strikes its conjugate's plus label. This covers
the second projection because the dictionary represents
both conjugate products. Axes and diagonals have one
rotation class each and are counted separately below.

Keep the 88 free prime generators of norm at most
449 and 17,836 explicit large ones with norm from
457 through 199,124. The [host implementation](gfn_gaussian_sweep.cpp)
uses two lists.

* Both sides include all 44,008 free monomials of
  norm at most \(\lfloor U/450\rfloor=202222\).
  For a wholly free product, multiply prime factors
  until first reaching norm 450. This prefix has norm
  at most \(449^2=201601\) and the remainder at most
  \(\lfloor U/450\rfloor\). Thus some represented
  factorization always exists.
* The right list also includes every explicit large
  generator. A product with just one such factor has
  a free cofactor of norm at most 199,124. For two
  large factors of norms \(p\le r\), multiply the
  smaller one into the free cofactor of norm at most
  \(\lfloor U/p^2\rfloor\) and include that result
  on the left. Repetitions are permitted. Three large
  factors would exceed U. No generated product has
  an unlisted large factor.

The left and right lists contain 62,421 and 61,844
entries. The construction uses 79,158 records including
shared subproducts. Generate the prime powers by 22
squarings each. Form composite powers by multiplying
parent powers. The smallest q is 167,772,161, larger
than U, so all axis projections are invertible. One
batch inversion supplies all \(-j/(F\beta^m)\) targets.
The code uses a 64-bit Montgomery radix with 128-bit
intermediates. Since \(q<2^{36}\), both the product
and the low-word correction fit well inside 128 bits.

Visit right entries by decreasing norm. The largest
and smallest admissible left norms both increase.
Insert to the current upper bound into linked hash
buckets in increasing norm order. Scan newest first,
stopping below the current lower bound. Hash the
smaller of a residue and its negative and check both
exact signed residues before marking the product.
Repeated decompositions write the same first-strike
slot idempotently. The 313 primes took 5,176,986
in-window probes and 5,129,196 matching representations,
including repeats. The power and join arithmetic only
examines primes of the split progression.

## Census and checks

| Split cutoff | Zero large factors | One | Two | Distinct struck entries |
| ---: | ---: | ---: | ---: | ---: |
| Raw | 341,103 | 3,153,940 | 1,709,068 | 0 |
| 32 bits, 24 primes | 292,135 | 2,704,021 | 1,464,655 | 743,300 |
| 36 bits, 313 primes | 263,001 | 2,431,713 | 1,316,960 | 1,192,437 |

Count single and double rows by their unique large
factors and distinct free cofactors. A separate bitmap
checks there is no duplicate index in these counts.
Subtract their losses from the total distinct strikes
to obtain the zero-row loss. The raw zero term uses
the [independent recurrence](gfn_gaussian_pivots.md#inventory-checks).
This table includes 635 symmetry controls with 100
and 163 strikes respectively. Thus **5,203,476 genuine
signed candidates** were covered, with **743,200** and
**1,192,274** distinct verified split-factor exclusions,
leaving 4,460,276 and 4,011,202. Primality of the
remaining labels is unresolved. The tail of the
9,676,776-label shell was outside the explicit cutoff.
All bounds grant every tail row up to its old price 53.

An independent two-coordinate recurrence reproduced the
[previous trace](gfn_gaussian_check.md#independent-checks)
on all 4,096 sampled ranks using split positions alone.
Of these 2,170 fell within the explicit inventory,
including 143 free-only entries and 1,036 minus signs.
All 2,170 indices and first strikes agreed with the new
implementation, including 496 nonzero strikes. The
remaining sampled tail rows had empty dictionary slots.
The [driver](gfn_gaussian_sweep.py) reports SHA-256
of the little-endian int32 row histograms and the
little-endian uint16 first-position vector respectively.

~~~text
40b5518ee36bb7d73a92ee0df269e82223bd254e604bea873adfe827e7b352f0
247a833b068c0c68c3b84bb3ef9102e09f694b2dadff87dcef3ed050de427668
~~~

## Capacity after physical strikes

For a projected singleton allow the larger of its
actual survivor count and the largest partner count in
that row, since one omitted factor might be hidden.
A double occurrence has its own counted row, and two
distinct pivots share a pair count. Compute the sum
of the d−1 greatest partner counts by adding over
thresholds 1 through 53 the number reaching each
threshold clipped to d−1. Apply the [same row relaxation](gfn_gaussian_pivots.md#counting-the-projected-patterns)
to the three censuses. The raw values reproduce all
five previous capacities.

| d | Raw | 32 bits | 36 bits |
| ---: | ---: | ---: | ---: |
| 391 | 1,571,511 | 1,353,578 | 1,221,720 |
| 972 | 2,486,656 | 2,148,698 | 1,943,212 |
| 1,083 | 2,606,389 | 2,251,309 | 2,035,390 |
| 1,776 | 3,140,864 | 2,706,232 | 2,442,258 |
| 2,494 | 3,489,858 | 3,004,037 | 2,709,875 |

The first possible dimension for 1,570,382 paid
jobs rose from 391 to 521 and then **629**. At 32
bits the adjacent ceilings were 1,569,379 and 1,570,950.
At 36 they were 1,570,276 and 1,571,644. This particular
deterministic test leaves both 972 and 1,083 open.
The original-input [symbolic circuit floor](gfn_gaussian_linear.md#bound-for-the-original-axes-and-norms)
rises from 6,256 to 8,336 and 10,093 nonlinear gates.
Under the [proportional price transfer](gfn_gaussian_pivots.md#inverse-price-test)
the last lower prices are 111,233.410 / 125,062.301
T4-years including proof, retry and independent replay.
At most .997042% / .671661% headroom remains
(1.010071× / 1.006762×). These are bounds at a
fixed quota. There is no observed campaign saving.

## The group at norm 457

Take \(\rho=4+21i\) and the 5,052 free \(\delta\)
of norm 168,792 through 199,124, modulo rotation.
All are in the open octants after multiplication
because a symmetry product would contain both conjugate
factors over 457. The two single rows give survival
of \(N_+(\rho\delta)\) and \(N_-(\rho\delta)\).
A prime-researcher independently used trial division,
a rational smooth-norm recurrence and direct Gaussian
squaring. Both counts and overlaps agreed.

| Cut | Plus | Minus | Both | Same nonzero first q |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 4,326 | 4,357 | 3,706 | 2 |
| 36 | 3,877 | 3,915 | 2,978 | 2 |

For each q put \(u=4k\), the size of the image of
m-th powers. Fix all small powers and draw the two
projections of \(\rho\) independently uniformly in
this image, fresh at each q. In particular the
rational norm power is not conditioned on. Each
oriented label avoids one target on each side.
Survival has probability \(\prod_q(1-1/u)^2\),
giving expected counts 4,329.951 and 3,893.515.
Every joint probability for two labels using these
same draws has denominator dividing \(\prod_q u^2\).
Under independence the product of the two marginals
would have denominator with two-adic valuation
\(4\sum_q v_2(u)\) since all \(u-1\) are odd. At 32
and 36 bits those valuations would be 324 and 3,768,
whereas at most 162 and 1,884 are possible. Thus
every pair is dependent in this conditional model,
even if its covariance is tiny.

For the n=5,052 plus labels, let c count ordered
distinct cofactor pairs with equal projected targets
on one side at a given q, and b those equal on both.
The other side has the same c by conjugation.
The survivor count X for that one position satisfies
\[
 E X=n(1-1/u)^2,\qquad
 E X^2=E X+
 \frac{n(n-1)(u-2)^2+2c(u-2)+b}{u^2}.
\]
This expands the two factors counting available
projection choices. Across the first 24 positions
the sums of c and b were 1,957,254 and 23,518.
The per-position variance divided by the independent
binomial variance ranged from .741210 to 1.330500.
A distinct [unconditional check](gfn_gaussian_dependence.md)
handles randomized cofactors and the late positions.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_sweep.py
~~~

The 32-bit pilot and complete 36-bit replay used
3.23 and 7.16 M4 CPU seconds, 9.34 and 29.66 wall
seconds, peak RSS 131,809,280 bytes. The latter
includes compilation, reporting, reference replay
and collision analysis. The actual sweep and row
reporting took 12.45 wall seconds. The independent
norm-457 check used 2.32 CPU / 10.92 wall seconds,
peak RSS 107,151,360 bytes. No GPU, cloud or full
target test.
