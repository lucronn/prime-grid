# Rejecting composite GFN divisor positions before a full join

## Protocol · December 21, 2026

The [bounded join](gfn_bounded_join.md) proves
that a position q is composite if its first
root fails inversion. This still requires
computing all 830 internal values and 128
right keys. Instead, check \(A^k=1\bmod q\)
for \(A=2^L\bmod q,\ q=1+2Lk\), mandatory
at every prime by the supplement for two.
Compare on exactly the same positions after
the same small-prime filter. The surviving
positions need no primality assumption for
the original direct confirmation.

* At each width 73 through 82 draw 16 distinct
  8,192-position aligned blocks uniformly without
  replacement using Random(20261221462), widths
  in increasing order. Keep all positions where q
  has no prime divisor below 8,192. Use exact
  wide remainders, compare whole masks to a
  product gcd or an independent sieve, and check
  that every surviving q is correctly classified
  by the C++ Euler gate against Python arithmetic.
  Verify all Euler survivors with FLINT. Measure
  pseudoprimes and simultaneous 95% sampling
  uncertainty, using the block as sampling unit.
  A passing Euler test by itself is insufficient
  to call q prime.
* Verify an ordinary and a late prime, an early
  rejected composite, and both types of composite
  from the earlier controls with the full host
  path. Check both gates on the identical
  first batch, then recheck the original positive
  controls and a 77-bit block with independent
  arithmetic. Compute first-root decisions on
  all kept positions by a cheaper exact equivalent
  using a single product of the first 128 right
  axes. Price the actual work of the original
  batch in the comparison. Charge the full join
  for any ambiguous residual cases. Reject the
  shortcut on losing any prime position, a wrong
  arithmetic result, or under 20% fewer products
  than first-batch early exit in any sampled width.
* Model the prior [same-list screen](gfn_seed_join.md)
  with the 1% primary premium, the two original
  debits, all reserves and fixed verification.
  Use four units per axis-position as before,
  80% scaling with total modular calls and
  5% of that original price added for new overhead.
  For b = 73 through 82, pay the old four units
  plus 5% through 72, then use the new ratios in
  each sampled band weighted by positions. For
  70 through 72 charge the same full price.
  Reoptimize separately for the first-batch
  exit and the Euler gate. Include a 50% scaling,
  10% overhead sensitivity and combined supply
  stress. Compare with 122,943.06 and the revised
  128,965.15 pooled plan. Require at least 5%
  total savings against pooled in the central
  scenario for continued study. Report the change
  against first-batch stopping alone. No device
  timing transfer or target-size label.

### Supplement before scoring

Sample aligned block numbers in draw order by
calling sample on range(2^(b−37),2^(b−36)) and
multiplying by 8,192. For a less conservative
cross-check, take 2,048 independent uniform
small-mask survivors with replacement per band
by rejection sampling, Random(20261221463) in
increasing b. Check each proposed position
against the product of odd primes below 8,192.
Use a separate simultaneous 95% bound on the
Euler pass fraction across the ten widths.
Allow the maximum per-width gate and full
costs when translating its upper endpoint to a
cost sensitivity. Keep the block and individual
studies separate.

Use 17 calls to encode \(2^{64}\) and square
16 times for A in both arms. Reuse A for the
six products to compute \(A^{48}\). Price a
first-root failure up to and including the
verification, excluding its downward pass. For
each width compare total calls on kept positions
to 164,871 times their count. Initialization,
sieving, scheduling, buckets, later direct
confirmations and transfer remain inside the
non-scaling and added cost assumptions.

## Early rejection versus the first batch

At a prime q in this progression the quadratic
character of 2 is one. Hence \(A^k=2^{(q-1)/2}=1\)
for \(A=2^L\bmod q\). Failure proves q composite.
Only prime positions are required for a complete
screen. All passing positions still use the
[verified inverse and direct confirmations](gfn_bounded_join.md).
Start with \(2^{64}<q\) in the three-limb
representation and square 16 times after encoding,
so A takes 17 modular calls in both arms.
The same A supplies the shift in six more calls.

For \(h(e)=\lfloor\log_2 e\rfloor+
\operatorname{popcount}(e)-1\), the Euler failure
costs \(17+h(k)\). The first-batch failure
costs \(15510+h(2k-1)\), including 676 shared
seed powers, 154 internal products, 44 singleton
powers among the first 128, 84 terminal products,
127 tree products, scaling the root and checking
the inverse. A passing Euler check adds \(h(k)\)
to the matched original path. If the original
first batch passes, charge all 23 batches as
in the preceding study, including for any
later failure. Since the first root equals
\((2^{48}\prod_{j<128}y_j)^L\), raising the
parenthesized integer to \(q-1\) gives the
same decision as the original check. These
counts precede direct confirmations.

## Observations

Across 1,310,720 raw positions 163,477 survived
the small-prime mask. Both tests retained the
same 49,510. FLINT proved all of those prime.
No difference between the passing sets or
pseudoprime was observed. The algebra allows
pseudoprimes and the implementation retains
their checks. The sampled modular work fell
from 5,896,490,489 to 4,134,543,389 calls,
a **29.8813% reduction** relative to first-batch
early exit. Each width cleared 20%.

| Bits | Kept by mask | Euler pass | Calls saved | Approx. simultaneous radius, pp | Independent pass of 2,048 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 73 | 16,430 | 5,287 | 28.109% | 1.15 | 632 |
| 74 | 16,391 | 5,103 | 29.091% | 1.17 | 624 |
| 75 | 16,198 | 5,141 | 28.506% | 1.10 | 675 |
| 76 | 16,482 | 5,082 | 29.357% | 1.23 | 652 |
| 77 | 16,270 | 5,014 | 29.365% | 1.17 | 642 |
| 78 | 16,324 | 4,951 | 29.832% | 1.57 | 603 |
| 79 | 16,367 | 4,846 | 30.550% | 1.06 | 632 |
| 80 | 16,392 | 4,794 | 30.903% | 1.13 | 581 |
| 81 | 16,300 | 4,677 | 31.462% | 1.54 | 603 |
| 82 | 16,323 | 4,615 | 31.907% | 1.41 | 586 |

For block costs \(a_i,b_i\) and
\(r=\sum b_i/\sum a_i\), use a paired linearized
standard error \(\sqrt{(16/15)\sum(b_i-ra_i)^2}/
\sum a_i\). The approximate two-sided Bonferroni
intervals use a t multiplier 3.28604 with 15
degrees of freedom. Independently, rejection
sampling took 165,885 raw positions to obtain
20,480 iid mask survivors. Of these 6,230
passed the Euler check. The simultaneous 95%
Hoeffding radius on the individual band pass
fractions is \(\sqrt{\log(400)/4096}=.0382461\)
rounded up. The cost sensitivity uses these
upper endpoints with the maximum bit-length
and popcount costs, even for passing composites.
This controls modular calls up to the key probes.
Timing and confirmation expense need separate
evidence.

An independent 77-bit mask used gcd with the
small-prime product. It matched every flag and
the 592,580,508 versus 418,566,516 calls.
The [driver](gfn_position_gate.py) records both
digests. The [exact wide C++ mask and gate](gfn_bounded_join.cpp)
matched Python and GMP at every sampled position.
The full paths agreed on all 19,878 keys at the
73, 77 and 82-bit endpoint primes. Three known
composites failed both checks, including one
coprime to all y. The four planted matches and
2,926 forced aliases passed their controls again.

## Conditional costs

For a sampled band write r for its total calls
divided by 164,871 times the kept count. Use
\(4u(1+e-f+fr)\) per raw axis-position, with the
[prior screening unit](gfn_screen.md), scalable
share f and extra cost e. This assumes a similar
small-prime mask density in the original price.
Charge \(4u(1+e)\) through 72 bits and weight
each subsequent band by its exact number of
positions. Transfer, setup, lookup, validation,
additional hit handling and synchronization
must fit this price. Retain the 1% primary
premium, two debits and full [proof and replay
reserves](gfn_clipped.md). Each row minimizes
over 70 through 82 bits. The upper column uses
the independent pass-rate sensitivity.

| Scenario | Depth | Quota | First-batch years | Euler years | Euler upper scenario |
| --- | ---: | ---: | ---: | ---: | ---: |
| f = .80, e = .05 | 78 | 1,682,284 | 122,036.07 | 121,669.84 | 121,782.23 |
| f = .50, e = .10 | 77 | 1,704,130 | 123,046.03 | 122,933.96 | 122,975.16 |
| f = .80, e = .05 with supply stress | 78 | 1,699,593 | 123,258.43 | 122,892.20 | 123,004.60 |

The central **121,669.84 T4-years** comprises
118,802.95 primary, 2,752.20 screening and
114.68 fixed. Its net score is .500087691226,
against .500087484515 at one fewer test.
Independent arithmetic matched this and the
combined .80 supply, V = 200, .99 rate stress.
At equal assumptions the gate alone saves
366.23 years, .3001% or 1.00301×. Compared
to [122,943.06](gfn_seed_join.md), the combined
revision saves 1.036% or 1.01046×. Against the
[128,965.15 pooled sensitivity](gfn_compact.md)
it saves 5.657% or 1.05996×. Both stress rows
miss the 5% gate. No device rate was measured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_position_gate.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_bounded_join.py
~~~

Two cost runs and one bounded regression used
5.34 CPU and 5.53 wall seconds on one low-priority
M4 thread, peak RSS 73,662,464 bytes. Independent
77-bit verification took .61 CPU seconds. No
accelerator, deep census or new target prime
label. Next bound true direct confirmations and
false fingerprint collisions across entire bands,
including composite positions that pass Euler.
