# Two signs in the same eleven-field host test

## Protocol · December 23, 2026

The [paired Euler test](gfn_family_four_paired_power.md)
has two representations. Compare one calculation for both
signs in the basis with $T^2=1$ against two individual
signs on the same host, with both signs scheduled in one
loop. Include both the [separate range](gfn_family_four_sign_range.md)
and the [unit extension](gfn_family_four_sign_units.md).
Store the true residue scaled by $(1+S)^k$, $S^2=2$.
Weight each raw square by $(S-1)^k$ before the centered
lift. This should make the unit permanent through the chain
without changing the carry operator.

* Use two complete sign pairs per k, chosen before timing
  from the 36-bit inventory. Use both orientations.
  At $k=0$ take (928746,8019) and (34626,646352).
  At $k=1$ use (916592,57287) and (81020,648160).
  At $k=2$ use (922270,92227) and (130428,652140).
  Recheck both minimal widths, the size and the complete
  sign mask independently of the grouped lookup. Also
  check the independent-only controls (924480,102720)
  and (131094,655470).
* Reuse the [host square](gfn_dither_ntt.h) on all eleven
  fields. Charge projections, modular squares, reconstruction,
  bit multipliers and both carry terms. Use one fixed
  16-bit midpoint table per walk. Include the independent
  sign conversion at exit in a second timing comparison.
  Check complete Euler walks at lengths 4, 8 and 16 with
  target-sized radix coefficients. Test exact scalar
  powers, membership in the quadratic ideals and damaged
  operations. Require all intermediate guards and endpoints
  to pass before timing. Check the small suite under undefined
  behavior instrumentation and in the optimized build.
* At lengths 256, 2,048 and 16,384 use dense starting
  polynomials and four connected steps containing every
  pair of multiplier bits. Check the endpoints against
  separate integer arithmetic. Warm each arm and run six
  paired samples with alternating order and reversed
  first arm on the other orientation. Compare pooled CPU
  and wall time at each length and report individual
  cases. A candidate accelerator must beat the matched
  individual signs on both clocks at the two largest
  lengths. Price the 1% sensitivity at the new supply,
  allowing for a relative price difference between sign
  jobs and the existing campaign.
* Use one low-priority M4 thread. Keep all target exponents
  symbolic. Measure the CPU paths at the stated sizes.
  Use no GPU, cloud or later research windows.

## What ran

The [C++ replay](gfn_family_four_sign_host.cpp) evaluates
the two projected signs separately, or starts with the
half-sum and half-difference in the T basis. Each step
takes the two independent scalar squares in all eleven
fields. The coupled path first converts to the two signs.
CRT weights include the modular inverse of two to
reconstruct the half-sum and half-difference.

Before lifting, apply the unit to those CRT accumulators.
The parity comes directly from the two diagonal terms at
even slots. The coupled square has parity only in its
first plane before the unit. Choose the unique lift
modulo $2Q$ from the field residues and parity. Check
the recovered magnitude against $.995Q$. A magnitude
check alone cannot detect every alias. The independent
oracle below checks the actual outputs.

After the bit multipliers, use two reciprocal terms from
the [separate guard](gfn_family_four_sign_range.md).
For $b=\operatorname{bitlength}(Q)+24$, round each
of four coefficient constants to the nearest multiple
of $2^{-b}$. Two scalar and two W terms contribute
at most six input words per argument, each at most
$3Q$ in magnitude. The error is bounded by
$9Q/2^b<2^{-19}$. Add a fixed 16-bit midpoint and
floor. Emit the carry with exact integer arithmetic.
The test uses pseudorandom draws at fixed seeds.
The theoretical tail bound assumes independent uniform
midpoints within each table.

The reference evaluates each projected result at the
quadratic radix and removes the scale. For generator
$G=X^2+\sigma\sqrt2 X+1$ of norm P, both integer
coordinates of the difference times $\bar G$ must be
divisible by P. This verifies membership in $(G)$
without assuming P prime or the quotient cyclic.
The initial unit is checked against one by the same test.

The [driver](gfn_family_four_sign_host.py) rechecked
all eight geometries at both signs through the original
167 primes. Both the instrumented and optimized runs
agreed at **124,174** intermediate projections, with
**10,089** mixed-bit steps on the coupled path. All
84 endpoints agreed with the reference, which itself
matched direct GMP modular exponentiation. Every
one-unit endpoint corruption failed. All warmed
four-step outputs passed the ideal comparison. The
216 timed results matched their respective warm-ups.

## Host timing

The table gives coupled time divided by time for the
two individual signs together. Each case pools six
balanced trials, with four connected squares per arm.
The core includes field setup inside each square, sign
arithmetic, CRT reconstruction, unit, multiplier and
carry. The second timing also includes input and output
basis conversion. Both exclude plan construction, final
unscaling and the oracle. All rows use the same
[ordinary host transform](gfn_dither_ntt.h).

| Length | CPU core | CPU with conversion | Wall core | Wall with conversion | Coupled core wins on CPU |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 1.079048 | 1.087379 | 1.079490 | 1.088043 | 0/36 |
| 2,048 | 1.061685 | 1.070474 | 1.061573 | 1.070354 | 2/36 |
| 16,384 | 1.074226 | 1.082522 | 1.073434 | 1.081708 | 0/36 |

| First coordinate x | k | 256 CPU core | 2,048 | 16,384 |
| ---: | ---: | ---: | ---: | ---: |
| 928746 | 0 | 1.081258 | 1.052914 | 1.090435 |
| 34626 | 0 | 1.059448 | 1.056517 | 1.074824 |
| 916592 | 1 | 1.079408 | 1.059537 | 1.064727 |
| 81020 | 1 | 1.099695 | 1.067939 | 1.072227 |
| 922270 | 2 | 1.073718 | 1.036650 | 1.077662 |
| 130428 | 2 | 1.081514 | 1.095726 | 1.066593 |

At length 16,384 the two individual signs used 2.544376
total CPU seconds and the coupled version 2.733235.
Both larger lengths missed the speed criterion. Use
separate signs for further work on this implementation.
The target has 2,097,152 words and requires a different
terminal degree for these fields. The [deferred scale](gfn_family_four_sign_fold.md)
tests just its inverse transform.

## Pair-price sensitivity

Take the [36-bit count](gfn_family_four_sign_units.md)
of 669,232 eligible intact pairs. At $r=36/86$ later
retention, take $C=\lfloor669232r\rfloor$ for joint
retention or $C=\lfloor669232r^2\rfloor$ for independent
retention. Fill the rest of the hypothetical quota
$B=1522712$ with individual sign jobs at price u in old-job
units. To save 1% against 1,540,626 old jobs, the maximum
price per pair is $(.99\cdot1540626-(B-2C)u)/C$.

| Retention | C | At u = 1 | At u = 1.01 |
| --- | ---: | ---: | ---: |
| Joint | 280,143 | 2.008952 | 1.974597 |
| Independent | 117,269 | 2.021385 | 1.911537 |

Both rows grant sufficient total later supply and the
prior depth-based probability model. The host ratios
cover just the core operations at reduced length.
The full price needs screening, weighted arithmetic,
proof, retries and independent verification.

## Reproduction

Use [the one-thread environment](gfn_family_four_flags.md#reproduction),
Clang with C++17, and GMP including gmpxx. Set GMP_PREFIX
for a custom installation and CXX for a different compiler.

~~~sh
probe gfn_family_four_sign_host.py
~~~

The first full run used 22.30 CPU / 22.79 wall seconds,
peak RSS 172,457,984 bytes on one low-priority M4 thread.

The publication replay again checked 124,174 intermediate
projections and 84 endpoints. The core CPU ratios were
1.074481, 1.069487 and 1.069333 at increasing lengths.
The wall ratios were 1.074523, 1.069522 and 1.068295.
The coupled arm lost all 108 comparisons on both clocks.
The full run used 20.05 CPU / 20.34 wall seconds.
