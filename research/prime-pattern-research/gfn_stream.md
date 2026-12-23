# Streaming the mixed exponent with a damaged check row

## Protocol · 2026-12-20

The [short T4 test](gfn_product.md) checked the real width and
80 steps. Test the complementary direction on a low-priority
M4 thread. Process **every bit** of that same D = 90,999,989
Euler exponent at two small moduli. Upgrade the fault bound
from two wrong transitions to three or more. Retain the
trusted checkpoint, comparison and input requirements.

* Use a direct C++ square and optional tripling per bit for
  moduli 1,000,000,007 and 1,000,000,403. Check each transition
  against the planned absolute positions and an independently
  extracted integer chunk. Stream each sample to every row
  before the next one. Reuse the two cached direct rows and
  ordinary rows above them. Check every interval endpoint
  with an independent whole-interval modular power and the
  last endpoint with the exponent reduced by Fermat's theorem.
  Exercise the earlier 2,048-bit spacing at the crossing and
  last interval against the independent boundary values.
* Use the original interval lengths and test **2,050** bits
  between samples, with nine rows (five erroneous transitions
  and one unreliable row). This also tests the three-, five-
  and seven-row prefixes. Measure resource use and price the
  separate two- through six-fault schedules with the T4 batch
  maxima, one spare product per interval, an extra ten seconds
  per interval and the original slower main rates. Also price
  the proposed 3,276-bit six-fault variant. Flag any excess
  over the 10% provision. Do not credit faster search from
  an operation count.
* Require detection of wrong endpoints from up to r transition
  errors even when one of the 2r−1 rows is masked. Try inverse
  pairs and the error polynomial with roots 1,2,...,2^(r−2)
  in geometric progression. Reproduce the order-seven failure
  at 2,048 with r=3, then require the correct endpoint at 2,050.
  Also test the limit of the theorem with more bad transitions.
  A healed endpoint may pass.
* At the mixed-to-plain crossing and last interval, try skipped,
  duplicated, shortened and stale records. Compare deliberately
  shared wrong input words, seed and length with a separately
  held schedule and checkpoint identity. Require rejection even
  where the arithmetic rows alone would agree. Save the scalar
  states on disk, check interruption, stale, altered, truncated
  and wrong-run data, recover from the last good checkpoint and
  reproduce the exact terminal values. Refuse to certify any
  zero endpoint. These scalar disk controls test restart logic.
  Production GPU transfers and sustained rate still require
  separate measurements.

An independent preflight derived endpoints 105017392 and
771771688 after the crossing interval and 764453115 and
358850229 at the end. It also checked algebraic fault masks
at the old spacing. The earlier direct checks on 65,537 lose
all plain-suffix information after 16 squares. The two new
moduli have odd prime order for three.

### Follow-up after the first scalar replay

The initial nine-row calculation reached both expected terminals
with two direct rows. Extend it to **five direct and four ordinary**
rows to cover a mixed budget of five errors anywhere among
transitions and check rows. Retain the guarantee for five
transitions plus one bad row. Recheck the first two rows and
compare every added direct row with its ordinary expression
after multiplying back the omitted factor. Test the case of
all combinations of lost rows up to the combined budget on
the injected errors. Test actual skipped, shortened and
repeated arithmetic in addition to the existing altered
record metadata. Simulate failure before atomic publication,
preserve an earlier committed scalar file and recover the
newer damaged file by replay from that earlier boundary.
Keep the trusted controller digests separate from both files.

As a sensitivity, suppose each independent attempt at an
interval sees Poisson incidents, each affecting at most
one transition or one complete row. Compute a conservative
threshold on the mean incidents per interval for which an
aggregate retry budget and the probability of any excess
incident count across the full plan both fit. Charge all
attempts. Compare the two-, three-, four- and five-fault
schedules. This tests the size of the reliability assumption.
Common inputs, persistent faults and actual incident rates
are outside this model.

### Six-fault extension

At 2,050 the six-transition option exceeded 10% in the
operation model. At 3,276 it fit with two direct rows.
Test six direct rows and five ordinary at 3,276 and give
the mixed-budget proof when the ordinary consecutive-run
bound misses by one. Repeat both complete scalar paths at
this spacing. Check all allowed damaged-row subsets of the
injected patterns for the combined six-fault guarantee.
Keep the 2,050-bit run as the primary experiment.

## A check that survives one bad row

Let \(B\) denote the spacing in steps here. Let \(X_0\) be a
trusted boundary and \(X_1,\ldots,X_T\) the common samples.
The first transition has width \(a\) and the rest have width B.
Write \(c_j\) for the intended bits of each transition and
\(b_j\) for its width. For \(k=0,\ldots,2r-2\), accumulate

\[
 J_k=\prod_{i=1}^{T-1}X_i^{2^{k(T-1-i)}},\qquad
 E_k=\sum_{i=1}^T c_i2^{k(T-i)},\qquad h_k=a+k(T-1).
\]

With \(z=2^k\) the ordinary row compares
\(J_k^z X_T=J_k^{2^B}X_0^{2^{h_k}}3^{E_k}\).
The [direct form](mersenne_direct_checks.md) compares
\(X_T=J_k^{2^B-z}X_0^{2^{h_k}}3^{E_k}\). It works for
every \(k<B\) by the same binary addition chain, including
the final k zero bits. Each check consumes its own accumulator.
Publish a boundary only on all passes and nonzero terminal.

**Claim.** Let \(r\ge2,\ B\ge2r-2,\ B\bmod r\ne r-1\).
Up to r erroneous transitions and one arbitrarily damaged
row cannot produce an accepted, incorrect unit endpoint.
Take at least the first two rows in direct form and assume
the seed, control flow, shared samples, input bits and final
comparisons are protected. The modulus is coprime to three.

At least one direct row is intact. Its equality and a unit
endpoint force the seed and all its interior samples to be
units, as all their exponents are positive. Thus the ordinary
and direct tests agree. Define the transition error
\(x_j=X_j/(X_{j-1}^{2^{b_j}}3^{c_j})\). On units the ratio
of the two sides of an intact row is

\[
 F(k)=\prod_j x_j^{u_j^k},\qquad u_j=2^{T-j}.
\]

Expanding the recurrence at \(k=B\) gives the ratio of the
computed endpoint to the correct one. Use inverses only in
the proof. Drop the trivial errors and pad to r terms with
neutral factors. In additive group notation put \(A_k=F(k)\),
writing the identity as zero. With \(d_i=(-1)^{i+1}e_i\)
from the elementary symmetric sums in the remaining u's,
the monic polynomial with those roots gives

\[
 A_{n+r}=\sum_{i=1}^{r} d_i A_{n+r-i}.
\]

If the lost row is off center, at least r consecutive
values are zero, forcing all subsequent values to vanish.
If it is the center, only \(A_{r-1}\) may be nonzero among
the first \(2r-1\) terms. Substituting \(n=0,\ldots,r-2\)
shows \(d_i A_{r-1}=0\) for \(1\le i<r\). Induction now
gives \(A_{r-1+mr}=d_r^m A_{r-1}\) and all other terms
zero. Our choice of B avoids this exceptional residue class.
The argument uses no division of a group element by an
integer or assumption about the group order.

**A genuine exception.** Modulo \(197=14^2+1\), take
\(g=36\) of order seven. Use seed three, three equal spacings,
chunks 1, 2, 1 and chronological errors \(g^4,g^2,g\).
Here \(F(k)=g^{4^{k+1}+2^{k+1}+1}\). Only row 2 fails among
rows zero through four. At 2,048 the true endpoint is 122
and the received endpoint 111. At 2,050 both equal 119.
This example demonstrates the need for care on arbitrary
unit groups. It makes no assertion about an order-seven
subgroup for the particular 100-million-digit input.

## When transitions and row failures share a budget

Take r direct rows and \(r-1\) ordinary rows. Let f count
the erroneous transitions and e the bad rows. For
\(f+e\le r\), exact transitions already suffice if \(f=0\).
Otherwise there is an intact direct row. If no f consecutive
rows are intact, the total row count cannot exceed
\((e+1)(f-1)+e=f(e+1)-1\). For \(r=2,3,4,5\) the respective
maxima of \(f(e+1)\) are 2, 4, 6 and 9. Hence \(2r-1\)
rows always give the run needed for the order-f recurrence.

At \(r=6\) the only exceptions have \(f=3,e=3\) or
\(f=4,e=2\). To reach eleven positions with no run of f
intact rows, every gap must contain exactly \(f-1\) good
rows. The lost rows must therefore be \(\{2,5,8\}\) or
\(\{3,7\}\), respectively. The first \(2f-1\) rows have
only a central loss. Apply the preceding proof with f in
place of r. The 3,276 spacing is divisible by 3 and 4
and also satisfies the original six-transition condition.

For a final unit, apply the direct-row unit argument backward
through every interval and the correctness argument forward.
With no transition fault in an interval, the unit property
propagates backward through the exact recurrence even if all
its direct rows are lost. For a screen that preserves primes,
argue under hypothetical primality, so every nonzero endpoint
is a unit. A winning candidate needs a separate complete proof.
The integrity assumptions matter. A stale common interior
sample can break **two** transition equations and a shared
wrong exponent can validate an entirely different power.

## Full schedule replay and restart controls

The [exponent preparation](gfn_bits.py) compared GMP powering
with FLINT recomputing every doubling by \((x-1)(x+1)+1\).
The libraries may share low-level routines. Separate byte
and integer slicing matched at all eight alignments, with
112 small and three full-sized changes rejected. SHA-256
of the MSB-first odd power was
278045eb9ba6be4a9b5f05d0fe1c3e0839b11203830cb60cac0a6305669ed841.

The [scalar stream](gfn_stream.py) called the [C++ step
loop](gfn_stream.cpp) on all 110,894,726 mixed and
222,298,111 plain steps per configuration. The bit reader
for the checks used independent slices of the trusted odd
integer. Every one of 318 interval endpoints agreed with
independent modular powers at both moduli. The first 317
intervals have 1,048,576 steps each and the last has 794,245.
Short remainders up to the selected block size are rebalanced
across the last two intervals on other inputs.

| Spacing | Direct + ordinary | Transitions | Row comparisons | First width, full / last |
|---:|---:|---:|---:|---:|
| 2,050 | 5 + 4 | 162,692 | 5,724 | 1,026 / 895 |
| 3,276 | 6 + 5 | 102,000 | 6,996 | 256 / 1,453 |
| 3,276 | 5 + 4 | 102,000 | 5,724 | 256 / 1,453 |

The third configuration was added after pricing both spacings
to verify the lower-cost five-fault alternative. Crossing
interval 106 split its mixed-to-plain transition as 1,920+130
at 2,050 and 1,198+2,078 at 3,276. All paths reached the two
precomputed crossing and final residues. Actual skipped,
shortened and repeated arithmetic caused wrong endpoints with
every row failing in **72** scalar cases. Separate record
checks rejected 36 shape faults. For deliberately paired
or multiple faults, 1,392 single-row overrides and 11,136
combined-budget overrides on the injected patterns all left
a failed row. Errors generated by a polynomial vanishing on
all but the last row, with more broken transitions than allowed,
could escape after masking that last row. The [separate
checks](gfn_guarantee.py) covered 187,980 small cyclic examples
including 128,040 wrong endpoints, and all 2,471 admissible
nontrivial transition-count and damaged-row combinations for
the mixed budget. Independent review confirmed the recurrence,
the exceptional examples and the two six-fault cases.

In six disk trials the controller retained expected digests
and run identity in memory. Each simulated an interruption
before rename, rejected damaged, stale, incomplete and
mismatched files, then replayed from the preceding committed
file to restore the exact accepted digest. The arithmetic
alone accepted each of 12 shared input mistakes with wrong
endpoints. The separately retained checkpoint or schedule
rejected the changed seed, chunk or gap. The test covers
in-process recovery. Persistent controller state, real device
readback and full-width storage still need a separate trial.

## Price and reliability sensitivity

The [operation counts](gfn_checks.py) retain the original
spare product, ten seconds per interval, mixed corrections
and conversion and comparison prices from the [short T4
trial](gfn_product.md). The two-fault, 2,050-step option
costs 31,239.13 s against the earlier 35,027.35 s, saving
10.82% of the checking component. At six transitions with
only two direct rows and spacing 2,050, 211,243.83 s already
exceeds the 208,577.26 s allowance. At 3,276 the six-fault
mixed budget fits it. All percentages below use 2,085,772.63 s
as the main-power denominator. The rates are projected from
short batches. No long GPU interval ran in this study.

| Combined budget r | 2,050 spacing | 3,276 spacing | Sufficient incident mean at 2,050 | At 3,276 |
|---:|---:|---:|---:|---:|
| 2 | 1.498% | 1.834% | .00017435 | .00017447 |
| 3 | 2.917% | 3.176% | .0021502 | .0021511 |
| 4 | 4.837% | 4.695% | .0101565 | .0101550 |
| 5 | 7.257% | 6.394% | .0148885 | .0196283 |
| 6 | Exceeds allowance | 8.291% | — | .0091135 |

The last two columns are **conditional upper limits on the
mean incidents per interval attempt**. Each attempt is
independent and has a Poisson count with mean at most
\(\lambda\). Each incident can damage one transition or
one complete check row. A retry starts from a trusted
point. Every rejection must consume at least one incident
if earlier intervals were within their budgets. To see why
a clean interval cannot suddenly give zero on a composite,
consider each prime power dividing the modulus. At each
accepted boundary the state is either a unit or zero on
each such component. This holds initially and is preserved
by clean transitions. When a transition is bad, a surviving
direct equality preserves the same property because the
exponent \(2^B-2^k\) on its accumulator exceeds the bit
length of the modulus. Any nonunit accumulator thus vanishes
on that prime-power component. An accepted nonzero boundary
has at least one unit component, preserved under clean work.

For the [original 67-bit allocation](gfn_depth_mix.md) take
\(A=318\cdot1{,}696{,}609=539{,}521{,}662\) primary intervals
at most. Bill the first 316 full intervals using the actual
initial gaps with 106 mixed and 210 plain intervals. The
last two get an upper bound for every possible initial gap
at or below B. For a direct row the cached-run optimizer
minimizes twice the extra squares plus three times the
products. That minimum is nondecreasing in the seed shift.
Price it at the largest shift times the larger of the square
price divided by two and the product price divided by three.
An initial bound charging the worst gap on every interval
was too loose to certify retries at six faults. The exact
first 316 gaps hold across the whole original width range.

Let J be the number of extra full attempts affordable in
the aggregate 10% overhead after this checking charge.
Each extra attempt pays a full interval at the slower main
rate, the larger checking cost, and another 4,624 s startup.
For \(T'=A+J,\ p=1-e^{-\lambda}\), pad early stops to the
same attempt count. A union bound using factorial moments
and a Hoeffding bound on the number of incident-bearing
attempts give the two sufficient conditions

\[
 T'\lambda^{r+1}/(r+1)!\le .0005,\qquad
 J+1-T'p\ge\sqrt{T'\log(2000)/2}.
\]

These spend .001 of the assumed .0020021 GFN execution
debit. The calculation covers primary arithmetic and retry
capacity. It assumes the operation prices, independent
attempts, confined incidents and trusted shared inputs.
It gives no measured probability of a hardware failure.

At 3,276 with the mixed five-fault budget, the actual
schedule prices at 133,372.05 s, **11.89% less checking
work** than at 2,050. The envelope is 133,569.91 s per
job. The remaining provision covers 10,741,197 extra
attempts. Retry capacity limits the incident mean to
.0196283. If each incident can instead break two equations,
replace r by \(\lfloor r/2\rfloor\) in the first bound.
The five-fault figure then falls to .0001760, while the
six-fault figure at 3,276 is .0021666. Unknown fault
mechanisms could defeat both models. Separate review
reproduced the primary five-fault and wider six-fault costs
and mean limits. Retain the full 10% provision and the
independent proof requirement.

## Screen width and matched costs

The [screening arithmetic](../eff-prime-search/quartet_tf_power.cuh)
was designed for \(q<2^{61}\). The former 64-bit cost
breakpoint needs validation. The [incremental sensitivity](gfn_wide_price.py)
prices the first 61 bits at 60 seconds per raw D and the
extra bands at \(60f(2^{b-61}-1)\) seconds. Both arms
screen all 4,620,694 raw bases. The [older nominal
model](gfn_depth_mix.md) pays a widening penalty on the
entire screen only beyond 64. Reoptimizing at every depth
from 61 through 72 gives the following projections.

| Multiplier f | Old depth / T4-years | Incremental depth / T4-years | Combined stress, incremental |
|---:|---:|---:|---:|
| 4 | 67 / 145,261.22 | 67 / 145,234.87 | 148,066.27 |
| 16 | 64 / 148,827.39 | 65 / 148,913.85 | 151,333.90 |

The fourfold plan retains 1,696,609 GFN and 244,527
Mersenne slots at .500087572854. Its 15,180 seconds per raw
base require 1.159 billion progression positions per second
at 67 bits. The slower archived 61-bit-compatible unmasked
sample took .00355019 s for \(2^{26}\) positions including
8,355,638 powers. The proposed price allows a 16.31-fold
slowdown from that short kernel sample. The actual wide
screen, depth-67 supply, conditional odds and sustained T4
rates remain unmeasured. The 26.36-year difference comes
from pricing, with no new end-to-end speed claim. The
[expanded-base scenario](gfn_early_sign.md) has additional
assumptions and a different two-stage screen bill.

## Reproduction

The final three-configuration replay took 14.82 CPU and
14.97 wall seconds, peak RSS 323,076,096 bytes. The group
controls and pricing took .93 CPU and .95 wall seconds.
The incremental width audit took 4.97 CPU and 5.16 wall
seconds. One low-priority M4 thread per process. The
earlier development runs and separate regressions are
outside those figures. No new cloud assignment, target
power or prime result.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_bits.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_stream.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_guarantee.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_wide_price.py
~~~
