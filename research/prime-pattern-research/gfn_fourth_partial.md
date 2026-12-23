# Comparing partial products on the fourth-power grid

The combined screen took **35.95% less CPU time** on the six
public windows, or 1.5614× the host throughput. Both groups cleared
the 30.456718% threshold. It recovered all **2,125** real matches
on the two shallow windows. Preparing the new graph cost another
0.367 CPU seconds once. The [conditional estimate](gfn_family_fourth.md)
stays at **93,490.705158 T4-years** for .500089126765061 modeled
discovery and proof. Device throughput and the cost of the
fourth-power arithmetic port are still open.

## What gets skipped

The [host experiment](gfn_fourth_partial.cpp) compares three paths.
A powers 391 seeds and constructs 4,800 full keys. B uses 314
seeds and the [all-divisor graph](gfn_discovery_sieve_joint.md)
with 1,692 internal products including the inverse tree. B still
finishes all keys. C reuses the same internal products but tests
whether each pair of candidate products could agree using just
six word products per key. This avoids the complete-key assumption
in the [previous bound](gfn_family_fourth.md).

Take L = 2²³, q = 1 + 2²⁴k and R = 2⁸⁷. Each left terminal
represents x^L and each right terminal represents (16y)^(−L),
both in Montgomery form. A match requires their sum to vanish
modulo q. All prime factors of the inputs are units after the
mask. This argument also works for composite q. The final test
always computes (16xy)^L modulo q and requires q−1. A partial
comparison alone never discards a candidate.

For a pair of internal operands x,y now denoting the stored
Montgomery integers, precompute u = y/q modulo 2¹²⁸. The original
ordering uses 243 different y on the left and 256 on the right.
For B = 2³², write x and u with least significant word first.
Compute the following residue modulo B.

    T = x₀u₃ + x₁u₂ + x₂u₁ + high(x₀u₂) + high(x₁u₁) + high(x₂u₀)

Here high takes the upper 32 bits. By the
[carry bound](gfn_discovery_fingerprint.md#modular-identity), a
true match has r−T in 0 through 9 modulo B, where r is the
negative of the other tag. Clearing the low bit of T extends
the range to 10. The table uses 11 high bits for a bucket,
20 retained bits and a 12-bit link. The next five bits after
the bucket select a bit in its bitmap. Even at wraparound the
interval touches at most two bits in at most two buckets.
Check a shared bucket once with the union of its bits. The
number of false comparisons depends on the actual data.

## Measured host screen

The [driver](gfn_fourth_partial.py) reuses the historical
[complete control](gfn_complete_screen.cpp) and authenticates
both [archived panel sets](gfn_complete_screen.py). Each timed
invocation includes mask construction, Euler tests, seed ladders,
graph evaluation, lookup, confirmations and result collection.
Checks on the returned records run outside the clock.

| Arm | Process CPU seconds | Wall seconds | CPU saved vs A |
| --- | ---: | ---: | ---: |
| A · 391 seeds, full keys | 1.650221 | 1.664217 | |
| B · 314 seeds, full keys | 1.437633 | 1.451724 | 12.8824% |
| C · 314 seeds, partial comparisons | 1.056895 | 1.063524 | 35.9543% |

C saved **26.4837%** of B's CPU. That comparison also changes the
direction of insertion in the host lookup and pays for the packed
heads and bitmap. The historical device control already inserts
the left axis. C won 36 of 36 comparisons with A on both clocks.
Pooled wall savings were 36.0946%. The first and second groups
saved 35.8730% and 36.0273% CPU, and 35.8906% and 36.2752% wall.

| Width | Passes | C confirmations | CPU saved | Wall saved | CPU saved omitting width |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 73 | 321 | 4 | 35.9574% | 35.9756% | 35.9537% |
| 79 | 304 | 7 | 35.6795% | 35.6329% | 36.0064% |
| 84 | 278 | 6 | 35.9869% | 36.0730% | 35.9487% |
| 74 | 347 | 4 | 36.0560% | 36.2194% | 35.9312% |
| 80 | 316 | 3 | 35.4549% | 35.3224% | 36.0642% |
| 83 | 295 | 7 | 36.6354% | 37.4155% | 35.8237% |

Each of six repeated rounds on an 8,192-position window uses a
different permutation of the three arms. These are repeat timings
on just six distinct inputs. Charged once against the 36 calls,
the additional graph preparation, 0.367235 CPU / 0.367254 wall
seconds for 600,790 bytes, leaves **13.70% CPU and 14.03% wall**
savings before common costs. This is a host comparison charging
all added graph planning even where it could be reused. At the
measured average it recovers the added planning by the 23rd call.
The harness generates historical inputs for all arms once. It
also compiles a sanitizer build and performs independent audits,
outside these throughput figures.

## Correctness and the boundary correction

All 14,121,600 keys reconstructed on the eight windows matched
their full references. The mask and ordered position lists agreed
with the independent Python calculations. The endpoint key
digests matched on all six high windows. Over their 1,861 passes,
the bitmap led to 346,576 traversed links and 31 exact
confirmations, versus four confirmations in A. Both gave zero
natural hits. Two planted matches, a false match and forced output
overflow passed in each window. The overflow case rejects the
entire partial result. A separate check exercises both ends of
the interval, duplicate stored words, wraparound and bitmap splits.

The first 8,192 positions in each of the two previously opened
bands gave the following results. Direct Python powers rechecked
all hits and both endpoint sets of 4,800 keys. An independent
sorted full-key lookup checked the match set on every pass.

| Width | Passes | A confirmations | C confirmations | True hits, both |
| ---: | ---: | ---: | ---: | ---: |
| 45 | 552 | 1,469 | 1,472 | 1,467 |
| 46 | 529 | 658 | 662 | 658 |

The first high-panel run saved 35.41% CPU. Review exposed a
valid input outside these panels where an assertion would stop
the program. At the [known prime control](gfn_balanced_groups.md)
k = 281,474,976,710,760, the private powers for p = 1,669 and
1,697 both start above 2q. Here the raw input is
(R/16 + qt)/p with 0 < t < p. Since q > 2⁷² and p ≥ 1,621,
the ratio to q is below 1 + 2,048/1,621 < 3. Subtract q once if
the input reaches 2q. The shallow controls use exact remainders.
The corrected audit now includes this prime and two composite
positions, another 14,400 keys. Repeating after this fix saved
36.0570% CPU, followed by the tabled result after strengthening
the output-order checks. All reported measurements use assertions.

## Shared storage and device decision

The independent [symbolic layout audit](gfn_fourth_slots.py) checks
the two orders of the lower inverse tree, every signed operand,
all 4,800 original ranks and the 322 retained inverse seeds.
During left insertion use 2,400 links, 2,048 full heads and
3,333 scratch words. Only six transformed labels also need raw
copies. After insertion, each of 416 lanes loads at most three
pairs of heads before a block barrier. Store two 12-bit indices
per word in 16-bit halves. Synchronize before using the freed space.
One owner walks each bucket to construct the bitmap. On the
right, 2,400 links + 1,024 packed heads + 2,048 bitmap words +
2 padding + 805 triples + 256 upper words occupy **32,580 bytes**.
The remaining space to 32 KiB is 188 bytes. This models lifetimes
and barriers. The timed CPU program keeps separate variables.

Using the [device arithmetic convention](gfn_discovery_sign_guard.md#price-sensitivity-and-reproduction),
A requires 15,364 × 21 − 8,221 × 3 + 4,800 × 3 = 312,381
word products. C's corresponding core needs 8,397 × 21 −
6,450 × 3 + 4,800 × 6 + 499 × 9 = **190,278**. Charging C
another 254 × 5 balanced-column products, eight three-product
low multiplications and 12 for the [streamed inverse](gfn_theta_unit_limb.md#fixed-scale)
gives **191,584**, down 38.6698%. The CPU uses Newton iteration,
ordinary multiplication for the two scale squares and exact
division for 50 singleton seeds. These estimates omit unequal
setup work, table reads, shifts, synchronization, register use,
packing, serial chains and confirmations.

At a 1% arithmetic penalty the fourth-power alternative needs
705.571286 T4-years from a late screen costing 2,322.592628.
Even with proportional savings on accelerated work, at least
78.56% of the screen would have to scale at that 38.67% rate.
The next test is to compile the actual 416-thread schedule,
check shared memory, registers, spills and barriers, then replay
the serialized device stages. A hardware trial would need the
same windows against the [391-seed wave](gfn_wave.md), with
setup charged per 64 windows. The nominal maximum ratio before
extra setup is .69621393. At .95 yield it is .69543282.
The alternative still needs evidence for the main arithmetic
port and candidate supply before changing the campaign estimate.

## Reproduction

Run the two commands from the research directory. The final
integrated run used 10.76 CPU / 11.28 wall seconds, peak
187,170,816 bytes, on an Apple M4 with Apple clang 21.0.0.
The symbolic audit used 0.94 CPU seconds and 110,641,152 bytes.
Earlier trials and review checks were additional. All calculations
used archived inputs and offline tools.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_fourth_partial.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_fourth_slots.py
~~~

## Test fixed before host timing · December 23, 2026

The [two-stage lower bound](gfn_family_fourth.md) charges each full
key. Try the [314-seed graph](gfn_discovery_sieve_joint.md) with
the [six-product comparison](gfn_discovery_fingerprint.md#modular-identity).
The question is how much time the cheaper comparison saves after
the series of 23 squares, mask, Euler gate and exact confirmations.

Use the six previously authenticated 8,192-position panels from
[gfn_complete_screen.py](gfn_complete_screen.py) at 73/79/84 and
74/80/83 bits. Compare A, the original 391-seed host control, B,
314 seeds with the same complete-key lookup, and C, the same new
graph as B with partial products and a 2,048-bucket bitmap. Use
first operands as stored. Include reconstruction of packed heads
and the bitmap from the linked lists. Each arm must regenerate its
mask, pass list, graph values and confirmations on each invocation.
Charge the one-time graph preparation separately. B and C use one
cache slot per distinct variable on the CPU. Verify the much smaller
proposed shared memory schedule separately.

Check all 4,800 keys for every passing position against A, check
the actual sorted hits against exact equality and the panel endpoints
against archived digests. Force two positives, a false tag and an
overflow on each high panel. Check the first 8,192 positions of each
known 45- and 46-bit band for actual matches, using independent
ordinary powers. Normalize inverse starts there. Include public
composite controls, cyclic bucket and bitmap boundaries, and the
two candidate endpoints of the comparison. Reject on any discrepancy.

Run undefined-behavior checks first. Time clang++ -O3 on one
low-priority M4 thread. After one warmup of all arms on each panel,
use all six permutations once per panel in deterministic shuffled
order. Report pooled process CPU and elapsed savings, both panel
groups and each width. Count wins and repeat the pooled CPU result
omitting one width at a time. A host pass for further work requires
C saving at least 30.456718% of A's CPU in each three-panel group,
positive savings on every width and improvement over B. This tests
only the scope for a device experiment. The price requires matched
device results including all setup and two reserves, plus independent
replication and evidence of the assumed arithmetic port. No device
allocation or use of reserved outcomes for this test.
