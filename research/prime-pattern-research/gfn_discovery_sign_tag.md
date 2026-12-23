# A one-word tag for the signed shift-four join

## Protocol before tag comparisons · December 21, 2026

The [signed join](gfn_discovery_sign_price.md) extracts a square
root of minus one in the inverse Euler gate. The current control
canonicalizes each full Montgomery key to its even representative
before using the original affine hash. Test the unsigned
32-bit product \(z(q-z)\), shifted right one after wrapping.
It should identify exactly the low-word pairs related by
negation about q. No sign decision, multiword subtraction,
per-position coefficients or high limb are needed in the tag.

Use the known 4,096-position sample to independently verify root
availability via ordinary powers. Freeze the first 1,024 and
next 512 positions separately for comparison of tag traffic, not
previously observed for this rule. Use every 391-seed join and
the exact 2,048-bucket chained search. Require exact agreement
on every naturally matching pair by direct powering after tag
equality. Check both signs, repeated elements, the top bit of
the link, a collision forced by adding \(2^{32}\), and a bad
case for inputs outside the canonical interval. Exhaust small
word sizes and compare an independent Python replay at each
group boundary. Compare occupancy, longest chain, total links
walked, tag matches and direct confirmations with the folded
affine hash on identical keys. Require less than 2% excess
total links in each group, no chain longer than 20, less
than .04 confirmations per position and zero hit differences.
These are engineering controls on a fixed set of positions.
Include adversarial truncation examples and keep the cost
provisional without real device throughput. Use low-priority
offline local computation with no GPU or new prime searches.

## Host timing protocol after the traffic check

The traffic gates passed on both panels. Measure three full
host paths on the [six archived 8,192-position windows](gfn_complete_screen.md#timings-and-sensitivity).
Use the same shared 391-seed factor graph, initial mask,
inverse Euler arithmetic, linked search with right insertion,
full confirmations and recorded outputs throughout.

* A uses the existing full exponent and affine tag.
* B keeps the full exponent, comparing only the low 31 bits of
  each canonical key after the usual negative right orientation.
* C uses the shortened exponent, verified gate root and signed
  low-word product tag, with fallback to A.

Retain both 73/79/84-bit and 74/80/83-bit panels. Verify the
pass lists, masked sets and full hit lists against A on all
runs. Keep all checks and replays outside the timer except
the actual root check, full tag confirmations and output.
Warm each path once per window. Use all six permutations
of the three paths, changing the first ordering by window.
Measure C++ steady-clock duration from initial mask clearing
through output, with Apple Clang at -O3 on one low-priority
M4 core. Require lower total time for C against A and
against B on each panel, at least 24 of 36 paired wins per
comparison, at least 2% less time pooled against A and
positive pooled gains after dropping any single window.
Also report B versus A and the pooled costs. Reject a gain
if any correctness test fails. These checks measure host
work on the specified windows. GPU cost needs a matched
device test. No new high bands or full candidate tests.

## Arithmetic and traffic

Set \(D=2^{32}\). For an odd q and a canonical nonzero
Montgomery representative z, take
\[
                h(z)=\lfloor(z(q-z)\bmod D)/2\rfloor .
\]
The numerator before and after wrapping is even, so this
shift loses no information. Equality of tags means
\(D\mid(z-w)(q-z-w)\). Exactly one factor is even, hence
\(w\equiv z\) or \(w\equiv q-z\pmod D\). Every class has two
distinct low words. A full canonical opposite has the same tag.
A lazy representative \(z+q\) can change it. The [implementation](gfn_discovery_sign_tag.h)
uses the low limb and the bottom three bits of the next
29-bit limb. Unsigned subtraction and multiplication wrap
directly. This replaces three wide coefficient products,
their sum and field reduction with one low product and
simple word operations. Root capture, verification, marked
scale and queue traffic remain chargeable.

With the [verified root](gfn_discovery_sign_price.md#the-factor-graph-and-its-joins),
the signed keys are \(Rx^{2^{22}}\) and \(Ri(16y)^{-2^{22}}\)
modulo q. The proof covers every prime position. For absent
or invalid roots, use the full exponent with negative right
orientation and the original affine tag. Keep the entire
earlier 46-bit census because a composite position may have
mixed signs across factors. Every composite q below \(2^{84}\)
dividing a target has a prime factor below \(2^{42}\) dividing
it in the same progression. The earlier census catches that
target. Every tag match still requires direct confirmation.

Use 11 bits for the 2,048 buckets and 20 beside a 12-bit
link. The largest tag can coexist with the end index 4,095.
Only the link field denotes termination. Full-power truncation
B has the same packing. Equality of canonical full keys implies
equal low 31 bits even for composite q. Neither low-word rule
guarantees random traffic on fixed keys. For instance, all the
values \(z+jD\) in the canonical interval have the same tag.

The [word controls](gfn_discovery_sign_tag.py) exhausted 511
odd-modulus partitions for widths one through nine. Four
planted matches in five checks covered duplicates, opposite
orientation, the all-ones tag and an intentional alias.
The [Clang undefined-behavior check](gfn_discovery_sign_tag.cpp)
replayed 7,372,800 keys with 14,975 modular calls per position.
Four direct Python joins at indices 0, 1023, 1024 and 1535
agreed on all six counters. A separate reviewer checked 4,096
signed tag and link cases with seed 70119031 and verified the
composite example. These traffic measurements insert **left**
and probe right, as on the device. Warp steps sum the maximum
probe length per consecutive group of 32.

| Panel | Half-power tag | Links | Checks | Hits | Peak depth | Occupied buckets summed | Warp steps |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,024 | Product | 2,880,533 | 4 | 0 | 10 | 1,447,059 | 297,039 |
| 1,024 | Folded affine | 2,879,704 | 9 | 0 | 10 | 1,447,782 | 296,875 |
| 512 | Product | 1,437,052 | 0 | 0 | 10 | 723,947 | 148,213 |
| 512 | Folded affine | 1,439,975 | 1 | 0 | 9 | 724,014 | 148,180 |

All traffic gates passed. SHA-256 on the two six-counter
little-endian uint32 records per position in draw order was
6049bc1964d40d9e99e7aa708cd6a1554f2c16e6cb73a3fa0bfd684597575997
both before and after sharing the signed tag definition.

## Matched host timings

The [driver](gfn_discovery_sign_host.py) builds the
[three paths](gfn_discovery_sign_host.cpp) from the existing
host graph and probe. These timings insert **right** and probe
left. Total links and matches are symmetric. Occupancy and
warp-step distributions need the specified orientation.
All 49,152 input positions and 1,861 passing rows per sweep
gave identical mask, pass and hit lists. Per sweep A, B and C
visited 5,234,585 / 5,238,033 / 5,232,406 links and made
4 / 3 / 4 direct confirmations. No natural hit occurred.
The C++ steady clock excludes shared generation, compilation,
warmup and reference verification.

| Bits | A seconds | B seconds | C seconds |
| ---: | ---: | ---: | ---: |
| 73 | .276867874 | .259732541 | .261283625 |
| 79 | .258123207 | .245699959 | .246368375 |
| 84 | .234567583 | .236619459 | .225395001 |
| 74 | .316171167 | .294660291 | .285235626 |
| 80 | .271567251 | .262180792 | .259714958 |
| 83 | .253280542 | .241433665 | .238966957 |
| All six rounds | 1.610577624 | 1.540326707 | 1.516964542 |

| Comparison | Wins / 36 | Panel savings | Minimum after one deletion | Pooled saving | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| C vs A | 36 | 4.7445%, 6.7896% | 4.8422% | 5.8124% | 1.061711× |
| C vs B | 20 | 1.2135%, 1.7985% | .9310% | 1.5167% | 1.015401× |
| B vs A | 34 | 3.5743%, 5.0824% | 3.7654% | 4.3618% | 1.045608× |

**C failed the 24-win requirement against B.** Its arithmetic
reduction is exact. Its extra elapsed gain over the simpler
comparison did not pass this test. Repetitions share one
machine and six windows. The [independent B replay](gfn_discovery_sign_replay.md)
changed the graph to 13,905 products and used four disjoint
widths. B saved 6.2383% there, winning 16/16. No inference
about target prime yield follows from either measurement.

After timing, an extra control-only path used the first pass
of each archived window. For \(a=16xy,\ a^L=-1\), replace
x by \(xa^2\) to reverse its half-power sign. Insert these
two exact half keys and flip bit 32 for a third key with
an identical tag but a nonmatching underlying input. Each
native search recovered both signs in three checks, rejected
the alias and discarded a capacity-one overflow. These
planted tests cover behavior missed by the zero-hit windows.

## Resources and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_tag.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_host.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_host.py --controls
~~~

Two traffic replays, one matched timing and the later native
controls used 12.02 M4 CPU / 13.28 elapsed seconds summed,
peak 124,141,568 bytes. The independent arithmetic check used
.03 CPU / .05 elapsed seconds, peak 17,924,096 bytes. The
disjoint replay used 3.58 CPU / 3.81 elapsed seconds, peak
124,780,544 bytes. Low-priority single-thread processes,
no GPU or cloud. Keep [112,524.691365 / 113,642.000729 T4-years](gfn_discovery_survival.md#joint-support-and-revised-50-price)
at conditional half odds with 1,562,267 / 1,578,064 primaries
and all testing, recovery, proof and replay costs. Elapsed
campaign saving credited 0%, 1×. The next issue is whether
a bounded fast probe and exact replay can control the cost
of collisions without assuming uniform low words.
