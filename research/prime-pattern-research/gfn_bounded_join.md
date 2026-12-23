# Bounded shared screening with verified inverse products

## Protocol · December 21, 2026

The [component schedule](gfn_seed_join.md) retained
89,472 bytes of residues before the lookup table.
Try keeping only internal values with later uses.
Every physical axis is in [41810,63550], coprime
to six. No axis can be a proper divisor of another.
Emit terminal products directly, and compute
single-use powers as needed. Store all earlier
internal products and shared powers in three
uint32 limbs. Fold the common power of two into
the root of each right-hand batch. For a prime
modulus \(q=1+2^{23}k\), an Lth power Z obeys
\(Z^{2k}=1\) for any unit base. Use this to
compute an inverse and check it exactly. Define
the screen over prime positions. Any position
rejected as composite must leave every prime
position covered.

* Use the clipped list at shift 48, the existing
  greedy component order, a balanced product tree
  on at most 128 consecutive y values, 1,024 bucket
  heads and one packed next pointer and fingerprint
  per y. Confirm every matching fingerprint by a
  fresh full power. Reject on an omitted index,
  truncation of a collision chain, false exclusion
  or wrong inverse. Require a static shared
  workspace at most 32 KiB including lookup, tree,
  internal cache and explicit scalar reserve.
  Separate read-only schedule data, thread-local
  state, audit outputs, confirmation and transfer
  costs. Count table traffic, tree depth and
  sequential dependencies as well as products.
  Require 40% fewer Montgomery products than
  164,871 in each genuine prime control. Also
  compare with the previous 91,541 product count.
* Use the largest eligible prime below each of
  73, 76, 77, 78 and 82 bits and the first prime
  above the midpoint of the 77-bit band. Replay
  all keys against Python exact powers and
  individual inverses. Include the actual final
  short batch. Test a nonunit and a unit composite.
  At the 77-bit endpoint plant four hits using
  opposite signs of a known root and repeated
  right powers, plus a negative. Force a 2,926
  entry chain, a full fingerprint collision and
  masked arithmetic boundaries. Include a hand
  check for overflow in the old 32-bit position
  filter. No candidate labels or launch.
* Exploit the fact that every seed's fourth
  power fits uint64 and lies below q. Encode that
  fourth power then square 20 times. Verify the
  largest possible input. Retain all assumptions
  on supply, proof, timing and independent replay
  from the prior study. No wall-time credit until
  scheduling and throughput are validated. Test
  cheap rejection of composite positions separately
  if the bounded arithmetic succeeds.

## Bounded layout and proof

There are 7,456 powers and products in the
[original schedule](gfn_seed_join.md). Every
axis is a terminal value. Its occurrence as
a proper component of a second axis would
require the second to be at least five times
as large. Thus 6,626 outputs can be consumed
immediately. Keep just 676 shared powers and
154 internal products. A single uint32 code
describes either a seed or two earlier indices.
The [compiler](gfn_bounded_join.py) verifies
every source and output. Each small seed a has
\(a^4<2^{64}<q\), so two ordinary products and
one conversion followed by 20 modular squares
give the same \(a^L\).

The [host mirror](gfn_bounded_join.cpp) uses
the same [three-limb arithmetic](gfn_position.h)
as the unbounded implementation. For each
batch of n right powers build a binary product
tree on slots n through \(2n-1\). Multiply the
root by \(G=(2^L)^{48}\). If q is prime,
\(Z=G\prod Y_j\) is a unit and \(Z^{2k}=1\).
Check \(Z^{2k-1} Z=1\) explicitly. A failed
check proves this q composite under correct
arithmetic. Even if q is composite, a passing
check gives the exact inverse. Start the descent
at its negative. Each child receives its parent's
value times its sibling's original product.
This gives \(-1/(G Y_j)\) at each leaf. The
two children are read before either is replaced.
All prime positions must be covered, including
those below this band. A composite position
needs no special credit as a divisor.

The table uses the low ten bits of a canonical
Montgomery value for the bucket, then compares
twenty more bits. Each word also holds a 12-bit
link and 4,095 ends the list. All matching
indices undergo fresh direct powers on the
uncompressed inputs. A 64-hit output overflow
returns a distinct failure status. The audit
rejects that status, and a production caller
would have to replay it before claiming coverage.
Any physical positives still require clipping,
cohort membership and deduplication by D.

| Working allocation | Bytes |
| --- | ---: |
| Internal values | 9,960 |
| Binary tree including slot zero | 3,072 |
| Bucket heads | 4,096 |
| Packed links and tags | 11,704 |
| Scalar reserve | 1,024 |
| **Total** | **29,856** |

The shared-workspace target passes. External
read-only codes take 29,824 bytes and the
original axes 26,504 bytes. The audit stores
106,016 bytes of keys, 48 bytes of statistics
and 256 bytes of hit indices. The host mirror
establishes a layout, not a register count,
occupancy result or throughput measurement.

## Full-list controls

With \(n=2926,\ t=23\) batches and
\(h=\lfloor\log_2(2k-1)\rfloor+
\operatorname{popcount}(2k-1)-1\), cost in
Montgomery products before confirmation is
\[
 21\cdot3254+4202+27+3(n-t)+t(h+2).
\]
The 27 includes the seed for 2 and six products
to reach power 48. Each fingerprint hit adds
23. There are 22 batches of 128 and one of 110.
Each uses seven levels up and down, plus a serial
root power. A literal schedule includes 23 such
serial chains.

| Bits | k | Products | Links visited | Longest chain |
| ---: | ---: | ---: | ---: | ---: |
| 73 | 1,125,899,906,842,620 | 83,595 | 10,558 | 9 |
| 76 | 9,007,199,254,740,926 | 83,710 | 10,558 | 10 |
| 77 | 18,014,398,509,481,971 | 83,733 | 10,600 | 11 |
| 78 | 36,028,797,018,963,966 | 83,825 | 10,522 | 10 |
| 82 | 576,460,752,303,423,455 | 83,986 | 10,574 | 10 |
| 77 | 13,510,798,882,111,521 | 82,629 | 10,500 | 10 |

All 39,756 keys agreed with Python powers and
individual inverses. No physical pair matched.
The 77-bit endpoint saved 49.213% of the original
164,871 products and 8.530% of the previous
91,541. The worst of these six still saved
49.060%. For the endpoint the internal array
requires 8,404 reads and 830 writes, or 110,808
logical bytes. The tree uses 17,464 reads and
11,658 writes, 349,464 bytes. The table uses
17,226 reads and 6,876 writes, 96,408 bytes.
These count one link read per visited entry.
They exclude setup reductions, normal integer
products, synchronization, code traffic and
audit output. An independent calculation matched
the counts, all last-batch inverse keys and
every injected control.

The composite checks at k = 6,755,399,441,055,753
and 13,510,798,882,111,525 both failed inversion,
with gcd against the y product 1,925 and 1.
All four planted sign combinations were found,
and the full 2,926-entry forced alias chain
yielded zero false confirmations. An additional
hazard is the old 72-bit position mask. At
k = 18,014,398,509,473,792 and p = 8,179, its
intermediate 11,060,379,635 would narrow to a
value giving remainder 2,630 instead of 7,904.
Use exact wide remainders in the next test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_bounded_join.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scaled_join.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_seed_join.py
~~~

Three bounded runs and two regressions took
4.75 CPU and 5.26 wall seconds on a low-priority
M4 thread, maximum RSS 99,827,712 bytes. Independent
endpoint arithmetic used .028 CPU seconds. No
new target labels or device run. Retain the
122,943.06 T4-year projection including proof
and replay. Against the [revised pooled
comparison](gfn_compact.md) of 128,965.15 this
saves 4.67%, below the 5% gate. Next check
Euler rejection on the position q before
evaluating the shared powers. Compare with
early exit already available at the first
failed product inverse.
