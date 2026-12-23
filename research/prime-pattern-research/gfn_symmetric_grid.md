# Sharing both axes of a smooth generalized Fermat search

## Protocol · December 21, 2026

A researcher proposed taking \(B=2xy,\ N=B^{2^{23}}+1\)
where x and y lie on the **same** axis. Use odd integers
in [645580,672810], coprime to three, with at least two
distinct prime factors, all at most 5,000. Require \(x<y\),
deduplicate by \(D=xy\) and remove every nonprimitive
odd exponent vector. The proposal predicted 3,782 axes,
667 distinct prime seeds and 7,075,932 eligible products.
A fixed small power of two gives more mixed steps and
fewer plain steps at the previously measured arithmetic
rates. This changes the order certificate, protected
costs, packing and valuation assumptions. No savings count
until those are addressed.

* Generate the independent factor list and sorted uint64
  products. Require every base in the old proven bit strip.
  Check all possible perfect powers by prime exponent.
  Require at least 4,550,000 distinct survivors after 32
  bits and at least 3,700,000 after 40 bits. The second
  threshold is a supply diagnostic. Use all 4,882 progression
  primes in the [earlier census](gfn_class_screen.md). Verify
  every hit by direct modular powering and check multiple
  full joins independently. Compare hashes to a separate
  implementation. Report every nonprimitive input and
  account for repeated hits. Preserve unlabeled survivors.
* Reconstruct each axis from shared prime powers. Invert
  only the seeds by batches of 128 including two. Verify
  every batch root, every axis power and inverse at the
  high 73, 76, 77, 78, 79, 82-bit test primes and the 77-bit
  midpoint. Above 72 bits test the existing Euler gate,
  a composite that fails the gate, one that passes with
  a bad inverse and rejection of a nonunit. Include early
  positive positions. Bound the layout at 32 KiB. Require
  at least 25% fewer full-join modular products before tags
  than the [joint private cuts](gfn_joint_seeds.md).
* Check enough deep supply under a specified higher-lift
  model, including covariance and harmonic evidence, before
  pricing a new campaign. An operation reduction in the
  sieve or mixed phase alone gets no measured time credit.
  No candidate primality test or new device work.

## Census results

Both supply gates passed. In the [driver](gfn_symmetric_grid.py)
trial-divide the axis, keeping the complete ordered multiset
of prime factors. For each j emit \(x_i x_j\) at \(i<j\).
The axes run from 645,593 through 672,809. Even the diagonal
endpoints satisfy \(128\cdot3256033567\le D\le128\cdot3536515888\),
so \(B=2D\) lies in the [previous physical strip](gfn_doubled_order.md).
As \(B=2\bmod4\), all these inputs are disjoint from the
shift-eight grid. The two grids cannot share the same N
at this exponent. This check does not establish worldwide
discovery priority.

There are 7,149,871 pairs, 7,075,940 distinct values and
7,075,932 with primitive odd vectors. Nonprimitive products
have an exponent common divisor, hence are perfect powers
of a prime exponent through 16 since \(5^{17}\) exceeds
the whole strip. Integer-root intervals and exact evaluation
found eight squares. They are omitted for the model and
counted as unresolved.

~~~text
429608148025 430434405625 432049863025 432549559225
433060073329 434050380625 443109892225 443362881025
~~~

The [compiled census](gfn_symmetric_grid.cpp) squares
each seed 23 times and multiplies the powers for each
axis. It retains full keys and builds collision chains by
descending index so each chain is increasing. Invert the
seeds in six product trees with root check. Scan j in
ascending order and stop each chain at \(i\ge j\).
The target \(x_i^L=-(2x_j)^{-L}\) is exact for a hit.
Every emitted pair passed a separate direct power of
\(2x_i x_j\) using ordinary division. Five complete joins
matched independent powers and per-axis inversions at
progression indices 0, 23, 24, 2048, 4881. All progression
primes passed a separate FLINT check.

| Additional positions | Pair hits before filtering | New distinct exclusions | Remaining |
| --- | ---: | ---: | ---: |
| 24 below 32 bits | 1,098,194 | 1,017,672 | 6,058,260 |
| 4,858 more through 40 bits | 1,504,231 | 1,149,805 | **4,908,455** |

The difference between pair hits and new exclusions includes
products with multiple representations, earlier hits and
ineligible products. Store only the first k for each eligible
D. At 32 bits D ranges from 416,795,486,393 to 452,669,259,245.
The upper endpoint at 40 bits is 452,663,876,773. A separate
implementation with smooth-number sieving, Proth proofs
for progression primes, direct powers per axis and reversed
lookup matched both pair and survivor counts and the sorted
digests. It spot-checked every 1,024th emitted pair.

SHA-256 of the ascending axis, sorted raw products, distinct
products, eligible products, 32-bit and 40-bit survivors, all
little-endian uint64, then first k (absent=0) in eligible
order as little-endian uint32

~~~text
7e5a4ca7b44062bdda7046a71acf4adf17d280fb0e5ca7c678e10bd1f2e5a5e7
df96436894ff5f525cac55e418da79c8118665b4e8aabad6e24d5d6cdb6dedae
a00d6b356f0898e338222994cc9080dca36bde02d473e8c20a8ef4d82a4a8ac4
c411259d31c835725b48bb4f51ae8306caa67df00dc21b08700db18481cf0b48
f091706e6331a35a944eb63ab056e1195e9d9c442ff50a2dfcae0f66f4da2582
e00498fb35812d1008ed800f0391aef710f96a728b7adf873ce6f4175f3cbf14
2d7f164e0b55ea9745d2719db869e6a30b42de97065136804a4392e071b92757
~~~

## High-band arithmetic

The high-band schedule uses a different representation
from the low-band host census. Insert a tag for each
forward axis before overwriting the 668 powers. Invert
the 667 prime seeds and the common scale \(2^L\) in
batches of 128, including a partial batch of 28. Use
exponent \(2k-1\) and require the inverse times its
root to equal one. At primes larger than the axes it
always does since the root is an L-th power and
\(q-1=2Lk\). A failure discards a composite position.
The base-two Euler gate is necessary at every prime q
by \(q\equiv1\bmod8\).

For each possible smallest prime p of an axis cache
\(-2^{-L}p^{-L}\). There are 131 such p. Use that
value once at the start of the inverse product. Each
other factor occurrence uses its ordinary inverse,
including repeated copies of p. Both sides then cost
7,578 products each beyond the seeds. The seed, scaled
copy and tree workspace is \(12(668+131+256)\) bytes.
With 1,024 16-bit heads, 3,782 packed 32-bit links
and 1,024 scalar bytes the total is **30,860 bytes**.
Read-only schedules, local registers, synchronization,
spill traffic, externally stored hits and recovery are
outside that layout calculation.

Use the [previous upper tariff](gfn_doubled_screen.md).
A full position before tag confirmations costs at most
\[
 18+22\cdot667+2\cdot7578+3(668-6)+12+131+h(k)+6h(2k-1),
\]
where \(h(u)=\lfloor\log_2 u\rfloor+\operatorname{popcount}(u)-1\).
The constant is 31,977. The fixed old cut charges
\(49059+h(k)+20h(2k-1)\). Here is the exact comparison
for the high arithmetic probes.

| Bits | k | Shared seed calls | Joint cut calls |
| ---: | ---: | ---: | ---: |
| 73 | 562949953421310 | 32,654 | 51,094 |
| 76 | 4503599627370463 | 32,690 | 51,200 |
| 77 | 9007199254740958 | 32,703 | 51,241 |
| 78 | 18014398509481983 | 32,725 | 51,305 |
| 79 | 36028797018963831 | 32,725 | 51,305 |
| 82 | 288230376151711693 | 32,760 | 51,410 |
| 77 | 6755399441055786 | 32,381 | 50,275 |

All 52,948 high keys agreed with separate integer powers.
The reduction ranged from **35.59% to 36.28%** before
tags. The midpoint k plus one failed the Euler gate.
The composite \(2^{80}-2^{40}+1\) passed that gate and
failed inversion with nonunit seed 97 and with unit
seed five alone. The high probes check the arithmetic
schedule. The packed high-band tag implementation and
actual device rates remain unmeasured. This candidate
supply cannot be added to the previous plan at no cost.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symmetric_grid.py
~~~

The one-thread low-priority M4 run including compilation
took 2.66 CPU / 2.87 wall seconds, peak RSS 348,782,592
bytes. The compiled low-band join took 1.12012 wall
seconds. The independent census and side-bound audit
used 1.56 CPU / 1.80 wall seconds including compilation,
peak RSS 104,988,672 bytes. The initial proposal and
its controls used .68 CPU seconds. No new device work.
