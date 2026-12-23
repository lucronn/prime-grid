# Sharing seed powers between the two axes of the divisor screen

## Protocol · December 21, 2026

The [common grid](gfn_progression.md#shared-arithmetic-and-verification)
evaluates 640 seed ladders in two waves per gated q.
A prime-researcher pilot proposes one wave with 391
ladders and 15,364 total Montgomery products, counting
assembly. Independently replay this construction with
the original C++ three-limb arithmetic and both complete
axis plans. Require at least 25% fewer Montgomery calls,
at most 416 initial lanes, no division by a nonunit,
and at most 1,024 cached triples including index zero.

* For each b from 73 to 86 take the first k at or
  above \(5\cdot2^{b-27}\) giving a prime, and the
  first starting at \(7\cdot2^{b-27}\) with every seed
  a unit and failing the base-two Fermat check. Require
  agreement with the pilot digest on all 134,400 keys.
  Include composite positions even though they fail the
  usual gate. Also check the first and last eligible k
  for unit seeds at each width. Keep the exact three-limb
  multiplier, grouped CRT, Newton quotient and the same
  signed right-axis scale. Use undefined-behavior checks.
* Require agreement with direct Python modular powers
  at every key, independent verification of the grouped
  inverses before decoding and tests on representatives
  exceeding q. Check that every forbidden small residue
  is detected. Count the lookup bytes, read and write
  dependencies, non-Montgomery work and price sensitivity.
  Give no accelerator speed credit for operation counts.
  No fresh cloud execution or full-size target test.

## One set of powers for both axes

Write \(q=1+2^{24}k,\ L=2^{23}\). The needed keys are
\(x^L\) and \(-(16y)^{-L}\). Every seed is a unit
after the existing small-prime gate, including at
a composite q. There are 255 forward primes. The
inverse axis uses all of them and 50 more plus 80
copies carrying the inverse scale. The 254 common
odd primes are sorted and split into three lists
of 84 and a last pair. Start 84 empty groups. For
each list stably sort groups in decreasing order
of their product and append one list element to
each in order. Keep the last pair together. The
50 private primes form singleton groups.

For a triple of distinct primes \(a,b,c\), compute
\(A=a^L,\ B=b^L,\ C=c^L,\ U=(abc)^{-L}\) in parallel.
After the forward keys have been consumed, form UC
and UA, then \((UC)B,(UC)A,(UA)B\). These give the
three inverses in five products at depth two.
The pair takes two products, and singletons already
give their inverse. The inverse of two has its own
ladder. This needs \(255+84+1+50+1=391\) initial
lanes, within one block of 416. Two more squares give
\(2^{-4L}\) from \(2^{-L}\). Multiply this into
80 designated copies, one used per right key. The
[old multiplication plans](gfn_progression_t4.py)
then assemble the exact same keys, with the minus
sign applied after the right output.

## Initial representatives

Use the original [three-limb multiplier](gfn_progression.cuh)
with \(R=2^{87},\ 2^{72}<q<2^{86}\). An ordinary
odd forward prime \(p\le1619\) satisfies \(p^8<R\).
Form its fourth power in 64 bits and widen the last
square. Encode \(p^8\) with the usual \(R^2\bmod q\)
by one Montgomery multiplication. Even if the input
exceeds q the product is below \(Rq\), so one final
subtraction suffices. Take 20 further squares. For
two, encode \(2^{64}\) and take 17 squares. For the
inverse of two start directly at \(R/2^{64}=2^{23}\)
and take 17 squares.

An odd group product P satisfies
\(1621\le P\le219826037\). For \(p\mid P,\ d=P/p\)
precompute the table
\[
   T_p[j]=-R[(1+2^{24}j)d]^{-1}\pmod p .
\]
Store zero at the single forbidden residue for each
p and require the existing gate. The [builder](gfn_group_seeds.py)
checked all 283,076 entries, including 304 zeros.
Form
\[
 u=\sum_{p\mid P} dT_p[k\bmod p]\pmod P,\qquad
 X=(R+uq)/P.
\]
The unreduced sum is below \(3P<2^{32}\), so at most
two subtractions suffice. Each term gives the required
congruence modulo its own p and vanishes at the other
primes. Thus the numerator is divisible by P and X
represents \(P^{-1}\) at scale R. Four Newton doublings
from P modulo eight give \(P^{-1}\bmod2^{32}\).
Extract the low 32 bits of X by multiplying by this
inverse, subtract their product with P and shift
the numerator by 32. Repeat for three words. The
numerator is below \(2^{115}\) and each intermediate
digit times P fits in 64 bits. The host check verifies
zero remainder and the exact product identity.

Keep this representative even when \(X\ge q\).
We have \(X/R<q/R+1/P<1\) and
\[
 X^2/(qR)< q/R+2/P+R/(qP^2)
 \le 1/2+2/1621+2^{15}/1621^2<.514 .
\]
The first Montgomery square is below \(1.514q<R\)
before the final subtraction. In the radix-\(2^{29}\)
loop every intermediate after i words is below
\(X+q\) since its two multipliers are both less than
\(2^{29i}\) before division by that number. Thus the
top temporary digit fits in 30 bits and two 29-bit
products, that digit and the incoming carry fit in
64 bits. All subsequent squares use canonical inputs.
Take 23 squares in total. The argument requires the
specified high widths. Retain the earlier arithmetic
below them.

## Work and storage

| Operation | Montgomery products |
| --- | ---: |
| 254 odd forward powers | 5,334 |
| Forward and inverse powers of two | 35 |
| 135 odd inverse products | 3,105 |
| Triple and pair expansion | 422 |
| Scale and 80 marked copies | 82 |
| Node and final assembly | 6,386 |
| **Total** | **15,364** |

The former 21,746 drops by 6,382 calls or **29.347926%**.
The [C++ host replay](gfn_group_seeds.cpp) uses one
1,024-triple cache. Slots 1–600 hold remapped forward
nodes, 601–855 forward seeds, 856–990 inverse products
and 991 the inverse power of two. Use the forward keys
as the inserted side, then probe with the inverse keys,
keeping every row index and confirming each tag match
on the original \(16xy\). This reverses the archived
device join's insertion order. All forward reads,
tag insertions and link writes must complete before
reusing the cache. Use slots 386–553 for the first
two triple products and 554 for the scale. Synchronize
before writing the unscaled inverse seeds in 1–385.
Synchronize before forming marked copies there, then
again before the first right assembly stage. The
normal stage boundaries remain. Right nodes end at
974. Together with 2,048 heads and 2,400 links the
shared layout requires 30,080 bytes.

The 566,152-byte lookup table is external to this
cache. The pilot representation uses 135 group
records of 17 words, 160 mark words and one ordinary
index, another 9,824 bytes above the two axis plans.
Each join needs 304 residue selections, table reads
and cofactor products. Additional work includes
Newton arithmetic and three exact quotient words
per group, wide raw powers, barriers and a changed
tag access pattern. Scattered reads, warp divergence
and register pressure could outweigh call savings.
The host replay verifies the operands and schedule.
Device races, occupancy, audit injection and elapsed
time still require a comparison on the real kernel.

## Verification and price sensitivity

Each of the 56 positions generated 4,800 Montgomery
keys. The [driver](gfn_group_seeds.py) checked every
one against direct integer powers of the original
axis values, and the first 28 positions against the
independent pilot digest. The pilot used a separate
Python implementation of the three-limb recurrence.
All **268,800** comparisons passed, including 14
deliberate composite controls. The two halves used
553 and 568 odd starting inverses at least q. Digest
order is ascending width, prime then composite for
the first half, low then high for the second. Within
each position use ascending forward keys and then
ascending right-axis keys by input, each result
canonical in ordinary arithmetic as 12 little-endian
bytes. The SHA-256 values are

~~~text
pilot 1a7b4d2897c40adb5b0a0d1ade9eb3b54e5b7f62a8d9cec0e55b4398ef98cedd
edges 8393828630f9428820a3ec2f8b2cfdafb931f69032d965d58ad74569140ebd03
~~~

At the [paired phase prices](gfn_joint_exposure.md#matching-the-earlier-scores)
only \(1574.525874405+379.147849387-58.675=
1894.998723792\) T4-years of high-band screening are
affected. If a fraction f of that time scales exactly
with these calls and the net additional cost is E
T4-years, the saving is \(556.142824 f-E\).
At \(f=.5,E=0\) this gives 278.071 years. Even at
\(f=1,E=0\) the effect across the whole campaign
is just .495% or 1.004975×. No measured speed gain
is available, so retain 112,353.623 and 113,470.930
at the same rates and odds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_group_seeds.py
~~~

The low-priority M4 replay including Clang and UBSan
used 1.76 CPU / 2.08 wall seconds, peak 103,120,896
bytes. The independent final limb replay used 1.01
CPU / 1.05 wall seconds, peak 32,800,768 bytes.
Earlier arithmetic variants and the prime controls
used .62, .63, .71 and .11 CPU seconds. No GPU,
cloud allocation or new primality result on a target.

Next check the complete insertion reversal, collision
walk and positive handling on deliberately planted
hits, including noncanonical inverse starts and full
output buffers, before considering any device timing.

## Reversed join and overflow controls

The follow-up replay computed the exact 31-bit tags
from the Montgomery limbs, inserted the forward side
into 2,048 heads and stored the high 20 tag bits and
12-bit next index per link. With ascending host inserts
each chain decreases to the 4,095 sentinel. Compare
the recovered index pairs to a full-key dictionary
built in the opposite direction. The final check
directly powers the original product modulo q.

For each of the 14 pilot primes replace the first
two inputs by opposite signs of
\(z(16y_0)^{-1}\), where \(z^L=-1\).
Deliberately give the third negative input the tag
of the first right key. The pilot walked 78,569
links and made 42 direct confirmations, retaining
all 28 planted hits and rejecting all 14 false tags.
The edge cases walked 78,333 links and had zero
confirmations. Four all-equal 8-by-9 joins tested
remaining buffer capacities 0, 71, 72 and 73.
Each counted all 72 hits. The insufficient cases
returned no usable output, and both sufficient cases
returned every distinct index pair. These verify
the remaining-space rule with small counts.

The full follow-up including compilation took 1.74
M4 CPU / 1.82 wall seconds, peak 102,744,064 bytes.
The next device-independent check is to compare
simultaneously issued warp work and memory access
for the two schedules. Preserve all audit injections,
including the altered left values at confirmation,
in any future device implementation.
