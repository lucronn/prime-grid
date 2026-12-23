# Fusing coefficient reconstruction and the reciprocal fold

## Protocol · December 20, 2026

Compare the [three-field implementation](prime_norm_window_reciprocal_scalar.md)
at the same two widths, with the same fields, input rows,
primality proof and exact digit output. Reconstruct on demand
in local memory. Every incoming digit must stay available
for parity until all tiles finish. Check every padded slot.
Count all repeated residue and parity reads, including both
ends of the output. Compare against the existing compiled
layout and also a staged layout with equal access ranges.

First check the arithmetic on CPU against independent integer
squares, with special attention to endpoints of clipped tiles,
the midpoint and the outgoing correction. Exercise full-size
coefficient magnitudes and both signs. Use lightweight checks
and compile the production kernels through Metal on battery.
Require AC and the current resource guard for GPU execution.

On the device compare both paths digit by digit on the two
extreme raw checks. Then check both widths against GMP on two
consecutive steps. Compare both output layouts and tap counts
on identical data, rotating all four through the four places
in each half of eight trials. Include both launches, padding,
all transforms, the correction and all digit writes. Require
lower mean wall and GPU times in both halves and overall.
Repeat a positive comparison with new data and reversed order
before crediting an improvement. Price equal-yield discovery
odds only after obtaining measured complete wall times.

## Recovery in shared memory

At shift zero write \(C_i\) for an exact signed coefficient
in each of the four consecutive blocks of length \(m=4,613,789\).
Extend each block by zeros. With \(B=2^{36}\) its shortened
coefficient is
\[
 (C_i\bmod B)+(\lfloor C_{i-1}/B\rfloor\bmod B)
       +\lfloor C_{i-2}/B^2\rfloor .
\]
In the [Metal implementation](prime_norm_window_reciprocal_stream.metal)
the last term is a signed shift of the top 32-bit word. With
the fixed shift, each shortened value depends only on its own
and the preceding two words. The [four-position carry rule](prime_norm_window_reciprocal_local.md)
then needs inner inputs from \(a-5\) to \(b-1\) for outputs
\([a,b)\), and outer inputs from \(a-(t+4)\) to \(b-1\)
for \(t\) taps. Clip each block to its own bounds before
adding its global offset. The last slot of block three is
the first padding position, so return zero there. A separate
kernel checks all 419,213 padding triples.

Each group reconstructs its own overlap once. After two
barriers the ordinary short convolution reads the two
outer rows from shared memory. It uses the same product
and boundary routines as the staged version. The boundary
kernel starts at \(m-3\) and extends both rows through
the last possible 59 spill positions. It writes all 121
corrections before the ordinary tiles launch. Store the
two output rows in the former transform slab. The
[host](prime_norm_window_reciprocal_scalar.hpp) exchanges
that buffer with the input only upon successful completion.
This prevents updates to input digits still needed by
another group's parity calculation. The staged comparator
retains the raw allocation for reference runs.

## Traffic and work

Let \(J=\lceil m/253\rceil\). All groups except the first
need \(2(t+4)+10\) extra coefficients. The boundary needs
the same overlap, and both the boundary and the last group
synthesize the known zero. Total live lifts are
\(4m+(2t+18)J-2\). The [independent enumeration](prime_norm_window_reciprocal_streamcount.py)
checked 500 reduced ranges and parity intervals. It counted
1,611,972 parity reads, including two at the boundary.

| Taps | Extra live lifts | Streamed bytes per square | Savings vs original staged | Savings vs equal ranges |
|---:|---:|---:|---:|---:|
| 10 | 3.75508% | 1,675,456,572 | 21.70818% | 20.89927% |
| 58 | 13.24160% | 1,696,465,596 | 20.72646% | 20.69401% |

Both implementations include the three transforms, all
residue reads, parity, padding, edges and output. With
equal ranges the difference is exactly two transfers of
18,455,155 live 12-byte words less the repeated parity
reads. That gives 1.383356 ms at 320 GB/s. The additional
lifts, register pressure, table accesses and actual memory
service determine the timing. The 509-pair estimate in the
enumeration requires different shared storage.

## Checks

The [CPU replay](prime_norm_window_reciprocal_stream.py)
compiles the stream kernel bodies as Clang vectors and
replays lane prefixes up to successive barriers. Each
intermediate cell has one writer and one lifetime per group.
It compares with independent Python folding and whole-integer
congruences on 48 FLINT polynomial squares and six synthetic
coefficient rows approaching the outer sign bound. All
42,036 output digits matched with undefined behavior checks.
The first two host builds needed a vector construction
adapter and a use of the live-length constant. The final
run took .96 CPU and 1.14 wall seconds, peak RSS 79,380,480
bytes. Small rows use the outer sign test. The [separate
lift replay](prime_norm_window_reciprocal_crt.py) exercises
the actual parity boundaries in 4,232 live cases with 408
parity reads. It checked 32 staged and 48 streamed padding
controls, including corruption and overdispatch.

The M4 runtime compiler reports 21,792 and 31,056 bytes
of threadgroup storage for the boundary and ordinary
kernels. With the [phase optimization](prime_norm_window_reciprocal_prune.md)
the three field passes use 32,768, 24,768 and 32,768 bytes.
All pipelines compiled in 3.43 wall and .83 CPU seconds,
peak RSS 193,445,888 bytes. The [log reader](prime_norm_window_reciprocal_chain.py)
accepted 20 synthetic runs and rejected 264 altered reports.
Full hardware execution awaits AC power.

Use --stream for staged versus streamed outputs. Use
--prune phase or --prune octet for original versus optimized
transforms with identical streamed recovery. The second
option includes phase sharing. For each mode use --check
first, then --save with a new file and --replicate with a
second file. The four plans use orders 0132, 1203, 2310
and 3021 in each half. Every plan appears at every position
once and each ordered adjacency occurs once.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_stream.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_streamcount.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --stream --check
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --stream --save prime_norm_window_reciprocal_stream.txt
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --stream --replicate --save prime_norm_window_reciprocal_stream_repeat.txt
~~~
