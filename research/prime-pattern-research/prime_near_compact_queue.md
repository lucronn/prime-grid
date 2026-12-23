# A six-byte queue for enumerating primes through TF67.5

## Protocol · 2026-12-19

For the [wide sieve](prime_near_wide.md), test whether a single
active stream with \(2^{16}\) positions per segment, \(2^{18}\)
queues and six-byte records can extend the [enumerator](prime_near_enumerate.md)
through \(2^{67.5}\). Reserve 64 MiB for other working state and
384 KiB for publication metadata. Reject on any excess over 4 GiB,
any width or queue invariant violation, or setup above 3,600 s per
sub-band at the earlier activation rates. Price 10, 20 and 50 ns
per odd input for aligned bands at least \(2^{60}\) integers long.

Compare both residue streams against a direct integer sieve on
four independent restarts with boundaries 0, 65,536, 262,144,
524,288 and 655,360. Use segments and rings of size 32 with
three records per block to force wraps, partial blocks and
recycling. Check every emitted label, forbid a ring shorter than
the required horizon and test a deliberately restricted base
stream against 25. Check the codec and arithmetic separately at
full widths. This deterministic check estimates neither production
throughput nor prime enrichment.

## Schedule and widths

For each aligned sub-band \([A,B)\) above \(2^{66}\) with
\(B\le2^{67.5}\), run the streams \(8i+r\), \(r=1,7\), in
succession, releasing the previous queue before starting the
next. Both endpoints are multiples of \(8S\), \(S=2^{16}\).
Regenerate every odd base prime \(p\le R=\lfloor\sqrt{B-1}\rfloor\)
in ascending order for each stream. Start its progression at
\[
 a_1=(p^2-1)/8,\qquad
 a_7=a_1+((6p\bmod8)p-6)/8,\qquad
 b_r=a_r+p\max(0,\lceil(A/8-a_r)/p\rceil).
\]
The two starts give the first multiples at least \(p^2\) before
clipping to the band. The cofactor in class seven first advances
by \(6p\bmod8\) since \(p^2=1\bmod8\). Every composite in the
streams has a least prime divisor whose progression reaches it.
Exclude 1 explicitly in the reduced test.

Activate both progressions in their respective passes at the
segment containing \(\max(A/8,a_1)\), so a single lookahead
prime suffices. Compute the advance only when \(a_r<A/8\) to
avoid unsigned subtraction underflow. Because \(0\le a_7-a_1<p\),
the first strike lies within \(p\) indices after the activation
point. Primes through \(S\) use the previous direct list. An
initial offset at least \(S\) skips the first segment.

For \(p>S\) encode the prime by
\[
 c=8\lfloor p/30\rfloor+
 \operatorname{index}_{(1,7,11,13,17,19,23,29)}(p\bmod30)
\]
with zero-based indexing. Decode with \(30(c\mathbin{\gg}3)\)
plus residue number \(c\bmod8\), retaining the code for requeue.
This is bijective on the required primes. At the largest endpoint
\(R\le U=14{,}446{,}490{,}412\) and \(8\lfloor U/30\rfloor+7<2^{32}\).
The old odd index \(p\mathbin{\gg}1\) can require 33 bits. Use a
literal six-byte record with the 16-bit offset in the low part and
the 32-bit code above it, avoiding implicit struct padding.

Add the prime to the offset for a queued strike. Divide by \(S\)
for the segment advance, retaining the remainder as the next offset.
This advance lies in \([1,\lceil U/S\rceil]=[1,220436]\).
Activation can additionally target the current segment. Insert
all activations before draining and omit targets beyond the band.
The \(Q=2^{18}\) ring slots thus identify the due segments uniquely.
The sum \(p+S-1\) fits 34 bits. Use unsigned 64-bit temporaries
for it, \(6p\), the decoded prime and segment numbers (under
\(2^{49}\)). Widen to 128 bits before squaring, multiplying the
clipping advance, or computing absolute positions and labels.
Even \(U^2+8U<2^{68}\), but absolute indices can exceed 64 bits.

## Memory

Use a single block pool with a free list in the recycled headers.
Each 512-byte block holds an eight-byte header (32-bit next index
and count or flags) and 84 records. Append only at the tail, and
drain one due queue in order. Before requeue, remove the current
record from the live count. No new entry can target this queue
during the drain since \(p>S\) and the advance is below \(Q\).
Only one tail per queue and one head globally can be partial.
Recycle each emptied block immediately. Allow two blocks beyond
the tails for the active head and a transient allocation. With
at most one live record per prime, the total bytes are bounded by
\[
   512\big(\lceil C/84\rceil+Q+2\big)+64\cdot2^{20}+384\cdot2^{10}.
\]
Here \(C\) bounds the count of all base primes, overcharging
the direct list. At depth \(d\) let \(U=\lceil2^{d/2}\rceil\).
By [Rosser–Schoenfeld, Theorem 1](https://doi.org/10.1215/ijm/1255631807)
take \(C=\lceil(U/h)(1+3/(2h))\rceil\) with
\(h=(d/2)\cdot.69314<\log U\).

| Depth ceiling | Base count bound | Pool blocks | Total bytes | Setup seconds, rounded up |
|---:|---:|---:|---:|---:|
| 67 | 556,961,431 | 6,892,640 | 3,596,533,760 | 2,329 |
| 67.25 | 604,976,366 | 7,464,246 | 3,889,196,032 | 2,535 |
| 67.375 | 630,518,118 | 7,768,315 | 4,044,879,360 | 2,645 |
| 67.5 | 657,140,754 | 8,085,251 | 4,207,150,592 | 2,759 |

The 64 MiB includes 32 MiB for [three bitmaps and the rank
index](prime_near_pipeline.md). The other 32 MiB covers 2 MiB
for queue head and tail indices, the 64 KiB flag segment,
6,542 direct records or fewer, a segmented base generator with
seed primes through \(\sqrt U<2^{17}\), and bounded input and
output buffers. For example, use a 1 MiB base flag segment,
8 MiB of decoded bases, 1 MiB each for direct and seed records
and a 1 MiB output batch. The largest estimate leaves 87,816,704
bytes spare. Allowing a second partial block for every queue
would add 134,217,728 bytes and miss the budget. The 384 KiB
publication allowance is additional to the 64 MiB. Independent
T4 work and checkpoints are separate.

## Generation prices

The setup column charges both passes at 100 ns per odd base
integer and 1 µs per activation, at most
\(2\lceil U/2\rceil\,10^{-7}+2C\,10^{-6}\) seconds. The
3,600-second allowance per sub-band leaves at least 841 seconds
for allocation and reset.

Write \(\Delta=B-A\ge 2^{60}\), \(M=\Delta/4\) for the total
processed positions. Each progression through both streams has
at most \(M/p+2\) marks including duplicates. With \(P(x)\)
the full inverse Euler product, apply the [two-sided bounds](quadratic_line_radius_strip_square_budget.md)
to obtain
\[
\begin{aligned}
 V_{\rm direct}/M&\le \log(P(S)/2)+2\pi(S)/M<2.4,\\
 V_{\rm queued}/M&\le \log(P(2^{33.75})/P(S))+2C/M<.76.
\end{aligned}
\]
The log of each Euler factor dominates \(1/p\). Direct records
per position are at most \(6542/S<.101\). Interval
Brun–Titchmarsh for both output classes gives an emission count
per position at most \(4/\log(\Delta/8)<.11\).

At the [earlier component prices](prime_near_enumerate.md)
and \(t\) ns per queued mark including decode, requeue and block
traffic, generation excluding setup costs at most
\[
  \big(3+.11(5)+2.4(1.5)+.101(8)+10000/S+.76t\big)/2
\]
ns per odd input. The divisor two accounts for the two residue
classes among four odd classes. With \(t=15,40,120\) the respective
costs are below 9.756, 19.256 and 49.656 ns. The 10, 20 and
50 ns prices therefore depend on sustained queue and component
rates. Downstream operations begin at prime handoff and carry
their own charges.

## Reduced replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_near_compact_queue.py
~~~

The [replay](prime_near_compact_queue.py) matched all 163,840
positions and 26,542 emitted primes. It serviced 85,887 queued
marks, saw 13,562 wraparound insertions, delayed 519 initial
targets and peaked at 56 live blocks. The short ring was rejected
and restricting base primes to the output classes let 25 through.
The four endpoint checks used 512 codec round trips plus first
strike and width checks near 32-, 33- and 34-bit boundaries.
The first run shared the direct sieve's small base list. The
second regenerated the list by trial division and reproduced
all counts. Together the two runs took .20 M4 CPU seconds and
.23 summed wall seconds with 20,283,392 bytes peak RSS.

This proves the stated queue storage bound and checks the
schedule on small labels. A sustained full-width memory benchmark
would still need to measure service time with the large queue pool.
