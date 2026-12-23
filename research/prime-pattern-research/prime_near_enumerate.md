# Generating the split primes on one CPU thread

## Scope

For the [deep near-square screen](prime_near_depth.md), emit
every prime \(p<B=2^j,\ p=1,7\bmod8\), at \(60\le j\le63\).
The [short pilot](quadratic_line_radius_strip_singular_grid_shortscan.c)
loops over all applicable base primes and recomputes their
initial multiples for each segment of \(2^{20}\) odd positions.
Near \(2^{63}\) that loop would scan well over a hundred
million base primes per segment. Its TF45 segment rate
does not price this larger loop.

The following is an operation and memory model. The live
arrays fit in **1.4 GiB** even at \(2^{63}\). The project
allowance of 10 ns per odd integer requires an average
of **20.972 ms per segment** in the design below. This
is a throughput target for generation alone. No deep
generation benchmark or full scan was run.

## Two residue streams with one rolling schedule

Process \(n=8i+r\) for \(0\le i<L=B/8\), first \(r=1\),
then \(r=7\). The downstream sieve can apply strikes in
either order to its common bitmap. These two streams
visit \(M=2L=B/4\) integer positions in total. In each
stream use segments of \(S=2^{20}\) consecutive indices,
one byte per position. Exclude \(n=1\) explicitly.

For **every** odd prime \(p\le R=\lfloor\sqrt{B-1}\rfloor\)
put
\[
    i_{p,1}=(p^2-1)/8,\qquad
    i_{p,7}=i_{p,1}+\big((6p\bmod8)p-6\big)/8 .
\]
Begin at \(i_{p,r}\) and advance in steps of \(p\).
Indeed the cofactor of the first multiple at least \(p^2\)
in class seven is \(p+(6p\bmod8)\), since \(p^2=1\bmod8\).
The initial difference lies in \([0,p)\). A composite
in either stream has a least prime divisor \(p\le R\)
and a cofactor at least \(p\), so it is crossed out.
Every prime in the stream survives. Restricting the
*base* primes to classes one and seven would miss
composites such as 25.

Stream the base primes in increasing order, sieving
those up to \(R\) in ordinary segments using only the
primes through \(\sqrt R<2^{16}\). Activate a base
prime when \(i_{p,1}\) enters the current segment in
either pass. This avoids sorting by \(i_{p,7}\).
Carry a lookahead prime across segments and restart
the small base stream for the second pass.

* For \(p\le S\), keep \(p\) and an offset in the
  current segment. Cross out all in-range multiples,
  then subtract \(S\) from the next offset. A new
  class-seven offset can initially be at least \(S\).
  In that case advance the segment without a strike.
* For \(p>S\), schedule only the segment with the
  next strike. Store a pair of 32-bit words \(p,o\)
  in that segment's queue, \(0\le o<S\). On consuming
  it, mark position \(o\) and set \(v=o+p\). The next
  queue lies \(\lfloor v/S\rfloor\) segments ahead,
  with offset \(v\bmod S\). Omit events beyond the
  final segment. On activation insert directly into
  the first applicable queue, including the current
  one, before draining it.

Here \(R\le3037000499\), so \(v<2^{32}\) and the queue
advance is from 1 through 2,897. A ring of 4,096
queues suffices, indexed by the low 12 bits of the
segment number. The activation can never schedule
beyond the same horizon. Use unsigned 64-bit arithmetic
for \(B\), segment numbers, absolute positions and
\(p^2\), widening **before** multiplication. In particular
the last rounding computation for a strike beyond the
range need not fit a signed 64-bit integer in label units.

## Space and setup

The [Rosser–Schoenfeld prime-count bound](https://doi.org/10.1215/ijm/1255631807)
\(\pi(R)<1.25506R/\log R\) gives fewer than
175 million base primes at the largest endpoint.
Use a shared pool of 4,096-byte blocks with a 16-byte
header and 510 records per block. Allocate on demand,
append to the current tail, consume sequentially and
recycle each block immediately upon draining it.
At most one record per large prime is pending apart
from the currently drained block. Allowing two partial
blocks per queue and two additional blocks gives
\[
         \lceil175000000/510\rceil+2\cdot4096+2
                    <352000\ \text{blocks}.
\]
This costs at most 1,375 MiB. A 1 MiB flag segment,
the 82,024 direct prime records below \(S\), a bounded
base stream with at most one segment of pending primes,
queue heads and tails, a small output batch and the
8 MiB strike bitmap fit below 1.4 GiB in total. This
assumes compact pooled records and no saved list of
all emitted primes. The two passes reuse the same space.

For setup, an illustrative allowance of 100 ns per
odd base integer on both passes and 1 µs per base
prime activation on each gives less than 660 seconds
combined even at the top endpoint. Reserve a separate
allocation and restart allowance if required. The
activation term is charged once per prime per pass,
including large primes that happen to make no strike
in the second class.

## A rate test for the 10 ns hypothesis

For a supplied prime the exact number of marks in
stream \(r\), including duplicate composite visits, is
\[
       H(p,r)=\max(0,1+\lfloor(L-1-i_{p,r})/p\rfloor).
\]
Let \(V_s,V_b\) sum this over both streams for the
direct and queued primes respectively. There are
\(M/S=2^{j-22}\) segments. With \(R_0(x)\) the full
inverse Euler product through \(x\), we have
\[
\begin{aligned}
 V_s/M&\le\log(R_0(S)/2)+2\pi(S)/M<2.52,\\
 V_b/M&\le\log(R_0(R)/R_0(S))+2\pi(R)/M<.46.
\end{aligned}
\]
Each prime's reciprocal is at most its log Euler factor.
Use the [two-sided product bounds](quadratic_line_radius_strip_square_budget.md)
with \(1.781<e^\gamma<1.782\), \(S=2^{20}\) and
\(R\le2^{31.5}\). Direct records visited per processed
position are at most \(82024/S<.079\). By interval
Brun–Titchmarsh the number of emitted primes \(A\)
satisfies \(A/M\le4/\log(B/8)<.102\).

Let \(t_c,t_e,t_s,t_b,t_d,t_g\) denote the seconds
per position cleared and scanned, prime emitted,
direct mark, queued mark with requeue, direct record
visited and segment overhead, respectively. Price
generation by
\[
 T_{\rm setup}+M t_c+A t_e+V_s t_s+V_b t_b+
       \frac{M}{S}\big(82024 t_d+t_g\big).
\]
This overcharges the direct list before all those
primes activate. Emission ends at handoff to the
root kernel. Root construction, verification and
strikes on the \(2^{26}\) near-square slots are
separate charges.

For sensitivity take \(t_c=3\) ns, \(t_e=5\) ns,
\(t_s=1.5\) ns, \(t_d=8\) ns and \(t_g=10\) µs.
These are explicit hypothetical component rates.
They consume at most
\[
       3+.102(5)+2.52(1.5)+.079(8)+.010
                         =7.932\ {\rm ns}
\]
per processed position before the queued marks and
setup. The original 10 ns per odd integer is 20 ns per
processed position on these two streams. Allowing
26 ns per queued mark gives \(7.932+.46(26)=19.892\)
ns, with space for the stated setup. At 60 ns per
queued mark the same model gives 17.766 ns per odd
integer before setup. At 200 ns it gives 49.966 ns.
Queue traffic and the cost of revisiting thousands
of destination blocks are the main measurement gaps.

| Depth | 10 ns per odd | 20 ns per odd | 50 ns per odd |
| ---: | ---: | ---: | ---: |
| 60 | 182.7 years | 365.3 years | 913.3 years |
| 61 | 365.3 years | 730.7 years | 1,826.7 years |
| 62 | 730.7 years | 1,461.4 years | 3,653.4 years |
| 63 | 1,461.4 years | 2,922.7 years | 7,306.8 years |

The table uses \(2^{j-1}\) odd integers and 365.25 days
per year, for one uninterrupted generation pass over
both residues. If the model restarts a full scan for
another origin, charge generation again unless the
origins are actually processed together. The segmented
schedule removes the repeated full base-prime scan.
It still leaves centuries of single-thread generation
at the hypothesized rates.
