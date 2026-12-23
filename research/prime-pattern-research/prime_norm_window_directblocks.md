# Separate direct-prime and flag cutoffs on the reciprocal line

## Protocol · December 20, 2026

Reprice the actual [transposed direct search](prime_norm_window_reciprocal.md).
Keep the whole label population, prior sieve history, prime law,
all 2,219 releases through \(1448\cdot2^{57}\), CPU/GPU overlap,
execution debit, primary proof and independent replay. Use no
aggregate service. Change only the cost of preparing the ordinary
public primes above TF58. The prior estimate crosses .50 on days
50,485,552 and 50,485,641. An independent preliminary calculation
suggests savings near 98 years at 4.1 ns/input or 112 at 4.0 ns.
Require agreement on both sides of each boundary, valid arithmetic
and space below 4 GiB. Require at least 100 projected years saved
at both T4 prices for a material change at fixed hardware prices.
Distinguish these price scenarios from measured savings.

* Reuse the [six-byte queue](prime_near_compact_queue.md) with
  \(2^{16}\)-position buckets. Separate the byte-flag length
  \(S\) from the direct-prime limit \(D\). Let records larger
  than \(S\) skip whole segments with a subtraction. Count each
  such visit including every miss. Charge the earlier 8 ns per
  direct record per segment, 1.5 ns per direct mark, 40 ns per
  queued visit, 3 ns per position, 5 ns per output and 10,000 ns
  per bucket. Compare \(S=D=2^{23}\) with \(S=2^{24},D=2^{26}\),
  holding the \(2^{18}\)-slot ring. Test \(S=2^{25},D=2^{27}\)
  with a shorter 221,184-slot ring and two extra ns per queue
  visit. Use upper and lower public prime-count bounds and
  account for all lists without counting a direct prime again
  as queued. Reject a configuration on any width, queue,
  activation, setup or memory failure. Use the minimum wheel
  band and largest square root for a common price. Round up
  to the next .1 ns per input including unvisited classes.
* Also use the known upper endpoint of each actual band to
  bound the two harmonic sums and the band length for emissions
  and clipping. Test this change alone, then combined with
  the separate threshold. Retain the original per-stream
  setup and publication costs. At each linear price calculate
  days, savings, speedup, and number of launches. Reuse the
  exact product and a separate floating calculation, with
  prices frozen before reviewing the new crossing days.
* Check the progression, direct-skip and queue update with
  disjoint reduced bands and wheels, including restarts, short
  segments, wraps, activation near a square and a wrong carry.
  Compare every emission with a direct prime sieve. Test a
  too-short ring and an overfull memory plan. Use the separate
  [native pilot](prime_norm_window_directpilot.md) to challenge
  the two direct-work allowances. If a price misses, include
  slower rates or a crossover and keep the original-price
  comparison as a sensitivity. No full queue, new prime labels
  in the discovery family, GPU or cloud. Use one low-priority
  M4 thread.

### Frozen arithmetic

For direct threshold \(D\), take \(C_0=\lceil(D/\log D)
(1+1.5/\log D)\rceil\), and subtract only
\(\lfloor D/\log D\rfloor\) from the old full base count
\(C=657140754\) for queue memory. For cost keep the entire
upper \(C\) in the queued endpoint term. For width \(\Delta\)
use the larger of the possible stream lengths for total cost
and the smaller in all per-position upper bounds. Use
\(\log(B)/2\) at the actual upper endpoint \(B\) for adaptive
pricing. Include blanket multipliers of 1.5 and 2 on the
direct-record and direct-mark prices and a crossover against
the original common 4.8 ns price. Compare both old and new
under each multiplier. Use \(2^{16}\) buckets in the physical
model and eight-position buckets with sixteen-position flags,
\(D=64\) and 128 or 144 ring slots in the reduced checks.

### Cache boundary after the first replay

The first two 16 MiB native inputs met all median group prices.
The 32 MiB input failed both rounds. At equal adaptive pricing the
smaller change saves only 90.65 years against 8 MiB. Test \(S=20\)
and 22 MiB with \(D=4S\), the original power-of-two ring and the same
rates. Check the 4 GiB bound before crediting either. Non-power-of-two
segments use an integral number of buckets. Require all bin medians
in both disjoint native passes, and at least 100 years saved at both
linear prices against the **repriced 8 MiB** schedule. Keep failures
in the sensitivity grid. In addition reprice the first three sizes at
the individual rounded pilot rates .90, 1.10 and 3.25 ns per mark
with 8 ns per direct record and the stated queue charges.

### Tiling after the cache boundary trial

The 20 and 22 MiB layouts passed their aggregate price yet
missed individual bins below \(2^{20}\). Keep every failure.
For those two lengths only, mark primes below \(2^{20}\)
in successive 4 MiB tiles, including the final half tile for
22 MiB. All larger primes remain in the full-length pass.
Take \(r=\lceil S/2^{22}\rceil\) and charge
\(8\cdot82025(r-1)(1/S+1/m)\) extra ns per wheel position
with \(m=\lfloor\Delta/30030\rfloor\), including skipped and
final partial visits. Retain the same two-sample per-bin
acceptance rule and the 100-year matched test at both prices.
Check actual carried offsets, clipped final pieces, and all
other charges. Report the two-sample timing as a targeted
follow-up to a failure.

## Separating three contributions to the calendar

At the original component rates, just charging each public
prime band by its own endpoint on the original **8 MiB** flags
lowers the .50 projection by 78.97–78.99 years. Changing to
16 MiB flags with a fourfold direct threshold saves a further
90.64–90.66 years under the same accounting. The latter falls
short of the preregistered 100-year comparison. The 20 and
22 MiB layouts would cross that threshold on paper, but both
missed the untiled native criterion. Repeated work on smaller
tiles is charged below.

### Input, screening and proof

This experiment uses the [direct reciprocal line](prime_norm_window_reciprocal.md)
with no prior exclusions. Write \(L=2^{166096404}\),
\(u=3+6(o+2^{2048}i)\) with uniform \(o<2^{2048}\),
\(0\le i<2^{27}\), and \(N=L^2+uL+1\). All candidates have
100 million digits. There are more than \(2^{2070}\) distinct
survivors of the full sieve over the starts. In one draw use
the earlier lower mean 4,828,308 and upper variance 10,700,000
for final survivors. The modeled prime law assumes independent
flags of rate \(e^\gamma\log_2(B_{\rm last})/332192809\)
on that list, about one in 2,763,159. Each prime from five
eliminates precisely one rank class modulo itself. The last
published bound is \(1448\cdot2^{57}\). All earlier released
lists, spent positions, overlap, shortages and second moments
are priced by the original nested calculation. None of the
timing changes identify an extra prime on a fixed final list.

A successful base-3 Euler test forces every prime divisor to
be 1 modulo \(L\). A split \((1+aL)(1+bL)\) would force
\(ab=1,\ u=2\), impossible in this family. Independently
repeat at base 6. Reserve 332,192,807 squares at .0066899224
seconds per square for each path, up to 2,078 small products
at two or three linear operations, one second per handoff,
75 days of reserve, and .002002 aggregate execution risk
plus finite selection losses. The two columns below price
each linear operation at zero or .001 seconds. The T4 runs
while one M4 CPU thread prepares the public primes. Full-size
squaring and queue throughput remain assumptions.

### Carrying a direct strike across arbitrary segments

In each residue \(c\) coprime to \(W=30030\), process the
integers \(c+Wi\) in increasing order. Start each base prime
\(p\nmid W\) at the first such multiple at or above both
the lower boundary and \(p^2\). Its stride in \(i\) is \(p\).
Above \(2^{58}\) all direct primes through \(D\) are already
past their square at activation. Keep one record of two
unsigned 32-bit words for \(p\) and its next offset. On
a piece of size \(s\), mark and add \(p\) while the offset
is below \(s\), then subtract \(s\) exactly once. The
outgoing offset is in \([0,p)\) even on a piece with no
marks. Since \(D+S<2^{32}\), all direct additions fit.
This applies to tiles, to the last clipped piece and to
a non-power-of-two segment.

For larger base primes keep the old six-byte records,
processing each \(2^{16}\)-position slice in turn. The
maximum forward jump is 220,436 slots. The original
\(2^{18}\)-slot ring allows masking. For the 32 MiB trial
use 221,184 slots and at most one conditional subtraction,
with two extra ns per queued mark. No requeue can return
to the current slice. At most one live record per queued
prime and one partial tail per queue are allowed, plus
two transient blocks. The [earlier codec and activation
proof](prime_near_compact_queue.md) applies unchanged.
Generating and activating the bases takes under 1,800
seconds per stream at the original prices, covered by
3,600 seconds per stream.

Let \(C_-= \lfloor D/\log D\rfloor\). The largest band
has at most \(C-C_-\) queued bases. In earlier wheel bands
\(\sqrt B>D\) also holds. Use
\[
 512\left(\left\lceil(C-C_-)/84\right\rceil+
                  Q+2\right)
   +112\cdot2^{20}+384\cdot2^{10}+S+8C_0
\]
bytes, with \(Q\) ring slots. The fixed storage covers
four 16 MiB candidate maps, two 8 MiB rank trees, 32 MiB
for other state and the separate metadata. GPU and
checkpoint memory are separate. The new 8 MiB bound is
slightly smaller than the original conservative accounting
because the queued count now excludes direct primes.

| Flags | Direct limit | Ring slots | Peak bytes | Bytes spare |
|---:|---:|---:|---:|---:|
| 8 MiB | 8,388,608 | 262,144 | 4,267,269,208 | 27,698,088 |
| 16 MiB | 67,108,864 | 262,144 | 4,283,831,520 | 11,135,776 |
| 20 MiB | 83,886,080 | 262,144 | 4,290,235,072 | 4,732,224 |
| 22 MiB | 92,274,688 | 262,144 | 4,293,426,168 | 1,541,128 |
| 32 MiB | 134,217,728 | 221,184 | 4,288,324,000 | 6,643,296 |

At 24 MiB with \(D=4S\) the power-of-two ring exceeds
the budget by 1,643,080 bytes. At 32 MiB it exceeds
the budget by 14,328,224 bytes. Tiling uses the existing
flag array in place.

### Band prices

For width \(\Delta\) and upper endpoint \(B\), put
\(m=\lfloor\Delta/W\rfloor,\ s=\log D,\ t=\tfrac12\log B\)
and \(f=5760\). The [Euler product bounds](quadratic_line_radius_strip_square_budget.md)
and interval Brun–Titchmarsh give the following upper counts
per processed position, including ceiling and restart terms,
\[
 \begin{aligned}
 d&=\log(1.782(s+0.5/s)f/W)+C_0/m,\\
 q&=\log\left(\frac{1.782(t+0.5/t)}{1.781(s-0.5/s)}\right)+C/m,\\
 a&=2\Delta/(mf\log(\Delta/W)),\\
 v&=C_0(1/S+1/m).
 \end{aligned}
\]
Here \(d,q\) count direct and queued marks, \(a\) counts
outputs and \(v\) counts direct-record visits. For the
tiled version increase \(v\) by the charge above divided
by eight. With \(j=40\) or 42, the ns per original integer
are bounded at these prices by
\[
     \frac{(m+1)f}{\Delta}
     \left(3+5a+1.5d+jq+8v+10000(2^{-16}+1/m)\right).
\]
Round upward to .1 ns. The common worst-band upper values
for 8, 16 and 32 MiB are 4.589244, 3.944124 and 3.738300 ns.
At 16 MiB multiplying both direct charges by 1.959
would use the entire former 4.8 ns allowance. The earlier
per-prime arithmetic prices of .40 and .65 microseconds
including first strike, range charges, inputs and all
publication overheads still apply. The revised release
subtracts the cumulative integer tick saving from the
old release, retaining between one and two seconds of
upward slack. A separate reconstruction rounded revised
times to whole seconds plus one and found identical
crossing days.

### Results from the controls

| Generation schedule | .50 years at zero | .50 years at .001 s |
|---|---:|---:|
| Original 4.8 ns | 138,221.91 | 138,222.15 |
| 16 MiB, flat 4.1 ns | 138,123.74 | 138,123.98 |
| 16 MiB, flat 4.0 ns | 138,109.69 | 138,109.94 |
| 8 MiB by band | 138,142.92 | 138,143.18 |
| 16 MiB by band | 138,052.28 | 138,052.52 |
| 20 MiB by band, failed direct price | 138,038.85 | 138,039.10 |
| 22 MiB by band, failed direct price | 138,033.15 | 138,033.40 |
| 32 MiB by band, failed direct price | 138,020.88 | 138,021.14 |
| 20 MiB tiled, including extra visits | 138,042.64 | 138,042.90 |
| 22 MiB tiled, including extra visits | 138,036.95 | 138,037.19 |

At 16 MiB all 60 sampled bin passes met their combined
record and mark price. The [native study](prime_norm_window_directpilot.md)
found two individual misses on 8 MiB and 40 of 60 on
32 MiB, the latter failing four of six medians in the
first run. The untiled 20 and 22 MiB checks had four
and sixteen misses respectively. The original 16 MiB
band schedule uses 1,960,355 launches. The probability
crosses .50 on days 50,423,594 and 50,423,684.

At 1.5 times both direct charges the 16 MiB adaptive
model saves 106.93–106.95 years against the historical
4.8 ns calculation. At twice both it saves 44.46–44.49
years. Applying separately rounded pilot mark prices
to the 8, 16 and 32 MiB cases gives 138,115.46–138,115.72,
138,032.78–138,033.04 and 138,108.41–138,108.67 years.
The implied 16 MiB difference against the similarly
repriced 8 MiB is about 82.68 years. A sampled maximum
median is a sensitivity for full-list throughput.

### Tiled verdict and independent check

**20 MiB with five 4 MiB tiles passes the local gate.**
The direct threshold is \(83,886,080\). For the primes below
\(2^{20}\), the extra four record passes cost at most
.12518 ns per wheel position. The calculation charges all
82,025 small primes, including six already in the wheel.
Both fresh offset sets on the earlier boundary prime windows
passed all six group medians. The largest median was .834
times its allowance. One of the 60 individual observations
missed at 1.176. With the repeated visits counted, the
aggregate ratios were .424 and .430. These are sampled
timing ratios. No discount from the unused allowance entered
the projection. At 22 MiB a median in the untiled one- to
eight-million range reached 1.015 with five individual misses
overall. Reject the corresponding faster crossing.

The accepted 20 MiB trial has projected band prices of
2.8 to 3.8 ns per original integer and a public sieve
publication time of 116,719.698 years. The 1,960,219
launches include 302,784 or 302,787 from the final list.
With zero linear cost, days 50,420,073 and 50,420,074 give
.499999914798 and .500000031938. At .001 s, days
50,420,167 and 50,420,168 give .499999925502 and
.500000042384. Thus the new direct .50 projection is
**138,042.64 to 138,042.90 years**. The 8 MiB schedule
repriced by band crosses on days 50,456,702 and 50,456,796.
At each price the change alone saves 36,628 days or
**100.282 years, .07259%, 1.000726×**. The full
difference from the historical estimate is 179.26–179.27
years, .12969% or 1.001299×. The 100-year gate is
sensitive to even small changes in these component costs.

A separate implementation reconstructed the calendar from
scratch, by integer ticks and independent decimal products
with a logarithmic check. It reproduced both adjacent-day
tests for all new candidate schedules. The native pilot
covers sampled direct-record work, flag initialization,
scanning and reference comparisons. The full working set
of the queues, downstream primality arithmetic, actual
uptime and the independence assumption still require
evidence. No full-search timing or qualifying prime was
obtained.

### Reproduction and resources

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_directblocks.py
~~~

The [calendar and miniature](prime_norm_window_directblocks.py)
checked 431,307 positions including 138,323 prime outputs
on two wheels across four clipped bands. There were 165,151
skips, 159,299 large direct marks, 171,852 queued visits,
28,357 wraps and 223 partial segments. Reusing the old
offset on a miss spoiled 75,159 outputs. A short ring and
two over-budget memory plans were rejected. Three timed
runs including the targeted tiled calculation used 3.86
M4 CPU and 4.18 wall seconds, peak RSS 42,270,720 bytes.
Independent arithmetic took .52 CPU and .56 wall seconds,
peak RSS 19,234,816 bytes.

The [direct-mark benchmark](prime_norm_window_directpilot.c)
and its [timing protocol](prime_norm_window_directpilot.md)
give the compile and replay commands. Initial, confirmation,
boundary and tiled builds and runs together cost 3.19 CPU
and 3.46 wall seconds, peak RSS 59,293,696 bytes including
compilation. The tiled arithmetic checks covered 3,340,140
offsets and 390,140,596 marks including duplicates. All
these studies used low-priority CPU work without production
draws, GPU, Colab or fitted prime labels.

A next test is to process a queue slice concurrently with
the direct tiles and measure whether the additional data
movement invalidates the projected savings. Use identical
prime and offset samples for both 8 and 20 MiB base plans
and a new independent sample for the queue interaction.
