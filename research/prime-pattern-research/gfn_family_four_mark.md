# Sharing a multiplier in the fourth-power prime screen

## Test plan before elapsed-time measurements · December 23, 2026

Keep the [40-bit inventory](gfn_family_four_even_census.md), charge
model, proof, recovery, delivery floor and premium on every step
from the [margin test](gfn_family_four_even_margin.md). The
[graph builder](gfn_family_four_mark.py) has already reproduced
the powers on four positions. Its right side carries the common
factor through 505 products, requiring 34 extra copies in place of
341 independent multiplications. Reuse the powers of 2 and 5
in the seed ladders. Time this change separately from CPU-specific
changes to the arithmetic and lookup.

Compare five complete serial screens in one binary on one low-priority
M4 thread. The incumbent uses the archived parity grid. The four
fourth-power arms use the previous graph and the shared graph,
each with either the original arithmetic or a lazy 64+23-bit host
product and exact upper-word tag. Only the original-arithmetic
comparison can isolate the portable graph change. Also compare the
two host variants against each other. Report cost per equal number of
positions, which covers four times as much physical divisor range
on the fourth-power grid. Do not count that factor a second time.

Use four new panels from windows(4) through windows(7), each with
16 disjoint windows of 8,192 positions. Incumbent widths 71–83
correspond to 73–85 for the proposal. Warm every arm. Rotate a
five-arm order before each window, reverse it on the schedule's
second orientation and then run its mirror. The last two panels
are a replication with the initial direction inverted. Include masks,
Euler or inverse gates, graph, joins, confirmations and result
processing. Check pass hashes, hit counts, hit hashes and probe
counts against a separate instrumented build. Require lower total
CPU and wall in both two-panel groups for a host improvement.
Report individual panel and pooled width ratios. Time no GPU work.

Use synthetic 5C above the existing cutoff, with independent direct
powers of every key at the first passing position of each window
and exhaustive matches in the shallow synthetic window. Reject on
any mismatch or undefined behavior. Check carry and lookup boundaries,
a missing mark and the archived 36- and 40-bit hit digests on every
genuine prime divisor position above 32 through 40 bits. False
probes can change when products move between operands. Require
identical true hits. No new prize labels, reserved panels or Colab.

If the portable graph wins, reprice at the slowest panel and pooled
width CPU ratios to the incumbent using the existing finite quota
and retry search, with independent replay. Compare to the unmarked
fourth power and the current 93,490.705158 conditional T4-year
reference at modeled delivery .500089126765061. Stress 1% yield
loss. Treat CPU ratios as sensitivities. A faster CPU multiply
alone earns no device-time credit. Check the maximum potential
saving before any larger follow-up.

## Results

**Sharing the multiplier saved 3.986% of the CPU time and 4.586%
of the elapsed time of the previous fourth-power screen on M4.**
The graph reduced CPU time in all four panels. A separate
64-bit arithmetic and lookup implementation, combined with the
shared graph, cut CPU time by 42.366% versus the old fourth-power
screen. Most of that difference came from changing CPU arithmetic.

The [price check](gfn_family_four_mark_price.py) gives the graph
change alone a conditional saving of **64.30–68.62 T4-years**
against the unmarked graph at matched stress settings. This is
0.069–0.073% of the full schedule. Even granting the entire late
screen for free leaves 91,200.385025 T4-years at the most favorable
of the 49 supported depths and nominal density. That floor depends
on retaining this family, charge model and depth limit. Focus the
next calculation on the full primality-test arithmetic.

### Moving a single factor

Set \(N=2^{21}\). For \(q=1+2^{24}t\), with q prime and
\(x,y\) units, the test for \(q\mid (4m(xy)^4)^N+1\) is

\[
 x^{-4N}=-(4m)^N y^{4N}\pmod q.
\]

Here m is 1 on the archived 32–40-bit interval and 5 on synthetic
windows. The [divisor restriction](gfn_family_four_twist.md#why-the-divisor-progression-works)
belongs to the actual family. For each q evaluate 2,675 keys
on each side of the join, covering 7,155,625 axis pairs including
duplicates and ineligible products.

Previously each right terminal \(y=ab\) combined a transformed
\(a^{4N}\) carrying \(\lambda=(4m)^N\) with a plain \(b^{4N}\).
There are 341 distinct transformed inputs. The new graph leaves a
plain and assigns the factor to b. Propagate demands down the
product graph in decreasing numerical order. If a product is
needed only with the factor, pass that requirement to exactly
one child, leaving the other plain. When both versions are
needed, compute the plain value first and make one extra copy
by multiplying by \(\lambda\). This places 505 factors without
an extra multiply. Of the 34 extra copies, 22 are seeds and
12 are internal products. The 830 left and 808 right original
products become 1,672 products. The graph grows by 272 bytes
to 80,700. All 82 seeds and the 77 inverses retain their original
slots. The output represents each terminal
with precisely the intended rational monomial and power of
\(\lambda\), as checked by the [builder](gfn_family_four_mark.py).

One existing ladder starts at \(2^8\). After 19 squares it
gives \(4^N\), and after 20 it gives the original seed output.
The \(5^8\) ladder reaches \(5^N\) after 18 squares. Thus the
actual screen dispenses with 341−34 = **307 full multiplies**,
one conversion and 17 squares. The synthetic screen spends
one extra product joining the two saved powers. Inversion of
the product of 77 left seeds checks its result against one
before expanding. The test halts on a failed inverse.

### How much room remains in this graph?

The [copy certificate](gfn_family_four_mark_bound.py) proves
**33 copies are optimal** with the same right product graph,
plain seeds, the mark on b at every terminal and the following
rules. A plain product needs two plain children. A marked product
comes from multiplying its plain value by the common factor or
from exactly one marked child. Count an extra operation whenever
both versions of one value are required. Closing all plain demands
down the graph forces six values to have both versions. The script
exhibits 27 disjoint sets of a parent and its children outside
those six. Each parent must be marked and both children must
be available plain. Producing the parent therefore costs one
extra copy somewhere in that set, including for a square with
one repeated child. A matching 33-copy construction passes the
symbolic replay. Allowing the mark to move onto a at six
terminals admits 32 copies, with three additional raw operand
slots and still 341 transforms. These are untimed follow-ups.
The prices use the measured 34-copy graph.

### CPU arithmetic

The [serial variants](gfn_family_four_mark_host.hpp) preserve
the original \(R=2^{87}\). For \(q<2^{85}\), inputs below
\(2q\) have product below \(4q^2<qR\), so Montgomery reduction
without final subtraction returns a value below \(2q\).
The seed conversion also has product below qR because its
initial power is below R and its other operand below q.
The implementation keeps the same domain through the graph
and canonicalizes for comparison to independent exact keys.

Let \(B=2^{64}\), \(m_0=-xy/q\bmod B\). Form
\(z=(xy+m_0q)/B\) from high and cross products. The carry from
adding the two low words is one exactly when the low word of
xy is nonzero. Because \(q\equiv1\bmod 2^{23}\), the second
multiplier is just \(-z\bmod 2^{23}\). Dividing the corrected
sum by \(2^{23}\) finishes the product. Both intermediate
numerators after the first cancellation fit unsigned 128 bits.

For operands u,v the exact tag is the upper 32 bits of
\(uvq^{-1}\bmod 2^{128}\). At an actual match \(uv+u'v'=hq\)
with \(0\le h<8q<2^{96}\). Thus the sum of the two tags is
0 or −1 modulo \(2^{32}\), according to whether the low 96 bits
carry. Rounding the stored tag down by at most three expands the
needed cyclic interval to distances 0 through 4. The earlier
six-product approximation uses distances 0 through 12. All tag
matches still require the original exact confirmation.

### Verification

The [runner](gfn_family_four_mark_host.py) used unsigned
word arithmetic, Clang C++17 with undefined-behavior detection
for audit, plus a separate optimized binary for measurement.
It checked 88,245 wide products and squares on 159 moduli
of 33–85 bits against canonical 29-bit arithmetic. Boundary,
bucket-wrap, duplicate-walk, cycle and invalid-link controls
passed. The two key audits both detected substitution of the
plain 2 seed for the scaled operand of the first right terminal.

On the independent [40-bit reference](gfn_family_four_even_census.md),
all four fourth-power arms agreed with the prime and sorted
\((t,i,j)\) SHA-256 digests at both checkpoints. The 289 primes
through 36 bits and 4,858 through 40 bits gave 760,010 and
1,505,438 cumulative matches above 32 bits. Every shallow
synthetic hit was computed independently by direct powers.
There were 461 hits on 552 passing positions. At high widths
there were 19,115 passing positions across the 64 fourth-power
windows and 19,355 on the incumbent. The measured synthetic high
windows had zero true hits. Pass lists and sampled sets of all
5,350 keys per window matched independent hashes. The high-width
audit included synthetic complementary operands for the exact tag.

| False probes | Real through 36 | Real through 40 | Synthetic shallow | Synthetic high |
| --- | ---: | ---: | ---: | ---: |
| Original | 6 | 108 | 12 | 423 |
| Shared | 6 | 107 | 11 | 424 |
| Wide, shared | 1 | 45 | 7 | 161 |
| Wide, original | 1 | 45 | 7 | 161 |

### Timing

Each row totals two visits to each of 16 windows. Times cover
per-window work inside the executable. Graph construction,
one-time loading, host audit, process startup and the initial
warmups are outside these times. The generator reports 0.413 CPU
seconds for the shared graph and 0.434 for the original graph.
The incumbent and fourth-power families use different physical
step widths. Only within-family comparisons isolate graph savings.

| CPU seconds | Incumbent | Original | Shared | Wide, shared | Wide, original |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | .593782 | .672487 | .643424 | .384713 | .400391 |
| 5 | .571413 | .657063 | .623789 | .369497 | .381189 |
| 6 | .523136 | .594067 | .575750 | .345334 | .347077 |
| 7 | .657836 | .737927 | .712504 | .434399 | .458352 |
| Total | 2.346167 | 2.661544 | 2.555467 | 1.533943 | 1.587009 |
| Total wall | 2.558619 | 2.904501 | 2.771289 | 1.672270 | 1.731310 |

Shared/original CPU ratios on the first and second groups were
.953114 and .967162. Wall ratios were .942291 and .966244.
With wide arithmetic the corresponding CPU ratios were .964981
and .968097, and wall ratios .965688 and .966108. Both comparisons
passed the grouped criterion. Across widths on the original
arithmetic the worst CPU ratio was 1.004800. On wide arithmetic
it was 1.027183. One wide panel was 1.002% slower on wall time.
Only a single M4 was measured. The ratios vary with workload
and system scheduling. Using 64-bit high products on that CPU
does not determine throughput on T4.

### Conditional cost at the same delivery target

Use all 4,093,353 entries in the archived inventory and the two
existing sign samples with 17,584 and 17,518 compatible draws.
Keep the ten-job shortage debit, the 1.96785% step premium
including retry, the checkpoint recount and independent replay.
Round up the maximum ratios to seven decimal places. The primary
and independent Decimal calculations agree on the minima, integer
quotas and costs. All 49 depths were tested for each row and
again at 99% relative yield.

| Late screen proxy | Ratio | Best bits | Jobs | Conditional T4-years | At 99% yield |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original, worst panel | 1.1498916 | 84.4375 | 1,549,531 | 93,373.554304 | 94,299.926817 |
| Shared, worst panel | 1.1005743 | 84.5 | 1,548,385 | 93,304.936200 | 94,230.596465 |
| Original, worst width | 1.2376098 | 84.3125 | 1,551,828 | 93,489.046787 | 94,416.520688 |
| Shared, worst width | 1.1880153 | 84.375 | 1,550,678 | 93,424.748680 | 94,351.833788 |

At the panel stress the shared plan has 388,736,063,997 windows
and 3,084,612 retry grants. Its predecessor and selected modeled
scores are .500089110258552 and .500089334692677. At width stress
there are 356,472,542,425 windows and 3,089,169 grants. Scores are
.500088904676199 and .500089128778290. The corresponding savings
versus the 93,490.705158 reference are 185.769 and 65.956 years.
With a fixed reference budget only 0.202311% or 0.071788% lower
prime yield can be absorbed, respectively. The previous separate
panel and width tests on the original graph gave 93,321.254984
and 93,369.065998. Fresh timing variation exceeds the gain on some
comparisons. Preserve matched comparisons and the current reference.

Across these depths the maximum affordable screen ratio is
1.23893755 at nominal yield, but .68106030 at 99% yield.
Zero late screen cost saves at most **2.449784%** versus the
reference under this model. A deeper sieve would require new
supply, arithmetic and reliability bounds. The screen experiment
gives no additional evidence on terminal prime density.

### Reproduction

Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
and the [three archived census files](gfn_family_four_even_census.md).
Run the scripts on a single low-priority thread with assertions.
The price script freezes the observed CPU totals by panel and by
width so the two calculations can be repeated on another host.

~~~sh
python -B gfn_family_four_mark.py
python -B gfn_family_four_mark_bound.py
python -B gfn_family_four_mark_host.py
python -B gfn_family_four_mark_price.py live.bin ranks.bin check-ranks.bin
~~~

The host audit and timing run took 35.98 CPU and 39.60 wall
seconds, with peak resident size 191,479,808 bytes. Repricing
and independent checks took 9.14 CPU and 9.50 wall seconds,
peak 224,788,480 bytes. Graph pilot, development and an initial
compile with unused-function warnings were additional. The staged
benchmark includes the archived control header through the same
system include path as the earlier runner. No GPU or Colab.
