# Sharing forward and inverse powers on the fourth-power grid

## Protocol before the compiled comparison · December 23, 2026

The [Miller test](mersenne_miller_depth.md) still has a long dependent
power chain per base. Test sharing in the [fourth-power screen](gfn_family_four_wave.md)
instead. It checks 2,675 × 2,675 presentations per eligible position.
All 77 inverse seeds appear among the 82 forward seeds. An initial
integer calculation found an obstruction to one common rescaling
and checked 13 proposed group starts at 34 moduli. The
[previous triple design](gfn_group_seeds.md) and [large groups](gfn_balanced_groups.md)
use different grids. Compare to the current 159-ladder GPU design
in serialized execution, including the same high-band gate in both
arms. The separate CPU batch inversion is a different implementation.

* Check the full integer row lattices for both axes. Rebuild the
  grouped plan with 12 columns of six odd seeds, a last quartet
  and a separate inverse of two. Require at most 96 ladders, three
  extra block barriers, no extra shared bytes, fewer scalar and
  masked square calls and a rigorous bound on every start.
* Check packed operations with exact symbolic labels, including
  concurrent accesses. Verify all grouped starts and final inverses
  on the [34 prime and composite positions](gfn_family_four_wave_inverse.py)
  against direct powers. Include damaged arithmetic and graph controls.
  Require all three sm_75 frontend builds, zero explicit PTX local
  bytes and the complete instrumented [wave replay](gfn_family_four_wave.py)
  including its archived digest and high-width synthetic controls.
* Time panels 8–11 of the archived window generator, two paired
  runs per arm per window in mirrored order, swapping the lead
  according to the archived order bit. Warm both arms. Include the
  mask, gate, complete join, exact probes and result handling.
  Require matching pass sets and probe counts. Require lower CPU
  and elapsed totals in both panel pairs to claim a host saving.
  Report the pooled ratios, each panel and one-time setup.
* Use the published census only through 40 bits and synthetic 5C
  above it. Use one low-priority M4 thread. Price the affected
  fraction at the last selected depth as a sensitivity. Device
  measurements and yield evidence remain necessary to change the
  discovery estimate. No paid compute or Colab.

### Follow-up protocol before repricing

The complete CPU timings decreased from 2.343151 to 1.782651 seconds.
At the fixed 84.375-bit cutoff an independent reconstruction priced
the timed late work at 1,475.350246 conditional T4-years. Test whether
reselecting the depth would also eliminate full primality tests.
Apply the pooled CPU ratio, the least favorable of the four panel
CPU ratios, half the pooled reduction and zero reduction as separate
hypothetical changes in the raw time per window. Include a free
timed-work endpoint to bound this approach. Hold setup fixed.

Use all 49 depths in the [terminal comparison](gfn_family_join_height.md)
under width stress at nominal and .99 yield. Require the two original
minima, preceding and funded scores, every grant count and an
independent Decimal price for each case. Solve for the first reduction
at which a deeper point can beat the old depth under the same new
tariff. No gain is adopted from carrying CPU timings to a device.

## Results

The [new seed calculation](gfn_family_four_roots.cuh) reduced
the complete serial screen's CPU time by **23.9208%** against
the same GPU algorithm with individual inverse powers. All 64
paired windows were faster on CPU and elapsed time. In a separate
[price calculation](gfn_family_four_roots_price.py) the first
deeper cutoff becomes cheaper at a **2.28894%** reduction in
timed late screening under nominal terminal yield. If the full
measured CPU ratio carried over to every T4 width, the model
would avoid 6,868 full tests and save 398.852 T4-years, or
0.4330% of this fourth-power scenario. The device ratio is unknown.

### Why a common denominator alone fails

For each eligible position $q=1+2^{24}t$, put $N=2^{21}$ and
$L=4N$. The two keys are $x^{-L}$ and $-(4m)^N y^L$ modulo q.
The mask excludes every nonunit seed. The archived positions use
$m=1$, while the other controls use $m=5$. Each key combines prime
seed powers with multiplicities given by the factorization of its
axis value. The screen shares its two lists over 7,155,625 pairs,
which include repeated and ineligible candidates.

Suppose substituting $w_p$ times each seed power introduces the
same multiplier $h$ at every terminal of one axis. For the row
$(1,v_2(x),v_5(x),\ldots)$ the product of the corresponding
powers of $(h^{-1},w_2,w_5,\ldots)$ equals one. These are units,
so every integer linear combination of the rows gives another
identity. The first 152 increasing left values span all of
$\mathbb Z^{78}$, and the first 222 right values span all of
$\mathbb Z^{83}$. Their integer row Hermite forms contain the
identity in each case. Thus all $w_p$ and $h$ equal one.
An independent check reconstructed exponents by division.
Pairs of full minors had absolute determinants 3 and 5 on the
left, 5 and 6 on the right, also certifying both spans.
This rules out a common scale from uncorrected seed substitutions
on this grid. Correction operations can change the conclusion.

### Thirteen short groups

The 77 inverse seeds are the first 77 forward seeds in the
[packed graph](gfn_family_four_wave_plan.py). Take two separately.
Arrange the next 72 primes in six rows of 12 in increasing order.
Use each column as a group, followed by the final four primes as
a thirteenth group. For each product P, prime $p\mid P$ and
$d=P/p$, store the following 16-bit table indexed by $j=t\bmod p$,
with zero where the inverse is undefined.

$$
 T_p[j]=-R\big((1+2^{24}j)d\big)^{-1}\bmod p,\qquad R=2^{87}.
$$

Each contribution $dT_p[j]$ is below P. Reduce the sum modulo P
by conditionally subtracting $4P,2P,P$ in that order. All fit in
64 bits since $22\,417\,030\,981\le P\le17\,716\,966\,674\,529$.
The resulting $u$ satisfies $uq=-R\bmod P$ by the Chinese remainder
theorem. Put $X=(R+uq)/P$. Then $PX=R\bmod q$. The product P is odd
and $0<X/R<1/P+1/4<1$, so we can compute X exactly by retaining the
low 87 bits of $uq(P^{-1}\bmod R)$. Unsigned wrap at 128 bits
preserves those bits. Precompute that inverse once per group.
The existing 32-bit reciprocal reduction computes $t\bmod p$
from its two halves since $p\le431$ and the combined residual is
below $p+p^2$. The table has 13,882 entries.

Even when X exceeds q the first square is safe. For
$2^{32}<q<2^{85}$,

$$
 \frac{X^2}{qR} < \frac qR + \frac2P+\frac{R}{qP^2}
 < 0.250072.
$$

The Montgomery reduction adds less than q to $X^2/R$.
The first lazy result is below $2q$, and every later undoubled
square stays below $2q$ because $4q<R$. Three 29-bit limbs suffice,
with 64-bit column accumulators as in the [prior arithmetic](gfn_inverse_gate.cuh).
The starting value for two is $R/2^{64}=2^{23}$, requiring 17
squares. The other inverse ladders take 23. The 82 forward
ladders still start at eighth powers and take 20 squares each.

For six forward powers A through F and $Z=(ABCDEF)^{-1}$,
form $CD,EF,ZA,ZB$ in parallel. Next form $ZAB,CDEF,DEF,CEF,CDF,CDE$.
The inverse of A is $(ZB)(CDEF)$, the inverse of B is $(ZA)(CDEF)$
and the other four are $ZAB$ times their respective three-factor
complements. For the quartet form $AB,CD$, then $ZAB,ZCD$, then
four leaves. During development an altered AB product on a sextet
survived the mutation test because that product had no consumer.
Removing all 12 unused products left **50, 74 and 76** operations
in the three layers. The first two use scratch slots 160–283.
The last writes 83–158 after all group roots have been consumed.

| Per position | Original | Grouped |
| --- | ---: | ---: |
| Ladders | 159 | 96 |
| Seed squares | 3,411 | 1,956 |
| Square rounds summed over 32-lane warps | 109 | 63 |
| Ordinary conversions | 159 | 82 |
| Extra recovery products | 0 | 200 |
| Core word products at unit price | 138,240 | 114,633 |
| Core with double charge on wide products | 222,363 | 179,145 |
| Plan bytes | 52,636 | 82,708 |
| Shared bytes per block | 32,388 | 32,388 |
| Block barriers | 10 | 13 |

The round calculation uses the longest lane in each warp with a
common square loop. Recovery costs another 2, 3 and 3 product
warps. The longest ladder still takes 23 squares, followed by the
three recovery layers. The [core count convention](gfn_family_four_depth.md#what-if-setup-is-free)
excludes reciprocal setup in both versions, lookup traffic, gate,
barriers and stalls. A device must handle the 30,072 extra plan
bytes, 76 digit lookups by 13 lanes per position and their arithmetic.

### Verification and paired timing

The [driver](gfn_family_four_roots.py) checked all symbolic reads
and writes, then the actual grouped starts, lazy ranges and final
leaves under UBSan. Of 442 odd-group starts, 104 exceeded q. All
2,618 individual inverses agreed with direct powers on the 34
prime and composite controls. An independent integer calculation
gave the same raw and final group digests. Changing a digit at
the first position triggered the square range check. A changed
operand, duplicate destination and concurrent read were rejected.
Clang emitted sm_75 PTX with 13 barriers and zero explicit local
bytes for 256, 320 and 384 threads. Native register use and
occupancy require separate checks.

The complete 27,080,216-byte replay matched the archived SHA-256
4d7b5817c5df457d6cbf3681a0f511fdc403543f7759052a356bb8afc5d7f5fd.
It covered 4,858 published prime positions with 1,505,438
confirmed triples, and 41 synthetic windows with 219,350
directly checked keys and 8,716 hits. The 85-bit planted
confirmation and its altered negative control also passed.

The [timer](gfn_family_four_roots_time.cpp) executed both complete
screens serially in the same process on one M4. Each row below
includes two visits per arm for each of 16 distinct windows.
The 64 unique windows had 19,002 passing positions and 438
confirmation probes per sweep. Both arms agreed with each other
and the independent pass lists. The one-time plan construction
and checks used 0.295 CPU seconds. Reading both plans and
constructing masks took 0.000660 CPU seconds. The timed totals
exclude those costs, the warmups and the correctness checks.

| Panel | Original CPU s | Grouped CPU s | Original wall s | Grouped wall s |
| --- | ---: | ---: | ---: | ---: |
| 8 | .579841 | .440549 | .579877 | .440588 |
| 9 | .583861 | .446867 | .583943 | .446911 |
| 10 | .576103 | .439569 | .576117 | .439581 |
| 11 | .603346 | .455666 | .611816 | .458658 |
| Total | 2.343151 | 1.782651 | 2.351753 | 1.785738 |

The two panel pairs saved 23.7420% and 24.0972% CPU, 23.7426%
and 24.3864% elapsed. Pooled speedups were 1.31442× and 1.31696×.
The mix of widths 73–85 follows the experimental schedule.
Physical search widths have different weights. These timings
compare the two serialized CUDA schedules. The earlier
[wide CPU implementation](gfn_family_four_mark.md#timing) uses
different arithmetic and batch inversion.

### Would the lower price eliminate tests?

The [previous terminal scenario](gfn_family_join_height.md)
uses a common arithmetic premium of about 0.599866%, field GRH,
a model for survival and prime yield, retries, deterministic proof
and independent replay. Keep its .500089126765061 delivery target.
At 84.375 bits, subtract the first $2^{26}$ windows from
356,472,542,425. The remaining 356,405,433,561 have a timed
charge of 1,475.350246 T4-years, including both reserves.
The 5,568,834,900 batch setups cost 74.197121 more. At every
cutoff multiply only the timed portion by the hypothetical ratio r.
The independent Decimal calculation instead prices the entire
screen at r and restores the missing fractions of setup fees.

| Relative yield | Timed assumption | Depth | Full tests | Grants | Conditional T4-years | Saved vs same yield |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Current | 84.375 | 1,548,532 | 3,084,904 | 92,111.947095 | — |
| 1 | Half CPU reduction | 84.5625 | 1,545,090 | 3,078,064 | 91,925.020827 | .202934% |
| 1 | Slowest panel | 84.75 | 1,541,664 | 3,071,256 | 91,721.845558 | .423508% |
| 1 | Pooled CPU ratio | 84.75 | 1,541,664 | 3,071,256 | 91,713.095333 | .433008% |
| 1 | Free timed work | 85 | 1,537,119 | 3,062,223 | 90,010.118825 | 2.281819% |
| .99 | Current | 84.375 | 1,564,182 | 3,116,006 | 93,026.201518 | — |
| .99 | Half CPU reduction | 84.5625 | 1,560,705 | 3,109,096 | 92,837.223539 | .203145% |
| .99 | Slowest panel | 84.75 | 1,557,244 | 3,102,218 | 92,631.996582 | .423757% |
| .99 | Pooled CPU ratio | 84.75 | 1,557,244 | 3,102,218 | 92,623.246357 | .433163% |
| .99 | Free timed work | 85 | 1,552,653 | 3,093,094 | 90,917.574855 | 2.266702% |

Under nominal yield the pooled ratio .760792198 would save
352.915289 years at the original cutoff and another 45.936473
by screening deeper, giving 1.004349× overall. At 84.75 bits
the preceding and funded scores are .5000890335848912 and
.5000892588243412. At .99 yield they are .5000889582798818 and
.5000891812770935. The two price calculations agreed on all
490 cases. Taking the least cost difference divided by the
additional timed charge over the deeper points gives the first
tie at 84.4375 bits with reductions of 2.288936% and 1.211781%
respectively. Repricing on both sides by $10^{-12}$ confirmed
both transitions.

Keep **93,490.705158 conditional T4-years** as the working reference.
A matched device comparison would have to include setup, memory
traffic, synchronization and the actual mix of widths. Even free
timed work saves at most 2.282% here through 85 bits. A larger
improvement requires cheaper full tests, higher yield or a
different screening domain.

### Reproduction

Use the [offline environment](gfn_direct_sass.md#reproduction)
and the [three public inputs](gfn_family_four_even_census.md#replay)
for the second command. The first uses the archived payload and
the local Clang sm_75 frontend. Run with assertions on a single
low-priority thread.

~~~sh
nice -n 19 python -B gfn_family_four_roots.py
nice -n 19 python -B gfn_family_four_roots_price.py live.bin ranks.bin check-ranks.bin
~~~

The first complete run including compilation used 11.25 CPU /
11.67 wall seconds on M4, peak RSS 172,703,744 bytes. Repricing
used 10.19 CPU / 10.26 wall seconds, peak RSS 261,554,176 bytes.
Development runs and independent checks were additional. All
measurements were offline.

The public checkout repeated the complete comparison on the same
64 windows. CPU time fell from 2.283882 to 1.754636 seconds
(23.1731%) and elapsed time from 2.284103 to 1.755355 (23.1490%).
All 64 windows improved again. The replay took 11.03 CPU / 11.68
wall seconds. Its price run took 10.22 CPU / 10.34 wall seconds
and matched all 29 output lines using the original frozen panel
times. This checks repeatability on the same hardware and inputs.
