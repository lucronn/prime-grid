# Register tiles for a shifted radix-four square

## Protocol · December 23, 2026

Price the length $m=2^{20}$ packed complex square with
$X^m=i$ per $2m$ original real words. Hold the
[36-operation correction](gfn_discovery_lift_lazy.md#cost-of-replacing-the-second-product)
and [298-span check](gfn_discovery_lift_blocks.md#when-the-arithmetic-could-win)
fixed. Compare the 73-operation estimate with three-shear
rotations, two roots per shifted butterfly and a direct
terminal quartic. Charge two conversions, global and shared
transfers, root fetches and block synchronizations. Price
scalar external feedback with a separate producer and
consumer, then vary fusion and packing. Split the calculation
at the ideal arithmetic-only bound and the first static
schedule that includes movement. Report how much additional
work each schedule tolerates before exceeding the folded
113.70 target.

* Tile 256 rows and 4,096 columns. Compare single complex
  transfers with paired transfers, 16 and 64 complex register
  groups, and two 16-way groups per lane. Check every address
  in a representative block for bijectivity, alignment and
  128-byte shared-memory bank coverage on both sides of each
  exchange. Check the internal global transfers by warp.
* Compare the terminal formulas with a direct reduced square,
  including a signed shift by X. Check generic complex inputs
  with a fixed seed and every fourth-root twist in small
  lengths. Reject a formula on absolute error over $10^{-11}$.
* Treat a layout with an indexing defect as invalid. Treat
  counts exceeding either break-even as losses under that
  tariff. Quantify the room for address generation, spills,
  instruction expansion and integration on any survivors.
  Keep static counts separate from GPU timings, numerical
  accuracy at physical size and campaign savings.

Use a single low-priority CPU thread, no new candidate labels,
no holdout access and no accelerator work.

## Result

The paired layout with a direct shifted terminal costs
**110.703125** modeled lane instructions per original real
word with the 36-operation correction. That leaves **2.999099**
for all omitted costs. A 31-operation correction would instead
give **105.703125**, leaving **7.999099**. The conventional
73-result network loses even on the paired layout. Actual
device throughput and error recovery remain open.

The [replay](gfn_discovery_lift_radix_cost.py) solves for the
zero of the earlier group margin by dividing the 109-core
margin by its per-operation slope. It recovers 113.702224
with the folded check and 115.435318 without. One unit is
65,536 warp visits per step. Arithmetic sensitivities below
use binary32 operations with one visit per multiply,
addition, FMA, conversion, exchange, vector transfer or
barrier instruction at warp issue. This grants single
instructions for wide multiplies and accumulates in the
inherited correction and free static signs and swaps.

## Arithmetic

At one node take the four children $z=w i^j$. Use input
digit exponents $k-1$ and inverse exponents $k-2$ with
$0\le k<4$. Across the ten digits the forward shift is
$-(m-1)/3$. Squaring doubles it and inverse indexing adds
$2(m-1)/3$. The factors $i^{\pm j}$ and $i^{2j}$ are
fixed quarter turns. For the other factors both directions
use $w,w^2$ and conjugates. Choose the parent angle
in $[-\pi,\pi]$ before division by four. Two pairs of
shear constants fit one four-float load. For a rotation
by $\theta$ do

$$
x\gets x-y\tan(\theta/2),\quad
y\gets y+x\sin\theta,\quad
x\gets x-y\tan(\theta/2).
$$

Twenty layers at $(16+3\cdot4)/8$ per real, two results
per real for squaring and one for scaling give 73. Three
FMAs per rotation give $(16+3\cdot3)/8$ per layer and
65.5 total. Both prices include one explicit power-of-two
scale per real. For input integers in units of $2^{-31}$
and output quantization in units of $2^{-17}$ the combined
factor after the unnormalized inverse is $2^{-65}$.

### Direct terminal

At the innermost node $z^4=t$, let $a,b,c,d$ be the
four complex coefficients. The two digit shifts cancel
locally. For $H=td$ the ordinary reduced square is

$$
(a^2+tc^2+2bH,\ 2ab+2cH,\ b^2+2ac+dH,\ 2ad+2bc).
$$

Precompute $2a,2b,2c$ in six scalar adds. Three squares
take nine operations using those doubled components for
the imaginary parts and a multiply and FMA for each real
part. Charge eight for $H$ and $a^2+tc^2$ after the
squares, then seven four-operation complex products
including accumulation. Total 51. Applying J, multiplication
by X, at this same node gives the more useful order
with $K=tc$,

$$
(2aH+2bK,\ a^2+cK+2bH,\ 2ab+2cH,\ b^2+2ac+dH).
$$

The two squares, three doublings, two twists and eight
products cost $6+6+8+32=52$. The terminal they replace
costs $2\cdot25+4\cdot4=66$ per eight real words. Thus the
J network costs **63.75**. The 51-result alternative needs
a separate signed crossing if the consumer requires J.
These formulas use the units digit. Moving this shift to
the most significant digit would multiply by $X^{m/4}$.

The replay compared both formulas against all sixteen
ordered terms of the direct reduced square, using binary64
complex arithmetic. For each of the $m/4$ twists satisfying
$t^{m/4}=i$ at each length 4, 16, 64, 256 and 1,024 it
used eight random inputs per formula. The largest absolute
error in 5,456 trials was $9.931\cdot10^{-16}$ or less.
This checks the algebra independently of FP32 rounding.

## Tile schedule

Take a $256\times4096$ packed complex image. The forward
column kernel processes the four leading radix-four
digits, the row kernel the remaining six, square and
six inverse digits, then the inverse column kernel
finishes. Each block covers 4,096 complex values. The two
column kernels each work on 16 consecutive columns. The
fused middle block takes one row. Forward layouts run in
reverse order on inverse, with a global boundary on each
side of the row kernel.

In the paired layout a thread holds 32 complex values.
Write the block coordinates as $u,v,w$ in $[0,16)$,
$w=2W+w'$ and $v=2V+v'$. A four-float transfer holds
both $w'$ values. Each phase computes two independent
16-point transforms per thread, retaining a pair index.

| Phase | Thread | Register indices | Transform direction |
| --- | --- | --- | --- |
| First | $8v+W$ | $u,w'$ | $u$ |
| Second | $8u+W$ | $v,w'$ | $v$ |
| Last, middle only | $8u+V$ | $v',w$ | $w$ |

In a column block $16u+v$ is the row and $w$ the local
column. In a middle block $256u+16v+w$ is the column.
The first exchange uses four-float slot $128u+8v+W$.
The second uses $135u+17V+8v'+W$. The latter gives
different banks to eight lanes varying W on the write
and eight varying V on the read. It takes 34,560 shared
bytes, the larger of the two buffers reused in place.
Across both outer kernels and the middle there are six
shared reorders, each a write and read. Charge a barrier
between write and read and one before reusing live scratch.
That gives one barrier per column kernel and seven in
the middle.

The single layout instead keeps 16 complex values per
thread and uses two-float transfers. Its second exchange
uses $271u+17v+w$. The deep layout uses paired columns
and a middle block of 64 threads with one 64-by-64
transpose each way, in two-float slots $65u+v$. The
replay enumerated every slot, both owners and each
128-byte bank group. Internal global transactions are
aligned and contiguous in every group. Padding raises
the single and deep middle scratch to 34,688 and 33,272
bytes. All three middle layouts exceed 32 KiB. With
64 KiB of shared memory per SM only one middle block
fits, giving eight, four and two resident warps for
single, paired and deep respectively before other
limits. Paired data alone need 64 scalar registers per
thread, deep data 128.

## Complete static comparison

Every quoted core includes two conversions and four
scalar external transfers per real word for producer
write, predictor read, predictor write and consumer read.
Within a 16-point group a lane needs one root record for
the first radix-four layer and four for the second.
The two streams share these records while $w'$ stays
in registers. The last phase has two separate prefixes,
retaining terminal records through the square. Thus the
paired schedule consumes $8\cdot5+2(1+4+1)=52$ records
per 64 reals. A direct terminal can load just the single
complex twist in the same instruction slot. A 64-point
group uses $1+4+16=21$ records, or $2(1+4)+16=26$
for both directions with terminal reuse.

| Layout | Internal global | Shared | Root loads | Barriers | 73 core | Shear core | 51 terminal | 52 J terminal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Single | 2 | 6 | 1.4375 | .28125 | 124.71875 | 117.21875 | 115.34375 | 115.46875 |
| Paired | 1 | 3 | .8125 | .140625 | 119.953125 | 112.453125 | 110.578125 | 110.703125 |
| Deep | 1.5 | 3 | .84375 | .0546875 | 120.398438 | 112.898438 | 111.023438 | 111.148438 |

Paired movement is 64 MiB of global values, 96 MiB
of shared values and up to 26 MiB of root requests.
Cache behavior determines how many of those bytes reach
DRAM. At a hypothetical 320 GB/s, streaming all 90 MiB
through DRAM would take 0.295 ms. The visit tariff gives
about 0.286 ms for the entire 113.70 core at the reference
5.269105 ms step. Check memory traffic before relying
on that tariff.

For the paired J terminal, two-float producer and consumer
accesses throughout would take two external operations
per word, yielding 108.703125 with the original correction.
Four-float access throughout gives 107.703125. Full fusion
with free interchange gives 106.703125. These require
corresponding carry layouts. With scalar feedback the
remaining allowance is only 191 whole extra instructions
per 64 reals across all three kernels, or 511 with the
31-operation alternative. Address generation, root
indexing, sign materialization, register spills, expanded
integer operations and alarms must share this allowance.
For example one extra address instruction on each of the
192 paired shared transfers per thread would already use
three operations per real. Inspect compiled code and time
the full chain before awarding a saving.

## Follow-up protocol · XOR indexing

Retain the padded controls and substitute an XOR permutation
at the last shared exchange in each middle block. Check
both sides and every bank group under the existing rules,
including a deep variant permuting only the four bank
bits of the vector index. Require exactly 32,768 bytes
of scratch per block. Charge one, two and three extra
address instructions per affected transfer. Also check an
explicit factorization into a lane-dependent base, reused
XOR masks and constant instruction offsets. Price only
within-pass address reuse in that case. Compare with the
same folded threshold under both correction prices.

### XOR results

All four middle layouts passed bijectivity and bank checks
at **32,768 bytes per block**. The replacement vector
addresses are

| Layout | Last shared exchange | Warps in two blocks |
| --- | --- | ---: |
| Single | $256u+16v+(w\oplus v)$ | 16 |
| Paired | $128u+8v+(W\oplus V)$ | 8 |
| Deep | $64u+(v\oplus u)$ | 4 |
| Deep, low bits | $64u+(v\oplus (u\bmod16))$ | 4 |

Each XOR permutes the low bits and is its own inverse
for a fixed higher coordinate. For the paired exchange,
varying W on the write or V on the read covers all eight
four-float bank groups exactly once. For the deep layouts
only the low four bits of a two-float slot select the bank
pair, so XOR on four bits suffices. The first exchange
when present keeps its original mapping.

These warp counts assume a full 64 KiB shared carveout,
no extra shared allocation or reservation, and sufficient
registers and block slots. At 65,536 registers per SM,
two single blocks permit at most 128 registers per thread
before allocation rounding. The other layouts still face
per-thread limits and spill risk. Check actual residency
from the compiled middle kernel and device configuration.

### Address charges

Only one reorder each way changes. Two directions times
one write and one read add four affected vector accesses
per vector, hence one per real on paired and two on single
or deep. For the paired write use base $128u+W$. XOR it
with V and add the fixed instruction offset $8v$. For
the read use base $128u+16V+V$, XOR it with W and add
$8v'$. Each pass uses eight masks including zero. For
each nonzero mask the two values of $v'$ can use the
same XOR result with different immediate offsets. The
inverse reverses those roles. This gives $4(8-1)/64$
or **0.4375** extra XORs per real. The replay verified
the corresponding base, mask and offset decomposition
for every lane and vector on both sides of every layout.

The following totals use scalar feedback, the direct J
terminal and 36 for correction. The first three columns
charge the specified number of extra instructions per
affected transfer. The last columns instead reuse XOR
results within each pass and grant directly encodable
immediate offsets.

| Layout | One | Two | Three | Reused | Reused with 31 correction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Single | 117.468750 | 119.468750 | 121.468750 | 117.343750 | 112.343750 |
| Paired | 111.703125 | 112.703125 | 113.703125 | 111.140625 | 106.140625 |
| Deep | 113.148438 | 115.148438 | 117.148438 | 113.117188 | 108.117188 |
| Deep, low bits | 113.148438 | 115.148438 | 117.148438 | 111.617188 | 106.617188 |

Three per affected paired transfer with 36 correction
exceeds the folded threshold by 0.000901. Paired reuse
leaves 2.561599 or 7.561599 at the two correction prices.
That allowance must still cover base formation, byte
addressing, instruction encoding limits and the other
omitted costs above. The XOR calculation assumes a
zero-based or suitably aligned shared buffer. Its static
occupancy ceiling gives no timing credit.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_radix_cost.py
~~~

One low-priority M4 thread used 0.91 CPU / 0.95 wall
seconds and 79,986,688 peak resident bytes in the original
audit. The expanded XOR replay used 0.93 CPU / 0.96 wall
seconds and 80,150,528 peak resident bytes. No accelerator
work or new labels. Keep the existing conditional estimate.
