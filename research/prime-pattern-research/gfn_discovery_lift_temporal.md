# Accumulating the correction check across 128 carry tiles

## Protocol · December 23, 2026

The [priority model](gfn_discovery_lift_priority.md) leaves
.869 µs with a free within-block reduction of the b partials.
The 16 inputs of each old partial span four warps. Widen the
[alarm](gfn_discovery_lift_alarm.md) to $W=65,536$ and
$L=N/W=32$. Every fixed carry lane then owns one offset for
all 128 active tiles. Accumulate the weighted b values over
time instead. Check a single root, two adjacent compatible
roots, and a pair whose ratio has order 1,024. The latter
choice comes after the initial [distance audit](gfn_discovery_lift_wide_alarm.md)
found new three- and four-term misses for single roots.
Keep the independent endpoint check for every version.

* Construct the signed emission and one or two running
  accumulators. Compare every word on the two q fields and
  both 484 and 538 controls using multipliers 1 and 3. Include
  signed extremes, dense random lifts, short missed patterns
  and the earlier weight-five miss. Use seed 20261223741.
  Prove accumulator and merge bounds. Independently evaluate
  the two projections without a fixed-width full-group sum.
* Reuse the existing four-layer forward packet for both
  sibling projections. Require one set of eight-term partials,
  check each second-root multiplier and reject a wrong weight.
  Compare both projected squares with a complete field square.
  On the 538 B wave and successor, form tentative emissions
  before the alarm is available. Recover from the saved input
  if needed. Check all outgoing planes, level shifts, parity
  and feedback using the original draws. Keep the ordinary
  field outside the decision.
* Verify all lane owners and epoch contacts on the 132-round
  dispatch. Count warp sectors, temporary storage, weight
  loads, accumulator publication and both merges. Compile
  against virtual sm_75. Compare incremental rates for both
  aggregate and peak visits. Test the cost of wider adds and
  a spill. Require a positive margin before device work.
  No campaign credit without a sustained matched run.
  One low-priority CPU thread, released controls only.

### Final-stage protocol after the first replay

Both roots flagged all 32 groups of the wave and none of
its successor. The virtual fused sweep gave three extra
sites per tile for two running sums. At an assumed 128
visits per final group and the old tiny-square price, the
projected margin was 1.088 µs. Replace that allowance with
two arithmetic kernels followed by a vote. Sum 64 b partials and
256 sibling partials per offset with one warp, including a
further Montgomery reduction. Compute the twisted square
and signed predecessor directly with 32 lanes per output,
splitting at 16 to avoid overflow. Verify the exact scales
and all discrepancies in the ordinary and recovered controls,
and check the compiled virtual prices including the sparse
tail, sector counts and final decision. Include the cost of
one additional carried operation. Retire any negative design
under the stated schedule.

## Results

Accumulating across time removes the within-block reduction
of the b corrections. It cuts the b partial requests from
2 MiB to **.25 MiB for one root or .5 MiB for two**. One root
weakens the sparse-error guarantee. Two suitably chosen roots
restore detection through four signed units per new group and
can share the entire forward sibling calculation. They still
admit an eight-unit error in both fields. The optimistic
two-root margin is .917 µs per eligible update after the
explicit final vote. Even one additional instruction per
carry word reverses the result at these prices.

### Lane and time ownership

For upper carry group g, warp $4i+k$ and lane $8j+l$, the
[strip layout](gfn_discovery_lift_ports.md#four-eight-column-strips)
has physical row and column

$$
r=(g\bmod8)+32\lfloor g/8\rfloor+8i+128j,\qquad c=8k+l.
$$

At active tile a the coefficient index is
$4096r+32a+c=32(128r+a)+c$. Therefore for a root z of
order $2W$ the required correction projection is

$$
 (P_z b)_c = \sum_{r=0}^{511} z^{128r}
  \underbrace{\sum_{a=0}^{127} b_{4096r+32a+c}z^a}_{A_{r,c}}
  \pmod q.
$$

The [carry routine](gfn_discovery_lift_temporal.cuh) finishes
the last diagonal term of Fb with unsigned low-word arithmetic.
It uses that same b to accumulate $A_{r,c}$ in a signed
64-bit register pair. The loop skips the four gap epochs.
The replay checks the physical row and column bijection and
all 2,097,152 tile positions. Each adjacent group of eight
lanes writes two aligned 32-byte sectors per root at the end.
There is no per-tile publication of b.

For two roots keep two wide sums and one selected q emission
record per lane. The record depends on j and the multiplier,
which stay fixed in the sweep. Each warp reads one common
pair of signed weights per tile. The 128-entry table occupies
1,024 bytes. The carry test supplies the inputs of the last
multiply-add, h and the signed predecessor in a synthetic
16-byte record. Its loads are present in all packet controls.
The comparison requires those operands to be live in the
integrated carry. Storing a new record for every word would
add two full 32 MiB passes.

### One set of sibling partials

The [column packet](gfn_discovery_lift_column.cuh) already
forms an opposite-root value for each quartet. At width
65,536 use first exponent $128r_0+2p+s$, with row offset
$r_0\in[0,8)$, pair index p and tile side s. Successive
registers add 1,024. For $z=t\lambda$ and $\lambda^{1024}=1$
the whole eight-term partial at t changes by one multiplier
$\lambda^{128r_0+2p+s}$ at z. This holds for both halves
of the 16 registers. Apply the multiplier at merge. The
[distance study](gfn_discovery_lift_wide_alarm.md) checks all
weight indices. Substituting the first projection for the
second fails on the dense controls.

The two tested choices for z are the adjacent compatible
root and $t^{129}$. Both have $z^{W/4}=-\rho$. The second
choice detects the published weight-five misses. Compatible
roots share all of those misses. A, B single-root minimum
weights are respectively three and four at the new width.
For $t,t^{129}$ the least missed weight is between five and
eight inclusive. Weight counts signed units with multiplicity.
The guarantees apply to a group of 65,536 positions, which
combines 64 old groups on A and 32 on B. Retain the
[independent check](gfn_discovery_lift_blocks.md) and final proof.

### Signed bounds and final decision

Let $R=2^{32}$, $H=R/2$ and $M(x)$ be signed Montgomery
reduction. Here $q^{-1}=2-q\bmod R$. Use the difference of
the high words of x and $q\,\operatorname{center}_R((2-q)x)$.
For $|x|\le B$ the magnitude is at most
$\lfloor(B+Hq)/R\rfloor$. All bounds below were checked
with integers in the [connected replay](gfn_discovery_lift_temporal.py).

| Limit | A | B |
| --- | ---: | ---: |
| Absolute b | 3,964,215 | 4,217,867 |
| 128-term b partial, upper in $10^{18}$ | .280 | .295 |
| Eight-term sibling, upper in $10^{18}$ | 5.998 | 5.847 |
| First reduced b partial | 616,126,531 | 614,980,243 |
| First reduced sibling | 1,947,489,507 | 1,907,456,055 |
| Second reduced b block | 1,183,398,743 | 1,172,098,539 |
| Second reduced weighted sibling | 1,681,391,619 | 1,657,798,659 |
| Direct half-square reduction | 1,827,255,398 | 1,799,551,519 |
| Final absolute discrepancy | 1,019,885,434 | 1,004,104,161 |

The partials use the [earlier limits](gfn_discovery_lift_column.md)
times the number of terms and the largest centered weight.
Group eight reduced partials, multiplying b by its row weight
and the second sibling by its phase. The signed sums fit
64 bits. At the second weighted sibling reduction only, bias
the high word h by $h-q\lfloor h/2^{30}\rfloor$ before
subtracting the high product. This changes the answer by
a multiple of q and bounds its magnitude by
$q+(q-2^{30})+\lceil q/2\rceil$. The unadjusted rule gave
2,360,539,801 on A and 2,238,005,789 on B on bounded stress
inputs. Adjusting once per block avoids biasing all eight
inputs separately.

The 64 b and 256 sibling blocks per offset have scale
$R^{-2}$. One warp sums each set across lanes then applies M
to each total. With incoming scale $\sigma$ write
$X=R^{-3}\sigma P_z x$ and $B=R^{-3}P_z b$ modulo q.
Compute the wrapped copy $zX$ by multiplying X by the
centered residue of $zR$ then applying M. For output c of
$J_zX^2$, lane i uses index $(c-1-i)\bmod32$ and the
wrapped copy exactly when $i\ge c$. Sum products in each
half warp first. Both signed 16-term sums fit. Reduce each
by M and add them in a wide register to give
$Y=R^{-1}J_zX^2$.

For $U=T/q$ and $\gamma=(2SUF(-\rho))^{-1}\bmod q$ use
the centered constant $K=R^4\gamma/\sigma^2\bmod q$.
The signed comparison is

$$
 M(KY-B)=-R^{-4}\left(P_z b-\gamma J_z(P_zx)^2\right)\pmod q.
$$

Its absolute bound is strictly below q, so a zero word
is an exact zero of the [projected error](gfn_discovery_lift_folded.md).
A vote warp reduces the nonzero flags. The sibling stream for
an incoming square was formed by the preceding forward. Keep
it separate from the next, tentative sibling until the vote.

### Arithmetic trials

The CPU harness checks both q values, both 484 and 538,
multipliers 1 and 3 and both root pairs in all 16 combinations.
It checks the signed emission, independent weighted projections,
all 524,288 retained words against a complete q square, and
both 32-word sibling squares against direct twisted convolution.
The [retained reconstruction](gfn_discovery_lift_column.py)
uses the same interpolation as before. The CPU decision uses
ordinary sums. A separate NumPy replay reconstructs both
64-bit shuffle words, all XOR trees and the vote on the actual
inputs. All signed discrepancy values and decisions matched.

The connected 538 B test uses the $t^{129}$ companion. The
tentative carry and q output are produced before the decision.

| Update | Wrong lifts | Nonzero groups, first / second | Level offsets after acceptance | Field words checked |
| --- | ---: | ---: | ---: | ---: |
| Coherent wave, ×1 | 126,035 | 32 / 32 | 0 | 23,068,672 |
| Successor, ×3 | 0 | 0 / 0 | 523,588 | 23,068,672 |

The first vote discarded a different tentative q output.
The saved q input, ten other transfers and identical draws
restored the next state. Both accepted states agreed in all
fields, parity, carries and adjusted levels, with normalized
feedback within $2^{-31}$. The replay shares the other ten
transfers with the reference. Full device recovery also needs
their original inputs or a checkpoint if they are overwritten.
These synthetic trials give no estimate of the trigger rate.

### Cost at the previous pooled rate

The [price replay](gfn_discovery_lift_temporal_price.py)
compiles Clang virtual sm_75 at 8, 16, 32 and 128 active
tiles. It compares ordinary expressions and an explicit wide
multiply-add. Reading the two weights into one aligned record
before the instructions keeps one vector load per tile.
Separate references in an early pilot generated two loads.
No spill or register conclusion follows from virtual code.

| Sites | No check | One standard | Two standard | One fused | Two fused |
| --- | ---: | ---: | ---: | ---: | ---: |
| 128-tile sweep | 1,696 | 2,086 | 2,347 | 1,960 | 2,095 |
| Increment per tile | 0 | 3 | 5 | 2 | 3 |
| Fixed increment per lane | 0 | 6 | 11 | 8 | 15 |
| Merge eight b partials | — | 117 | 212 | 113 | 190 |
| Merge eight sibling partials | — | 85 | 138 | 85 | 142 |

The compact forward has 710 sites versus 423 for the
already-folded control. Specializing the old 2,048 width
likewise gives 709, so the apparent change from the earlier
760 is explained by compile-time indexing. The explicit
final normalization, direct decision and vote have 154,
95 and 29 sites. Charge all branches. The first two kernels
use one warp per root and offset. The final one uses one warp.

Start with the [split schedule](gfn_discovery_lift_priority.md).
Replace the 337 forward increment by 287 and replace the one
b accumulation in the carry by the measured per-tile increment.
Remove the earlier merge and small-square prices
$1/16+2/32+(157.375+128)/2048$. Add the fixed sweep difference
plus one q factor load per lane over 128 tiles, 64 b merge
warps, 256 sibling merge warps and the three final stages.
For the peak proxy also price the setup on 32 of 40 blocks
and round each separate merge and final launch to multiples
of 40 warps. Treating virtual increments like the prior
visit tariff is a sensitivity assumption.

| Checks | Aggregate room | Peak room | Limiting µs | Maximum full-step replay rate |
| --- | ---: | ---: | ---: | ---: |
| One, ordinary | 1.074775 | 1.285788 | 1.673115 | .048421% |
| Two, ordinary | −1.385675 | −1.757425 | −2.735805 | 0 |
| One, fused | 2.063056 | 2.521140 | 3.211585 | .092945% |
| Two, fused | .588935 | .713279 | .916802 | .026533% |

The single-root rows are arithmetic sensitivities with weaker
protection. At two fused checks, even one additional operation
per carry word leaves −.411065 aggregate and −.536721 peak.
A store and reload per tile leaves −1.411065 and −1.786721.
One extra microsecond per update also consumes the margin.
The price excludes device launch latency, staging changes,
actual register allocation, recovery and memory stalls.

For two roots the b and sibling streams together use 1.5 MiB
of partial writes and reads. Temporal weights request 2 MiB
of warp sectors, q factors .03125 MiB and sibling weights
.5 MiB. The first merges broadcast their own weights.
At the final normalization each warp reads 10 words per lane
at stride 32. The sector comparison counts one ideal read per
word versus eight times that many requested bytes. The
two decision operand loads traverse 32 records of 12 bytes.
Including these, the extra requests over the original field
are 32.778 MiB with ideal normalization and 33.325 MiB with
strided normalization in the fused case. Cache hits can reduce
off-chip traffic. There is no measured T4 saving.

### Reproduction

Use [the existing LLVM harness](gfn_dither_columns_ptx.py)
and the pinned CPU environment. The host arithmetic runs
with undefined-behavior traps. On one low-priority M4 thread
the arithmetic used 16.24 CPU / 16.78 elapsed seconds and
1,218,871,296 peak resident bytes. The price replay used
2.12 CPU / 2.18 elapsed seconds and 135,970,816 peak bytes.
Pilots and repeat runs are additional.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_discovery_lift_temporal.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_discovery_lift_temporal_price.py
~~~
