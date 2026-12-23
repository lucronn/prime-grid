# A direct sixteen-coefficient square for generalized Fermat primality tests

## Protocol before compilation · December 21, 2026

The [octet study](gfn_warp_floor.md) deferred this route because
each terminal adds 64 wide products. Try eliminating *both*
the terminal split and join including their permutations, deep
twiddles and corrections. Turn off the alternating inverse swap
at the parent only. Test an entire square at the two physical
inputs against the current alternating octet, with the original
recovery, endpoints and costs. The change targets the arithmetic
repeated throughout approximately 333 million steps per job.

* Use the natural squared root and signed 64-bit dot products.
  Reduce the high word safely. An independent range check
  found a legal-word overflow in the unmodified reduction.
  Try (i) recentering the last three weights, (ii) shifting
  the high word before subtraction for the four longest
  wrapped rows, (iii) folding their wide differences directly.
  Use the old reduction only where the full bound passes.
  Count all corrections. Keep the original registers and
  barriers outside the terminal. Compensate for the missing
  inverse level by doubling the old recovery weights.
* Compare Clang sm_75 counts with the existing alternating
  version, including all columns and the same 770-instruction
  charge per ordinary carry thread. Require fewer virtual
  instructions and global loads, no added synchronization,
  calls or virtual locals. Also compare product widths and
  counts with each wide multiply charged twice, and record
  middle live registers. Prefer the least work passing the
  signed bounds. Test the full-width host path if a static
  improvement survives. For a new device experiment require
  either a 1% whole-step proxy decrease or evidence that the
  memory or register change merits an independent trial.
* Verify all eleven fields on signed extrema, run the overflow
  witness and independent comparisons to literal parent squares.
  Use the existing UBSan checks for all 23,068,672 output words,
  mutation of the deep root, wrong scale and the connected
  carry, draw, wrap and export paths for both shift values.
  Charge changes to dispatch or carry before drawing timing
  conclusions. This experiment uses one low-priority local
  thread and no cloud allocation.

## First result and follow-up protocol before the padding test

The high-word guard uses 2,282 middle instructions against
2,382, but peak virtual liveness jumps from 104 to 142 words.
In the compiled direct version 30 shared addresses, each a
pair of 32-bit words, span the central peak. The two stride-one
masks now coincide, so the compiler can keep the same addresses
for both sides of the square.

For a logical word \(256g+16r+c\), use the address
\(260c+16g+r\). This adds four words between columns. Now
both the stride-one and stride-256 indices can use additive
offsets. Try this with the guarded direct terminal and the old
octet as a matched control. Keep the same warp ownership and
all orientation masks. Require a one-to-one mapping, aligned
vectors, all 32 banks per transaction, no new synchronization,
no intervening read/write races and room for three resident
blocks within 64 KiB. Use a pitch of 256 as a bank-conflict
control. Check scalar and vector instruction counts and
liveness. Run the connected checks for each improved version
with central peak no worse than the unpadded octet. Count any
gain against the best matched octet as well as the original.
Use the existing compiler and hardware criteria.

## Direct terminal and recovery

Let \(n=2^{21}\), \(R=2^{32}\), \(K=R/4\). For the natural
last split root \(W\), put \(T=W^2\) in the field of order q.
Compute each coefficient of \(x^2\bmod (X^{16}-T)\) by summing
over \(i\le j,\ i+j\equiv k\bmod16\). Double the first
operand when the indices differ. For \(i+j\ge16\), the larger
index is at least 8. Use \(z_j=T x_j\bmod q\) for that operand.
This takes eight preweights and 136 wide products instead of
72 wide products plus the deep split and interpolation.
Only the quotient of the natural squared root is stored in
the last table. Its signed root is recovered by rounding.
Every stored quotient round-trips during host table creation.

The original last split evaluates the two halves at \(W,-W\).
Squaring and using unnormalized sums and differences gives
twice the direct result for ordinary orientation. At a formerly
swapped parent let the two direct results be \(A,B\) and the
parent root be \(w\). The reversed splits give \(2A/w,-2B/w\)
because their last squared roots are \(w,-w\). The swapped join
therefore returns \(2(A+B),2(A-B)/w\). Remove the stride-one
orientation mask, disable that swap at depth three of base
8192 and use its ordinary inverse root. Both cases now have
the same ratio. Thus the transform scale is \(n/(16R)\).
The [recovery plan](gfn_warp_quartet.py) doubles the previous
weight in each field and checks the compensated identity.
An independent enumeration checked 720,896 parent matrices
and 1,441,792 child roots. In 704 sampled parent pairs
(seed 202612211737), retaining the old swap failed for all
352 reversed pairs. Dropping the factor of two, changing
the parent sign or using the unsquared root failed all 704.

### Signed bounds and damage tests

The [alternating forward bound](gfn_warp_floor.md#range-proof)
at the last full split is \(11q/8\). One correction centers
each word within \(q/2\). Nearest-integer root quotients and
rounded products give
\[
 |z_j| \le (1/2+q/(4R))q < 4q/7.
\]
There are sixteen ordered contributions to row k and
\(b=15-k\) wrap. For every partial sum,
\[
 |s|\le (4+bq/(8R))q^2 < 2^{63}.
\]
After cancellation of the low word by the signed representative
\(c=s(2-q)\bmod R\), the raw value is
\(h-\lfloor cq/R\rfloor\) for \(h=\lfloor s/R\rfloor\).
Indeed \(q(2-q)\equiv1\bmod R\) for these eleven fields.
The raw magnitude is bounded by the numerator bound divided
by R plus \(q/2\). From row 4 onward the minimum headroom
is over 1.21 million signed units.

For rows 0–3 replace h by \(h+q\) when negative and \(h-q\)
otherwise before subtracting the high correction. Since
\(|h|<3q/2\), the result lies within \(q+\lceil q/2\rceil\),
strictly below \(2^{31}\). Fold with
\(U(x)=x-q\lfloor x/K\rfloor\) using unsigned low words.
All rows now lie in \((-q/8,9q/8)\). At inverse depth three
both the shifted sum and the difference have magnitude below
\(5q/4\). Lifting negative sums and using the floor product
both give values in \((-q/4,5q/4)\). Even two like outputs
paired at depth two give magnitudes below \(3q/2\), where
the full fold restores the original bounds. The alternate
wide correction requires this full fold one level earlier.
The centering alternative recenters weights 13–15 to leave
at most ten copies with a rounding expansion.

For \(q=1224736769\) the following actual root slots break
an unguarded signed subtraction. The last input alternates
sign by coefficient. Narrowing each raw value changes its
field residue. The fixtures also run through the compiled
terminal against a literal ordered product.

| Slot | Input magnitude | Row | Raw | Guarded and folded |
| ---: | ---: | ---: | ---: | ---: |
| 36 | 612343361 | 0 | 2159265866 | 934529097 |
| 69 | 612351936 | 3 | 2153310885 | 928574116 |
| 69 | 612351936 | 3 | −2153310885 | 296162653 |

An independent high-word implementation (seed 202612211653)
checked 52,848 outputs and 792 inverse boundary cases using
natural roots, signed edges, centering thresholds, alternating
and random inputs. All matched. A separate doubled-scale
reciprocal version matched 67,616 outputs on 4,226 vectors
(seed 202612211632). Omitting that scale failed 56,352
nonzero outputs. The selected code uses the high-word guard.

## Shared addressing and compiler controls

In the pitch-260 layout each column occupies the interval
\([260c,260c+255]\). The last address is 4155. The stride-16
vectors are aligned because their masks are multiples of four.
In a group of eight lanes c varies modulo eight. At stride
256, varying c modulo eight and r modulo four supplies the
whole bank index. At stride one the 32 logical lanes supply
\(16g+r\bmod32\), with c either fixed or toggled by eight,
which contributes zero extra bank offset. Both stride-one
masks are zero in the direct square. The same lane reads and
next writes every used cell. Independent enumeration for
each terminal checked 16,384 transfers, 12,288 reuse events
and 1,024 transactions. Cross-warp counts were 3,584, zero,
zero and 3,584 in order. At pitch 256, 768 transactions
collapsed to four banks. Three blocks of 16,624 bytes
require 49,920 bytes after rounding to 256-byte units.

A single combined offset followed by vector and cell
extraction cost 2,422 / 2,301 middle instructions for
octet / direct, with 100 / 141 peak virtual words.
Splitting the offset first works because the extra scalar
displacements are divisible by four. This lets Clang fold
them into shared instructions. Also compare the project's
[earlier row layout](gfn_ring_alternative.md#middle-pass)
on both terminals, retaining the original columns throughout.
The row layout uses 17,408 bytes per block. Its stride-one
bank argument still holds when the mask is always zero.

| Middle layout and terminal | Middle PTX | Global loads | Product score | Peak words | Whole step | Saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original octet | 2,382 | 80 | 894 | 104 | 8,033,501,696 | 0% |
| Direct, recentered weights | 2,287 | 78 | 946 | 142 | 7,896,531,456 | 1.704988% |
| Direct, guarded high word | 2,282 | 78 | 946 | 142 | 7,889,322,496 | 1.794724% |
| Direct, wide fold | 2,289 | 78 | 954 | 142 | 7,899,415,040 | 1.669094% |
| Pitch 260, octet | 2,271 | 80 | 835 | 70 | 7,873,462,784 | 1.992144% |
| Pitch 260, guarded | 2,181 | 78 | 892 | 81 | 7,743,701,504 | 3.607396% |
| Previous rows, octet | 2,245 | 80 | 822 | 61 | 7,835,976,192 | 2.458772% |
| Previous rows, guarded | 2,156 | 78 | 888 | 72 | 7,707,656,704 | 4.056077% |

The product score counts every mul or mad once and every
wide form a second time, including address operations.
The emitted opcode breakdown matters. In the matched row
comparison, signed wide products increase from 76 to 146,
unsigned wide products decrease from 47 to 38 and sixteen
64-bit low products disappear. The direct square saves
**1.637569%** against the row octet and **1.648084%**
against the pitch-260 octet with the same placement.
More wide products may cost more than the saved operations.
All eight variants use two block and two warp barriers,
32 scalar and eight vector shared accesses in each direction,
and zero virtual local accesses or calls. The cooperative
check at shifts one and four and multipliers one and three
matched all eight non-middle kernel counts and barrier
profiles. Ordinary carry uses 770 instructions, the two
cooperative bodies 4,325 and 4,028.

A [prior T4 test](gfn_ring_address.md#device-result) changed
both columns and middle addressing on the octet. A virtual
5.707223% saving accompanied a 0.753921% loss against the
faster control and excessive drift. This test cannot identify
the effect of the middle alone. Require a direct native
comparison with actual register, occupancy, spill and elapsed
time readings. The middle runs separately from the cooperative
columns. Its allocation needs three blocks on each T4 SM.

## Full-width checks and price sensitivity

Clang with undefined-behavior checks matched all 23,068,672
signed field outputs in each of five host replays. These were
the unpadded guarded version and both terminals on each of the
two padded layouts. Each replay passed four connected boundaries
for \(d=55826137939\) at shift four and five for
\(d=425666959249\) at shift one, with all nine positive wrap
mutations detected. Wrong scale was rejected at every nonzero
reference word. Damaging one root changed 1,966,080 outputs
in direct mode and 1,835,008 in octet mode. Table storage
across eleven fields fell from 71,513,728 to 19,609,216
bytes. Each padded direct replay also checked 16,896 terminal
outputs against the literal product over all fields, eight
root positions and twelve input patterns. The cases repeat
across layouts. These are arithmetic checks on synthetic data.

For a continuous interval of t steps and middle count M use
\[
 W(t,M)=11\cdot2^{17}t(1039+M+1022)
    +770((t-1)2^{21}+8257\cdot256).
\]
Compute \(d(t)=1-W(t,2156)/W(t,2382)\). This is
4.06255208% for 1,584 mixed steps and 4.06255195% for
1,537 plain steps. A conversion fraction f scales the
[original rates](gfn_ring_interval_cost.py) by \(1-fd(t)\).
Hold every other campaign fee fixed including screening,
draw, export, proof, verification, recovery and audit.
Use the [same workloads and probabilities](gfn_wave_quantile.md)
at nominal and .99 density. These are sensitivity cases.
The actual change may be negative.

| f | Density | T4-years | Saved years | Reduction | Speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 112,729.032848 | 0 | 0 | 1 |
| 0 | .99 | 113,852.375993 | 0 | 0 | 1 |
| .25 | 1 | 111,631.671008 | 1,097.361840 | .973451% | 1.00983020× |
| .25 | .99 | 112,743.917557 | 1,108.458436 | .973593% | 1.00983165× |
| 1 | 1 | 108,339.585488 | 4,389.447360 | 3.893804% | 1.04051564× |
| 1 | .99 | 109,418.542250 | 4,433.833743 | 3.894371% | 1.04052178× |

An independent rational calculation used the two published
caps C, width credits G, upper block counts B and retry counts D.
With \(L=8388608\), mixed steps are \(324804230C-G-LB\).
Plain steps including reserve are \(8388607C+LB+1.05D\,2^{20}\).
Multiplying each by its rate and d, adding and dividing by
31,557,600,000 gives 4,389.447360407 and 4,433.833743284
T4-years at full conversion. Price credit remains zero.

Next compare the original octet, the previous row layout
on its own, and the same rows with direct arithmetic. Keep
the original column and carry implementations except for the
required recovery weights. Check decoded endpoints separately
for each arm. Require the [existing sustained timing and
pricing gates](gfn_ring_interval.md#timing-gates) on both
shifts. The [separate split replication](gfn_ring_interval.md#replication-on-shift-four)
and [screen extension](gfn_wave_extend.md) have distinct
experiments and costs.

## Reproduction and resource use

From the project directory, run the [driver](gfn_direct_sixteen.py)
with the command below. Omit the final option to repeat the
pitch-260 pair as well. Use --static for compiler, arithmetic
bounds, transfer and price checks alone.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_direct_sixteen.py --row-only
~~~

| M4 run | CPU seconds | Elapsed seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Initial static comparison | 3.21 | 3.71 | 150,208,512 |
| Unpadded high replay | 19.98 | 21.06 | 352,010,240 |
| Pitch-260 pair including static checks | 40.73 | 43.75 | 352,010,240 |
| Row pair with all compiler and price checks | 76.81 | 80.45 | 369,278,976 |
| Rational cross-check | 1.15 | 1.27 | 69,844,992 |

The table records the timed main runs. Exploratory compiler
and read-only probes are additional. Independent sampled
orientation, reciprocal and high-guard checks used about
1.4 CPU seconds combined. No GPU allocation in this experiment.
All six prior free T4 setup receipts and source maps rechecked
after extending the recovery helper. Zero metered charges
and the meter reported idle.
