# One word per quartet across the square boundary

## Protocol · December 23, 2026

The [connected replay](gfn_discovery_lift_alarm.md) held a whole
q input and spread the inverse over four slots. Test whether one
stored word per quartet suffices at both ends. Use the same direct
31-bit predictor, parity, even q cofactor and scaled J transform.
Keep the [independent check](gfn_discovery_lift_blocks.md). This is
an arithmetic experiment on public controls. Use one low-priority
host thread and keep new candidate outcomes sealed.

* Preweight the three terms of each q emission by the quarter root
  power. Check signed Montgomery accumulation, both retained and
  opposite projections and their actual branch squares, including
  the scaling that changes with the even cofactor. Bound all sums
  before reduction. Compare against the ordinary unscaled q plane.
* Try spreading the returned word r into just the first two slots
  as $(r/2,r/(2\rho),0,0)$ and just the first as $(r,0,0,0)$.
  Account for the provisional sibling in the second rule. Reject
  any discrepancy from a direct full transfer, after correction
  and level adjustment, on accepted and replayed test inputs.
  Compare every alarm group with the projected integer error.
  Include a wrong-sibling control and reproduce a weight-five miss.
* On a trigger, restore q without reading that input plane. Derive
  the missing digit using five S residues plus one other T residue,
  and independently using five S residues and normalized feedback.
  Test both endpoints, signed extremes, random values and a damaged
  auxiliary residue. Include a counterexample to using S alone.
* Test the 484 and 538 plans at both fields A and B, length 128,
  with multipliers 1 and 3 in succession against integer convolution
  and direct powering. At physical length use the 538 coherent wave
  on B followed by its first successor. Require a real trigger on
  the wave. Test both spreads and archive all failures. Use the
  draws from seed 20261223104. The oracle may hold the full input
  and the reference square for comparisons only.
* Count global requests on all four edges of the transform,
  recovery storage, lane reductions and possible extra passes.
  Require a positive margin after charging overhead for a timing
  proposal. Treat the existing model as a comparison and give
  no campaign saving without sustained hardware evidence.

### Layout test after the arithmetic pilot

The pilot reproduced both physical outputs and found about
126,000 bad decisions on each wave. A preliminary layout check
suggests that a warp owning four eight-column strips could
keep each quartet in one warp. It also indicated 22 MiB of
extra draw and parity requests in natural order. Test these
consequences in a separate [layout replay](gfn_discovery_lift_ports_layout.py).

* Check the staged 142-epoch launch for the two fields, grouping
  two tiles into one compact packet. Test strict dependencies,
  the wrap, changed slots and whether removing **all** q column
  work reduces the peak of the per-block role costs. Compare this
  case with the published aggregate saving and test a schedule
  with both compact and ordinary tasks.
* Enumerate every regular position in the proposed four-strip
  map. Check the two carry predecessors, projected addresses,
  packed return, byte sectors and partial counts. Transpose the
  draw table and pair parity bytes half an image apart. Require
  exact recovery of every original index, the original draw
  and parity request counts and complete coverage. Charge any
  required data conversion separately.
* Count the compact q array passes and middle roots, real
  square and both streams of partials at width 2,048. Report
  aggregate and peak sensitivities, overhead before recovery,
  and a failure condition for either. These models do not
  determine elapsed time. No hardware request.

### Dispatch challenge before trying a shorter schedule

Ten full fields and a quarter field take 5,248 column jobs at
8,192 words per job. The lower bound is 132 epochs on 40 blocks.
Try a queue with earlier forward jobs first and two gaps inside
the consecutive carry sequence. Require strict dependencies and
at most two root banks per block, with a check of every assigned
slot. Compare aggregate work and the sum of per-epoch maxima
with the 142-round dispatch. Count idle places. Grant no cost
discount for the shorter loop or for possibly cheaper compact
arithmetic. Treat the compact transform itself as unimplemented.

## Arithmetic results

**One retained word per quartet works at both ends in this
replay.** The [CPU experiment](gfn_discovery_lift_ports.py) used
a separate alarm input of 1,024 words at physical length.
Both spread rules recovered the coherent wave and processed
its successor cleanly, matching all 92,274,688 emitted field
words across four comparisons. A known five-term error still
passes the alarm. The shorter column assignment below fits the
job count but has no elapsed measurement on hardware.

### What the carry needs

Use the [quarter method](gfn_discovery_lift_quarters.md) for
$C=dS$, $P=C^n+1$, $n=2^{21}$, $T=qU$, $Y=X^{n/4}$, $Y^4=-1$.
The two test fields are A = 1,102,053,377 and B = 1,092,616,193.
Let $\rho$ be the retained root and $FG=q$ with $F(\rho)=0$.
The retained square gives $r=c(\rho)$ for $c=x^2$ in each
quartet. Substituting $c_0$ for c in the provisional transfer
requires only $c_0(\rho)=r$ for the integer lift. Indeed, with
$V_q=2U$ the difference between real and provisional transfers
satisfies $2SU\delta=J(c-c_0)\bmod q$, where J is the signed
predecessor. The right side vanishes at $\rho$. At the other
three roots G vanishes, so $G\delta/q$ is integral. The
[wrapped predictor](gfn_discovery_lift_recode.md) can use the
resulting provisional word with the same signed bounds.

Choose $t^{w/4}=-\rho$, $L=n/w$, and let $P_t$ reduce modulo
$X^L-t$ over q. The [folded check](gfn_discovery_lift_folded.md)
for a predicted half lift b and true half lift $b^*$ is

$$
P_t(b-b^*)=P_t b-
 \frac{J_t((P_t x)^2-P_t c_0)}{2SU F(-\rho)} .
$$

The two-slot choice $c_0=(r/2,r/(2\rho),0,0)$ has the correct
retained value and zero opposite value, so $P_t c_0=0$.
A single nonzero monomial cannot vanish at a nonzero root.
The one-slot choice $c_0=(r,0,0,0)$ instead needs the weighted
sum of the returned r over $w/4$ positions per group. Omitting
that term changed the syndrome in every one-slot test. Prefer
the two-slot choice for the cost study.

Precompute the three centered weights in position i of a quartet

$$
R\sigma\rho^i(2aU,-C,1)\pmod q,
\qquad R=2^{32}.
$$

Here $\sigma$ is the original input scale and $a=1,3$. Form
each dot against the corrected q word, h and Jh. Sum even
positions into A and odd ones into B. Montgomery reduction
of $A+B$ and $A-B$ yields the scaled retained and opposite
inputs. Finish the latter with the $w/4$ weighted sum before
discarding any corrected words. At each square the test checks
the original inverse scale times $k/2$ for the
[even cofactor](gfn_discovery_lift_lazy.md), with k the old
cofactor multiplier. This is a normalization check against
the exact host implementation of the branch.

For each field, plan and scalar, sum all twelve absolute
weights times their individual limits, using the direct
predictor bound plus $\lfloor(q+\|F\|_1)/2\rfloor$ for the
corrected q word and 10,800,829 for both carry inputs. This
sum plus $2^{31}q$ stays below $2^{63}$. Dividing by R gives
a maximum absolute reduced result of 952,418,953 across the
eight cases, smaller than either field. All wide additions
therefore fit and the combined results require no recentering
on these fixtures. This conclusion depends on their weights.

### Recovering a lost q input

For each original unscaled digit x, $|x|\le dS$, use the five
S residues and one other fixed field p. With $s_i\mid S$ put

$$
u_i=\operatorname{center}_{s_i}(x(S/s_i)^{-1}),\quad
r_0=\sum_i u_i S/s_i,\quad
h_0=\operatorname{center}_p((x_p-r_0) S^{-1}).
$$

The integer $(x-r_0)/S$ has magnitude below $d+5/2<p/2$,
so $h_0$ is that integer. The input for q is $r_0+Sh_0\bmod q$.
Both dots can use centered weights. Each has five terms below
$(1.104\cdot10^9/2)^2$ in absolute value. Restore the old scale
when feeding the device transform. The two digits zero and S
agree on all five S residues but differ at q.

With normalized feedback y the alternate recovery is
$\operatorname{round}(dy-\sum u_i/s_i)$. An input error below
$4\cdot10^{-9}$ contributes less than $2.7\cdot10^{-6}$ to
the argument even at d = 663. The replay computes the sum
in binary64 and checks agreement with the exact field lift.
It tests 4,105 inputs per plan and field at both perturbation
signs and rejects a sixth word changed to shift the quotient
by one. The two methods also agreed on every connected input.

The host holds the old planes. The
[in-place device path](gfn_discovery_direct_ring.cuh)
overwrites them. Retaining six old inputs costs 48 MiB of
capacity plus original draw access and any required parity.
A copy on every step would add 96 MiB of requests. Using
separate destinations could preserve the inputs without a
copy pass if their lifetimes fit. Retaining six forward images
instead needs their inverse transforms during recovery.
Keeping the whole old q is another option at 8 MiB of capacity,
with a full write to charge. Any speculative columns must be
discarded on a failed step before another dependent square.
A checkpoint-only solution must pay for all intervening steps.

### Replay details

| 538 input on B | Slots | Wrong decisions | Groups firing / 1,024 | Corrected words differing by multiples of q |
| --- | ---: | ---: | ---: | ---: |
| Coherent wave, ×1 | 1 | 126,017 | 991 | 0 after replay |
| Coherent wave, ×1 | 2 | 126,035 | 991 | 0 after replay |
| Successor, ×3 | 1 | 0 | 0 | 524,431 |
| Successor, ×3 | 2 | 0 | 0 | 523,925 |

Use the [.073 wave](gfn_discovery_lift_alarm.md) on B at
width 2,048 with the ninth-power root. On any discrepancy
restore the original unscaled q input, square it fully and
use its transfer with the original draws. The outgoing signed
level changes by $-2k'$ for a q-word difference of $k'q$.
Every level change, parity, signed crossing and carry matched.
Each spread advances its own normalized vector. A pilot shared
that vector between spreads. Their normalized values can differ
by $2^{-31}$ even with identical exact outputs. Separate feedback
reproduced the original counts. Adding the weight-five alias to
the actual error left the syndrome unchanged on all four tests
while changing the correction. Passing this alarm is insufficient
for certification. Keep the independent endpoint check and final
deterministic proof.

At length 128 the 16 connected comparisons checked 22,528
field words against direct integer convolution and powering.
A separate short control replaced branch squares with Python
integer convolution modulo $X^m-t$ and the real predictor with
direct convolution rounded to 17 fractional bits. All 16 passed.
At physical size the ten intact fields, projection and emission
code are shared by the trial and reference. These comparisons
test the q replacement on two inputs. They cannot estimate a
campaign error frequency.

### Additional controls after the first schedule

An independent price review found two weaknesses in the initial
132-epoch queue. Few carry outputs feed the next forward epoch
immediately, and charging the extra carry work by its aggregate
misses the concentration on 32 of 40 blocks. A trial reassignment
put each packet next to its carry whenever that epoch had the
same bank and direction available. Reproduce the ordering, check
all dependencies again and compare the inclusive cache footprint
with both earlier schedules. Report the maximum-role surcharge
on the predictor, its two carry contacts and the local alarm
work. Test a two-stage wide shuffle reduction at the carry.

## Scheduling and price

The [layout replay](gfn_discovery_lift_ports_layout.py) found
**132 rounds**, the minimum for these packet sizes and one
packet per block. The proposed wide shuffle implementation
exceeds the peak allowance even with free synchronization.
Retire that implementation under this cost test. Other carry
layouts and device rates remain open.

### Shorter schedule

On the original [142-round assignment](gfn_family_column_slots.md),
compressing four half-columns into one packet at the earliest
inverse and latest forward slots preserved all dependencies on
both fields. The largest block cost in each epoch stayed fixed
even with the entire q exterior free. That sensitivity loses
the 57.75 operations of exterior credit in the aggregate model.

For the replacement, each full half-column has $512\times16$
words. Combine both halves of two adjacent tiles in the compact
field, $128\times64$ words. Each direction needs $10(256)+64$
jobs. With 40 blocks the minimum is $\lceil5248/40\rceil=132$.
Call the complete fields 0 through 9 and the compact field 10.
Each block b may take field $b\bmod10$. The first three groups
of ten blocks also accept fields 10, 0 and 1 respectively.
The last ten need one choice. The assignment actually uses 62
of 68 allowed incidences. Bank sizes for the new transform
require a separate device implementation.

Carry tiles in order in all epochs except 0, 44, 88 and 131.
Queue the eleven inverse jobs needed for wrap initialization
first. Order the other inverse jobs by first tile of use.
After a carry release all full forward packets of that tile
and any compact packet whose second tile just finished. At
each epoch take the oldest forwards except the last 19 in
the queue, flush at 131, then fill with inverses. Assign
jobs to blocks by augmenting paths. Without this reserve
a required inverse finishes too late. The final queue has
32 idle places. A separate event replay confirmed both
2,624-job sets and all inverse, carry and forward orderings.

Within each field and direction first take available slots
one epoch from their carry, or at zero for wrap initialization.
Pair the remaining packets and slots in ascending ideal and
available epoch order. This changed 4,897 jobs. Every field,
direction and block cost stayed fixed. The table gives the
[inclusive footprint](gfn_family_four_handoff.md#charging-both-neighbors-of-a-field-sweep)
guarantee under fully associative LRU with just these work
addresses, draws, parity and bootstrap allowance. A compact
half-tile counts as 8 KiB. The new predictor arrays are
excluded. A lower guarantee alone cannot predict misses.

| MiB with guaranteed reuse | Available | 3 MiB | 3.5 MiB | 4 MiB |
| --- | ---: | ---: | ---: | ---: |
| Original | 176 | 161.40625 | 164.53125 | 169.28125 |
| Queue | 164 | 2.734375 | 9.4375 | 23.234375 |
| Near carry | 164 | 153.265625 | 155.09375 | 155.78125 |

### Four eight-column strips

For upper block group g from 0 to 31, warp $4i+k$ and lane
$8j+l$, assign row $g\bmod8+32\lfloor g/8\rfloor+8i+128j$
and tile column $8k+l$. One warp covers eight quartets, so a
single sector supplies its eight compact q values. Each retained
value is shared by four lanes. The folded b and sibling streams
have respectively 16 and four contributions per offset in a
block. At width 2,048 that offset recurs after 32 tiles. Keeping
both streams until then needs $2(32)(32)8=16384$ bytes per
block versus [11,296 free](gfn_family_column_slots.md#shared-memory-and-staging).
Publishing both streams immediately uses 4 MiB of writes and
reads combined, twice the previous partial count. The merging
arithmetic increases by $3/32$ per word. This still needs the
within-block reductions across four warps.

The three boundaries at columns 8, 16 and 24 account for
196,608 cross-warp predecessors for each of sent and h.
The [current ring](gfn_discovery_direct_ring.cuh) uses a
warp-local predecessor and alternating shared records. Keep
a record row per logical row, indexed locally by
$i+4\lfloor j/2\rfloor+8(j\bmod2)$. On regular contacts
the replay verified 256 four-word and 128 two-word service
groups at both flips and both directions. All gave distinct
banks within each group. The naive index $4i+j$ used only
nine of sixteen two-word slots per group. An upper-half
barrier after sent and another for published h edges, or
equivalent communication, still need implementation. The
seed uses the preceding row's last two positions. At the
wrap change sign after computing h.

Natural byte order takes 8, 16 and 8 MiB of regular draw,
parity read and parity write sectors on this map. For a
logical position $j n/4+u$, use array index

$$
32\lfloor u/8\rfloor+16(j\bmod2)+2(u\bmod8)+\lfloor j/2\rfloor .
$$

Use this index for each 16-bit draw and each byte of parity.
An aligned 16-bit load at the address for half the even input
index supplies the two diagonal bits. The replay checked the
inverse map for all positions, adjacent pairs, and the original
4, 4 and 2 MiB request counts. It assumes the producer already
uses this order. A separate full reorder of existing draws
would add 8 MiB per image, and converting each parity array
would add 4 MiB. Initialization, checkpoints and exports need
the same address convention.

### Where the predicted gain goes

Use [B middle roots](gfn_discovery_middle_reuse.md) at 42
sectors per warp and [packed real square traffic](gfn_discovery_lift_traffic.md).
For one removed field the four edges between carry, forward,
middle, inverse and carry have one read and one write each.
The old field uses 64 MiB plus 5.25 MiB of middle root requests.
At one quarter with proportional root traffic the same field
uses 17.3125 MiB. Add 68.375 MiB for real work and 4 MiB of
partial requests. The total increases by **20.4375 MiB**
per step on these components. With 2 MiB of partials the
increase is 18.4375 MiB. These are warp sectors before
caching. Extra alarm work, staging and recovery are excluded.
The 48 MiB array reduction is already inside this comparison.
It provides no second credit against the time budget.

Use [641, 591 and 409](gfn_family_column_base.md#whole-interval-count)
visits per inverse, forward and carry warp. Sum 16 warps
per role across all blocks for the aggregate. For the peak
proxy use 40 times the largest block per epoch. The first
drops from 82,313,216 to 78,528,512 visits, the second from
91,695,360 to 87,592,960. Loop, setup, seed, idle and barrier
changes receive zero credit. These two exterior credits are
57.75 and 62.59765625 operations per coefficient.

With the [pooled steady tariff](gfn_discovery_lift_alarm_price.md)
and 4 MiB partials the aggregate room is 7.355307 operations
or 11.450101 µs per eligible step before unpriced work.
In every active epoch a carrying block sets the maximum.
A uniform added carry operation costs $40/32$ in the peak
model. Apply this to the [31-operation correction](gfn_discovery_lift_recode.md),
two carry contacts and 1.5 local fold operations. Leave
the separate transforms and final merges at aggregate prices.
The resulting room is

$$
7.355307-57.75+62.59765625-(31+2+1.5)/4=3.57796325
$$

up to rounding. A two-stage butterfly across j with 64-bit
dots needs two 32-bit shuffles per stage. Those four shuffles
alone cost five in the peak model. The other version with
2 MiB partials has 3.671714 peak room. Eight extra operations
would consume the aggregate margin too. The shuffle test
applies to this specific mapping and tariff. It leaves the
costs of wide adds, root weights, alarm merging, publication,
recovery, spills, and the global decision unmeasured. A new
proposal would need a cheaper exchange or correction and a
connected benchmark. Keep 93,490.705158 conditional T4-years.

### Reproduction

Run each command separately with the pinned environment.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_discovery_lift_ports.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_discovery_lift_ports_layout.py
~~~

On one low-priority M4 thread the arithmetic took 6.31 CPU
and 6.55 elapsed seconds, peak 1,166,655,488 resident bytes.
The layout check took 1.19 CPU and 1.21 elapsed seconds,
peak 92,798,976 resident bytes. Earlier pilots, reviews and
replays were extra. No accelerator work or new prime labels.
