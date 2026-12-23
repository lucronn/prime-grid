# Routing a proof attempt with an integer sum

## Protocol · 2026-12-19

Use the unmodified integer product \(W\) of the
[five counts](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfive.md). Try to use
its positive support without extracting that
support. First weight every slot in order by
a distinct binary place. At the first jointly
occupied slot a prime contributes exactly one.
Use only a fair reversal within the first occupied
grid, testing the price of the **First** schedule
of the [one-position plan](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.md).
Allow arbitrary carries after the selected place.

Then group the draws into \(k=1,2,4,\ldots,1024\)
blocks of \(r\) starts each. Weight the integer
sum of each whole block by one radix-four place.
Recover only the index of the first nonzero digit.
On that block use the earlier single binary-field
word on one unary form to recover up to two primes.
Charge every ordinary false mark, but use the
divisibility by 32 of all other composite products
to protect against a carry from the immediately
preceding block. Compare omitting that allowance.
Use both widths at the extended wheel and seek .50
after the joint .002 loss. Compare upper tag counts,
total starts, maximum integer precision and the
available annual acquisition seconds. Check the
previous block length as a control.

Test first-slot reversal on every prime placement
through eight slots. Exercise the block selector
on complete small lists with products 0, 1, 32
and 243, including earlier unmarked composite
blocks, carries from two blocks back and later
false marks. Compare against direct summation,
the admissible event, the selected block and
number of prime positions. Require failures when
omitting the last precision bit and when protecting
two previous blocks indiscriminately. Evaluate
the five products at actual small grid positions
and test routing followed by circle decoding.
Use short low-priority local arithmetic only.

### Refinement after the first run

The best total number of starts at either width
used two blocks. The first digit alone should
decide which block to read. Test replacing its
full fivefold product by the square of the
Eisenstein count alone modulo four. Compare
the number of ordinary marks modulo four on each
miniature grid. Require a disagreement on using
the unsquared count. Retain the earlier controls.

## No list extraction in the integer expression

Write \(W\) for the product of the five positive
counts and \(C\) for the first count \(4u^2+3v^2=N\).
At every physical position
\[
 [N\text{ prime}]\le [W>0],\qquad
 C\equiv0\bmod2 \ \Longrightarrow\ 32\mid W .
\]
For the second implication suppose \(W>0\).
Every prime to odd exponent splits in all five
fields and every other prime contributes an odd
ideal factor. Thus every positive count has the
same two-adic valuation as \(\tau(N)/2\).
In particular the five counts are simultaneously
even if \(C\) is even. Each prime has \(W=C=1\).

Pad every draw to \(u\) slots, setting unselected
slots to zero. Use a fair bit to read the slots
of each grid in ordinary or reversed order,
keeping the draw order. If there are \(L\) slots
in total, form
\[
                    H=\sum_{i<L}2^iW_i\bmod 2^L .
\]
If the earliest jointly occupied position is a
prime, the index of the low set bit of \(H\) is
exactly its slot number. All preceding terms
vanish in the integers and all later terms have
higher valuation. A zero word gives failure.

The [First policy](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.md) bound still
holds with this one random bit. On the first grid
with \(s>0\) occupied positions, if it has any prime
the probability that a prime is at the chosen end
is one for \(s=1\), at least one half for \(s=2\)
and at least zero thereafter. Thus it is at least
\([Z>0]-(s-1)/2\), the pointwise bound sufficient
for \(f(p)\) there. The chosen grid is independent
of the reversal. This needs 19,728,272 bits for
14,132 narrow starts or 27,894,798 bits for 1,251
wide starts. One could use this scalar to choose
the proof position without reporting any lists,
provided the scalar itself can be evaluated.

## One radix-four digit per block

Take \(k\) blocks of \(r\) consecutive independent
starts and read
\[
         H_k=\sum_{i=0}^{k-1}4^i\sum_{j\text{ in block }i}W_j
                       \pmod {4^k}.
\]
Read the first nonzero radix-four digit. A zero
word or digit three may be declared a failure.
On the selected block alone read the
[48-bit circle sum](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md) weighted
by the ordinary parity \(C_j\bmod2\) with
[active ranks](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md) local to that
block. Recover up to two positions, select one
and run a proof and independent replay.

Credit the event that block \(i\) has one or two
primes, its predecessor if present has **no primes**,
and all still earlier blocks have **no jointly
occupied positions**. Debit any ordinary false mark
anywhere in the batch. Then the predecessor has
sum divisible by 32, so its contribution is zero
through radix-four digit \(i\). All still earlier
terms are zero. The current digit is the exact
prime count, and its circle sum contains just these
positions. The events for different \(i\) are
disjoint. A sum of 32 two blocks earlier could
contribute two to digit \(i\) and cannot be ignored.

Use the [same rounded-down and rounded-up
moments](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.md) with \(U=.000101876216\)
or \(.001630019452\) an upper on the prime mean.
Let \(f_0=.000000006873\) or \(.00000010996\)
be the enlarged ordinary false-mark upper including
endpoint, sampling and proof errors, respectively.
Set \(x=1-U+B_2/2\). The [coupled lower](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
for one or two primes in a block is
\[
    L_r=r(A-B_2/2)x^{r-1}
           +\binom r2(A-B_2)^2x^{r-2}.
\]
The code checks the derivative condition
\((r-2)A^2<(2A-3B_2)(1-U)\). The second term
is zero at \(r=1\). Independence of starts and
the union bound within a grid now give the floor
\[
  L_r\left\{1+(1-U)^r
             \sum_{i=0}^{k-2}(1-m)^{ri}\right\}
                         -.002-kr f_0 .                            \tag{1}
\]
Here \(m\) is the joint occupancy upper per draw,
and the .002 allowance covers both reads together.
Using \(m\) in place of \(U\) would demand a fully
empty predecessor. All powers are rounded outward
in units of \(10^{-30}\) after floating-point
selection of the block size. The code checks the
preceding size when positive and ensures one
block fits \(2^{24}+1\) tags. The table samples
the 22 comparisons. Column three omits the carry
credit, column four includes it.

| Width | Blocks | Earlier \(r\) | New \(r\) | Total draws | Upper tags in one block | Floor, down |
|---:|---:|---:|---:|---:|---:|---:|
| 1,024 | 1 | 7,898 | 7,898 | 7,898 | 11,025,608 | .5000060147 |
| 1,024 | 2 | 4,211 | 3,552 | 7,104 | 4,958,592 | .5000750586 |
| 1,024 | 4 | 2,293 | 1,938 | 7,752 | 2,705,448 | .5000634459 |
| 1,024 | 16 | 643 | 589 | 9,424 | 822,244 | .5001926835 |
| 1,024 | 1,024 | 11 | 11 | 11,264 | 15,356 | .5060691767 |
| 16,384 | 1 | 593 | 593 | 593 | 13,222,714 | .5001515617 |
| 16,384 | 2 | 314 | 254 | 508 | 5,663,692 | .5001830613 |
| 16,384 | 4 | 174 | 140 | 560 | 3,121,720 | .5007638610 |
| 16,384 | 16 | 51 | 45 | 720 | 1,003,410 | .5027930775 |
| 16,384 | 1,024 | 1 | 1 | 1,024 | 22,298 | .5157197847 |

## The two-block simplification

For both widths the fewest starts here occurred
at two blocks. Then (1) becomes
\[
                   L_r(1+(1-U)^r)-.002-2r f_0 .
\]
This special case needs no joint-support estimate.
It follows by crediting one or two primes on the
first block, or an empty first block followed by
one or two primes on the second. At the two previous
block lengths 3,551 and 253 the respective bounds
are below .499984213 and .499011741.

Only the first block needs a selector. A **two-bit
sum on a single form** suffices,
\[
       \sum_{j\text{ in first block}} C_j^2\bmod4 .
\]
Each even count contributes zero and each odd
count one. On the credited event choose the second
block for zero and the first for one or two.
There is an equivalent implementation with at
most two circle reads. Read the first block. If
its word is nonzero use the decoded positions,
otherwise read the second block. On the credited
event a nonempty first block has a decodable,
nonzero word. The latter implementation avoids
the sum of squared counts. Which costs less
depends on the price of the two kinds of read.
A separate prime-researcher verified the two
disjoint events and the decoder logic. Use distinct
occurrence tags even on repeated draws. Bound the
second read error conditionally on the selection
history, or include both potential errors in the
joint .002 allowance.

**Resource limits.** The two-block plans take
at most 1,573,470,366,144 or 112,517,304,556
random start bits and 1,012,625,472 or 72,411,844
wheel digits in table width order. They use the
same extended wheel and supply above
\(2^{221490615}\) distinct primes under Dirichlet
GRH. Reserve 75 days, two setup and decoding hours
and the same modeled 86.06894–109.21294 T4-days
for proof and replay. Charge every start, long
lift, mask, integer selector or extra word, full
coefficient query, decode and retry against the
remaining 15,612,801–17,612,443 seconds. Dividing
by all slots of both blocks gives 1.574–1.776
or 1.378–1.555 seconds per upper slot, respectively.
All floors presume the required full reads can
meet the budget. The bit lengths alone give no
such timing guarantee.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryroute.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryroute.py) checked 510
reversal patterns and 1,620 synthetic eligible
block events. Of these 255 used the predecessor
divisibility and 1,015 included a later false
mark. One less bit failed four times. Protecting
two predecessors unconditionally failed 40 times.
On the 384 miniature grids at \(M=5,k_0=6,d=3,s=2\),
retain only the 1,079 selected positions coprime
to 5005. All 727 eligible low-bit reads passed.
The selector and a circle of order 17 recovered
138 singletons and 107 pairs, 54 in later blocks.
The sum of squares matched the ordinary mark
count modulo four on every grid. Omitting the
square failed on 119 grids. The original run and
the refinement together used .23 M4 CPU seconds,
.26 summed wall and 26,312,704 bytes peak RSS.
