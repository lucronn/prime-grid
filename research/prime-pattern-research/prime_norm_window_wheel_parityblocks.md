# One-bit queries on shuffled blocks with a fixed total position budget

## Protocol · December 20, 2026

Remove every nonlinear polynomial between a supplied positive
norm count and the reply on the [two-offset draw](prime_norm_window_wheel_twooffsets.md).
Retain all 16 panels, 36-bit early sieve, \(l=524288,M=364989\),
one guarded proof and replay. Keep the full uniform shuffle
order of the \(K\) selected slots, including dummies. Use
only parity of an unweighted sum of the ordinary positive
representation counts over part of that order. Compare with
the [earlier parity descent](prime_project_arms.md) and
the 20-bit control with two offsets, 226,483 positions per
panel and 22 replies. An actual producer of such parities
is the outstanding question.

* Within a panel require at most \(m\) binary replies and
  \(K\) total addressed positions including all rereads.
  Guarantee recovery on any singleton and no nomination
  on a blank. On the blank path query disjoint blocks
  until the first odd answer. Search it by querying the
  smaller half at each step. For a block followed by \(j\)
  replies bound its length by \(2^j\). Minimize the number
  of pairs in a common block by equalizing lengths subject
  to those capacities. Check the remaining position budget.
  Prove or refute optimality in this query model even for
  adaptive programs using other overlaps.
* Lower bound the chance of any odd block by the earlier
  prime mean less one charge per selected pair and one
  more per selected pair in a common block. Test transfer by
  centering the entire success flag before convolution.
  Do not reorder the subset after shuffling. Try deliberate
  adverse grouping by original rank. Check empty, overfull,
  dummy and repeated labels and both sides of each threshold.
* On \(18\le m\le1024\) find the minimum sufficient cap
  in \([226000,235000]\) when feasible and maximize the
  all-in service rate. Hold the two-offset update at +1 µs
  per prime and panel. Charge one more microsecond per
  addressed slot, one per slot of the largest block for
  control, one byte per slot and reply at 320 GB/s, and
  one second per reply. Retain all setup, list generation,
  failed paths and verification. Include .01, 10 and 100 s
  reply-cost sensitivities. Require at least .4% saved
  against the old 5.2853007185062 s quote at one second,
  and quantify the speed needed to beat the newer 20-bit
  plan. Retain failures.
* Independently enumerate small admissible partitions and
  complete flags, include a failed naive equal partition,
  same-group cancellation, shuffled and nonshuffled pairs,
  and actual positive representations on two reduced ranges.
  Use only cheap deterministic controls and symbolic large
  parameters on one low-priority M4 thread. No physical
  search, fitting, GPU or cloud.

### Added transfer control

The first grid chose 174 replies at the one-second price,
with .500000023037 using the centered absolute error. Test
the prime-researcher's refinement charging the mean signed
error and the second moment separately. Compare an explicit
finite concavity bound at and beyond the negative truncation,
measure the price-grid effect, and recheck both adjacent
probabilities and chosen lengths. Keep the earlier result
for comparison. Use the original transfer assumptions.

## Result

At one second per reply the highest service allowance on the
grid is **5.320855180 s per requested position**. It uses at
most 2,784 one-bit replies and 3,624,224 positions in total.
The reader needs only the parity of a sum of ordinary norm
counts. It dispenses with the degree-six polynomial and
individual weights in the 20-bit interface. At the same
per-position price as that newer interface it loses 5,401 s.
A .02801% increase in throughput would pay for the difference.
The physical comparison depends on acquiring both types of sum.

### What must be computed

Use [both rounded offsets](prime_norm_window_wheel_twooffsets.md)
on the 100-million-digit line. Keep the fixed wheel to
\(2^{25}\), the live mask to \(2^{36}\), no prior exclusions,
the same two shared wide uniforms, and private denominator
and numerator draws per panel. There are over \(2^{173058861}\)
prime lifts per fixed rank and slope under Dirichlet GRH.
The 16 panels each have \(l=524288\) raw slots. If the
live length is \(S\), pad to \(\max(S,364989)\) and take
the first \(K\) slots of the uniform shuffle including dummies.
Keep that order throughout.

For a consecutive part of the shuffled list, return the
parity of the total number of positive pairs \(x,y\) with
\(x^2+2y^2=N_i\) over its real entries. A prime contributes
one. A squarefree composite contributes zero or an even
power of two. Charge the earlier repeat event over the
entire raw draw, so all replies are valid on its complement
regardless of how queries are chosen. This is a linear
functional modulo two of the ordinary counts.

### Optimality in the binary query model

Consider any deterministic adaptive parity program for one
panel that makes at most \(m\) queries, counts each addressed
slot on each use toward a cap of \(K\), returns no position
on the all-zero input and recovers every singleton. Fix all
private random coins for a guaranteed program. On the blank
path each slot must appear at least once or its singleton
is indistinguishable from the empty input. The budget then
forces a partition, each slot appearing **exactly once**.
A pair inside the same block follows the blank path.
If \(j\) queries remain after a block, its length is at
most \(2^j\), because its possible singletons all give the
same first nonzero answer. These arguments still apply
when later queries on the nonempty path overlap.

Order the blank-path blocks in reverse. Saturate capacities
\(1,2,4,\ldots\) while at or below the mean size still
needed. Balance the remaining lengths to differ by at most
one, shorter blocks first in reverse order. This minimizes
\(\sum_i b_i(b_i-1)\) under the capacities. Moving one
position from a block at least two longer to a shorter
unsaturated one strictly reduces the sum. Empty or unused
queries can be padded to \(m\) blocks of capacity \(2^j\).
On this grid \(K\ge m\), so the minimizer uses all blocks.

On a blank answer advance to the next block. On an odd
answer descend within that block by querying the smaller
half. Keep it on odd, the other half on even. This always
finds a marked position whenever any block is odd, including
arbitrary overfill. A block of size \(b\) needs at most
\(\lceil\log_2 b\rceil\) more replies and at most \(b-1\)
more positions by induction on the larger half. The suffix
after a saturated block has exactly \(b-1\) positions. At
the first balanced block the full smaller powers ensure
the same inequality. Each successive length in reverse
increases by at most one. Therefore **all** paths fit both
caps. This attains the minimum unavoidable number of missed
two-element supports for the stated program class. With
cross-panel queries, blank-path guesses or other oracles
the argument would need new assumptions.

### Chance of reaching a proof

For \(J\) selected primes and block counts \(J_i\),
\[
 1_{\exists i:\,J_i\ {\rm odd}}
 \ge J-\binom J2-\sum_i\binom{J_i}2 .
\]
The formula is exact through two hits and the right side
is nonpositive from three onward. For a fixed pair of real
primes conditional on both being selected, its same-block
probability is \(\rho=\sum b_i(b_i-1)/(K(K-1))\).
This requires the private uniform order. Reordering by raw
index could concentrate pairs in one block.

In the notation of the [reference rectangles](prime_norm_window_wheel_twooffsets.md)
write \(A=l(p_--2^{-60})/D_*\) and
\(d=\binom l2\lambda p_+^2/(M(M-1))\).
The uniform lower bound for a hit on one reference panel is
\[
        a=AK-d\left(K(K-1)+\sum b_i(b_i-1)\right).
\]
The minimized collision term is increasing in \(K\) and
goes up by at most \(2K\) on adding one slot to any available
block. The score therefore increases up to 235,000 because
\(A>4\cdot235000d\). There is no assumption of independent
prime labels.

### A second-order transfer

Given the two original wide draws, let \(h_*\ge a\) be
the reference probability of any odd block in one panel
and \(h\) the actual probability, before finite and repeat
debits. Write \(e=h-h_*\). On the enlarged box subtract
one half from the underlying conditional hit function and
extend by zero outside. Both kernels have mass one and
all shifts stay in this box. The centering therefore leaves
the error on the input box unchanged. The two-dimensional
multiplier bound \(2\delta\) gives
\[
 E e^2\le\delta^2(1+2^{-80})(1+2^{-88}).
\]
For the signed mean, compare any two fixed shifts of the
uniform base box. The relative loss of overlap is at most
\(R/V+T/R=2^{-80}+2^{-88}\). Averaging the shifts gives
the same bound on \(|Ee|\).

Conditional on the wide draws the outcome probability
is \(F(h)=1-(1-h)^{16}\). For \(g=16\),
\[
 F(h)\ge F(a)+F'(a)e-\binom g2 e^2 .
\]
Indeed \(h\ge a+e\), and on \([0,1]\) the magnitude of
the second derivative is at most \(g(g-1)\). When \(e<-a\)
the right side is decreasing as \(e\) moves further left
and is already nonpositive at \(-a\). The total debit
from this transfer is below \(1.60\cdot10^{-19}\).
Even charging the centered first absolute moment would
only subtract \(5.832\cdot10^{-10}\) and gives identical
winning cells. Deduct the separate .002002192036 for all
the earlier guard, arithmetic, finite-sampling, execution
and repeated-factor losses.

### Charges and controls

Of the 31,557,600 s year keep 75 days of reserve, setup
of 9,400 s per panel, .0010003 s per raw position, one
guarded base-3 primary, a separate base-6 replay and
handoffs. Each power uses 332,192,807 squares and at most
110,910,907 small products. Use the 177,992,335-byte tape,
52,709 padded prime batches and the full additional
microsecond for the second offset. The
[supplied-residue timings](prime_norm_window_wheel_offsetpilot.md)
cover a subset of the arithmetic. After the common work
19,286,758.669621 s remain. Deduct \(16m\) replies at the
stated price, one microsecond for each of \(16K\) positions
plus the largest block, and \(16(K+m)\) bytes at 320 GB/s.
The all-in remaining rate must cover computing parities,
failed and repeated queries, and all adaptive access.

| Seconds/reply | \(m\) | \(K\) | Total replies | Net previous | Net floor | s/position |
|---:|---:|---:|---:|---:|---:|---:|
| .01 | 984 | 226488 | 15744 | .499998473567 | .500000005381 | 5.322190802 |
| 1 | 174 | 226514 | 2784 | .499998492168 | .500000023620 | 5.320855180 |
| 10 | 62 | 226583 | 992 | .499998478201 | .500000008682 | 5.317266476 |
| 100 | 29 | 226789 | 464 | .499998525275 | .500000052739 | 5.302383225 |

The one-second plan uses 16 blocks of 1,378, 147 of 1,377,
then one each of the powers of two from 1,024 down to one.
The same-block probability of a shuffled pair is .0060474484.
At the earlier 5.2853007185062 s per position the saving is
128,857.33 s or .40832% of a year (1.00410×). At the newer
5.3223455492 s it costs .01712% extra (speed ratio .999829).
At .01, 10 and 100 s per reply the respective throughput
increases needed against the newer quote are .00291%,
.09552% and .37648%. The 18-reply plan also passes with
228,006 slots per panel. Seventeen replies cannot cover
even the lower end of the cap interval.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_parityblocks.py
~~~

The [replay](prime_norm_window_wheel_parityblocks.py) verified
1,099 capacity-limited allocations, 8,406 complete flags,
including 394 nonempty all-even cases, 5,040 permutations
and 2,100 Taylor inequalities with 756 clipped cases. A
naive four-block split of 12 positions used 14 positions
and six queries. A fixed adjacent pair hidden in one block
on seven slots cancelled on 720 permutations. On
\(N=17+72j\) over 320 consecutive indices starting at
501 and 5008, sieve by 5, 7, 11 and 13. Each interval
retained 183 labels with 89 and 78 primes. Two odd
composites on the first interval had repeated factors.
Direct positive representations supplied the query bits.

Two M4 runs used .27 CPU and .30 wall seconds, peak RSS
22,069,248 bytes. Independent checks of all 1,099 small
allocations, the suffix condition at \(K=226483\) and
9,696 Taylor cases used .03 CPU and .05 wall seconds,
peak RSS 17,235,968 bytes. No GPU, cloud, fitted model
or production label. The next test is an exact parity
reader on the actual shuffled input that avoids computing
each ordinary norm count individually. The full search
still has no measured benefit from these reply budgets.
