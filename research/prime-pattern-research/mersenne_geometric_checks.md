# Three geometric product checks at a proof point

A repeated-squaring test saves only its proof points. An
interior error can disappear before the next such point.
This allows a cheaper guarantee than locating or flagging
every bad sample. The [reference code](mersenne_geometric_checks.py)
certifies the **terminal residue** with three product
comparisons, even if up to two sampled transitions and
one complete check are faulty. It needs a trusted starting
residue, an even spacing, an intact unit test, and the same
immutable samples for all three checks. Recompute from the
trusted start on any failure. Keep intermediate samples
private to the span. A passing primality screen still needs
a deterministic proof and independent confirmation.

## Why the three checks work

Let \(X_0\) be the trusted unit seed modulo \(M\). Split
\(L=a+(T-1)B\) repeated squarings into an initial gap
\(1\le a\le B\) and \(T-1\) full gaps of **even** length \(B\).
For \(j=1,\ldots,T\), denote the computed sample by \(X_j\).
The transition errors and their weighted product are

\[
 e_j=X_j / X_{j-1}^{2^{b_j}},\qquad
 F(k)=\prod_{j=1}^T e_j^{(2^{T-j})^k},
 \qquad b_1=a,\quad b_{j>1}=B .
\]

Here division is only for the proof. All samples must
be units. Expanding the recurrence for \(X_j\) gives
\(X_T=X_0^{2^L} F(B)\). Thus the only required value
of the error product is \(F(B)=1\).

With at most two wrong transitions, write
\(F(k)=x^{u^k}y^{v^k}\), where \(u=2^{T-i}\)
and \(v=2^{T-j}\) for the affected positions. Use
a factor one for a missing error. For every positive
integer \(d\),

\[
 F(k+2d) F(k)^{u^d v^d} = F(k+d)^{u^d+v^d}.
\]

Both sides have identical exponents of \(x\) and \(y\).
Two values one at \(k,k+d\) therefore imply value one
at every later index of that progression. Require all
three comparisons for \(k=0,1,2\) to pass. One arbitrary
fault in an accumulator or its verification leaves two
intact comparisons. The pairs 0,1 and 1,2 propagate
by ones. The pair 0,2 propagates by twos and reaches
every even \(B\). The proof needs neither primality of
\(M\) nor an assumption on its group order.

If every check is intact, the same argument handles three
bad transitions. With roots \(u,v,w\), each satisfies
\(t^3=(u+v+w)t^2-(uv+uw+vw)t+uvw\). Apply that relation
in each exponent to propagate any three consecutive ones.
The extra protection against a damaged row uses the
two-transition limit.

## Computing the products

For each \(k\), start a separate accumulator \(J_k=X_1\).
On each remaining interior sample \(X_j\), replace \(J_k\)
with \(J_k^{2^k}X_j\). At the end compute

\[
 A_k=J_k^{2^k}X_T,\qquad
 D_k=J_k^{2^B}X_0^{2^{a+k(T-1)}}.
\]

Then \(A_k/D_k=F(k)\). Compare \(A_k=D_k\) directly.
For \(h=a+k(T-1)\), perform \(|B-h|\) squarings on
the operand with the larger exponent index, multiply
by the other operand and perform \(\min(B,h)\) final
squarings. Each check reads its own starting copy. Sharing
a corrupted transform, seed power, or mutable input could
damage multiple comparisons at once.

Check \(\gcd(A_0 A_1\bmod M,M)=1\) using reliable
arithmetic. At least one of the first two left sides is
intact. Each includes every interior sample and the
terminal with positive exponent, so a nonunit anywhere
prevents acceptance. The seed's unit property follows
from the trusted input. A protected running product of
these left sides across spans permits one final GCD if
every boundary remains provisional until it passes.
That variant requires reliable aggregation and a recovery
plan for a failed batch.

## Fault and proof controls

Two implementations, Python and independent JavaScript
BigInt, tested six transitions from seed 3 at the following
triples \((M,a,B)\).

| \(M\) | \(a\) | \(B\) |
|---:|---:|---:|
| 31 | 1 | 2 |
| 35 | 1 | 4 |
| 49 | 3 | 8 |
| 2047 | 8 | 8 |
| 127 | 1 | 14 |

At each position use all invertible multipliers from 2
through \(\min(50,M-1)\). Test every position and every
pair of distinct positions with both multipliers chosen
independently. Of 1,134 singles and 114,915 pairs, all
111,675 wrong endpoints failed at least two checks.
The other 4,374 ended correctly, including 244 accepted by
all three checks. Those accepted cases distinguish this
guarantee from [detecting the transitions themselves](mersenne_radix_five.md#detecting-two-incorrect-blocks-with-shared-products).
The independent implementation tried each of 348,147
single-row overrides and the same number of accumulator
doublings. In 4,662 cases doubling repaired the outcome of
one failed comparison. Zero wrong endpoints were accepted.

**Adverse cases.** All positions below are one-based,
all accumulator indices zero-based. The first two cases
pass the unit test even after the indicated replacement.

- Modulo 31 with \(a=1,B=3,T=6\), multiply samples 1
  and 3 by 2 and 16 during the chain. Replacing \(J_1\)
  by 13 hides the wrong endpoint 25 in place of 28.
- Modulo 127 with \(a=1,B=4,T=6\), multiply samples 4,
  5 and 6 by 3, 80 and 9. Replacing \(J_2\) by 93
  hides the wrong endpoint 72 in place of 84.
- Modulo 35 with \(a=1,B=4,T=6\), multiply the
  first sample by 15, continue correctly through the
  remaining interiors, and take the original correct
  terminal plus 7 modulo 35. Only the first and last
  transitions are faulty.
  Every comparison passes with nonzero left side. The
  GCD rejects even after replacing any single row by
  the equality \(1=1\).

At exponents 8179, 8191 and 9689 and proof powers 7 and
10, each of the six complete base-3 proofs matched its
archived digest and passed the independent verifier. The
small tests included a native checkpoint round trip.
On 65 small-modulus controls with the actual planned
span lengths and spacings, 780 injected inverse pairs
gave 2,340 exact identity ratios. The ordinary comparison
passed every pair. Both additional checks failed on all
505 wrong endpoints. The complete low-priority replay
took 12.52 s wall, 12.40 s CPU and 33,980,416 bytes peak
RSS on the M4.

## Arithmetic cost

With \(T\ge2\), the exact additional square and product
counts before the GCD are

\[
 V=3(T-1)+\sum_{k=0}^2\max(B,a+k(T-1)),\qquad U=3T+1.
\]

Each row copies the first sample, streams \(T-2\) products,
and multiplies once on each side of the final identity.
One more multiplication combines two left sides. Three
10M word buffers use 240 MiB for the accumulators. This
excludes the seed, comparison scratch and host copies.

At exponent 408,944,629 the 1,024 proof spans have lengths
399,357 through 399,360. For \(B=1056\), \(T=379\),
\(a=189\ldots192\), every span uses 4,302 extra squares
and 1,138 products. At 1.5 squares per product the extra
arithmetic is 1.505% of the main loop. The earlier eleven
overlapping checks cost 3.322% on the same price model.
The geometric construction saves **54.71% of checking
arithmetic** or **1.759% of main plus checking arithmetic**
(1.0179×), under the terminal-only requirement. The
minimum over even spacings through 4,096 at the same
price is 1.502% at 998. At exponent 332,268,407 it is
1.667% at 896. These percentages exclude the GCD,
transfers, retries, proof generation and verification.

## Full-width T4 measurement

The [GPU experiment](mersenne_geometric_t4.py) kept
the three configurations fixed from the
[earlier trial](mersenne_radix_five.md#interleaved-t4-comparison).
At \(p=408944629\), each plan passed the four short GMP
register checks. The in-place 11M plan reproduced the
two archived full registers at step 2053. All three
plans loaded that dense residue and ran through step
8581. The first 192 squares initialized each product.
Every plan then performed six blocks of 1,056 squares
and five updates. Each block had six segments of 176
steps with all six possible orders. Each order occupied
the final segment once. The clock was sampled after a
queue drain every 44 advances, including those costs
in the square times. Each row reread the materialized
sample with a fresh transform.

| Plan | Main ms/step | Update ms | Verify s | Host read/check s | Active 6,528 steps s |
|---|---:|---:|---:|---:|---:|
| 11M in place, one check | 7.96989 | 12.8718 | 8.652 | 0.846 | 61.516 |
| 11M separate, one check | 7.85123 | 11.5037 | 8.651 | 0.907 | 60.756 |
| 10M separate, three checks | 7.51772 | 61.7313 | 23.952 | 1.917 | 75.222 |

Main means cover 6,336 advances per plan. Update is time
per interior update after initialization, including all
active rows. The last column includes the first 192 squares
and copies. It excludes setup, files and the GMP product
and GCD. The 11M configurations used one stream with
graphs. The 10M plan used two streams with graphs disabled.
Every plan used two lines per carry group. Neither a second
stream nor the smaller transform alone explains the timing.

**Replicated 11M effect.** Separate buffers saved 1.489%
on main squares and **1.236% of measured active time**
(1.0125×). They won 35 of 36 segments and all six blocks.
The earlier trial saved 0.864% over 2,048 steps including
the final check and host reads. The cadence and timing
boundaries differ between experiments. This layout uses
the ordinary 11M arithmetic in both cases.

**10M tradeoff.** Main squaring saved 4.248% against
separate 11M, winning 32 of 36 segments. Savings by block
were −0.360%, 2.262%, 5.746%, 6.979%, 5.219% and 5.080%.
When 11M went first, 10M saved 4.041%, and when 10M went
first it saved 4.453%. The 432 processor clock samples
ranged from 630 to 1,125 MHz. The plans averaged 856, 811
and 920 MHz in table order. The memory readings were all
5,000 MHz. The clocks and the small number of trajectories
limit transfer to longer runs. With three final checks
the measured short 10M span took **23.81% longer** than
separate 11M before CPU unit checks.

**Validation and CPU cost.** All three plans agreed byte
for byte on the terminal and \(A_0\). All five equalities
passed using full canonical registers. The other two rows
on 10M have internal checks only. The long inputs and
outputs have cross-plan controls. The independent GMP
squaring reference extends through 133. On the Colab host
GMP took 5.8724 s to combine \(A_0,A_1\) from 10M and
196.4054 s for the GCD. It returned one. Charging both
serially gives 277.500 s for the short 10M interval.
Both 11M controls share the same \(A_0\) on this run.
An independent parse of the raw records reproduced the
ordering, rates and stage sums. The ten register digests
also agreed between the live snapshot and the final receipt.

## Pricing the longer spans

For length \(L\) near 399,360, take the recorded times
for the first 192 steps scaled to \(L-378\cdot1056\),
then charge the initial copies, 399,168 main advances,
377 updates, all final comparisons and reads once. This
multiplies measured main block time by 63 and the five
updates by 75.4. It assumes the same comparison rates
when the right-hand split changes. The count of squares
in each right-hand verification stays 1,056. Prices per
span averaged over the 1,024 lengths are **3,197.13 s,
3,149.25 s and 3,051.39 s** in table order before the
CPU merge and GCD. These are projections from a short
experiment. The first twelve segments alone would imply
a 0.21% loss on 10M even before the CPU charge.

Against separate 11M this gives a margin of 97.86 s or
3.107% (1.0321×). Repricing the single check at spacing
768 with 520 products, using the measured update and main
square prices for the count differences, reduces the
margin to 3.088%. Charging the CPU product and GCD to
10M on every span, with zero CPU unit-test charge on 11M,
turns the gain into a 3.316% loss. Charging the same GCD
price to both plans projects a 2.750% saving. The latter
uses the measured price on a different 11M input and
assumes a trusted single check on 11M. The checks provide
different levels of fault protection.

There is also a conditional screening policy. On a true
prime every nonzero left side is a unit. The pilot checked
all left sides for canonical nonzero values in the timed
read stage. With one bad row, each intact nonzero left
side still certifies that all samples are units under the
prime hypothesis. Thus one can protect true primes from
rejection under the stated fault model without a local
GCD. The modulo-35 example rules out giving that policy
the all-moduli endpoint guarantee. Positive results
require a separate deterministic proof.

## One GCD per batch

For an all-moduli guarantee, defer accepting a group of
\(H\) proof points. Keep three separate running products,
one per row of left sides. Allow one wrong comparison
stream per span and one arbitrarily corrupted running
product for the entire group. At the end take one exact
GCD of the product of all three running values with \(M\).
At any span a nonunit sample enters at least two correct
left sides. At least one of their running products is
intact. No multiplication by another residue can remove a
shared divisor from that product. A passing group therefore
has unit samples throughout. Starting at its trusted seed,
the recurrence proves every boundary by induction. The
final combination, GCD and accept decision must be reliable.
Keep a recoverable seed and treat all the group's proof
points as provisional until acceptance.

For group sizes 1, 2, 3, 4, 8, 16 and 32 the Python
controls rejected **594** damaged groups. A version
retaining only two lanes missed 132. All 63 corresponding
clean group controls passed. Independent BigInt checks
covered 540 combinations on groups of 4 through 32.
For the modulo-35 control \(X_T=23\) instead of 16,
\(A=(15,15,15)\). Replacing \(J_0\) by 8 passes row
zero with \(A_0=9\). Losing the second running product
now hides the failure in two lanes. A third lane caught
all 180 tests using this actual accumulator replacement.

Copy the first three values, perform three multiplications
per later point, then two exact multiplications and one
GCD. At the measured CPU prices, the extra serial charge
per point for a full group is
\[
  ((3H-1)\,5.872424362+196.405363191)/H\text{ seconds}.
\]
Use a shorter last group when required. Three running
values take about 153 MB of packed data plus scratch.
The following model charges no GCD on the single-check
11M comparison. It assumes no retries in the savings column.

| Spans per group | Added s/span | 10M saving | Break-even mean steps per latent fault |
|---:|---:|---:|---:|
| 2 | 112.884 | −0.477% | Already slower |
| 3 | 81.252 | 0.527% | 227 million |
| 4 | 65.251 | 1.035% | 153 million |
| 8 | 41.434 | 1.792% | 177 million |
| 16 | 29.526 | 2.170% | 291 million |
| 32 | 23.571 | 2.359% | 535 million |
| 1,024 | 17.803 | 2.542% | 15.88 billion |

If independent latent faults arrive at rate \(\lambda\)
per advance and any such fault requires repeating the full
group, multiply the group cost by \(\exp(\lambda H L)\).
The final column uses the mean length and a full group
for that penalty, including at size three. No empirical
fault rate or batch timing is available. The three-lane
calculation charges one more merge per span than a trusted
two-row batch. Its higher fault tolerance concerns only
the running products.

At group size eight, the projection saves about 0.67 days
per test of this exponent (1.0182×). Transferring the
same fraction to the entire [788,011-test window](mersenne_radix_five.md#checked-base-3-intervals)
would save about 0.75% of modeled Mersenne main work at
the same discovery odds. The first twelve timed segments
instead imply a 1.59% loss with the same batch. Costs of
protected state, restores, proof assembly and independent
replay still need matched measurements. The separate
[reciprocal search model](prime_norm_window_queueprice.md)
uses other arithmetic. Keep both search estimates at
their prior values.

**Next test.** Reproduce the simpler 11M layout gain at
a second exponent with the native proof schedule. For
10M, measure the same three rows on 11M and the same
single row on 10M. Check a real unit batch end to end
before extrapolating the clock-sensitive difference.

## Reproduction

The [receipt](<../experiments/short-transform-332268407/race/cuda-408944629-geometric/report.json>)
has SHA-256
`b54717fc8c6425cf04bd397837230282873f65f0a50eef6b88991487e98a4e76`.
The archived source and worker matched the preallocation
hashes. The 573,815-byte package regenerated exactly.
The T4 used driver 580.82.07 and g++ 13.3.0. The build
took 86.23 s, the resident run 483.33 s, the allocation
through confirmed release 599.44 s. Estimated charge
was 0.21980 CU at 1.32 CU/h, with a 0.20535 CU balance
drop at release. A separate meter check showed zero active
assignments, zero CU/h and 283.91166 CU remaining.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_geometric_checks.py --proofs --schedules
rtk proxy ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_native_t4.py --geometric --verify
~~~
