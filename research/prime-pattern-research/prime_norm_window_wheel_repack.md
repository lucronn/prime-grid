# Compacting the ranks before an aggregate count

## Protocol · December 20, 2026

Use the [independent long panels](prime_norm_window_wheel_buchstab.md)
at the same wheel, proof and setup prices. Predict that the early
strike bitmap through a much shallower cutoff than 1,000 bits can
support a single 10-bit address per panel, with two nonscalar
products per retained rank. Check whether resizing the panels and
allowing proof aliases can even dispense with the extra mask.

* Start with the [one-count polynomial](prime_norm_window_wheel_annihilator.md).
  Test roots 2, 4, 8, 16 on the squarefree domain. Check sharpness
  in degree, multiplication count, precision and sole-prime capacity.
  Compare roots 2, 4, 6, 8 on the universal even domain and the
  original 20-bit policy. Test positive norm counts and unordered
  divisor counts separately, charging repeated labels.
* With a supplied exact mask, take a uniform cyclic interval of
  at most \(1023c\) survivors in rank order, using an independent
  128-bit word per panel. Give each nonzero tag at most \(c\)
  preimages and try them all on the first nonzero reply. Price
  primary tests including misses and the first successful independent
  replay. Credit just the first isolated prime. Debit multi-prime
  panels, finite sampling, repeats, proof and execution losses.
  Derive the inclusion bound from a prime anchor, two survivor
  moments, and a convexity bound. Check the finite endpoints and
  errors explicitly. Require .50 net conditional on Dirichlet GRH
  and exact acquisition. Compare controls on identical draws.
* Report the smallest passing integer \(b\) for masks through
  \(2^b\), starting at the existing \(b=25\), with 192 and 256
  panels, then all affordable \(g\ge16\) at each \(c=1,\ldots,8\).
  Use \(\lfloor2^{23}/g\rfloor\) ranks per panel. Check every
  smaller depth through 80 and use binary search above that
  through 4,096 where needed. Include the one-million-second
  residual sensitivity. Charge the seed, acquiring the list
  including misses, compaction, permutation, output and all
  retained coefficients. Report where saved coefficient work
  pays for a new mask, including illustrative 1, 10, 100 and
  1,000 ns per prime visit. Keep the no-mask control throughout.
  Reject a calendar improvement without a timed producer.
* Exhaust small finite anchored slope boxes, survivor bitmaps,
  rotations, aliases, cancellations, false words and repeated
  labels. Test small actual prime and composite labels on disjoint
  size ranges with identical strike histories. Use exact arithmetic
  checks and symbolic scale, with no statistical extrapolation
  from toy positives. One low-priority CPU thread, no production
  draw, GPU, cloud or model training.

### Extensions after the initial grid

The first crossing came at 25 bits without a producer, and at
27 with a million seconds reserved. Replace the visit sensitivities
by the [wide-input batch price](prime_norm_window_wheel_livework.md)
for operational comparisons. Recheck those cells and their
predecessors. For the divisor input, try reserving all tags that
are zero mod 32, since the quartic is a multiple of 32 on every
even count. Debit every encounter of a prime and a possible
interfering repeat on its panel, in addition to the old global
odd-composite debit. Test the five-root, three-product variant
on 12 to 15 bits as an alias-free control on the same survivors.

For expensive labels, compare with a single-proof 20-bit address
at the **minimum sufficient retained prefix** on identical draws,
with and without a mask. Use the 20-bit six-root norm polynomial
and its repeated-label charge on both. Test \(16\le g\le256\),
also 384 and 512, \(25\le b\le40\). Price known prime counts
at 26, 27, 28 and 32 from the wide-input study and take the
upper count bound on the other cells. Maximize seconds affordable
per coefficient including all downstream work. Check the winning
predecessor and matched cost against the best unmasked control,
as well as the price above which a mask saves time.
These are deterministic envelopes and price sensitivities.

## Result

The best modeled price in the alias-free grid comes from a **34-bit
early sieve and 35 independent panels**. The same 20-bit address
can tolerate 4.70666 seconds per retained coefficient, up from
3.73847 seconds on the matched unmasked draw. Counting the early
pass and the entire reserved calendar, the saving at the unmasked
price would be **3,909,548 seconds, or 12.39%**. This assumes a
later exact aggregate on arbitrary indexed subsets at a fixed
price per input. Obtaining that aggregate at these prices remains
open. The physically available [direct projection](prime_norm_window_reciprocal.md)
is still about 138,222 years at .50 on one T4 and a concurrent M4
thread.

The shorter 10-bit polynomial succeeds algebraically even without
an additional mask. On the same 27-bit survivors, paying for three
extra proof attempts costs more than 1.48 seconds per coefficient.
Consequently the five-root, 12-bit control can afford much more
expensive inputs.

### What the scalar encodes

Use the [long-panel draw and notation](prime_norm_window_wheel_buchstab.md),
writing \(c\) for the proof quota and \(c_0\) for the fixed passing
class. In each of \(g\) panels choose independently uniform
\(0\le v<V=2^{173058884},\ 0\le t<R=2^{173058804}\).
The labels have the form
\[
 N_i=N(v+i(1+2t)),\qquad
 N(y)=X+1+D(3+18(c_0+Py)),\quad 0\le i<l=\lfloor2^{23}/g\rfloor .
\]
Here \(X=2^{332192808},\ D=2^{110730965}\) and \(P\) is the product
of primes from five through \(Y=2^{25}\). Keep the original wheel
and all labels in its passing class. They are nonsquare, being
17 modulo 72. Prime and pair bounds under Dirichlet GRH are
\(p_\pm\) as in the linked study and \(\lambda p_+^2\), with
\(\lambda=1+2^{-59}\). At fixed rank and slope there are over
\(2^{173058861}\) possible prime lifts.

Let \(C=(1*\chi_{-8})(N)/2\) or \(C=\tau(N)/2\). Either input
is one at a prime. At a squarefree composite the positive counts
are \(2^j,\ j\ge1\). The norm count may also be zero. With
\(y=x(x-15)\) compute
\[
 P_4(x)=\prod_{a=2,4,8,16}(x-a)=y^2+55y-135x+1024 .
\]
Then \(P_4(1)=315\) with inverse 1011 modulo 1024. For \(j\ge5\)
the four factors at \(2^j\) have 2-orders 1 through 4, so this
polynomial kills the whole required composite domain and zero.
Two nonscalar products suffice. Multiplication by a constant and
all additions also require work.

The degree and precision are sharp for this domain. Lifting the
integer coefficients and interpolating at \(2,4,8,16\) gives
denominators of 2-order at most six. Every polynomial of degree
at most three vanishing there modulo 1024 must be even at one.
Adding 32 as a node gives maximum order ten, excluding a unit
at one for degree four and precision eleven. One product can
only reach degree two. On the universal even domain the same
fourth-degree limit is seven bits by the nodes \(2,4,6,8,10\).
Roots \(2,4,6,8\) attain it by the factor \(2^4\,4!\) in the
falling factorial. An odd prime in the modulus would equate
one to a positive power of two there.

On the masked ranks retain at most \(k=1023c\) survivors, as
specified below. In retained order assign rank \(j\), starting
at zero, the tag \(a_j=1+(j\bmod1023)\). Read only
\[
 W=1011\sum_j a_j P_4(C_j)\pmod {1024}.
\]
Continue on zero. On the first nonzero word, try all its retained
preimages in order, at most \(c\), then stop. A tag with no
preimage can abort. An isolated retained prime is recovered off
the repeat charges. For any fixed mask and independent random
coins, if zero means continue, a word-only reader has 1,023
other outcomes. Each can cover at most \(c\) sole-prime locations
on the all-fail path, proving this capacity bound for guaranteed
recovery over the opaque singleton domain. If each individual
count is already visible, testing its parity directly is cheaper.
The product comparison concerns arithmetic inside a scalar
aggregate and gives no method to acquire its inputs.

For \(P_5(x)=P_4(x)(x-32)\) the guaranteed precision rises to
15 bits, since the factor orders then sum to fifteen. Normalize
at one modulo the required power of two. Three products suffice.
Thus 4,092 positions take only 12 bits with one proof.
For the 20-bit control take the [six-root polynomial](prime_norm_window_wheel_annihilator.md)
at \(0,2,4,8,16,32\) and the single-prime address \(2j+1\),
giving up to \(2^{19}\) positions with three products.

### Conditioning on a true prime

Let \(Z=2^b,\ 25<b\le4096\). Acquire the exact bitmap of ranks
having no prime divisor in \((Y,Z]\). If \(K\) positions remain,
take \(\min(k,K)\) consecutive survivors cyclically from a uniform
start in their rank order, skipping empty panels. Use one fresh
128-bit integer \(U\) with start \(\lfloor UK/2^{128}\rfloor\).
The total variation charge over all panels is at most
\(gl/2^{128}\le2^{-105}\). For \(b=25\) simply use the first
\(k\le l\) ranks, with no extra randomness.

Fix \(i\) and \(y=v+i(1+2t)\) with \(N(y)\) prime. On
\(2^{20}R\le y<V\) all \(R\) slopes are possible. This
interior has prime mass at least \(p_--2^{-60}\) per rank,
since the total mass discarded from either end together is
\(2^{20}R/V\). At a prime \(q\in(Y,Z]\), any \(m=1,2\) specified
other ranks give exactly \(m\) distinct forbidden residues for
\(t\bmod q\). Indeed the anchor is a unit and all nonzero
rank differences and the fixed step are units there. Thus the
reference CRT probabilities of joint survival are
\(\prod_q(1-m/q)\), equal to \(S=\prod_q(1-1/q)\) for one
rank and at most \(S^2\) for two.

To compare the finite slope interval apply Bonferroni through
orders 127 and 128 to the events, one per prime, of hitting the
specified ranks. A term on \(j\) primes differs by at most
\(m^j/R\) by counting the allowed residue classes in that
intersection. Through degree 128 the total endpoint error is
below \(2^{8+128(b+1)}/R\). The reference difference between
truncations is bounded by
\((2\sum_q1/q)^{128}/128!\le10.4^{128}/128!\), since
\(\sum_q1/q\le-\log S<5.2\). Both errors together are below
\(\epsilon=2^{-120}\). Use the [reciprocal Mertens bounds](quadratic_line_radius_strip_square_budget.md)
\[
 S_\pm=\frac{25}{b}
  \frac{1\pm1/(2\log^2 Y)}{1\mp1/(2\log^2 Z)} .
\]

With this anchor the other live flags have covariances at most
\(3\epsilon\), using the **same** exact \(S\) in both moments.
Write \(d\) for \(1/2\) clipped to \([S_-,S_+]\). Then
\[
 E K\le m_*=1+(l-1)(S_++\epsilon),\qquad
 \operatorname{Var}K\le v_*=(l-1)d(1-d)+3l^2\epsilon .
\]
For an ideal independent rotation the prime's inclusion probability
is \(E[k/\max(k,K)]\). Jensen's inequality and
\(E|K-k|\le\sqrt{\operatorname{Var}K+(E K-k)^2}\) give the bound
\[
 A=\frac{k}{k+\tfrac12(\sqrt{v_*+(m_*-k)^2}+m_*-k)} .
\]
Use one for \(k=l\). This bound includes overloaded panels,
low surviving counts and all misses. No independent rank
sampling assumption enters.

### Stopping and repeat errors

For a mask put \(\mu=l(p_--2^{-60})A,\ L=l\). For an unmasked
prefix put \(\mu=kp_-,\ L=k\). Write
\(u=\binom L2\lambda p_+^2\). At least two retained primes have
probability at most \(u\), and the exactly-one probability
is at least \(s=\max(0,\mu-2u)\). This follows by bounding the
contribution from multiplicities \(j\ge2\) by \(2\binom j2\).
With independent panels the worst clean-first probability is
\[
 \frac{s}{s+u}\{1-(1-s-u)^g\}.
\]
The continuation recurrence \(h\mapsto s+(1-s-u)h\) increases
with clean probability and decreases with contamination. This
allows arbitrary tag cancellation, spurious addresses, and all
losses from earlier multi-prime panels. The prefix lower bound
increases with \(k\) here. For the unmasked case the one-step
derivative before repeat charges is
\(p_-(1-h)-(2k-1)\lambda p_+^2(1-h/2)\).
With \(h\le1-(1-2^{19}p_+)^{16}\) when \(g=16\), or more
generally \(h\le1-\exp(-2^{23}p_+/(1-2^{19}p_+))<.71\),
this exceeds \(.14p_-\), also exceeding the full unmasked
norm-repeat derivative \(g\cdot .000415/Y\) on the price grid
through 512. For masked ranks increase \(k\) at fixed \(L\).

The quartic has nonzero residues 959, 160, 768 at \(3,6,12\).
For the direct half-divisor version charge every squared prime
on the exposed ranks. At fixed slope the probability per rank
is bounded by
\[
 B_b=\frac{2(1.25506)-1}{Z\log Z}+\frac{2^{166096405}}{V}.
\]
Indeed each \(q>Z\) gives one class modulo \(q^2\), hence
\(1/q^2+1/V\). Partial summation, subtracting
\(\pi(Z)/Z^2\), uses \(x/\log x\le\pi(x)\le1.25506x/\log x\)
on this range. Charge \(gLB_b\).

For the norm input with \(b<60\), use the
[positive repeat bound](prime_norm_window_wheel_annihilator.md).
A nonzero count at \(q^2\mid N\) requires \(N/q^2\) represented.
For \(q\le2^{60}\) the quotient interval still has the original
step, a reduced split class, at least \(V/q^2-1\) lifts and
more than \(2^{127}\sqrt{X/q^2}\) lifts. The earlier .000414
rate upper bound applies with the same logarithm loss and a
longer interval. Use \(gL\) times
\[
 .000414(1/Z+2^{60}/V)+2^{-60}+2^{166096405}/V .
\]
Use the plain bound from 60 onward.

One optional guard for the half-divisor version keeps only the
992 tags nonzero modulo 32. Since \(P_4(2v)\) has the factor
\(16(v-1)(v-2)(v-4)(v-8)\), it vanishes modulo 32.
Skip words zero modulo 32. Outside the [old odd-composite charge](prime_norm_window_wheel_conditional.md),
interference then requires a prime and a repeat on the same panel.
Fix the prime's lift and pad the slope interval as in the prime
pair bound. Each squared prime at another rank determines one
class for the slope, with endpoint \(1/R\). Use
\(gL(L-1)\lambda p_+ B_b\) with \(V\) replaced by \(R\) there.
The replay rounds either endpoint allowance up to \(2^{-8192}\).

Keep all previous execution, parity, guard, numeral and shape
losses from the [panel study](prime_norm_window_wheel_buchstab.md),
including .002002 per primary and numerical slack \(10^{-32}\).
The probability model requires the guarded Euler proof and a
separate successful base-6 verification. The screening word is
only a nomination.

### Charging the producer and comparing identical draws

The original Julian year deducts 75 reserve days, \(9400g\)
seconds for setup, .0010003 seconds per original slot on
\(2^{23}\) slots, \(c\) times 2,444,166.914668 seconds for base-3
proof attempts plus one CPU second each, and 2,555,077.821668
seconds for independent base-6 verification. The proof prices
include handoffs. Also charge seed generation at an illustrative
1 GB/s, one extra transport at 320 GB/s of the whole seed, a
bitmap, eight bytes of list traffic per original rank, a three-byte
word per panel, and one microsecond per rank for scanning,
compacting and indexing. Recompute the retained addresses
from the compact list on that panel. The complete proof reserve
and all panels are charged even after early termination.

For the mask additionally apply the [wide-input projection](prime_norm_window_wheel_livework.md)
for both large random operands at every prime. With \(J\)
complete 65,536-prime batches and seed size \(T\) bytes, debit
\[
 g+J(8.015529+(2g+1)65536\cdot .000009622+T/(320\cdot10^9))
\]
seconds. This includes the shared synthetic pilot allowance for
prime generation, trees, constants, modular roots and clearing
positions, a further wide operand, tape rereads and a second
per panel for handling. It extrapolates earlier M4 timings.
At 34 bits the visits per panel are enclosed by 726,916,077
and 912,849,658 after the wheel. The upper count gives 13,929
batches and 735,374.293 seconds. At 27 bits the measured count
gives 85 batches and 131,021.384 seconds for 1,204 panels.
Illustrative 1 through 1,000 ns per visit produced the same
first two norm and divisor cutoffs, but even the slowest of
those prices allowed only 8,352.4 seconds on that norm cell.

| Input and word | \(b\) | \(g\) | \(c\) | Cap per panel | Net bound | Seconds left |
|---|---:|---:|---:|---:|---:|---:|
| Norm, 10 bits | 25 | 1,294 | 4 | 4,092 | .500020878 | 573,795 |
| Divisor, 10 bits | 25 | 1,085 | 5 | 5,115 | .500137448 | 94,236 |
| Guarded divisor, 10 bits | 25 | 1,074 | 5 | 4,960 | .500149013 | 197,636 |
| Norm, 10 bits | 27 | 1,204 | 4 | 4,092 | .500283786 | 1,288,777 |
| Divisor, 10 bits | 27 | 1,221 | 4 | 4,092 | .500186000 | 1,127,137 |
| Guarded divisor, 10 bits | 28 | 1,197 | 4 | 3,968 | .500253847 | 1,192,863 |
| Norm, 12 bits | 27 | 1,204 | 1 | 4,092 | .506289786 | 8,621,281 |

The first three rows give the largest residual at the minimum
depth. The next three require a residual of at least a million
seconds. The 27-bit norm cell has 6,967 raw ranks per panel.
At 26 bits its floor is .487100836. At 27 bits with one fewer
panel the floor is .499992827. On the same retained inputs the
12-bit control can spend 1.749886 seconds per rank versus .261587
for the quartic, a 1.488299-second difference. The universal
seven-bit quartic version peaks at just .080126 on the unmasked
grid. Fixing 256 panels instead requires 502, 128 or 66 bits
of early sieving for one, four or eight primaries respectively.
For 192 panels the cutoffs are 671, 171 or 88. Even the 66-bit
walk would require under \(1.35\cdot10^{-6}\) ns per prime
per panel before downstream acquisition.

For a later 20-bit aggregate costing \(a\) seconds per supplied
index inclusive of coefficient acquisition, misses, aggregation,
decoding, retries and records, the reserved variable cost is
\(agk\). These are the best grid cells by allowable \(a\) and
the matched no-mask control. The predecessor column reduces
the per-panel cap by one.

| \(g\) | \(b\) | \(k\) | Net | Predecessor | Seconds left | Seconds per index |
|---:|---:|---:|---:|---:|---:|---:|
| 34 | 25 | 155,380 | .500001170 | .499998984 | 19,750,353.27 | 3.738530 |
| 35 | 25 | 150,871 | .500000046 | .499997793 | 19,740,953.23 | 3.738473 |
| 35 | 34 | 115,372 | .500002676 | .499999489 | 19,005,578.94 | 4.706658 |

The matched draw has 239,674 ranks per panel, 8,388,590 total,
and the masked version uses 1,514,265,445 seed bytes. At 34
bits \(S\in[.73340953,.73718210]\), with anchored inclusion
at least .65298559. The retained cap falls from 5,280,485 to
4,038,020. Dividing the extra cost by 1,242,465 saved inputs
gives the break-even **.59186721 seconds per omitted input**.
Against the best unmasked grid cell, the crossover is .59826037
seconds and the saving at that cell's cap is 3,909,321 seconds.
These savings require the indexed price to hold for the selected
inputs including irregular gaps. A device that computes every
position anyway loses the saving. The estimates are conditional
price bounds, with no measured target-scale speedup.

### Finite controls and replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_repack.py
~~~

The [replay](prime_norm_window_wheel_repack.py) checked the
quartic against direct products, degree obstructions, all
10-bit residues, both endpoints and the exact stopped recurrence.
An independent count by positive solutions of \(x^2+2y^2=N\)
and by divisors below \(\sqrt N\) used labels \(17+72j\) with
\(0\le j<256\) or \(1024\le j<1536\), first removing multiples
of five and seven, then eleven and thirteen. The two intervals
had 146 and 295 live labels, 91 and 140 trial-division primes,
and two and four repeats. All five exceptions for each
polynomial input had repeated factors. These are identity
checks on disjoint size ranges. They supply no fitted rates.

There were 59 exact full-period anchored moments and 59
differences on short intervals, with 12 clipped endpoint
checks. Over 3,586 rotations the small decoder recovered all
12,483 singleton cases, with 10,724 cancellations and 11,760
spurious nonempty answers on multiple hits. Five local runs
including targeted controls used 6.27 M4 CPU seconds and
6.72 wall seconds in total, peak RSS 29,884,416 bytes.
No training, GPU, cloud or production labels. An independent
target-size acquisition and timing remains the decisive test.
