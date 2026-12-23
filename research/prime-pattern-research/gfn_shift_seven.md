# Selecting generalized Fermat candidates by length and plain squarings

## Protocol · December 21, 2026

The [new list timings](gfn_grid_trial.md) give a 6.4009265 ms
original mixed peak. Keep 6.1468673 ms for plain squares.
At these rates an extra block of 8,388,608 plain steps in
place of mixed steps saves 2,131 seconds per test. Try raising
the guaranteed shift to seven. The pilot below used base sizes
and product multiplicities only. Make the comparison at the
same 50% probability target including all charges.

* Take x in [85466,94001] and y in [71654,80012], excluding
  multiples of three or 128 and entries having any prime
  component above 4,000. A geometric pilot centered the two
  axes on the square root of the target geometric midpoint,
  times and divided by 1.088. The endpoints give 3,290 keys
  each. Of 6,935,175 pairs inside the original base strip,
  5,809,030 products are distinct. Use B=128xy and
  N=B^(2^23)+1. Require primitive odd exponent vectors and
  at least 3,600,000 distinct survivors through 40 bits.
  Repeat the existing progression screen and direct checks.
  Seek independent counts and digests. Check both shared
  schedules on all seven upper controls, including inverse
  failures and a 32 KiB limit. Charge the full overhead.
* In this list and the [shift-four list](gfn_shift_four.md),
  use w=333192839 minus the bit length of N, rounded down
  in units of 100004. Use a=min(6,v2(xy)). Sort by decreasing
  2 floor(w/100004)+3a, then increasing B. This values an
  extra plain block at about 150,000 bits of height after
  allowing for both test cost and inverse-height odds.
  Keep the first 3,600,000 on each list separately. Compare
  the old shift-four price, the revised assignment on the
  same grid and the new shift-seven population. Give no
  credit for any overlap between these populations.
* Use disjoint cells by the two integer scores. Reserve
  floor(n c/3600000) places for a cell of size c. Fill unused
  places from any survivors in priority order. Trim to a hard
  cost budget by dropping the last job until within budget.
  Prove a joint bound on filled slots, expected width and
  costs from individual cell and total supply moments.
  Check tiny cases exhaustively, including underfilled
  cells and trims. Keep the full nine-component terminal
  allowance, proof, independent replay, audit and recovery
  costs. Use the existing total and terminal retry caps and
  charge every retry at the slower rate.
* Use 786,432 harmonic proposals from Python Random seed
  20261223181, 16 ranks per retained position and cell with
  PCG64 seed 20261223182 on shift seven, 20261223183 on
  shift four. Process cells by increasing (a,width bin),
  with ascending D inside each. Require a mean survival
  floor of .466 on each, conditional on the prescribed-sign
  model. Use the existing KL upper and test threshold .521,
  half-size bets and log lower 31 for the joint sample.
  Charge at most 10^(-10) combined sampling risk. Establish
  the variance ceiling for all subsets. No live device test
  or target primality labels.
* At the nominal and 99% density assumptions require both
  adjacent quota checks at .500087571661, fewer jobs than
  the earlier shift-four quota and a positive total saving
  over both controls at the updated rates. Reprice also at
  the previous 6.2248931 ms mixed peak and at equal rates.
  Report any failure, the cost crossover, and what a small
  change in relative prime density would do. No timing
  credit for the independent rounding-table experiment.

## Measured inventory and arithmetic

The [panel run](gfn_shift_seven.py) used the full
[progression join](gfn_class_screen.cpp). For every prime
\(q=2^{24}k+1<2^{40}\), match \(x^L\) to \(-(128y)^{-L}\)
modulo q with \(L=2^{23}\). These are all possible small
prime divisors since the multiplicative order of B at such
a divisor is \(2L\). The two powers denote separate axes.
The largest \(128y\) is below \(2^{24}\) and every untrimmed
B is below \(2^{40}\). Direct division-based squaring of B
confirmed all 3,933,636 pair hits on the full rectangle.
Five complete joins matched independent Python powers.

The strip contains 6,935,175 pairs and 5,809,030 unique
products D. Set aside the 353 whose odd part is a perfect
power. This is a restriction for the dependence calculation.
The two axes each have at most six factors of two and the
odd part of D lies strictly between one and \(5^{15}\).
Testing the prime exponents 2, 3, 5, 7, 11 and 13
therefore suffices. Among 5,808,677 eligible D,
4,975,503 survived 24 primes through 32 bits and **4,031,170**
survived all 4,882 through 40 bits. A separate C++ pass
used trial division, gcd of odd exponents, a separate
progression sieve and sorted direct forward and inverse
powers. It agreed on counts, first strikes, the surviving
list and all 66 selected cell sizes. It took 13.89 user /
14.09 wall seconds and 86,933,504 bytes peak RSS.

Retain all scores above five and the first 4,939 of
91,352 at five through D=6,960,069,874. The [old grid](gfn_shift_four.md)
returned 3,717,087 survivors, with 67 occupied cells in
its 3,600,000-entry priority list. Determine each width
cut by taking the floor of the exponential and checking
both adjacent D by outward-rounded logarithms. Converting
directly to an integer rounded to nearest in the first
attempt and failed the cut assertion. The corrected pass
verified all 18 boundaries.

SHA-256 in order, shift-seven first k per eligible D
(little-endian uint32, zero for none), ascending survivors
through 40 bits, shift-seven priority D and shift-four
priority D (little-endian uint64).

~~~text
401e6b85de2d6ba44b3b228e5be877f6f946237716ac3d78dbc33e6432c56888
345a405122f114b7fa21cac68feb203918e2be603c84efdd40464ee19b8dcb76
4962251befba4bc81708d1f64f338f319f4daf2cadbcb56428976f657b167062
01035f88ed03c770d0bf0a295f5ae5948cdd801f84b2de552d1cc7ea52ed5d2f
~~~

The [two high-position schedules](gfn_shift_four.py) use
549 primes including two, five inverse batches and 59
scaled starts. Prefix caches need 451 and 446 entries.
Pair caches need 478 and 494 with 3,830 and 3,857 assembly
products, fitting 32,528 bytes. Both agreed with direct
powers at all seven controls. The composite inverse check
rejected a nonunit. The priced work before confirmations is
\(21466+h(k)+5h(2k-1)\), with h the binary powering cost,
versus \(14086+h(k)+3h(2k-1)\) on four. Charge the full
6,626-key and 10,826,200-pair allowances on both. The
projected screen rises from 2,004.354 to **2,090.934
T4-years**, an extra 86.580 years.

## Proof controls

Write \(B=2^s d\) with d odd. The physical s runs from
7 to 19. The cap at six on the extra valuation applies
only to priority and price. Here \(d<2^{33}\), so there
are at most eight distinct odd primes, all at least five.
For each prime r dividing d take its least power
\(w_r\ge 2^{37}\). Then
\(W=\prod w_r<2^{296}d<2^{329}\) and \(W\mid d^L\).
Use the [complete order proof](gfn_symmetric_carry.md)
with \(H=3^{(N-1)/(2W)}\bmod N\). Require \(H^W=-1\)
and \(H^{W/w_r}\ne-1\) for every r. A complete pass gives
index below \(2^{296}<\min(2^{2sL},\sqrt{N})\), sufficient
for primality by that proof. The suffix has \(sL-1\)
plain steps. The full nine-component and 318-interval
allowances cover this range. Use the common retry price
for all intervals.

Two selected D at width bin nine exercise both extremes.
The independent exponent check used directed 128-bit MPFR
for the lengths and direct powers modulo 1,000,003 for
the complementary powers.

| D | s | Bits in W | Mixed steps | Plain steps |
| ---: | ---: | ---: | ---: | ---: |
| 6,512,068,685 | 7 | 205 | 273,472,348 | 58,720,255 |
| 6,512,586,752 | 19 | 119 | 172,810,101 | 159,383,551 |

The [host checks](gfn_grid_check.py) gave 42 quotient
edges, 12,312 splits, 73,728 residues and 1,148 corrections.
For each radix the two carry implementations passed 8,192
lifts each, with 216 repeated steps on the original path.
Six exact exports covering 18,432 words per input passed
and 35 damaged cases per input were rejected. UBSan and
GMP checks used 7.60 user / 11.80 wall seconds, peak RSS
228,982,784 bytes. The archived device manifests replayed
successfully. The two new radices have host coverage only.

Separately test every odd core from 5 through 199 coprime
to three and all 13 shifts, using r itself in place of
each large power for these small controls. At L=4 and
8 there were 858 cases each, 97 and 39 FLINT primes,
92 and 38 certificates. All 130 certificates were correct.
Six genuine primes remained inconclusive. Direct powers
independently agreed on all side and sign decisions.

## Conditional supply

The [prescribed-sign model](gfn_sign_prefix.md) keeps the
actual quadratic signs and assumes independent uniform
higher lifts per odd prime and fresh q. The harmonic sampler
retained 27,396 positions. Its KL upper .036279 bounds
the harmonic mass by \(39\cdot.036279\). At each accepted
position the fraction X of 16 sampled ranks with matching
sign estimates the cell fraction. If the harmonic mean
match fraction is at least .521 then \(1+x\), with
\(x=(.521-X)/2\), is nonnegative with expectation at most
one. Conditional on the accepted count the draws are
independent for each cell. The lower bound on the log
product is \(\sum(x-x^2)\). Its minima were 154.48124725
at (1,5) for seven and 147.6617081875 at (2,2) for four.
Markov and a union bound including the KL event charge
\(5\cdot10^{-11}+140e^{-31}<5.483\cdot10^{-11}\).
Jensen and the same log remainder as in the
[earlier calculation](gfn_symmetric_budget.md) give

\[
 E S_i/c_i\ge\exp(-.521\cdot39\cdot.036279-1/(2\cdot65535))
 =.47847054328\ldots
\]

Use .466 for the primary comparison. This estimates supply
under the model. The physical census ended at 40 bits.

For covariance embed both grids in the shift-four strip,
allowing shifts 4 through 19. A given odd core fits at
most once because the strip ratio is less than two.
The [minor-gcd argument](gfn_shift_four.md) still applies.
For g from 2 through 15 sum the diameter bounds over all
16 shifts before the coprime cap. The weighted small-g
row is at most .119439989. The large-g common-support
bound is still .427366749. Their sum is below .547, giving
variance at most the mean on every fixed subset by the
symmetric weight inequality. The later replacement debit
is \(256/(2^{55}-1)\).

## Joint hard budget and quota

Let \(C=3600000,\ t_i=\lfloor n c_i/C\rfloor\) for quota n
and cell sizes \(c_i\). Use \(P=.0061468673\) seconds for
plain and \(P\le M\le M_* =.0064009265\) for mixed steps.
Let F(M) be the full virtual shift-one primary charge and
\(s_i\) the guaranteed shift, capped at the grid shift plus
six. The discount for a job in cell i with width saving
\(w_i\) is \(D_i(M)=Mw_i+L(M-P)(s_i-1)\). The primary cap is

\[
 nF(M)-\sum_i t_iD_i(M).
\]

Take \(\min(S_i,t_i)\) seats from each cell, fill to n
from all remaining survivors in fixed priority, then drop
the last job repeatedly until affordable at these cell
charges. Before trims the count is \(\min(n,\sum S_i)\)
and excess cost is at most \(\sum_i D_i(M)(t_i-S_i)_+\).
Each trim removes at least \(F(P)-\max_i D_i(M_*)>0\).
Cauchy–Schwarz with the variance bound gives the expected
shortfall upper

\[
 J(t,\mu)=\min\{t,(\sqrt{(\mu-t)^2+\mu}-(\mu-t))/2\},
 \qquad e_i=J(t_i,.466c_i).
\]

For a fixed t this bound decreases above the supply floor
for \(t\ge1\), and zero seats give zero loss. Thus the
expected trims R, missing slots U and expected selected
width W obey the following bounds uniformly in M.

\[
 R\le R_* = 1+\frac{\sum_i D_i(M_*)e_i}{F(P)-\max_i D_i(M_*)},
 \qquad U\le R_*+J(n,.466C),
 \qquad W\ge\sum_i w_i(t_i-e_i)-R_*\max_i w_i .
\]

The width inequality discards every filler contribution
and charges each trim the maximum width. The [driver](gfn_cell_budget.py)
checked 19,440 small cases with opposite filler orders,
including 492 trims and 9,720 supply shortages.

Apply the [fill and width chords](gfn_symmetric_budget.md)
and [first-prime delivery calculation](gfn_prefix_recovery.md)
with total and terminal retry caps only. Charge every retry
at the mixed rate, 12,000 terminal retries, three copies
of all proof sides, 41 recovery pairs, 164 independent
powers, fixed audit and verification. Keep .0030042202
residual risk and the replacement debit. Each interval
allows 683 draws and 684 exports costing 21.21948519 seconds
in total. The old four control retains its earlier omitted
component savings. Both revised plans charge full sides.

| Grid | Density | Jobs | Retries | Trims upper | Missing upper | Net at n−1 | Net at n |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Four | 1 | 1,653,881 | 3,289,260 | 8.629 | 26.298 | .5000874097273 | .5000876193209 |
| Seven | 1 | 1,653,743 | 3,288,986 | 12.832 | 30.399 | .5000874763423 | .5000876859382 |
| Four | .99 | 1,670,665 | 3,322,613 | 17.926 | 77.883 | .5000875670062 | .5000877720233 |
| Seven | .99 | 1,670,534 | 3,322,353 | 29.517 | 88.381 | .5000873870548 | .5000875922368 |

All four cross .500087571661 at the displayed quota.
At nominal density seven reserves 806,667,665,416 bits
and 13,589,547 plain blocks above shift one. Its expected
width lower is 806,139,402,180.698 bits. The quota drops
113 jobs versus the old four and 138 versus the revised
four. An independent decimal calculation reproduced the
quotas and projected bills.

## Peak scenario and matched timing challenge

T4-years below use 31,557,600 seconds. Values are separate
conditional 50% budgets at the same assumed prime densities.
They require the prescribed supply, inverse-height prime
law, dependence, incident and sustained arithmetic assumptions.

| Density | Mixed ms | Old four | Revised four | Seven |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 6.1468673 | 113,222.589 | 113,226.401 | 113,294.328 |
| 1 | 6.2248931 | 114,439.138 | 114,399.994 | 114,347.509 |
| 1 | 6.4009265 | 117,183.784 | 117,047.728 | 116,723.582 |
| .99 | 6.1468673 | 114,351.242 | 114,353.892 | 114,422.194 |
| .99 | 6.2248931 | 115,579.964 | 115,539.394 | 115,486.068 |
| .99 | 6.4009265 | 118,352.075 | 118,213.998 | 117,886.265 |

At the separate peaks seven saves 460.202 T4-years versus
old four (.392718%, 1.003943×) and 324.146 versus revised
four. At .99 the respective differences are 465.810 and
327.732. Reducing seven's prime density alone by .1%, .2%
or .3% lowers its nominal saving versus old four to 345.325,
230.242 or 114.881 years. At .3% it costs 21.176 years
more than revised four. At equal phase prices seven costs
71.739 years more than old four.

Both revised prices are affine in M at fixed quotas.
Seven beats revised four only when mixed steps exceed
plain steps by **44.016059 µs** nominally or **43.816266 µs**
at .99. The 254.0592 µs separate-peak gap combines different
measurement conditions. Replay the [pilot](gfn_rounded_replay.py)
and [actual list](gfn_grid_timing.py) receipts, averaging
the original arithmetic's paired mixed minus plain times
per step over the four overlapping blocks. Each receipt
contains two orders of each phase. The later mixed-only
blocks have no corresponding plain control.

| Receipt | Matched gap in µs |
| --- | ---: |
| Pilot high | 18.260375 |
| Pilot low | 8.816850 |
| Shift four | −22.911900 |
| Shift one | 21.227500 |

No run cleared either crossover. The two actual list
trials averaged −.842200 µs. Transferring the four-run
average of 6.34820625 µs while holding P fixed gives
113,321.568 / 113,321.885 / 113,380.015 years for old four,
revised four and seven. Seven adds **58.447 T4-years**.
At .99 the respective costs are 114,451.211 / 114,450.345 /
114,508.751. These are sensitivities to the phase gap.
There is no sustained shift-seven device timing or
target primality evidence. Retain the previous working
budget and withdraw the peak-based saving as an estimate
of achieved progress.

## Follow-up bound fixed after the timing check

Test whether rearranging seats within the selected
shift-seven cells can close the measured-gap deficit.
Consider reservations up to .478471 times each cell size,
rounding the certified supply fraction upward for an
optimistic comparison. Allow all of those width credits
and all the corresponding plain steps, even at smaller
quotas. Grant shift 19 to the entire capped group. Permit
perfect fill, zero trims and zero incident loss. Retain
the residual risk, retry charges, fixed costs and screen.
At the pooled gap and fixed P require a lower bound on
the resulting invoice above the matched incumbent at
both densities to close this restricted optimization.

## Bound on all reservations with this shortfall calculation

Let \(a=.478471\) round up the survival floor used for the
mean guarantee. It bounds the credit in the method, with
actual survival still unknown. Give every member of the
last valuation bin the maximum physical shift 19, writing
\(\bar s_i\) for these optimistic shifts. The two totals are

\[
 A=a\sum c_iw_i=840219592490.402040,\quad
 V=a\sum c_i(\bar s_i-1)=14953747.943316 .
\]

Write \(D_*=MA+(M-P)LV\). For \(t_i\le ac_i\) these
bound all reserved width and discounts. In fact the same
price floor holds for **arbitrary reservations** with
\(\sum t_i\le n\) under the same hinge, trim and width
calculation. For any credited mean \(\mu_i\le ac_i\),
the shortfall \(e_i=J(t_i,\mu_i)\ge(t_i-ac_i)_+\).
Thus the width credited after shortfalls is at most A.
Write U for the computed upper on missing slots including
trims, \(x=n-U\). By the formula for trims,

\[
 \sum_i t_iD_i(M)\le D_*+\sum_i e_iD_i(M_*)
 \le D_*+(U-1)F(M).
\]

The primary budget therefore costs at least
\((x+1)F(M)-D_*\). For the score let \(H_*=333192839\),
\(s=1000032\), \(p=1.781072417990198\cdot79r/H_*\),
\(q=1-p\), \(b=pA/(H_*q)\) and \(h=ps/(H_*q)\). Define

\[
 \beta(z)=b\int_0^1 e^{-hzt}\,dt,\qquad
 G(z)=1-q^z(1-\beta(z)).
\]

For \(0\le x\le n\), concavity gives
\((1-q^n)x/n\le1-q^x\). The width term in the score
is at most \(q^n\beta(n)\le q^x\beta(x)\). Hence even
before incident loss the credited gross probability is
at most \(G(x)\). A nonpositive x leaves only a width
term bounded by b, below the target. As \(\beta\le b\)
and \(\beta'\ge-bh/2\), the derivative of G is at least
\(q^z[p(1-b)-bh/2]>0\) on the nonnegative axis.

Take the first integer k with G(k) reaching the target
plus the fixed debits. The driver checks both adjacent
values. Any passing quote needs \(x>k-1\), hence primary
cost above \(kF(M)-D_*\) and at least k jobs. The retry
cap is nondecreasing because adding jobs at a fixed
retry count lowers the positive Bernstein margin and
raises the variance term. Keep the usual retry bill
at k and every fixed charge.

| Density | Optimistic k | Retries | Floor in T4-years | Excess over old four |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,653,561 | 3,288,624 | 113,358.917 | 37.349 |
| .99 | 1,670,289 | 3,321,866 | 114,485.240 | 34.029 |

Independent arithmetic reproduced the two bounds.
At the pooled gap, changing reservations within these
cells cannot produce a cheaper certified invoice.
This result applies to the current rounded widths,
supply guarantee, score and tariffs. New screening
costs or a different method of proving supply or prime
density would require a new comparison.

## Offline reproduction

The timing option replays the four locally archived
receipts. The default budget run works without those
receipts and omits the empirical gap comparison.

The final end-to-end replay on one low-priority M4 thread
used 16.19 user / 17.43 wall seconds, 414,007,296 bytes
peak RSS. An earlier run used 17.24 / 18.76 seconds,
532,365,312 bytes peak RSS. The host tests and independent
screen are timed separately above. This study used local
CPU time and archived data only.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_grid_check.py --seven
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cell_budget.py --timings
~~~
