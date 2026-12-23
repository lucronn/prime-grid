# Streaming two weighted checks across the last mixed bit

## Protocol · December 21, 2026

Can changing some transition widths by one bit eliminate
one running product, and can fewer refreshes and exports
pay for longer transitions? Use the same corrected power,
prime support and two-fault model as the
[rectangular checks](gfn_rectangular_checks.md).
Freeze the following test before running the stream.

* Use nine wide accumulators, eight odd buckets and one
  dyadic accumulator. Compare against seven odd buckets and
  two accumulators at equal spacing, and the previous
  sixteen plus two. For each design scan integer B from
  1,536 through 2,600, separate mixed and pure costs and
  independent cached runs from 1 to the smaller of 2,047
  and B minus two. Use saturated chunks for mixed bounds.
  Include head effects in pure scans and give the controls
  the same search and price rules. Also report the prior
  1,584 spacing with 51-bit runs. Count the spare product,
  conversions, comparisons, copies and administration.
* Require the original terminal multiplier g to cover all
  selected schedules. Check the determinant and exponent
  conditions, including the whole allowed prime support.
  Reject any schedule exceeding the old plain tail and
  boundary caps. Use the first 316 full spans only. Reserve
  the existing tail, retry, delivery, proof and verification
  charges. Reprice the separate archived, peak and adverse
  cases from the [order budgets](gfn_order_remainders.md).
  Also test compatibility with the [new rounded
  rates](gfn_rounded.md) as a conditional scenario. Require a
  lower modeled ceiling than the previous rectangular
  allowance at both densities. Report the difference from
  reoptimizing the controls and the break-even overhead.
* Replay one sample at a time. Use a physical exponent
  from the shift-one list construction with odd core
  416795486393, all six proof axes and the original g.
  Check its last mixed span, the following plain span,
  the terminal and every side on 1,009 and 10,007.
  Compare to the independently supplied low-bit digest,
  old weighted checksums and endpoint residues. Test
  maximum corrections, high seed, all-zero chunks, random
  samples including nonunits, stale and disordered data,
  a wrong transition with either row masked, accepted
  faults and interrupted replay. Reject any unexplained
  scalar discrepancy or buffer overflow. Use the previous
  protected record and checkpoint machinery with temporary
  files. No target-size test, device run or cloud spend.

### Follow-up after the nine-image run

At rounded rates the nine-image design cost 22,025.658 s
for the first 316 full spans. The same-memory control cost
22,213.761 s, but the optimized eighteen-image control
cost 21,992.043 s. Before closing this comparison, test
whether the single dyadic accumulator can also improve
the best control within that original memory allowance.
Use b from 8 through 17 shifted and 7 through 16 equal,
the same widths, objective and caps. Fix b for the two
phases so the allocations are constant. Only price the
rounded pilot here. Require the two schedules to beat
the best equal schedule on the 286-plus-30 mixture, pass
the valuation, saturation and nonunit controls, and replay
the same physical span and the plain continuation. Keep
the nine-image result separately. Report the marginal
saving and its sensitivity even if the larger layout wins.

## Moving one bit to a level boundary

Use \(T=n+1,\ x=T-i\) for transition i, \(S=2^{20}\).
For bucket count b set
\[
 m(x)=\lceil x/b\rceil,\quad
 u_i=1+2(x\bmod b),\qquad v_i=2^{m(x)} .
\]
Choose \(n=\lfloor (S-1)b/(Bb+1)\rfloor\) and
\(a=S-nB-m(n)\). The first transition has width a.
For all other transitions use width B, plus one if
\(x\bmod b=0\). There are exactly \(m(n)\) longer
transitions and \(1\le a\le B+1\). This just changes
the grouping of the original exponent bits. Each sample
is immutable while both rows update.

For either weight row check the direct equation
\[
 X_T=X_0^{w_1 2^a}3^{\sum_i w_i c_i}
       \prod_{i=1}^{n}X_i^{2^{B_{i+1}}w_{i+1}-w_i}.
\]
Here \(c_i\) is the actual chunk, including any plain
zeros. The dyadic exponent at interior i is
\((2^{B+1}-2)2^{\lfloor(x-1)/b\rfloor}\). The extra
bit occurs exactly when the weight halves. Maintain
one descending product, squaring when the level drops.
This costs \(n-1\) products and \(\lfloor(n-1)/b\rfloor\)
squares. Finish with the run of ones from bit 1 through
B and the seed at \(a+m(n)\).

For the odd row bucket the interior samples by
\(j=(x-1)\bmod b\) and let their products be \(G_j\).
Define
\[
 P=\prod_{j=1}^{b-1}G_j,\quad R=\prod_{j=1}^{b-1}G_j^{j-1},
 \quad J=P(PRG_0)^2 .
\]
For \(j=0\) the exponent on the interior sample is
\(2^{B+1}-3\). For \(j\ge1\) it is
\((2^B-2)(2j+1)+2j-1+2b\,{\bf1}_{j=b-1}\).
The complete interior contribution is therefore
\[
              J^{2^B-2}\,P\,R^2\,G_0\,G_{b-1}^{2b}.
\]
Insert the seed at a plus each set bit of \(u_1\).
This uses positive powers only. Both identities hold
for arbitrary samples, including zero and nonunits.

### Memory and operation counts

Update the b odd buckets and the dyadic product in
separate storage. In the odd array, overwrite slots
\(b-2,\ldots,1\) by suffix products in descending order.
Slot 1 holds P. Multiply slots 3 through \(b-1\) into
slot 2 to get R. Reuse slot 3 for J. Keep slots 0,
1, 2 and \(b-1\) through their last injections. This
takes \(n-b+(b-2)+(b-3)+3=n+b-2\) products and one
square before the scan. At b=17 the last bucket enters
at bits 1 and 5 since \(2b=34\). The equal-spacing
control uses the [earlier identity](gfn_rectangular_checks.md#arithmetic-without-division)
with all set bits of \(2b\), including bits 1, 2 and 3 for
b=7. In that control two dyadic products take \(n-1\)
products after combining and
\(\lfloor(n-1)/b\rfloor+\lfloor n/b\rfloor-1\) squares.

The nine streamed images occupy **864 MiB** at the
[wide image size](gfn_coded_live.md), down from 1,728 MiB.
The larger follow-up uses all 1,728 MiB. These count the
persistent checker accumulators only. The implementation
budget must also hold the live arithmetic engines, immutable
seed and sample, checkpoint state, separate correction
words, product scratch and scan buffers. The odd row can
use freed slots for its cache, saved factor and scan
output. Reserve separate temporaries for the dyadic row.
The scalar driver uses Python integers with explicit bounds.
The largest b=8 mixed sums need 2,042 and 2,098 bits,
so two independent 263-byte words suffice there.

For a cache of c ones, construction takes \(c-1\) squares,
\(\lfloor\log_2 c\rfloor+\operatorname{popcount}(c)-1\)
products. If the run spans bits \(\ell,\ldots,H-1\), insert
\(\lfloor(H-\ell)/c\rfloor\) cached factors plus
\((H-\ell)\bmod c\) individual factors. Start at the
maximum of the correction top bit, highest seed or low
injection, and \(H-c\). If the correction has no bit
at this top position, the first injected factor initializes
the scan and saves a product. Increasing the correction
never lowers either count. All-one chunks simultaneously
maximize both. Empty corrections can favor very long
runs since the scan shrinks as the cache grows.

Charge b plus one or two copies for accumulator initialization,
one per cache doubling and one scan initialization per row.
For the first doubling copy J once and use the still live
original as the saved factor. This saves the redundant first
factor copy in the [short device loop](gfn_live.cu).
Budget at least 32 copies at the full product tariff. At
18 images the largest possible copy premium is eight
products because \(c\le2047\). The [search](gfn_rectangular_stream.py)
checks every allowed cache width, dropping widths dominated
by a smaller width with at most as many products. The square
count is a maximum of a constant and an increasing function
of c. The scan initialization can only cost more products
as c increases. For the joint copy fee compare all remaining
pairs within eight products of each row's optimum.

## Error bound with larger determinants

Keep the [previous prime argument](gfn_rectangular_checks.md#restoring-the-original-prime-decision)
including its assumptions about independent row state, trusted
schedule, fresh inputs, nonzero test and at most two damaged
rows and transitions combined on a normal attempt. The
interior exponents exceed 333,192,839 and the seed weights
are unequal. These are exactly the inequalities used to
prove saturation of any nonunit component after a normal
acceptance. In each schedule the columns are distinct and
give distinct odd-over-power-of-two fractions. On a unit
component an intact row constrains the weighted transition
errors. One fault is killed by a weight and two by the
nonzero determinant of their columns.

Let C include the old lcm through \(2^{46}-1\) and extend
it by all weights and absolute nonzero determinants used.
There is no need to compute C itself. The union of selected
schedules has 936 distinct columns and 437,580 absolute
pair determinants, the largest 85 bits. For odd r in the
entire eligible support, put
\(q=r^{1+\lfloor\log_r(2^{46}-1)\rfloor}\). An extra
r-adic power would require
\[
                  2^k A\bmod q=D,\quad
             A,D\in\{1,3,\ldots,33\},\quad 1\le k\le79 .
\]
This follows by removing the smaller common dyadic factor.
Equal dyadic levels give a nonzero difference bounded by
32. The [finite check](gfn_rectangular_stream.py) used all
667 primes from 5 through 5,000 and found no such equality.
All weights separately obey the same valuation cap.
Both physical grids use only this support. Thus the old
\(g=\gcd(C_{\rm odd},d^L)\) works exactly, including on
omitted proof axes. The 46-bit bound applies to each
prime power needed in g, even when a determinant is larger.

Use these checks on the first 316 full spans including
the pure spans there. The [length rule](gfn_checks.py)
leaves at least \(332192019-316S=842003\) plain steps
and at most two intervals. Apply the exact geometric checks
there. These squares clear all possible dyadic error orders.
The mixed exponent is \(d^L/(Wg)\). In each independent
terminal copy raise H to g before the sign and side checks.
At a prime the residual odd error divides both
\(C_{\rm odd}\) and \(N-1\), hence g. On any full pass,
raising conceptually by \(C_{\rm odd}/g\) preserves the sign
and all inequalities in the order-\(2W\) subgroup since
this quotient is coprime to \(N-1\). This gives the previous
deterministic proof with the corresponding powered witness.
A candidate hit still needs fresh independent certification.

## Replay and failure controls

The [replay](gfn_rectangular_stream.py) uses
\(d=416795486393=11\cdot13\cdot19\cdot53\cdot937\cdot3089\),
\(s=1,\ L=2^{23}\) and all six powers in W.
The bit lengths of W and g are 240 and 252. The mixed
part has 323,804,380 steps after the leading one. To
recover the last \(t=842972\) mixed bits and a residue
of the preceding prefix, reduce \(d^L\) modulo
\(Wg\,2^t\operatorname{lcm}(1008,10006)\) and divide by
\(Wg\). Only 105,372 bytes of exponent data are needed.
The digest of those bytes and both old 1,597- and 1,629-bit
correction digests matched the independent calculation.

| Modulus | Start of span 309 | Last mixed bit | End of 309 | End of 310 | H |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,009 | 904 | 588 | 404 | 949 | 573 |
| 10,007 | 1,770 | 4,625 | 7,404 | 3,631 | 3,299 |

All four shifted pairs matched the boundary controls.
The full sign powers and each of six complementary powers
also matched division of the original exponent after a
separate modular reduction. These are small-modulus tests
of the actual bit schedule. In 30 additional two-row
comparisons with direct positive powers, including the
high-seed layout at B=1,931, all counts and results agreed.
The pseudorandom seed was 20261221512. An independent
integer calculation verified 4,213 interior identities
and enumerated both caches at eight control widths.

With b=8 at rounded prices, transition 416 consumes
1,367 mixed bits and 662 plain bits. The correction sums
are 2,040 and 2,097 bits. Truncating both to 64 bits
failed both rows on both moduli. The [checkpoint controls](gfn_stream.py)
rejected discontinuous, truncated or wrongly anchored
records. The driver interrupted the stream at the crossing,
restored the prior boundary, interrupted a commit before
rename, and recovered by recomputation after each of three
corruptions. The plain continuation still matched. A single
bad transition at the crossing or endpoint was caught even
with either comparison masked.

Two transition errors can pass. Modulo 1,009 multiply
the outputs at distances four and zero by 935 and 302.
Both checks agree with 576 in place of 404. The ratio
has order seven, covered by C. This illustrates the
weaker intermediate guarantee. The surrogate modulus
is unrelated to the order of an actual prime on this grid.

## Equal-odds pricing

Use the [same four wide operation rates](gfn_coded_rows.py)
of 6.885231, 11.020750, .917122 and .803926 ms for squares,
products, conversions and comparisons. Include a spare
product, \(n+2\) conversions, three comparisons, the copies
above, and 11 seconds per span. At n interiors pay for
\(n+1\) draws and \(n+2\) exports. This respects the
[conditional lift bound](gfn_pair_envelope.md) on \(S+683\)
states per attempt. Freeze each true transition input before
its fresh draw. Longer transitions are permissible in that
bound. Transferring the hardware incident rates to the new
cadence and resident memory is a separate assumption.

| Timing basis | Draw ms | Export ms | Mixed B, a, n | Runs | Plain B, a, n | Runs |
| --- | ---: | ---: | --- | --- | --- | --- |
| Archived, b=8 | 19.006243 | 4.154600 | 1856, 1721, 564 | 53, 64 | 1926, 764, 544 | 385, 642 |
| Peak and adverse, b=8 | 23.203218 | 4.154600 | 1925, 1308, 544 | 52, 52 | 1969, 1001, 532 | 656, 656 |
| Rounded pilot, b=8 | 23.203218 | 7.492969 | 2029, 1547, 516 | 52, 52 | 2049, 1473, 511 | 512, 512 |
| Rounded pilot, b=17 | 23.203218 | 7.492969 | 1986, 1923, 527 | 64, 64 | 2049, 1506, 511 | 512, 512 |

| Design | Mixed S / P | Plain S / P | Mixed s incl. boundary | Plain s incl. boundary |
| --- | ---: | ---: | ---: | ---: |
| Archived, b=8 | 3984 / 1219 | 3919 / 1127 | 65.829252 | 63.886244 |
| Peak and adverse, b=8 | 4103 / 1189 | 4004 / 1104 | 68.123764 | 66.166063 |
| Rounded pilot, b=8 | 4305 / 1138 | 4161 / 1062 | 69.890100 | 67.902983 |
| Rounded pilot, b=17 | 4178 / 1153 | 4128 / 1070 | 69.528733 | 67.830061 |

Each loaded check before boundary fees fits the old
58.055970836 s plain tail cap. The old 683 draws and 684
exports cover both tails and every retry. Keep the old
classification of slow primary steps, the historical retry
floor and the rounded pilot's external boundary premium.
The 316 initial spans are the only source of savings.
Allow 310 mixed and six pure for shift one, 286 and 30
for shift four, by the respective \(L-1\) and at least
\(4L-1\) plain suffixes. The inherited geometric budget
charged 310 plus six for both. For a fair comparison
between rectangular designs price the same number of
mixed and pure spans with each one's actual boundary count.

| Seconds per full job for the first 316 spans | Archived | Peak | Rounded pilot |
| --- | ---: | ---: | ---: |
| Geometric budget with boundary caps | 23200.838 | 24106.663 | 24828.231 |
| Previous rectangular B=1584, c=51, actual counts | 21000.912 | 21865.467 | 22564.882 |
| Equal spacing, nine images | 21005.065 | 21663.380 | 22213.761 |
| Shifted, nine images | 20790.386 | 21468.379 | 22025.658 |
| Equal spacing, eighteen images | 20748.046 | 21434.282 | 21992.043 |
| Shifted, eighteen images | | | **21920.119** |

The initial nine-image proposal beats its memory-matched
control by .846787% on this part of the rounded budget.
It costs an additional 33.615 s against the optimized
eighteen-image control. In the larger follow-up the equal
minimum was b=16 and the shifted minimum b=17. The 71.923 s
difference is .327042% of the matched checks and boundaries.
The runner-up shifted b=16 costs 21,925.033 s. An independent
integer evaluation of all 1,038 interior coefficients in
the b=17 pair reproduced both loaded counts and the price
transfer. The actual mixed stream there had 1,998 and 2,021
correction bits, versus saturated maxima of 2,000 and 2,023.

### Conditional 50% ceilings

Start each arm at its geometric budget. Subtract the
new initial charge including the appropriate boundaries
from the old one. Debit 112.190673603 seconds for three
independent terminal corrections and preparation, then
.000002 seconds for cap rounding and take the floor.
The resulting reductions per full job are 2,298 s archived,
2,526 s peak and adverse, 2,690 s rounded with nine images
and 2,795 s rounded with eighteen. The last one uses the
two [rounded pilot timings](gfn_rounded.md#conditional-price-at-50-discovery-odds)
only as a conditional rate scenario. No joint timing exists.

Use the [width and terminal transfer](gfn_rectangular_checks.md#equal-odds-cost-transfer).
At quota Q and reduction \(\delta\) credit only
\[
 ((Q-2300)\delta -1438901.4842952765)/31557600
\]
years. This covers lost width and side discounts and reserves
the extra charge on 12,000 terminal retries, 41 recovery
paths and 164 independent powers. Keep the 100 audit years,
prior screening, recovery and final proof. Add .0005 years
to the quoted starting bills and round final prices upward
to the next .001. Each row starts independently.

| Scenario | Nominal T4-years | At 99% density |
| --- | ---: | ---: |
| Archived shift one, nine images | 99,874.771 | 100,865.026 |
| Peak shift four, nine images | 114,264.547 | 115,403.600 |
| Adverse shift four, nine images | 115,678.539 | 116,831.741 |
| Rounded pilot shift four, nine images | 113,082.694 | 114,209.733 |
| Rounded pilot shift four, eighteen images | **113,077.199** | **114,204.182** |

Against the previous [nine-versus-eighteen comparison
basis](gfn_rectangular_checks.md#conditional-50-campaign-ceilings)
at peak rates the nine-image projection reduces the earlier
114,306.206 by 41.659 T4-years. Against the rounded geometric
113,223.428 the larger projection saves at least 146.2285
T4-years after rounding, .1291504% or 1.00129317×.
The b=17 improvement over reoptimized equal b=16 alone
is only about 3.764 T4-years on the same transfer scale.
An added .215 microseconds per primary step across all
affected spans including retries can consume that marginal
gain. Against the rounded geometric bill the corresponding
margin is 8.36 microseconds. The difference between the
two shifted memory options is just 5.495 projected years.

The [shift-one](gfn_disjoint_grid.md) and [shift-four](gfn_shift_four.md)
40-bit inventories contain 3,814,565 and 3,717,087 separate
survivors. Use respectively 1,653,816 and 1,653,856 jobs
at nominal density, 1,670,546 and 1,670,641 at .99 density.
The prime rate, supply after 79-bit sieving, dependence and
incident assumptions are those of the corresponding lists.
No change to candidate selection or discovery probability
was measured. Both combined scenarios depend on sustaining
the pilot rates at longer redraw intervals with the wider
checks resident. The previous rounded estimate remains the
device-informed reference pending a joint run.

## Reproduction and next test

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rectangular_stream.py
~~~

Five low-priority parent M4 invocations including partial
pilots took 15.48 CPU / 16.51 wall seconds, peak RSS
77,316,096 bytes. The final complete run took 5.27 CPU /
5.42 wall seconds. Two independent Python checks reported
.47 CPU seconds combined before the independent cache grid.
The additional small integer controls used JavaScript
and a separate sweep. No GPU or cloud usage in this study.

Next test the actual wide-image layout and full correction
words at the device interface. Rehearse without hardware
by replaying the buffer writes, including overlapping copies
and interrupted captures. Compare with the scalar checksums.
The .215 microsecond margin for the larger design makes
more fine spacing sweeps a low priority.
