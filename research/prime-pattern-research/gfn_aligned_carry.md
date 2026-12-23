# Four shared transform factors in a generalized Fermat radix

## Protocol · December 21, 2026

Test \(N=B^n+1,\ n=2^{21}\) with the original
[eleven signed transform primes](gfn_pair_envelope.md)
and \(B=4096dS\), where S is a product of four
of those primes. A pilot counted raw axis slots
before taking any divisor positions. Use four
factors because the [five-factor count](gfn_aligned_supply.md)
cannot fill the projected quota even with every
row surviving. This is a different family from
the fourth-power radices in the shift-four model.

* Test collapsing seven 12-input quotient rows
  to four input columns plus one common correction.
  Preserve the original fractional and slope
  projections, dither and exact integral quotients.
  Reject any wrong congruence, overflow or change
  to the carry trajectory. Require at least 3%
  fewer product halves for the complete square at
  the [paired count tariff](gfn_packing_floor.md).
  Charge setup, new shared traffic, synchronization,
  potential timing penalties and screening separately.
  Give no T4 time credit for a count.
* Use every four-subset of the eleven primes at
  both ends of its admissible odd d interval,
  excluding multiples of three. Check both
  multipliers, signs, near-guard lifts and both
  wraps. Test full recurrences in small rings
  with real word sizes, including the two physical
  grid endpoints, a negative unit, all half digits,
  and random starts. Use Random(20261221547).
  Require independent calculation and detection
  of incorrect alignment, missing scale, stale
  predecessor or reversed wrap.
* Let \(C_0=256\cdot3256033567,\ C_1=256\cdot3536515888\).
  Choose the two left primes from the smallest
  five, the two right primes from the largest six.
  Left values \(X=p_i p_j x\) with composite x
  coprime to six lie in
  \([4C_0^2/(5\cdot64),4C_1^2/(5\cdot64)]\).
  Right values \(Y=p_k p_l y\) with prime y above
  three use the factor \(5/(4\cdot64)\) instead.
  Take the first 2,560 values of each in increasing
  order. Require no repeated product across the
  resulting grid and \(B=4096XY\) in the complete
  [packed range](gfn_dither.md).
* Screen all prime divisor positions below
  \(2^{32}\). Compare the survivor bitmap with a
  second independently generated one. Test zero
  operands when a divisor position itself is a
  transform prime. On the ordered survivors use
  Random(20261221548) for a distinct sample of
  2,048 ranks. Test survival through 36 bits.
  Use a 95% one-sided Hoeffding lower bound.
  Advance the supply study if the lower bound
  exceeds .80 and the projected surviving count
  at 81.322 bits exceeds 1.7 million under a
  36/b law. No assumption that this projection
  gives a verified supply guarantee. No labels of
  target candidates or full-size primality tests.
* Compare the expected extra sieve cost at fixed
  depth and two bits shallower. Retain proof,
  replay, retries and failure assumptions in the
  risk discussion. Price the change as a sensitivity
  pending measured phases and an independent deep
  supply study. Use a single local CPU thread only.

### Price protocol after the shallow pilot

Use a conditional supply sensitivity directly from the
32-bit census. Grant 90% of the \(32/b\) mean on these
survivors. Test a bound on the variance using arbitrary
fixed signs at each remaining progression prime and fresh
independent higher lifts for the odd prime factors of the
axes. Check the predicted two-row bound on small moduli.
The pilot can falsify the mean at 36 bits but cannot
establish it to the proposed horizon. Give every deep
survivor the conservative full-strip marginal in the
[prior projection](gfn_prime_dependence.md) at depth b,
and stress this by .99. Use at least the respective
[paired comparison scores](gfn_joint_exposure.md#repricing-at-a-slower-measured-control).

Use the same recovery pressures with a premium for
dither failures. Check the side-power schedule proposed
by an independent researcher, splitting at the axes,
and transfer the old costs for ordinary arithmetic,
audits and verification to a suitable deterministic
representation. Compare depths \(81+\log_2(5/4)\)
through \(83+\log_2(5/4)\) in one-bit steps. Transfer
the old fees per raw position and show sensitivity
to higher prices. Require the new main arithmetic to
break even after all these costs before considering
a device benchmark. Report the required rate change
and the outcome if the paired product-count saving
transferred proportionally. Keep all timing claims
conditional on actual experiments.

### Compiler protocol after pricing

At both grid endpoints and both multipliers, compare a
generated aligned carry with ordinary signed paired rows
on the **same** new radix. Keep the physical order of
field planes. Unroll the four shared columns first in the
dots. Test the straightforward shared-memory transfer of
the extra seven words and a version shuffling within each
warp with a shared slot per warp at the boundary. Preserve
the two block barriers and two predecessor lanes. Reject
calls, local memory operations and errors in either the
dense or paired replay, including the negative wrap and
a partial last block. Require the original GMP coefficient
checks on the host with undefined behavior trapping and
a separate layout check. Compare whole-square virtual
counts with the recorded 770-instruction carry and
9,094,660,608-instruction paired control. Use the
2.658% and 3.102% whole-step break-even figures as
diagnostics at the transferred and 25% higher screening
prices. A virtual instruction reduction supplies no
elapsed time credit.

## Four-column identity

Let \(S\) also denote the four selected field indices,
\(T=Q/S,\ Q=\prod_j q_j,\ u=4096d,\ B=uS\).
Use \(a=1,3\) for the multiplier and \(R=2^{32}\).
For the unfused coefficient x use the
[signed lift](gfn_pair_envelope.md#range-and-probability-result)
\(x=\sum t_j M_j\) with \(M_j=Q/q_j\). Include a
twelfth term \(M_*=Q,\ t_*=-h\). Set
\(A_j=\operatorname{round}(aM_j/B)\). The original
fixed-point correction \(\kappa\) gives the quotient
\(Z=\sum t_j A_j+\kappa\). The two slope projections,
two fraction projections, predecessor, dither and
rounding rule still compute this same integer for each
given signed lift.

For \(j\) in T or the last column take \(G_j=aM_j/S\).
These are integers congruent to a modulo 4096, since
each field prime is one modulo \(2^{21}\). For j in S
take the closest integer in this congruence class to
\(aM_j/S\). Precompute \(r_j=(uA_j-G_j+a)/4096\), then
form the following shared correction and short dot.

\[
 H=d\kappa+\sum r_jt_j,\qquad c=4096H-a\sum t_j,
 \qquad D=c+\sum_{j\in S}G_jt_j .
\]

Expanding gives \(uZ=D+\sum_{j\notin S}G_jt_j\).
Modulo \(q_j\) in T the last sum has just one surviving
term, \(a t_jT/q_j\). Also \(a u x\equiv B a t_jT/q_j\).
For the emitted digit \(y_i=a x_i-BZ_i+sZ_{i-1}\),
with \(s=-1\) at wrap and \(+1\) elsewhere, we obtain

\[
 \begin{aligned}
 y_i&\equiv a x_i+sZ_{i-1} &&(q_j\mid S),\\
 u y_i&\equiv-BD_i+s(D_{i-1}+a t_{i-1,j}T/q_j) &&(q_j\mid T).
 \end{aligned}
\]

The four S fields keep the full quotient. In each T field
the current coefficient disappeared and only four columns
remain in D. Store \(y/R^2\) or \(uy/R^2\) respectively.
Absorb \(u^{-2}\) into the seven corresponding lift
weights for the next square. The inverse exists because
\(d<q_j\) and the fields are odd. Both predecessor terms
must reverse sign together. Refresh and export must apply
or remove the scale on the correct fields. Those paths
have yet to be connected to this kernel.

### Integer ranges

The prior lift and fixed-point proof applies throughout
the original strip, conditional on a frozen mathematical
input before a fresh table of independent draws. Use the
guard \(|x|\le.495Q\) before multiplying by a. For
\(T_j=\lfloor(q_jR+q_j^2)/(2R)\rfloor\), the absolute
mass bound is \(m=7+\sum T_j=8093105671\), with
\(m_S\le3124939776\). Also \(d\le117534164\) and
\(|r_j|\le\lfloor d/2\rfloor+1\) by the two nearest
integer bounds and integrality. All paired inputs fit in
signed 32 bits. Compute their cross terms with unsigned
64-bit wrap and interpret the bounded result as signed.

From the original slope and dither rule,
\[
 |Z-a x/B|<3(.495)Q/B^2+1+2^{-19}<31507.
\]
Thus \(|\kappa|\le\lceil m/2\rceil+31507=4046584343\).
The [integer controls](gfn_aligned_carry.py) include
an in-range lifted coefficient with zero predecessor
and draw giving **2,405,429,381**. A signed 32-bit
correction fails even inside the guard. For a 32-bit
unsigned multiplication by d with a 64-bit result,
subtract \(dR\) when the original correction is negative.

Before cancellation the absolute sum for H is below
\(2^{60}\). The stronger bound comes from
\[
 c=u(Z-a x/B)+\sum_{j\in S}(a M_j/S-G_j)t_j .
\]
Hence \(|c|\le15174497792147456<2^{54}\) and
\(|H|\le(|c|+3m)/4096<2^{42}\). Multiply H by 4096
only after cancellation. The row numerators are bounded
by \(m\lfloor q_j/2\rfloor+|\kappa|\) on S and
\(m_S\lfloor q_j/2\rfloor+|c|\) on T. After one signed
Montgomery reduction the limits are 1,766,268,217 and
1,061,449,527. The final numerator magnitudes are below
.183236 and .430374 times \(Rq_j/2\) respectively.
Every output lies strictly between \(-q_j\) and \(q_j\).

Off guard, the original lift error below .004266 still
gives a represented value of magnitude at most .504266Q.
Allow even Q and replace 31507 by 64000. The correction
fits below \(2^{32}\) in magnitude, H below \(2^{43}\),
c below \(2^{55}\), and the two final ratios are below
.183236 and .431222. This checks arithmetic safety. A
wrong lift can still invalidate a result, covered only
by the [conditional incident model](gfn_pair_envelope.md#recovery-at-the-existing-quotas).

### Replays and mutations

All 330 four-subsets at their two admissible d endpoints
and both multipliers gave 1,320 plans. Each used six
coefficients including both guard edges and a random
value with Random(20261221558). An independent integer
implementation matched the 87,120 little-endian signed
output words by SHA-256.

~~~text
a53f3516f839f5269d6a56700a7f4abd828c7b888fc25358a9765fd4424ef6c9
~~~

Omitting the scale or using the current lift in place of
the predecessor each changed 55,440 congruences. Reversing
only the short dot at wrap changed 9,240. A unit quotient
shows the missing cancellation if a T field is declared
shared. On the frozen 192 connected steps at ring lengths
four and sixteen the scaled and original implementations
gave identical integer digits and direct modular values.
The proof preserves exact Z for a given lift. Distinct
representatives at a rounding threshold can still lead
to different legal digit expansions.

## Measured grid and conditional survival

The [grid driver](gfn_aligned_grid.py) found 2,885 and
2,706 physical axis choices before taking 2,560 per side.
There are 552 distinct x and 241 distinct y. Each field
factor occurs once and the partitions recover both field
pairs. Then the largest residual prime y recovers the
split because \(x\le9097<9103\le y\). This proves
uniqueness of all 6,553,600 B and rules out proper powers.
The extrema, checked with outward interval logarithms,
give **100,000,185 to 100,276,979 decimal digits**.

Every prime divisor is \(p=1+2^{22}k\) by the order
of B. Through 32 bits there were 96 prime positions,
3,582 zero axis keys and 1,366,055 strike events including
repeats. A zero base modulo p cannot yield minus one.
There were **5,315,944** survivors. Through the next
1,224 prime positions 1,810 of 2,048 distinct sampled
survivors remained. The measured ratio .8837890625
gives the one-sided 95% lower value .85674502527 for
this fixed 32-to-36-bit step under uniform sampling
without replacement. A separate program used trial
division for the axes, Proth checks for the positions,
row bitsets, popcount selection and candidate-first
scalar powers. The bitmap and the ordered little-endian
uint32 index and uint64 first additional divisor trace
(zero for a survivor) matched these two hashes.

~~~text
6523fe0b34ff0dfab13d566317bb4178664884b984342ef4e35a12b009d4f7b5
5a39c4a63ea4b8c9a32b058996a25ee4a646c7ad028c09b8d2b1b4935bc2999a
~~~

Multiplying the lower value by \(36/b\) and the census
projects 2,016,168 survivors at \(b=81+\log_2(5/4)\).
The physical-supply gate passed. The confidence bound
ends at 36 bits. For pricing make a separate assumption
that the surviving count X has mean at least
\(\mu_0=.90(32/b)\cdot5315944\) given the shallow data
and prescribed signs. This would require .80 at 36 bits.
The actual harmonic sign exposure and mean at depth
still need checking.

### Dependence from identical field pairs

As in the [sign model](gfn_sign_prefix.md), fix all
signs and sample independent higher logarithm coordinates
modulo k per odd base prime and progression prime. A
compatible strike has probability \(1/k\), otherwise
zero. Distinct S or distinct y give a two-column minor
of determinant one up to sign, so those two rows are
independent. With both fixed, subtract the two exponent
rows and use the common y coefficient. The greatest
common divisor g of the residual valuation differences
is at most five since \(x<5^6\). The joint strike
probability is at most \(\gcd(k,g)/k^2\). This follows
by solving for y and using the image of the remaining
linear form in the cyclic group.

Within each left field pair, group x by the exponents
of its prime factors modulo h. For \(h=2,3,4,5\) the
counts of distinct unordered collisions are 16, 0, 0, 0.
An independent census obtained 2,537 singleton groups,
seven doubles and three triples for h equal to two.
Thus only 16 pairs times 2,560 right choices can have
positive covariance. Even there g is two. The excess
over independence per progression prime is at most
\(1/k^2\) for survival as well as strikes. Telescope
the products of the two survival laws over primes,
bounding all other factors by one. With \(k\ge1024\)
the sum is at most \(1/1023\). This gives
\[
 \operatorname{Var}(X)\le5315944/4+2(16)(2560)/1023
 <1329066.079 .
\]
This assumes independent lifts between primes. It
covers arbitrary compatible or incompatible fixed
signs, but the mean floor is separate. For a quota
\(j<\mu_0\), bounding the positive part by a quadratic
gives \(E(j-X)_+\le\operatorname{Var}(X)/(4(\mu_0-j))\).
Subtract that shortage divided by j from one for
the fill factor on every prefix. The calculation
has no target prime labels or measured enrichment.

## Proof and independent replay

Use \(M=N-1,\ F=2^{12n}\). The odd part of B has
at most nine distinct prime factors. Five distinct
primes at least five already exceed 9,097 in product.
Each of the four field primes, each prime dividing x
and the prime y contribute their least power
\(w_r=r^e\ge2^{37}\) to W. All \(e\le16\).
Compute \(P=3^{M/(2W)}\bmod N\). Require
\(P^W=-1\) and \(P^{W/w_r}\ne-1\) for every r.
A prime has the full sign since \(N\equiv5\bmod12\).
A failed side after a full sign leaves an unresolved
candidate.

To see sufficiency, let \(O=\operatorname{ord}_N(3)\).
A full sign gives \(O\mid M\) and forces F to divide
the order at every prime factor. A complementary
power squares to one exactly when \(w_r\mid M/O\).
In that event its odd \(w_r\)-th power is itself, so
it equals minus one. The side tests therefore imply
\[
 M/O\le\prod_r(w_r/r)<2^{333}<\min(F^2,\sqrt N).
\]
For a semiprime the order divides both predecessors
and is below \(\sqrt N\). Repeated prime powers
cannot add factors to O since M and N are coprime.
With three or more factors counted with multiplicity,
the shared F reduces the lcm of the predecessors
below \(M/F^2\). These contradict the index bound,
as in the [full-order proof](gfn_symmetric_carry.md#full-order-certificate).
In the semiprime case \(O\le\sqrt N-1\) suffices
directly. The enumerated grid gives a stronger index
bound \(2^{290}\). For a uniform nonsquare at a prime
the worst union of side failures over the grid is
below \(1.971\cdot10^{-11}\). The fixed witness
three after earlier misses still needs its own
\(10^{-10}\) conditional allowance.

Split W into the disjoint axis products \(W_X,W_Y\).
Raise P to each one to start the opposite branch.
Sort components decreasingly within an axis. Recursively
split after the first floor-half and raise to the
product of the opposite child to visit each child.
Finish the full sign from the smallest X leaf only.
All binary powering counts separate into a sum over the
two axes, including the two starting exponents. The
[price driver](gfn_aligned_price.py) checked complementary
powers modulo 77. A second implementation also covered
nonunits on all 2,560 zipped pairs. Individual maxima
give 1,454 squares, 707 products and 17 calls. The
maximum weighted costs per axis are 12.498837544 and
5.278134548 seconds. With ten seconds of overhead,
round up to **27.776973 seconds per copy**. Pay for
three copies on every primary, terminal retry and
independent replay.

The old replay used a square radix split. Here a separate
deterministic implementation can use a twelfth ordinary
field 1,004,535,809. The product of all twelve exceeds
\(2n(B+2^{24})^2\) throughout the strip. The balanced
powers of three through \(3^{4095}\) fit in 41 columns
by the low-end radix bound, so the
[window table](gfn_window_replay.md) needs 8,060,928
bytes. A production implementation still needs exact
carry, conversion, comparison and timing against the
original independent engine. Using the previous rates
for these operations is a sensitivity.

The separate axis lists imply \(2^{318}<W<2^{437}\).
Use at most 333,112,594 main steps, including 25,165,823
plain ones. At most 307,946,771 are mixed. Charge the
old larger mixed interval-check budget. The first 316
spans are full and both possible tails are plain.
The independent window budget uses 25,666,327 products
including table preparation, 8,225 seconds setup, all
squares, products, conversions, comparisons, terminal
copies and the 10% arithmetic margin. It comes to
2,890,968.208020 seconds per replay. A separate outward
power check found a tighter maximum of 333,112,515
main steps. Keep the larger figure in all prices.

## Matched price sensitivity

After screening, assign a conditional prime floor
\(1.781072417990198\,b/333192839\), or .99 times this,
on every filled place following earlier misses. This
is an extra assumption about prime density and dependence.
Use the [prefix campaign](gfn_prefix_recovery.md) with
the common retry pool at the slower phase, 5,000 extra
retry starts, 12,000 terminal retries, 41 paired recovery
slots and 164 window replays. Inflate the conditional
incident means by 1.00000002, retain the .0030042202
residual debit, add .00001 and an extra \(10^{-10}\)
for sides. Apply each pressure to its prefix and require
the respective nominal and .99 scores .500088250031
and .500088407582. Primary and retry overheads are
51,838.340188 and 4,708.239229 seconds including the
prior boundary and startup tariffs. The fixed reserve
is 119.014799486 T4-years including audit and replay.
All extended costs and incident laws need validation.

Use \(b=j+\log_2(5/4)\). Transfer 58.675 T4-years
for \(k<2^{48}\) and \(1.25\cdot.278581776\) seconds
per window of \(2^{22}\) later k, up to the exclusive
\(5\cdot2^{j-24}\). Add three days of preparation and
selection separately. This family has four times the
old raw positions at fixed depth. It also needs 5,120
axis terms versus 4,800, different seeds and reduction
of the long axes before direct confirmation. The B
product is too large for a direct 128-bit multiply.
No measured cost per new position is available.

| j | Density | Jobs | Retry starts | Score at one fewer | Score | Screen years |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 81 | 1 | 1,608,880 | 3,204,832 | .500088181581 | .500088397569 | 1,953.674 |
| 81 | .99 | 1,625,133 | 3,237,131 | .500088380478 | .500088594303 | 1,953.674 |
| 82 | 1 | 1,589,335 | 3,165,991 | .500088035570 | .500088254216 | 3,849.413 |
| 82 | .99 | 1,605,391 | 3,197,899 | .500088364297 | .500088580754 | 3,849.413 |
| 83 | 1 | 1,570,260 | 3,128,084 | .500088045115 | .500088266418 | 7,640.891 |
| 83 | .99 | 1,586,123 | 3,159,608 | .500088334007 | .500088553096 | 7,640.891 |

The assumed minimum mean supply decreases from
1,882,631 to 1,837,442 at the three depths. The
expected shortage cap ranges from 1.214 to 1.323
places rounded up. Use the [two paired prices](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
in earlier / slower order. The matched nominal costs
were 112,353.623 / 125,907.976 T4-years. The third
column below transfers those phase times directly.
The fourth multiplies only main and retry phase times
by the ratio of product counts. The final column gives
the required reduction in those times to break even.

| j | Density | Direct transfer, T4-years | Product proxy, T4-years | Break-even % |
| ---: | ---: | ---: | ---: | ---: |
| 81 | 1 | 115,279.114 / 129,107.812 | 110,134.444 / 123,316.879 | 2.657 / 2.582 |
| 81 | .99 | 116,422.703 / 130,391.097 | 111,226.063 / 124,541.665 | 2.655 / 2.579 |
| 82 | 1 | 115,799.633 / 129,460.339 | 110,717.461 / 123,739.756 | 3.169 / 2.902 |
| 82 | .99 | 116,929.362 / 130,728.071 | 111,795.848 / 124,949.696 | 3.148 / 2.883 |
| 83 | 1 | 118,248.962 / 131,745.716 | 113,227.784 / 126,093.789 | 5.487 / 4.827 |
| 83 | .99 | 119,365.110 / 132,998.209 | 114,293.209 / 127,289.186 | 5.431 / 4.776 |

At j equal to 81, the product proxy would save
1.975173% / 2.057929% (1.020150× / 1.021012×)
nominally and 1.978363% / 2.061739% at .99.
A 25% more costly screen raises nominal break-even
to 3.101146% / 2.976460%. Doubling it requires
4.432162% / 4.158936%. At the original depth the
product proxy loses even with the original per-position
fees. An independent 70-digit replay reconstructed
the nominal j equal to 81 result, both adjacent
scores and both price scenarios from the archived
rates and binomial tails. These figures depend on
the new mean, prime, hardware and recovery assumptions.
They do not qualify for a change in the discovery estimate.

## Compiled result

In the [paired count](gfn_packing_floor.py) the old
317 product halves per carry site lose seven times
eight for the removed columns and eight for the
four zero cancellation coefficients. Add twelve
for the paired r dot and allow three for \(d\kappa\).
The resulting 268 reduce 2,198,863,872 to 2,096,103,424
per square, **4.673343% fewer** or 1.049025× by count.
The paired input adds fall from 178 to 134 before
the additional wide sum, shifts and sign adjustment.

The [device-free generator](gfn_aligned_kernel.py)
retains field addresses and places the four S inputs
first in each paired dot. The short rows reuse the
first two input cross products. It transfers seven
additional predecessor words per lane. Direct shared
storage increases the allocation from 15,360 to
22,528 bytes per 256 lanes. The warp version needs
only another 224 bytes, writing each warp's last
lane and using seven upward shuffles elsewhere.
Every lane participates before the exit mask.
Both variants have two block barriers, zero virtual
local loads or stores and zero calls. Neither has
a native register or occupancy measurement.

At both endpoints the common host arithmetic passed
16,384 GMP coefficient comparisons in total with
undefined behavior traps, dense versus paired rows,
both multipliers, limits, partial blocks, parity
independence, bad scale and wrong wrap controls.
The separate warp layout check verified the two
predecessors at block and warp seams and the short
final block. The Clang 22 virtual counts agreed for
all four endpoint and multiplier cases. These are
static PTX counts using the recorded transform cost
of the [named paired control](gfn_warp_variants.md#dense-carry).

| Carry | Instructions per lane | Per square with transforms | Reduction vs prior |
| --- | ---: | ---: | ---: |
| Original family | 770 | 9,094,660,608 | — |
| New grid, ordinary | 762 | 9,077,750,272 | .185937% |
| Short rows, shared | 704 | 8,955,150,336 | 1.533980% |
| Short rows, warp | 732 | 9,014,336,512 | .883201% |

The shared change by itself saves 1.350554% relative
to ordinary carry on this same grid. Even the total
1.533980% fails the price diagnostic. If time followed
this count, the j equal to 81 nominal bills would be
113,590.426 / 127,206.994 T4-years, or 1,237 / 1,299
more than before. The product and instruction proxies
give opposite answers. In the previous device study
the dense carry saved 5.67% virtually and lost 1.61%
on the first device. Give this route zero time credit.
At the earlier prices the virtual target requires
at most 655 instructions with this transform. The
next local test should reduce the common correction
and two 12-input fractional projections together or
reduce new screening work per k. Any improved carry
must be compared with the same optimization on the
original grid before timing.

## Reproduction

Run in the project on the M4 with the archived price
inputs. The last command also needs Homebrew GMP,
Clang and LLVM 22. The compiler emits virtual assembly
in a temporary directory. No GPU is required.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_grid.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_carry.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_price.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_kernel.py
~~~

The four final replays, axis pilots, first controls,
initial coarser variance price and compiler inventory
used 11.60 parent M4 CPU / 12.49 wall seconds, peak
157,450,240 bytes. Independent checks cost .66 CPU
seconds for the lift and bounds, .47 for the bitmap,
.82 for the sample, .71 for the certificate, .36
for the variance and .13 for the price. The separate
[five-factor census](gfn_aligned_supply.md) used 3.26
CPU seconds. No device time, cloud allocation, model
training or target power was needed for these checks.

## Follow-up protocol · Share the fractional sum

The first compiler test missed the threshold by 49
virtual instructions. Test whether using a denominator
that includes d can replace the two full fractional
dots by one four-term dot in addition to the common r
dot already paid. Allow a new legal rounding rule
within the same strict \(2^{-19}\) tolerance. Check
signed high products against exact integers, near ties,
the guard, arbitrary signed inputs, connected modular
values and the original compiled GMP oracle at both
endpoints. Require a separate range review and at
most 655 virtual instructions for both multipliers on
the direct shared layout before prioritizing further
device work. Charge the multiword reciprocal explicitly.
No timing extrapolation from a cheaper virtual opcode.

The preliminary range review found that increasing
the slope unit can invalidate the earlier reciprocal
error argument. Use \(2^{60}/J\) with a 20-bit shift.
Transmit the floor of the previous projected slope in
units of the new high word. Its extra error is below
\(2^{-30}\) and it needs only one 64-bit slot. Accumulate
the mass in pairs of two signed 32-bit words before
widening. Test the unmodified control separately.

The arithmetic check below gave 663 virtual instructions.
Test whether explicitly packing **both** the old and new
predecessor arrays into groups of four contiguous 32-bit
words can close the remaining gap. Preserve word count
with a final pair and/or singleton. Verify all lane tags,
128-byte shared transactions, crossing a warp, and the
compiler's actual vector operations. Require a 2.658%
saving against the better of the scalar control and an
equally packed original carry. If the common optimization
also helps the old family, report the separate result.

### Shared denominator and lift correction

Set \(m=31-\operatorname{bitlength}(d),\ U=2^md\)
and \(s=24+m\). Thus \(2^{30}\le U<2^{31}\). Define
\(\delta_j=(aM_j/S-G_j)/4096\). Only the four S terms
can be nonzero. The identity
\[
 d(aM_j/B-A_j)=-r_j+a/4096+\delta_j
\]
lets us reuse the r dot in rounding. Store the slope
weights \(aM_j/B^2\) at scale \(2^{24}U\), with high
word unit U. Let J be the high word of the Q column.
For the centered lift, the previous 20-bit proposal
would need an extra eight-bit shift after the high
product. The tested code instead pre-shifts by **28**
and takes the signed high 32 bits with
\(\operatorname{round}(2^{60}/J)\).

An independent search gave a guarded counterexample
to keeping the old 24-bit shift and \(2^{56}/J\) with
the new U. For S indices (0,1,2,9), \(d=59547919\),
\(a=3,\ t_j=\lfloor1099q_j/2200\rfloor\), the correct
lift is five. The reweighted old estimate gives six
and the revised estimate gives five. The
[driver](gfn_aligned_round.py) reconstructs these t
from actual in-range signed inputs. For
\(J_*=64000\cdot2^{31}\) and mass L equal to 8,093,105,671,
the revised absolute error is at most
\[
 \frac{L+2^{28}+2}{10953\cdot2^{30}}
 +\frac{7.5J_*+L+2^{28}+2}{2^{61}}<.001159 .
\]
The pre-shifted operand has magnitude at most 3,840,032
and the reciprocal at most 98,032. This leaves room
inside the .495 lift guard. For arbitrary in-range
words the represented coefficient remains below .505Q
in magnitude, so the earlier off-guard safety bound applies.

### Fractional projection

For each i form the signed slope dot before sending its
floor in units U to the next lane. Negate **after**
truncation at the wrap. Call this received number V.
Let \(P=\sum r_j t_j,\ E=a\sum t_j\) and let l be
the 16-bit draw. Compute
\[
 \begin{aligned}
 F&=\sum_{j\in S}\operatorname{round}(2^s\delta_j)t_j
       +E2^{s-12}+256\,lU,\\
 A&=-P+\left\lfloor(V+\lfloor F/2^{24}\rfloor)/2^m\right\rfloor,\\
 \kappa&=\left\lfloor A\operatorname{round}(2^{80}/d)/2^{80}\right\rfloor,
 &c&=4096(d\kappa+P)-E .
 \end{aligned}
\]
Use a signed 64-bit E and multiply by a positive
power of two. The order of shifts avoids forming
\(2^{24}V\) in a machine word. The final product
uses its signed high 64 bits and an arithmetic shift
by 16. A four-product expansion with signed high limbs
matched the exact integer high half on the test inputs.

With \(L_S=3124939776\) and \(d_0=53658730\),
\(|F|<2^{60}, |A|<2^{59}\) and the reciprocal is
below \(2^{55}\). The two projection errors, truncated
predecessor, floor before dividing and reciprocal error
sum to less than
\[
 \frac{L+L_S}{2^{55}}+2^{-30}+\frac{1}{d_0}
       +\frac{475615726965119268}{2^{81}}
 <5.277\cdot10^{-7}<2^{-19}.
\]
Here \(|A|\le d_{\max}(\lfloor L/2\rfloor+64002)\)
uses the true fraction bound one half per term,
the represented slope below 64000 and the draw and
truncation budget. The rounding trajectory remains
within the guard proof even when the exact floor changes.

At S indices (0,1,4,5), \(d=56372747,\ a=1\), set
\(t_2=d,\ t_3=-d\), every other term, predecessor and
draw zero. The exact quotient is integral since the
fields differ by \(2^{21}\). The rounded reciprocal
gives a quotient one lower. Negating the input gives
the exact floor. This is an arithmetic counterexample
to requiring exact division. All 10,560 guarded
fractional checks passed the perturbed-floor inequality,
including 2,923 alternative floors on this tie-heavy
panel. All 1,320 arbitrary-input checks, 96 connected
steps, 16,384 compiled GMP checks and deliberate bad
scale and wrap controls passed. The new pseudorandom
seeds are 20261221559 and 20261221560.

### Packed transfers and matched control

The first version counted 663 instructions with
a dead second slope store. Removing that slot gave
660, packing the predecessor records gave 651, and
using the full signed product \(d\kappa\) directly
gave 647. This last change was selected after the
compiler pilot. It replaces the mask and high-word
correction by a single virtual low 64-bit multiply-add.
Its native cost is unknown. Relative to the previous
268-half tariff, moving two twelve-term projections
to one four-term projection saves 20 halves. Charge
up to eight halves for the signed high product, two
for the widened draw multiplication, and retain the
three halves for \(d\kappa\). This gives 258 ahead
of additions, shifts and constant scaling.

The control also drops the low slope after truncating
the complete projection. Its additional normalized
error is below \(2^{-30}\), well inside its original
budget with \(L/2^{54}\). Its eleven output words
are packed 4,4,2,1. The new eighteen are packed
4,4,4,4,2. Store one aligned record per lane in
each array. For w words per record, the 32/w lanes
in each 128-byte group address distinct banks since
the word addresses are \(w(i+c)+j,\ 0\le j<w\),
with c zero or minus one. The generator checks the
lane tags of both compiled store and load sequences
at the first, interior and partial last blocks.
Each direction emits two four-word and one two-word
vector operation on the control, and four four-word
and one two-word operations on the aligned grid.
Both have two block barriers. Shared allocation
with the compact slope is 13,312 versus 20,480 bytes.

| Variant | Scalar records | Packed records |
| --- | ---: | ---: |
| Original paired | 770 | 768 |
| Original with compact slope | 764 | 762 |
| Aligned with shared fractional sum and full signed product | 656 | 647 |

The initial direct layout missed 655. The follow-up
vector layout passed 2.658% against the better control,
including its common slope change. Both endpoints and
multipliers gave 9,077,750,272 and 8,834,664,192
virtual instructions per square, **2.677823%** saved.
All generated device code is subject to real compiler
allocation, native instruction expansion, memory effects
and synchronization costs. The high 64-bit product
alone can consume the small remaining margin.

If the new-to-control instruction ratio applied directly
to both prior phase tariffs at 81.322 bits, nominal
prices would be 112,331.221 / 125,789.611 T4-years.
This would save 22.402 / 118.365 years or .019939% /
.094009% (1.000199× / 1.000941×). The same calculation
at .99 density gives 113,445.031 / 127,039.376 years.
Just **1.147% / 6.059%** extra screening cost erases
the nominal gains. A 25% increase loses both comparisons.
No speed credit. The next decision needs an estimate
of the cost of forming 5,120 aligned axis keys, then
matching and confirming them, against the actual old
4,800-term screen. Test reusing the eleven field powers
and the 793 residual powers before any device allocation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_round.py
~~~

This follow-up including compiler pilots and the
repeated original controls used 20.04 M4 CPU /
22.83 wall seconds, peak RSS 160,890,880 bytes.
Independent range and counterexample checks used
.03 CPU / .15 wall seconds, peak 16,531,456 bytes.
No GPU, cloud allocation or target test.
