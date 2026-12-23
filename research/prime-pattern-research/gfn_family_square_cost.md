# Cost of the square and twice-square campaign

**Retain 93,490.705158 conditional T4-years** for the existing
campaign at modeled discovery and proof probability .500089126765061.
The lower of the two nominal square-family estimates is **92,574.928450
T4-years** at 83.6875 bits. Transferring all applicable rates would
save 915.776708 T4-years, or 0.979538% (1.009892×). A 1% relative
yield loss on the square family alone raises that estimate to
93,491.211083, exceeding the reference by 0.505925 years.
The adopted saving from this calculation is zero.
[Reference campaign](gfn_family_intervals.md) · [Cost driver](gfn_family_square_cost.py)

The [later matched host test](gfn_family_square_host.md) found
the original square grid above the transfer threshold. Deleting
105 low-use powers put the smaller screen below it on four
panels. Applying its worst panel CPU ratio gives a conditional
0.200355% campaign saving, sensitive to the mixed-step rate.

The estimate needs measured throughput on the new connected arithmetic
and screen, direct evidence of deep inventory, and support for the
assumed conditional prime rate, witness failures, incident law and
independent replay. Device testing must cover the actual mix of
three rotated fields and two aligned fields, including both signs,
phase transitions and checkpoint costs. The comparison prices two
fixed depths and makes no claim of a global optimum.
[Research protocol](gfn_family_square.md)

## How much supply the prices assume

Write \(N=2^{21}\) and \(C=k\ell(hdpq)^2\), with \(k,\ell\)
each 1 or 2, C even and coprime to three. The two large primes
p and q divide C. For a prime divisor r of \(C^N+1\) the order
of C is \(2N\). This makes r equal to 1 modulo 8, so 2 and
hence C are squares modulo r. Thus \(4N\mid r-1\). A window
of \(2^{22}\) consecutive t in \(r=1+2^{23}t\) now spans
\(2^{45}\) in r. At 82.6875 bits the screen uses 221,344,105,800
such windows. Doubling that count gives 83.6875 bits at the
reference number of windows.
[Geometry](gfn_family_square_supply.py) · [Screen](gfn_family_square_screen.py)

The 5,925,542 distinct bases leave 5,164,853 observed survivors
through 32 bits. The two sign samplers each used \(2^{20}\)
proposals over 52 dyadic bands. One draws by rejection from the
rectangle, the other by rank among live cells. For H compatible
hits the first integer U satisfying
\(U-H-H\log(U/H)\ge27\) above H gives the mean floor
\(\lfloor5{,}164{,}853\exp[-52U\cdot512/(2^{20}\cdot511)]\rfloor\).
Use the smaller floor at each depth. The union allowance for all
six comparisons is \(6e^{-27}<1.13\cdot10^{-11}\), within the
existing sampling debit of \(10^{-10}\).
[Rejection sampler and covariance](gfn_family_square_stock.py) ·
[Rank sampler](gfn_family_square_sample_check.py)

| Depth in bits | First H / U | First floor | Second H / U | Second floor | Expected shortage ceiling |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 82.6875 | 18,803 / 19,829 | 1,928,246 | 18,899 / 19,928 | 1,918,784 | 1.490 |
| 83.6875 | 19,046 / 20,079 | 1,904,441 | 19,151 / 20,187 | 1,894,249 | 1.653 |
| 84 | 19,128 / 20,163 | 1,896,509 | 19,222 / 20,259 | 1,887,484 | 1.704 |

These floors depend on independent uniform higher coordinates for
odd primes at every remaining gate given the signs and the fixed
contribution of two. For random stock X, variance at most
\(V=0.287\cdot5{,}164{,}853=1{,}482{,}312.811\) and a mean
floor \(\mu_0>J\) imply
\(E[(J-X)_+]\le V/[4(\mu_0-J)]\).
This follows by bounding the shortfall by
\((X-E[X])^2/[4(E[X]-J)]\). The table uses \(J=1{,}670{,}000\).
All priced quotas are smaller. The driver rounds the expected
shortfall up to **two jobs** and uses fill \(1-2/J\). Individual
realizations can fall further short. The driver takes this input
from the two sampling runs and the variance bound.

## Matched delivery

For physical depth B and relative yield d, the assumed per-job
probability is \(5.345470278820122\cdot10^{-9}dB\), rounded here.
Use the incumbent's 13 recovery checkpoints, incident inflation
1.00000002 and retry capacity plus 5,000 grants. Deduct .0030142203
including sampling, then \(9/(2^{22}w-1)\) for the unscreened
tail with w new windows. The first two yield cases target
.500089126765061. The .95 case targets .500089191181394, rounded
up from its earlier score. Each row checks the adjacent crossing.
[Calibration](gfn_aligned_octet_frontier.py) · [Recovery](gfn_prefix_recovery.py)

| Bits | Yield | Jobs | Retry grants | One fewer job | Selected score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 82.6875 | 1 | 1,582,314 | 3,152,039 | .5000890699746015 | .5000892895930884 |
| 82.6875 | .99 | 1,598,297 | 3,183,801 | .5000889853915659 | .5000892028124555 |
| 82.6875 | .95 | 1,665,598 | 3,317,544 | .5000891716156983 | .5000893802416818 |
| 83.6875 | 1 | 1,563,406 | 3,114,463 | .5000890221758599 | .5000892444517697 |
| 83.6875 | .99 | 1,579,198 | 3,145,846 | .5000889589984047 | .5000891790504538 |
| 83.6875 | .95 | 1,645,694 | 3,277,990 | .5000891522130601 | .5000893633660710 |

## Proof, verification and replay

Let \(M=C^N\) and \(s=v_2(C)\). Use one component each for
\(p^2,q^2\) and the least power \(w_r\ge2^{37}\) of each
distinct odd prime r dividing hd. Repeated factors across h
and d share one component. The driver checks
\(\prod w_r\mid(hd)^{16}\). With \(W=p^2q^2\prod w_r\)
compute \(H=3^{M/(2W)}\) modulo \(M+1\). Require \(H^W=-1\)
and \(H^{W/w}\ne-1\) for every component w. A failed side
after a sign pass leaves the candidate unresolved.

For \(O=\operatorname{ord}_{M+1}(3)\), the sign forces \(O\mid M\)
and the full two-part \(F=2^{sN}\) of M into the order at every
prime divisor. A side failure is equivalent on this sign to
\(w\mid M/O\). Passing every side therefore forces
\(M/O\mid pq\prod(w_r/r)\). The latter product has at most
241 bits, below both \(F^2\) and \(\sqrt{M+1}\), sufficient for
the deterministic order test. At a prime the sign follows from
\(M+1\equiv5\bmod12\). The union bound on a side failure for a
uniform nonsquare is below \(2.5550\cdot10^{-11}\). The fixed
witness three retains the inherited assumed allowance.
[Order argument](gfn_order_remainders.md#a-deterministic-order-bound)

There are three to seven odd components and W has 156 to 321
bits under independent axis extrema. The two subtree checks
match all complementary powers against direct modular powers.
Completing the sign once gives a maximum charge of 21.736233 s
per copy. The primary price pays three copies, verification
and checkpoints. Each independent replay allows 27,595,236
products, all squares, three terminal copies, a 10% margin
and setup, totaling 2,918,576.351952 s. Charge 164 replays,
41 protected recoveries, 12,000 terminal retries, a 1.05
retry premium and 100 T4-years of audit. The independent
12-field reconstruction and replay table pass capacity checks.
[Proof fees](gfn_discovery_parity_price.py) · [Side tree](gfn_symmetric_carry.py)

## Rates and sensitivity

Directed logarithms enclose the primary length
\(\lfloor\log_2(M/(2W))\rfloor\) between 332,192,483 and
333,190,829 steps. The final \(sN-1\) steps are plain, with
\(1\le s\le32\). Group all distinct bases before screening
by s, guaranteed full spans b (316 or 317) and an upper length
rounded up to 16,384 steps and clipped at the global ceiling.
The 1,845 classes bound any feasible distinct list. For each
trial rate, fill the quota from the costliest classes first,
reordering at every break-even calculation.

Only \((b-2s)\cdot1{,}047{,}024\) mixed and
\((2s-1)\cdot1{,}048{,}234\) plain steps receive the faster
prices of 5.269105334318 and 5.350468649520 ms. Uncovered
steps cost 5.451383687508 and 5.423939039535 ms respectively.
Every retry uses the slower raw rate. The driver checks all
short final splits and the valuation endpoints, keeps the
318-span boundary reserve and adds exits beyond the original
13,959 per primary. Setup costs 204.122262 ms alongside the
one-second allowance. Draw, publish, import and excess exit
cost 34.324597, 12.853344, 160.2131 and 2 ms respectively.
[Arithmetic rates](gfn_family_distinct.py) · [Boundary charges](gfn_family_column_forty_cutoffs.py)

Keep eight preparation days and \(2^{26}\) early windows,
charging \(58.675\cdot(5675/5300)\cdot1.25=78.533166\)
T4-years for early work. Each late window costs 0.070374079 s
times two successive 25% reserves, plus 0.353919623 s per
started batch of 64. The late factors below multiply both
terms. Each column holds every other tariff fixed. Mixed ties
are the eligible mixed ms per step that exhaust the savings
against the nominal reference. A negative margin requires a
faster mixed phase at the specified screen rate.
[Screen tariff](gfn_family_column_price.py)

| Bits | Late factor | Nominal T4-years | Saved T4-years | Mixed tie (ms) | Mixed slowdown to tie |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 82.6875 | 1× | 92,861.967267 | 628.737891 | 5.308977259 | 0.756711% |
| 82.6875 | 1.5× | 93,266.864472 | 223.840686 | 5.283342714 | 0.270205% |
| 82.6875 | 2× | 93,671.761677 | −181.056519 | 5.257558059 | −0.219151% |
| 83.6875 | 1× | 92,574.928450 | 915.776708 | 5.327750894 | 1.113008% |
| 83.6875 | 1.5× | 93,384.845658 | 105.859500 | 5.275926343 | 0.129453% |
| 83.6875 | 2× | 94,194.762866 | −704.057708 | 5.223518009 | −0.865182% |

With the mixed rate fixed, the late factors tying the nominal
reference are 1.776417× and 1.565352× respectively. At the
deeper cutoff and 1× late rate the nominal cost divides into
81,701.111858 years of eligible mixed steps, 5,251.320436 of
remaining primary work and excess exits, 1,619.834415 of
late screening and 4,002.661741 of all other costs.

| Relative yield on both families | Reference T4-years | 82.6875 bits at 1× | 83.6875 bits at 1× |
| ---: | ---: | ---: | ---: |
| 1 | 93,490.705158 | 92,861.967267 | 92,574.928450 |
| .99 | 94,417.313549 | 93,789.326699 | 93,491.211083 |
| .95 | 98,319.794839 | 97,694.169971 | 97,349.382013 |

## Reproduction

Run both stock scripts first to check the numerical premise for
the two-job debit. Use Python 3.12 with gmpy2 2.3.2, python-flint
0.9.0 and numpy 2.5.5, assertions enabled and one low-priority
thread. The cost driver rebuilds the geometry and prices the
quota using the supplied shortage cap.

~~~sh
python -B gfn_family_square_stock.py
python -B gfn_family_square_sample_check.py
python -B gfn_family_square_cost.py --shortage 2
~~~

The cost driver reconciles two fee calculations exactly. A
separate in-memory replay used the [eager geometry](gfn_family_square_check.py),
FLINT factor counts, direct recursive subtree fees, decimal
logarithms and bisection on the sorted columns. Removing the
cheapest jobs first, summing charges from individual fees and
subtracting successive prefix losses reproduced both nominal
scores and both 1× prices to the displayed precision. The
driver pins the SHA-256 of that sorted class histogram to
7d49156d82183ce39784f14e70b393969f2bd26cad20aa4dab77f4770b143854.

The final price run used 2.31 CPU / 2.53 elapsed seconds on an
Apple M4 with peak resident memory of 95,764,480 bytes. The
independent replay used 3.42 CPU / 3.48 elapsed seconds and
94,060,544 bytes. Sampling, development and pilots were additional.
Both price checks ran offline with zero GPU or Colab use.

## Depth sensitivity after the 40-bit census

The [new stock check](gfn_family_square_census.md) gives a
conditional 84-bit mean floor of 1,907,921. Monotonicity
allows the same two-job shortage charge at all shallower cuts.
The [65-point replay](gfn_family_square_frontier.py) uses
the first full window at each sixteenth of a bit from 80 to
84 and checks both previous prices. Nominally 423,919,683,755
windows at 83.625 bits need 1,564,574 jobs and 3,116,785 grants
for 92,574.012507 T4-years. This would save 916.692651 years
or 0.980517% if both the timing and yield assumptions transfer.

| Late charge multiplier | Best depth tested | Conditional T4-years saved |
| ---: | ---: | ---: |
| 1.25 | 83.3125 | 566.05 |
| 1.50 | 83.0625 | 277.67 |
| 1.75 | 82.875 | 32.37 |
| 2 | 82.6875 | −181.06 |

With setup fixed at 353.919623 ms per batch, the estimated
88.56, 91.21, 104.83 and 109.85 ms windows save 570.99,
526.21, 313.71 and 241.87 years after reoptimizing. Tie,
0.5% saving and 1% saving require raw window times at most
128.46266, 94.80946 and 69.50615 ms respectively. Scaling
setup as well gives a tie at 1.785902 times nominal.

For the fixed worst-list policy in this interval the reciprocal
depth chord and the delivery floor differ by under nine jobs
at both ends. Both are affine in reciprocal depth. Most expensive
class totals and the unrounded retry root are concave in quota.
Charge nine jobs at the largest marginal price plus two grants
each and one for rounding. The lower chord plus continuous
screening cost has form A/b + C·2^(b−45) + D. At any interior
minimum its first derivative fixes C·2^(b−45), bounding
curvature within 0.0312500001 bits. Adding that interpolation
loss, the measured maximum grid excess over the chord and one
setup of at most two seconds bounds any gain between grid
points by 0.949520 T4-years. Even free late screening at
84 bits gives 90,617.636955 years under this policy.

The replay took 3.59 CPU / 3.65 wall seconds on one low-priority
M4 thread and peaked at 95,010,816 bytes. The adopted price
remains 93,490.705158 conditional T4-years pending measured
device performance and calibration.
