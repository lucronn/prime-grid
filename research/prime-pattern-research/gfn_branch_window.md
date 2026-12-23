# Sharing powers before different final computations

## Protocol · December 21, 2026

The [head calculation](gfn_shared_head.md) concerns identical
leading bits. A group can instead share an arbitrary integer
power and allow a different chain of operations after each
projection. In particular the grid \(B=16xy\) has large
shared divisors of the actual retained exponent. A prefix
built for x might eliminate almost 55% of the work if a
product of many candidate moduli cost as little as one
modulus and the terminal power were free of extra products.
Compare two distinct models.

* For a shared tree of square and optional tripling steps,
  grant every row the projection of any window of w previous
  steps along a branch, including all intervening states,
  plus three. Let each row then use arbitrary products,
  divisions and the optional scalar. Test the proposed
  determinant bound on the separation of cheap outputs
  within the shared tree. Permit arbitrary signed small
  digit recoding and separate short odd multiples of the
  terminal exponents. Require a proof for the actual grid
  with arbitrary allowed choices of odd sides. Seek the
  price needed at w = 0, 1,584, \(2^{20},2^{23},2^{24}\).
  Give all extraction and preparation for free in this
  lower bound. Include a sensitivity for a single dense
  write per shared or private step at 320 GB/s and charge
  the primary work at the lower rate on the matched list.
* Check every pair of paths through depth five of a binary
  tree with digits 0,1 and through depth three with digits
  −1,0,1. Test every possible single seed position and
  the base scalar. Include a false control dropping the
  width or distance term. Check the terminal coefficient
  bound under all signed one-step continuations and small
  mixed multi-step continuations. Check all distinct pairs
  of scaled targets for bases divisible by 16, coprime
  to three, in [1,600,1,728], \(L=4,8,16\), with W one
  or the odd radical. Use exact small integer arithmetic
  to test the determinant dichotomy, the odd ratio and
  the disjoint-path count.
* For the concrete shared divisor, start with the physical
  2,400 x and y axes. Choose sorted x at zero-based
  indices 0, 800 and 1600 and sorted y at 75i for i from
  zero through 31. Use \(L=16,32,64\). Use the actual
  side omission policy and the first retained power at
  least \(2^{37}\). All divisions must be exact. Compare
  full direct powers with the projected factor computation
  for consecutive groups of 2, 4 and 8, including the
  formation of the product modulus, extraction and the
  changed-base continuation. Check every sign and side
  residue, including on composites. Check a common trial
  sieve through 257 and retain all inputs as arithmetic
  controls. Run both orders under GMP. Demand a reduction
  of at least 1% on the two larger sizes for a batch size
  to advance to an independent timing. A small result has
  no physical timing credit.
* At physical scale use the actual ranges and side counts.
  Compute the break-even per-lane shared step price for
  fixed-window continuation with and without a budget
  for extraction, checks and storage. Use the wider
  serial schedule, both quotas, the same candidate order,
  screening, recovery, proof, verification and audit.
  Any missing rate is an explicit sensitivity. Single
  low-priority M4 thread, no device or cloud use.

## What must be computed

Use the [actual grid](gfn_shift_four.md#proof-price-and-phase-ordering)
and the [order certificate](gfn_order_remainders.md#a-deterministic-order-bound).
Write \(B_i=16x_i y_i\), \(L=2^{23}\),
\(N_i=B_i^L+1\) and \(E_i=B_i^L/(2W_i)\). Each W is a product
of the least powers \(w_p\ge2^{37}\) of the retained odd primes.
Even allowing an arbitrary subset,
\(W_i<2^{333}x_i y_i<2^{369}\). Both axes avoid three.
There is only one job per distinct product. From
\(Z_i=3^{E_i}\bmod N_i\) require \(Z_i^{W_i}=-1\)
and \(Z_i^{W_i/w_p}\ne-1\) on every retained side. A valid
omission criterion is still needed for a proof. For
\(Z_i=3^{c_i E_i}\) the same implications apply to the
witness \(3^{c_i}\). If c is odd and coprime to W the
sign and side results at primes agree with the original
test. Indeed the sign is unchanged and a complementary
power at a sign pass has order dividing \(2w_p\).
Three is a unit since \(N_i\equiv2\bmod3\).

The next argument concerns **formal exponents**. A successful
test at one particular residue order need not compute a
prescribed integer exponent. The bound leaves open such
identities, other witnesses, shared private circuits and
projection from several separated intervals.

## Disjoint final paths

Begin a tree at exponent one with edges \(g\mapsto2g+b\)
for binary digits 0,1 or signed digits −1,0,1. Write D
for the digit span, respectively 1 or 2. A job i can
take every power on the last w edges ending at a chosen
node, including both endpoints and the scalar three.
It can then make \(t_i\) private products or quotients of
available powers with an optional scalar factor three or
one third at each step. Grant free projections, extraction,
storage, inverses and final checks. Count each shared edge
once regardless of its modulus or number of uses.

Consider two jobs with endpoints at tree distance d.
Take the earliest node among their last common ancestor
and the two window starts. Its exponent U precedes the
last common ancestor by at most w steps. Every seed has
exponent \(aU+b\) with vector \((2^j,r_j)\) for a j-digit
tail, or \((0,1)\) for the scalar. For any pair of seeds
from the two jobs,
\[
       |a b'-a'b|\le D\,2^{w+d}.
\]
Indeed, if the paths to those seeds have h shared edges
from U and separate legs of lengths r and s, the common
tail cancels. The remaining normalized tails differ by at
most D, giving the factor \(2^{h+r+s}\), with
\(h+r+s\le w+d\). This also covers nested paths and
the scalar bound follows from the maximum seed depth.

Every private result is an integer linear combination
of its seeds of absolute coefficient sum at most
\(2^{t_i+1}-1\), by doubling and adding at most one.
Consequently the final determinant has magnitude
\[
 |a_i c_jE_j-a_j c_iE_i|
   <D\,2^{w+d+t_i+t_j+2}.
\]
It is divisible by \(2^{4L-1}\). Therefore
\(w+d+t_i+t_j+\log_2D\le4L-3\) forces zero.
The sum of both leg lengths matters even when their
lengths are equal.

Relative to its own window start each job has slope
of magnitude at most \(2^{w+t_i}\), because scalar factors
have zero slope. A zero slope leaves absolute exponent
below \(2^{w+t_i+1}\), impossible for the short paths
below since \(E_i\ge 2^{332192436}\). Moving the origin
back to U only adds powers of two to the slope. Hence
its odd part has the same bound.

To see why proportionality is expensive, reduce \(B_i/B_j\)
to m/n. The smaller term is at least 13. In fact
\(11(247389\cdot228725)<12(237377\cdot219468)\)
rules out all smaller terms through 11, and 12 contains
three. At least one of m,n is odd. If m is odd then the
odd part of the numerator of
\(c_i E_i/(c_j E_j)\) in lowest terms is at least
\(13^L/(W_i |c_j|)\). The analogous argument holds for
odd n. A zero determinant would require the same ratio
of the two slopes. Put
\[
 P=\lfloor L\log_2 13\rfloor-369=31,041,169,\qquad
 R=\min\left(\left\lfloor{4L-3-w-\log_2D\over2}\right\rfloor,
                    P-w-z\right)
\]
for \(1\le |c_i|\le 2^z\), with z zero for exact targets.
Use a positive radius. For \(t_i,t_j<R\) at least one
required odd part exceeds the corresponding slope bound.

Charge each job its first \(\min(t_i,R)\) private steps
and, when short, the last \(R-t_i\) shared edges of its
path. There are enough edges since at depth h the largest
possible output is below \(2^{h+t_i+1}\). If two charged
paths overlap then \(d+t_i+t_j\le2R\), forcing the
impossible proportionality. Thus the total of shared edges
and private products is at least **R per job**, even across
a branching forest with free projections.

### Two variations

* For arbitrary nonzero multiples cap the shared depth at
  333,192,839. Then \(|c_i|<2^{t_i+1+\Delta}\) for
  \(\Delta=333192839-332192806+370=1,000,403\).
  Take the smaller of the exact radius and
  \(\lfloor(P-\Delta-w-1)/2\rfloor\) to cover both
  private lengths. Without the depth cap the [common
  multiple](gfn_common_multiple.md) is a separate possibility.
* In a separate tree for each x, the smaller reduced y is
  at least 25 by \(23\cdot228725<24\cdot219468\) and
  the exclusion of three. Also
  \(\gcd(E_i,E_j)\ge (16x)^L/2^{739}\), by clearing
  the two denominators. Thus use \(P_x=38,955,120\)
  and replace \(4L-1\) by 183,347,561 in the determinant
  test. This stronger charge assumes no sharing between
  different x groups.

## Checks and prices

The [tree checker](gfn_branch_window.py) tested 446,160
binary and 75,376 signed seed pairs including all widths
in the protocol. Dropping d failed 150,274 and 13,442
times, dropping w failed 18,628 and 524 times, and setting
D to one failed 192 signed cases. All 96, 14,400 and
3,110,400 ordered private continuations through lengths
one, two and three passed. The scaled replay passed 90
target pairs, 2,172 path charges and 1,810 determinant
checks. An independent researcher reported 36,864 binary
and 2,125,764 signed checks at depth five. Replacing the
sum of legs by their maximum failed 12,222 and 631,780
times, and dropping the signed factor failed 202,160
times. The independent recalculation agreed at widths
1,584 and \(2^{20}\).

Use the [two wider lists](gfn_skip_weave.md#campaign-sensitivity)
in nominal and .99 density order. These are **component
sensitivities** at .00648008869930816857 seconds per step
or one dense 332,192,806-bit write at 320 GB/s. The last
column grants the entire year to these steps. Small initial
states, implicit representations and other arithmetic can
have different traffic and prices. The integer operation
count is independent of those prices.

| w | Signed exact R | Capped multiples | Separate x exact | Exact T4-years | Dense write years | One-year µs/step |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 16,777,214 | 15,020,382 | 38,955,120 | 5382.645 / 5437.067 | 107.787 / 108.876 | 1.20389 / 1.19184 |
| 1,584 | 16,776,422 | 15,019,590 | 38,953,536 | 5382.391 / 5436.810 | 107.782 / 108.871 | 1.20394 / 1.19189 |
| 1,048,576 | 16,252,926 | 14,496,094 | 37,906,544 | 5214.437 / 5267.158 | 104.418 / 105.474 | 1.24272 / 1.23028 |
| 8,388,608 | 12,582,910 | 10,826,078 | 30,566,512 | 4036.984 / 4077.800 | 80.840 / 81.657 | 1.60518 / 1.58911 |
| 16,777,216 | 8,388,606 | 6,631,774 | 22,177,904 | 2691.322 / 2718.533 | 53.893 / 54.438 | 2.40777 / 2.38367 |

At width 1,584 the nominal charge alone is 26,211,884,366,928
steps. The bound permits material improvements over the
current schedule, motivating the following exact construction.

## Projecting an actual common power

For fixed x put \(W_x=\prod_{p\mid x,\ p\text{ odd}}w_p\).
For any set S of right keys compute
\[
 G={(16x)^L\over2W_x},\qquad
 Z=3^G\bmod\prod_{y\in S}N_{xy},\qquad
 R_{xy}={y^L W_x\over W_{xy}}.
\]
Every retained prime either occurs in x and has its
component in \(W_x\), or occurs in y and its component
divides \(y^L\). This covers repeated supports across
both axes. Thus \(G R_{xy}=E_{xy}\) exactly, and
\((Z\bmod N_{xy})^{R_{xy}}\) gives the ordinary main
power on every input, including overlapping moduli. Finish
the same terminal and complementary powers.

The [GMP replay](gfn_branch_factor.py) regenerated both
2,400-key axes and the fixed omission policy. For each
length all 96 distinct inputs were timed even when the
common sieve had a strike. Both orders matched all 96
terminal residues and 469 complementary residues per length
against direct powers. The small sign and side counts are
arithmetic controls. No candidate labels were inferred.

| L | Survived through 257 | Sign and sides passed | Direct CPU ms | Pair / direct | Four / direct | Eight / direct |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 72 | 2 | 21.271 | 1.07447 | 1.28052 | 1.60152 |
| 32 | 68 | 1 | 99.705 | 1.26766 | 1.66715 | 2.11736 |
| 64 | 69 | 0 | 608.513 | 1.30172 | 1.67469 | 2.14908 |

Times sum both orders including identical generation and
sieve charges in each arm. At L = 64 the pair cost 792.114
ms, of which 430.267 were product formation, shared power
and projection, and 359.720 were continuation and checking.
Groups of eight spent 943.962 ms on the first part alone.
Every grouping failed the 1% gate at both larger sizes.
These are small M4 measurements with no full-width extrapolation.

### What a cheaper shared prefix would need

At most five different odd primes divide x because the
product of the six smallest allowed exceeds 247,389.
Thus \(W_x<2^{185}x<2^{203}\). There are at least
183,348,096 prefix squares and at most 149,344,726
continuation squares. The original binary length in steps
is at least the sum of the two actual counts. Allow 254
table products plus at most one per eight-bit window,
18,668,345 products in total. A 256-entry table alone
can take 10,662,170,880 bytes per active lane. Use the
[generic tariffs](gfn_wave_bisect_price.py) .006885231
and .011020750 seconds for squares and products. Relative
to the faster original step price the continuation
surcharge is at most 266,245.029047 seconds per row.

If the shared work costs fraction \(\lambda\le1\) of
the original fast rate **per lane**, the conservative
saving in seconds per grouped job is at least
\[
 (1-\lambda)1188111.924929-266245.029047-\text{extra fees}.
\]
The sufficient break-even ratios rounded to nine places
are .775909135 at zero fees, .772879117 at one hour per
job, and .703188713 at one day. As a sensitivity only,
.75 with one hour and groups of eight permits a saving of
1,331.3631 / 1,344.9702 T4-years after reserving seven
ungrouped jobs for each x. The [always-split
comparison](gfn_skip_weave.md#campaign-sensitivity) would
be 111,193.516528 / 112,297.236403 T4-years, a reduction
of 1.1831722% / 1.1835129% or 1.011973× / 1.011977×.
This assumes the full-list tariff applies, grouping can
preserve delivery order, and all extra storage, preparation,
extraction, changed-base verification and correlated fault
recovery fit those fees. No such rate or incident model
has been demonstrated. Keep **zero credited savings, 1×**.

## Reproduction and scope

Run gfn_branch_window.py and gfn_branch_factor.py with the
[offline single-thread command](gfn_wave_bisect_price.md#reproduction).
The first used 1.66 CPU seconds, 2.18 wall and peak RSS
45,252,608 bytes. The second used 6.92 CPU seconds, 7.13
wall and peak RSS 74,285,056 bytes. The independent tree
review used 2.52 CPU seconds, 2.63 wall and peak RSS
17,678,336 bytes. All used low-priority Apple M4 work.
No GPU or cloud computation.

Retain the 3.6 million distinct inputs, 3,129,803 measured
46-bit survivors, modeled wider supply of at least
1,673,666.78 in expectation, 1,562,424 / 1,578,221 jobs,
and 50.008836246% / 50.008867697% conditional discovery
and proof scores. Keep the 79-bit hazard, later-column
and thinning assumptions, screening, serial setup, records,
retry grants, 41 recovery pairs, 164 independent powers,
100 audit years, proof and independent replay. The
always-split bills remain 112,524.879600 / 113,642.206628
T4-years. The [bounded switching alternative](gfn_wave_grant_limit.md#result)
retains its separate 112,535.807783 / 113,653.136004
conditional budgets. Neither the timings nor the tree
argument changes prime density or rules out candidates.
