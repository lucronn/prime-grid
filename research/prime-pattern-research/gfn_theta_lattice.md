# A product grid with one arithmetic progression on each axis

## Protocol before the census · December 21, 2026

The [previous 22-reply construction](gfn_theta_row.md) used
primes by rank on x and two arithmetic progressions on y.
Try to make each axis a single ordinary progression, in the
same bit window, while preserving the conditional chance
of locating an ordinary parity mark in 22 answers. The
unconditional local product for L equal to \(2^{21}\) predicts
.651508421 survival through 40 bits, or 1,935 per 2,970.
This pilot used only the 19,588 progression primes.

Freeze \(u=282601092121,\ x_i=u+30i,\ y_j=u+6+30j\)
with \(0\le i<2053,\ 0\le j<2970\), \(D=5x_i y_j\),
\(B=2^{80}D,\ L=2^{21},\ N=B^L+1\). Require at least
100 million digits, at most 333,192,839 bits, distinct
products, no perfect powers of B, and one deterministic
base-three test. The two offsets have distinct residues
modulo 30. Try to recover them from the high and low digits
of the product in base u. Use directed logarithms and
small positive and negative controls. Try to prove each
pair of odd valuation vectors has index at most two from
the relative width and congruences. Attempt to reduce
this to one by peeling private odd valuations, then
matching residual squarefree classes. Check whether
the entire axis set even has independent valuations.

* Sieve every \(q=1+2^{22} k<2^{40}\), retaining duplicate
  matches and handling axis nonunits. Use the [integer
  scaled join](gfn_theta_row.cpp) and a separate exact
  two-digit lift for the 159-bit base. Check synthetic
  nonunits, a known square strike, a direct subrectangle,
  and the x-major live bitmap by independent reproduction.
  Require zero square hits, no rows above 2,048 survivors,
  a minimum of 3.85 million live cells and sufficient
  modeled rate. Record cuts at 32, 36, 38, 39 and 40 bits.
* Use the [row second moment](gfn_theta_row_mass.md),
  same terminal, execution, square and signed gate laws
  conditional on this new board, \(t\le T\le1.2\),
  \(t=M\cdot40\cdot1.781072417990197\rho/333192839\)
  and \(\sum u_i^2\le .002T\) on row means. Test uniform
  affine ordering modulo 2,053 with first block 1,024
  and then shorter h. Price a single interval per y
  query by including verified zeros. Require .99 and
  nominal net scores above .500087571661. Test when
  ordinary contiguous x intervals suffice. Charge
  all setup, proof, retries and independent replay under
  the old price scenarios with the new mixed and plain
  lengths. Check a 21-answer equal-rate adverse case.
* The test is structural. No rating of a physical parity
  reader from a fast sieve. Keep every survivor unlabeled.
  Target six M4 CPU seconds per census, no GPU or cloud.

### Refinement after the first census

All 5,023 axis entries can be eliminated by successive primes
of valuation one private among the remaining entries. Thus
every forest of bipartite edges has independent strikes under
the prescribed-sign model. Test a stronger conclusion for
**any event** on the full vector of modeled labels. Condition
on survivors of all other columns and use the exact equality
of terms through degree three in a thinning probability.
Charge general quadruples by \(k^{-4}\) and four-cycles
separately by \(k^{-3}\). Bound their weighted mass by the
row second moment squared over four. Require an absolute
event error below \(2\cdot10^{-16}\), without replacing the
marginal or square hypotheses. Check small cyclic quotients
directly, include a failed independent four-cycle and a
sharp fourth derivative control. Seek an independent
certificate for the triangular elimination and the census.

## Exact base list and proof

Write \(a=30i,\ b=6+30j\). Since \(ab<u\), the two
digits of \(x_i y_j-u^2\) in base u are \(a+b,ab\).
Their quadratic recovers both offsets and the residues
modulo 30 determine their order. Hence the 6,097,410
cells are distinct. Both axes are coprime to 30, so
\(\nu_5(B)=1\). Directed log enclosures in the
[driver](gfn_theta_lattice.py) give **100,000,004 decimal
digits throughout** and 332,192,821 to 332,192,822 bits.
The extreme D are 399316886348387674156835 and
399317099189427622680785. The increment to the odd
N cannot cross an integer power of two or ten.
As \(D<2^{79}\), \(2^{80L}>\sqrt N\). Also
\(N=5\bmod12\). Therefore the prime test
\(3^{(N-1)/2}=-1\bmod N\) is necessary by reciprocity
and sufficient since every prime divisor would exceed
the square root by the order of 3. It agreed with trial
division on 31 small examples including eight primes.

Since all prime divisors have the form \(q=1+2^{22}k\),
match \((5\cdot2^{80}x)^L\) to \(-1/y^L\) at those primes.
The [shared join](gfn_theta_row.cpp) now skips any zero
power in the prefix inverse. With \(s=5\cdot2^{80}\) and
\(v=xy\), form the two low digits of sv in base q.
Use the low product plus q times the cross terms modulo
\(q^2\) before the [scaled lift](gfn_theta_lift.h).
No product of two full 159-bit bases is needed. The
nonunit and repeated-residue fixture has four hits in nine
cells. A simple root and its three adjacent lifts, 20 direct
physical controls and the original shift-44 full regression
all passed.

| Cut | Primes | Hits | Live | Live per x | Rows over 2,048 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 96 | 1,286,748 | 4,933,098 | 2,331–2,473 | 2,053 |
| 36 | 1,320 | 1,959,492 | 4,417,618 | 2,083–2,239 | 2,053 |
| 38 | 5,188 | 2,292,109 | 4,183,186 | 1,949–2,141 | 678 |
| 39 | 10,180 | 2,453,001 | 4,074,218 | 1,895–2,086 | 21 |
| 40 | 19,588 | 2,604,900 | 3,974,106 | 1,834–2,043 | 0 |

There are 2,123,304 distinct exclusions and **zero square
strikes**. For the ordinary bit \(O(N)=\tau(N)/2\bmod2\),
a one requires a prime kernel \(N=qY^2\). The [Pell
argument](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
excludes every simple strike here since
\(80\cdot2^{20}>2^{19}(40+2/\log 2)\).
The [independent census](gfn_theta_lattice_audit.md) agreed
including the x-major digest with one byte per live flag.

~~~text
f765514ec546dac7115bd50334b2eb6e8cffe35d96c0e5600610c27f134d48d9
~~~

## Why the axes have independent coordinates in the model

Every pair of distinct odd valuation vectors has a column
of ones at 5. Its two-row index is the gcd of their
differences at the other primes. If d divides that gcd
then the ratio of the larger to the smaller D is
\((a/b)^d>1\) in lowest terms. The total relative width
is less than \(1/1800000\). For \(d\ge4\), \(a-b\ge2\)
and \(b^d\le D_{\max}\) would give width greater than
\(8/D_{\max}^{1/4}\), impossible. For \(d=3\) the ratio
after cancelling 5 is one modulo 30. Cubing permutes
those units so \(a-b\ge30\), also impossible.

The actual structure is stronger. Factor all 5,023 axis
entries by sieving their two progressions. Successively
delete an entry which contains some prime exactly once
and no other remaining entry contains it. Every entry
deletes. A second implementation chose the largest such
prime simultaneously at each stage and verified the
reverse certificate, with **4,935, 84 and 4** deletions.
The selected square submatrix is triangular with unit
diagonal. Hence, under the [prescribed-sign gate
model](gfn_sign_prefix.md#conditional-law-and-variance),
the 5,023 axis logarithm lifts are jointly uniform over
the cyclic order k for **every** k, even conditional on
all unselected coordinates including 5. All axes are
smaller than a fresh q. The strength of this statement
depends on the model of the underlying lifts.

## Comparison on every event of the vector of labels

Fix any enabled edges at a fresh q, with any prescribed
targets. Each demands one equation on independent vertex
values \(X_i+Y_j=c_{ij}\bmod k\). On a forest these equations
have independent strikes by removing leaves. In particular
all strike moments through degree three are exact, and
the only nonforest quadruples are rectangles, with joint
strike chance zero or \(1/k^3\). A common additive shift
from the external factor does not affect this bound.

Replace one column at a time by independent strikes of the
same marginals. Condition on R, the survivors from all other
gates and independent terminal decisions, and on any policy
coins. For any event of the final vector let f be its
indicator as a function of which members of R are struck.
For a fixed realized strike set S retain each strike with
probability v independently. Call the expected indicator
\(F_S(v)\). The derivatives at zero through order three
have matching expectations in the two models, by the
forest property. The fourth derivative anywhere in [0,1]
has magnitude at most \(4!\cdot8\binom{|S|}{4}\).
Indeed each fourth mixed difference of f has eight
positive and eight negative terms and the remaining
coordinates are averaged. The third-degree Taylor error
at one is at most \(8\binom{|S|}{4}\).

Put \(K=2^{18},\ Z_r=1/((r-1)(K-2)^{r-1})\), upper
bounds for the sums of \((k-1)^{-r}\). For four cells,
the joint survival at another gate agrees with independence
except for the fourfold intersection. Its excess relative
to independent survival is at most \(k/(k-1)^4\le
2/(k-1)^3\). Thus reaching the replaced gate costs at most
the product of the four final marginals multiplied by
\((1-1/k)^{-4}/(1-2Z_3)\), valid throughout the hybrid.

Write \(\pi_{ij}\) for the marginal probabilities,
\(u_i=\sum_j\pi_{ij}\), \(T=\sum_i u_i\). The fourth
unordered mass is at most \(T^4/24\). The rectangle mass
is at most \(\sum_{i<j}(\sum_l\pi_{il}\pi_{jl})^2/2
\le(\sum_i u_i^2)^2/4\). With \(T\le1.2\) and
\(\sum u_i^2\le.002T\), the total absolute error on
**any event** in the final vector is bounded by
\[
 \frac8{1-2Z_3}\left(2Z_4\frac{1.2^4}{24}
  +\frac{KZ_3}{K-1}\frac{(.002\cdot1.2)^2}{4}\right)
 <1.095\cdot10^{-16}.
\]
This controls replacing the shared gates within the
model. Real prime density and calibration remain open.
The [checker](gfn_theta_lattice_price.py) reproduced the
four-cycle discrepancy and all strict subsets at 27
small orders and shifts, tested the Taylor bound through
11 strikes including sharpness at four, and checked 729
weighted rectangles. The separate [geometry audit](gfn_theta_lattice_windows.md)
uses the coarser pair-only debit.

## Conditional price of the progression questions

Choose a uniform offset and nonzero stride modulo the
prime 2,053. Identify an odd row by successive disjoint
blocks of sizes \(h,512,\ldots,1,1\), using the last row
implicitly and bisecting any odd block. These questions
use the full single y progression and a modular progression
of x indices. For each final y split, cut at the median
of the live positions and probe the physically shorter
piece, retaining the intervening verified zeros. Its
cost plus all subsequent costs is at most the original
physical span minus one by induction. The total is at
most **22 replies** and \((h+1024)2970-1\) visits.

For a fixed union of K' rows the affine ordering has the
same first two sampling moments as a uniform permutation.
Use the [row Taylor bound](gfn_theta_row.md) at every
\(z=K't/2053\), rather than a common coefficient. Average
over \(K'=J+B+hB'\) with J uniform from 0 through 1,023
and B and B' independent fair bits. The mean floor t is
.849738620315 nominal or .841241234112 at .99. Debit
.0040042001 for execution, \(M/(2^{22}\cdot262143)\)
for any square under the [conditional lift
assumption](gfn_theta_strip.md#conditional-risk-and-price),
the gate error and \(2053\cdot2052/2^{128}\) for one
bounded draw. Total loss below .004007814543.

| Density | First passing h | Floor at h = 936 | Floor at h = 1,024 |
| ---: | ---: | ---: | ---: |
| 1 | 913 | .503124471966 | .514059565009 |
| .99 | 936 | .500109281313 | .511063121479 |

The .99 result at h = 935 is .499980227520. With 21
binary answers and one nomination, even a nonlinear policy
has at most \(2^{21}\) possible outputs per seed. A feasible
equal-rate law gives at most .448411 by the union bound.
The [second calculation](gfn_theta_lattice_windows.md)
also gives a **fixed no-wrap interval** on both axes with
a different assumption on just three cumulative row masses.
It exhibits a clustered counterexample without additional
concentration information.

The 936-row start costs at most 5,821,199 visits, **8.2182%
more** than the earlier 921-row start on prime ranks.
Under the two old [arithmetic scenarios](gfn_theta_rectangle_arms.py)
charge 164,420,661 mixed and 167,772,159 plain steps,
eight retry reserves, fixed checks, setup, proof and a
separate replay, with 30 extra seconds for the censuses.
These assumptions transfer timings to a new multiplier size
without a device measurement. The fixed totals are
5,188,983.155 / 5,476,554.895 seconds rounded up.
The slower case leaves 1,185,502.050 seconds per answer
or 4.480356 per visit at opposite price extremes. Doubling
all reserves leaves 3.539561 seconds per visit. A cheap
physical reader is still required. Credit **0% savings**.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_lattice.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_lattice_price.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row.py
~~~

The main census used 5.20 CPU / 5.62 elapsed M4 seconds,
peak 125,140,992 bytes including compilation. Pricing
used .13 CPU / .15 elapsed and the old board replay
3.13 CPU / 3.33 elapsed. The separate census and pivot
certificate used 4.23 CPU seconds. No GPU, cloud, labels
or target-sized powers. A [single progression](gfn_theta_line.md)
can remove the product axis entirely if its census is
affordable.
