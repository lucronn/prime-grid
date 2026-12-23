# Exact lifts on blocks the size of the wheel

## Protocol · 2026-12-19

Start with the [reverse two-band sampler](prime_scalar_bands.md)
and the [three norm moments](prime_norm_tree.md). Write \(G=m/96\)
for the **entire** wheel in exponent coordinates. At fixed slot,
group raw anchor indices into consecutive blocks of \(G\), with
one possible shorter final block. On the corresponding real shell,
test whether the first lift of a base solution modulo \(G\)
determines its anchor exactly. Retain the carry from the two
residues, both signs through the signed chart, the upper and
lower real endpoints, and every nonunit coordinate derivative.
For every surviving pair compare the address obtained by
linearization to the actual integer label. Require all three
sums per address and at every prefix to agree with independent
integer counts before and after applying both guards.

The target is to get a requested lift or to concentrate the
prime probability enough to compensate for acquisition and
proof cost. Compare three methods.

1. Enumerate base solutions using separate signed lists and
   apply the real shell and linear lift. Independently compute
   the totals on intervals using the signed divisor sum on
   complete labels. Price both explicit procedures. Test whether
   the unconditioned or guarded block summaries uniquely specify
   the two children at the next split.
2. Use uniformity of the solutions in small rectangles to estimate
   whole-block and prefix sums without listing the base solutions.
   Keep the absolute error. Check whether the estimate determines
   an integer or a parity, and whether any considerable interval
   can be eliminated for having no points. Derive a bound on the
   second factorial moment of the number of lifts in each base
   class from intersections of two translated annuli. Check how
   the guard tests couple those two lifts. Charge the number of
   classes still occupied on the full wheel.
3. Instead of specifying an address, choose it by sampling an
   actual signed point. Compare uniform points, uniform occupied
   classes followed by one chosen point, and restriction to
   singleton classes. Include the possibility that primes
   concentrate entirely in the most favorable permitted classes.
   Compare their best possible enrichment to uniform accepted
   labels from the same wheel. Count a prime exactly once and
   a composite with its actual multiplicity. Price generation,
   guard handling, complete deterministic tests and independent
   replay. A sampler that cannot reach the required odds even
   with free point generation fails the calendar comparison.

### Reduced inputs and controls

Use the first one, two or three primes of \(5,11,17\) as the
inert guards, one per slot. Also test 11 alone, and a base
prime 7 with one or two guards. Use dyadic parts \(T=2,4,8\)
when \(G=T h\le2000\), where \(h\) includes the guards and
any base prime 7. Use two slopes varying by one wheel step.
Fix the low anchor by \(v_2(A+1)=\log_2 T+4\), \(A=31\bmod96\),
the reverse guard residues, and \(A=1\bmod7\) when present.
Choose \(G^2\) plus the least exponent residue for the start
and \(5G^2\) plus the least compatible slope residue for the
first stride. Take two complete blocks and a final
\(\lfloor G/3\rfloor\)-anchor block. Keep the full raw row
and then apply the exact two valuation restrictions per guard.

Use a separate direct positive norm enumeration for \(G\le110\)
and a whole-progression character count for every size. Check
all local conic counts. As adverse controls omit the carry,
use the projected address without its real cut, retain only
unit first or only unit second derivatives, and omit the second
guard. Measure prefix collisions where the parent moments,
length and location agree yet the child moments differ, including
collisions within a fixed input wherever possible. Check distinct
base-class hits and the complete ordered-pair histogram by
displacement. Compare ideal point and class draws with actual
prime labels on the reduced inputs using a deterministic test.
The panel checks identities, with no training or extrapolation
of the small prime fractions.

For the local guard calculation enumerate both first lifts
modulo every toy guard, every pair of offset differences modulo
that prime, and verify the local overlap factor and its extremal
bounds including zero differences. At physical size use the
existing directed guard products and compute the base norm
product through \(2^{21}\) by outward rounding. Use only
integer or rational inequalities to certify the proposed
enrichment limits. Limit replays to one low-priority thread.
Do not build a physical wheel or perform any production tests.

### Sampler checks before measuring its substeps

Use the [point sampler](prime_norm_wheel_sampler.md) with
small parameters. Test the tile proposal on all eligible
axis orders and all tiles for radii based on
\(n_0=2^{12},2^{14},2^{16}\) and \(D=n_0/2\).
Check omissions, duplicated ties and acceptance. For the
coarse conic use \(h=4,5,6\), \(W=3,15,21\), and
\(N=31,127\) when coprime. Enumerate the odd slopes and
projected roots, and independently compare to all pairs
modulo \(F=2^h W\) with the correct norm modulo \(2F\).
Check reusable rotations at 5, 7, 11 and 17, including
zero coordinates. Compare the translated lift on the
first eight sorted classes per case at signed tile origins
\((0,0),(1,3),(-3,1)\) and side \(m/4\). Reduce the
remaining modulus to at most 16, check each rank against
enumeration and compare recovered points with direct
congruence tests. Measure the effect of dropping the
low-part carry. On toy moduli \(2^4,\ldots,2^9\) compare
the mean over odd slopes of the maximum discrepancy over
all intercepts for two offset widths against the stated
analytic bound. Preserve empty classes.

Use the per-position conditional upper rate
\(.26347593000/\ell\) for independent draws at a fixed
slope and slot, and price optimistic test counts at 50%
before execution losses. At both linear prices allow 75
reserve days, two setup hours, proof inputs, a full test
per primary and one independent signed replay. Charge
generation separately by operation counts. Do not infer
a speedup from the cost of a small toy sample.

The side \(m/4\) gives a horizontal interval twice the
remaining modulus. Also test \(m/16\) for \(h=6,7,8\),
choosing at most three remaining high bits and enough to
keep the dyadic low step inside the shorter interval.
For \(h=7,8\) generate the first eight classes by the
slope and CRT construction and restrict exhaustive coarse
enumeration to the original smaller cases. This makes
the carry and empty-class controls nontrivial. Include
a boundary tile at the origin only for congruence checks,
without presuming that it belongs to a physical shell.

## What the complete lift reads

Fix one slot \(i\) and a block \([a_0,a_0+D)\) of
\(D\le G\) raw anchor indices. Put \(N=A_0+m a_0+i s\).
The base signed coordinates use
\[
 0\le x_*<12G,\ x_*=1\bmod4,\ 3\nmid x_*,\qquad
 0\le y_*<16G,\ y_*=3\bmod16 .
\]
Keep \(4x_*^2+3y_*^2=N\bmod m\) and define the integer
\(c=(4x_*^2+3y_*^2-N)/m\). For
\(x=x_*+12Gu,\ y=y_*+16Gv\),
\[
 \frac{4x^2+3y^2-N}{m}
     = c+x_*u+y_*v+G(6u^2+8v^2).                           \tag{1}
\]
Keep the real shell \(N\le4x^2+3y^2<N+mD\).
The left side of (1) is then an integer in \([0,D)\),
so its exact value is \((c+x_*u+y_*v)\bmod G\).
Both nonunit derivatives are allowed. Their common gcd
with \(G\) is one since the base target is a unit.
Every positive point on a label has one such signed
representative. The formula needs no independence of slots
and handles the shorter interval at the end.

The [block replay](prime_norm_wheel.py) covered 90 blocks
including 30 partial ones, 188,784 base classes, 58,238
labels and 66,505 representations. The independent
[character formula](prime_norm_budget.md) initialized the
count of each label by summing \(\chi_{-3}(d)\) over
divisors with \(d^2<N(a)\). It used the moving lower
endpoint of a single residue class per \(d\) coprime to
\(m\). Every label agreed, as did all 2,390 additional
direct positive norm checks. The two implementations
matched at all 52,836 prefix triples with and without
the guards. Dropping \(c\) changed 38,033 per-label counts.
Omitting the real cut changed 54,450. Requiring a unit
first derivative missed 17,516 points, and a unit second
derivative missed 20,453, with 3,589 missed by both.
Using just the first guard changed 5,332 anchor decisions.

At the same wheel, block, guard mode, endpoints and parent
moments, changing the slope yielded 1,925 different left
child summaries from the first ones encountered. Within a
row, matching only the parent length and moments gave
16,846 conflicting left children at different locations.
A total alone does not specify a split in these data.
The tests leave formulas using the input slope and location
open.

## Aggregate counts without listing any base classes

Write \(\alpha=\pi/(4\sqrt3)\) and
\[
 \mu=2\alpha\prod_{p\mid G,\ p\ge5}(1-\chi_{-3}(p)/p),
 \quad R_0=\mu G/\alpha,\qquad
 \eta_s=\prod_{p\ {\rm guard}}(1-r_p/p),
\]
where products are over primes and \(r_p\) counts the one
or two distinct forbidden raw residues. There are exactly
\(R_0\) signed base classes. In the variables
\(x/(12G),y/(16G)\) the shell has area \(\alpha D/G\).
The prime-researcher [prefix proof](prime_norm_wheel_prefix.md)
gives the following errors on every consecutive interval
of length \(D\le G\), at every legal slope and slot.
The raw total is within \(G2^{-27767000}\) of \(\mu D\).
The passing total is within \(G2^{-7599990}\) of
\(\mu\eta_s D\). These formulas use the finite products
and the interval length. The three aggregate main terms
follow by multiplying by the known sums of \(1,i,i^2\),
with errors multiplied by the same nonnegative sums.

Every passing interval of length at least \(G2^{-7599984}\)
contains points at every slot. Positivity leaves both children
alive over millions of initial splits. Meanwhile the absolute
error bound is far larger than one at a particular address.
It cannot provide an exact parity. Directly iterating \(R_0\)
classes per slot requires more than \(2^{166095889}\) years
even at a nominal one bit per class and 320 decimal GB/s,
since \(G>2^{166095956}\), \(R_0>G\) and this rate is
below \(2^{67}\) bits/year. The independent character loop
also ranges through more than \(2^{k-14}\) possible
divisors on a full physical label. Both are comparison
algorithms.

## How often does a base class contain several passing points?

Fix a complete block and a slot. Write \(C_f\) for the
number of passing points in signed base class \(f\), and
\(T_1=\sum_f C_f,\ T_2=\sum_f C_f(C_f-1)\).
Here the points may have different anchor addresses.
The first moment is the guarded prefix estimate with \(D=G\).

For the second moment sum over ordered displacements
\(w=(j,t)\ne(0,0)\) of signed points in a class. Write
\(\Omega\) for the full annulus in the scaled coordinates.
The displacement is integral, with both magnitudes below
\(2^{465}\), and the two real tests give the intersection
\(\Omega\cap(\Omega-w)\). Its inner squared level in the
form \(6u^2+8v^2\) is \(N/(mG)\) between \(2^{880}\)
and \(2^{930}\) by the label and wheel bounds. The
independent [annulus proof](prime_norm_wheel_annulus.md)
gives
\[
 \left|\sum_{w\ne0}|\Omega\cap(\Omega-w)|-\alpha^2\right|
                                      <2^{-46}.             \tag{2}
\]
The next calculation transfers the continuous overlap to
the actual accepted classes. It retains the dependence of
the two guard decisions.

### The local overlap factor

At a guard \(p\), let \(B_p\) be the forbidden set of
raw indices with size \(r_p\). For fixed base residues
\(x,y\bmod p\), the first raw index modulo \(p\) is
uniform over the \(p^2\) coordinate lifts modulo \(p^2\).
Indeed the norm has a nonzero partial derivative modulo
\(p\) and \(p\) divides \(m\) once. By (1) the second
index differs from the first by \(\delta=jx+ty\bmod p\).
Thus the fraction passing both constraints, averaged over
the \(p+1\) base points at this inert prime, is
\[
 B_p(w)=1-\frac{2r_p}p+
   \frac1{p(p+1)}\sum_{4x^2+3y^2=N\bmod p}
                         |B_p\cap(B_p-\delta)|.              \tag{3}
\]
The notation \(B_p(w)\) is the numerical factor, while
\(B_p\) alone denotes the set.

If the shift is zero modulo \(p\), the factor is \(1-r_p/p\).
Otherwise every line \(jx+ty=\delta\) meets the nonsingular
conic in at most two points. Summing over the \(r_p^2\)
ordered forbidden pairs gives
\[
 \left|\frac{B_p(w)}{(1-r_p/p)^2}-1\right|
 \le
 \begin{cases}
      r_p/(p-r_p), & p\mid j,\ p\mid t,\\
      r_p^2/(p-r_p)^2, & \text{otherwise}.
 \end{cases}                                                \tag{4}
\]
A nonzero shift has at most 22 common guard factors since
each exceeds \(2^{21}\). With \(U=2^{21}\) and
\(S=\sum_p1/p<.110\) over guards, the sum of the bounds in
(4) is at most \(44/(U-2)+4SU/(U-2)^2<.000021190\).
Bounding the absolute product error by this sum divided
by one minus the sum gives
\[
                  \prod_p B_p(w)=\eta_s^2(1\pm2^{-15}).
                                                               \tag{5}
\]

### Summing the restrictions

At each prime use a single failure event for either point.
By (3) its complete local mass is at most \(2r_p/p\).
Intersections at different primes have the product of these
local masses by CRT when computing the main term of the
[prefix discrepancy estimate, equation (10)](prime_norm_wheel_prefix.md).
The real shell intersection is common to all terms.
Bonferroni through orders 30 and 31 involves divisors
\(z\le2^{27\cdot31}<2^{1000}\). The unweighted coordinate
predicate of that estimate is exactly the simultaneous
failure test on the two lifts. The total omitted density
at this shift is at most \(.44^{31}/31!<2^{-145}\).

There are fewer than \(2^{932}\) shifts, fewer than
\(2^{22\cdot31}\) subsets per sum and absolute error below
\(G2^{-27765000}\) per subset and shift. Thus
\[
 T_2=R_0\sum_{w\ne0}|\Omega\cap(\Omega-w)|
                 \left(\prod_p B_p(w)\pm2^{-145}\right)
                     \ \pm G2^{-27763000}.                 \tag{6}
\]
This is a formula with bounds on the two error contributions.
It requires no hypothesis on prime density. Combining
(2), (5) and (6), using \(\eta_s>.803\) and the directed
upper bound on \(\prod_p(1-1/p)\), gives
\[
             T_2\le .406410015\,\mu G\eta_s.               \tag{7}
\]
The [price calculation](prime_norm_wheel_price.py) uses the
slightly sharper unrounded value, adding \(2^{-39}\) to
an upper bound for \(\alpha\) to cover all additive errors.

## Converting the counts to prime odds

For each \(n\ge0\),
\[
 [n\ge1]\ge n-n(n-1)/2,\qquad [n=1]\ge n-n(n-1).
\]
Hence at least \(T_1-T_2/2\) classes have a passing point
and at least \(T_1-T_2\) have exactly one. Each full block
has exactly \(G\eta_s\) passing addresses since all guard
primes divide \(G\). On the entire raw interval pool the
classes by their block identifier and base residues. Use
all complete blocks in the lower count, allowing every
prime in the final partial block in the upper numerator.
That block has relative length below \(G/K<2^{-862}\).
The relative endpoint and prefix errors fit inside a
subtraction of \(2^{-60}\) from each denominator below.

The [outward product calculation](prime_norm_wheel_price.py)
first brackets the norm mean on the base primes through
\(2^{21}\) using [directed rounding](prime_cache_edges.py).
For the guards use
\[
 \prod_p(1+1/p)=\frac{\prod_p(1-1/p^2)}{\prod_p(1-1/p)}.
\]
The numerator is between \(1-S/U\) and one. Each of the
\(\ell\) floor operations in the [wheel census](prime_row_wheel.c)
loses less than one unit at scale \(2^{56}\), and later
factors are below one. The denominator lies between
\(64580536727503621/2^{56}\) and that number plus
\(\ell/2^{56}\). This gives
\[
             1.1157479383 < \mu < 1.1157479967 .
\]

At fixed slope and slot, each prime has exactly one
positive representation by the [Eisenstein formula](quadratic_line_radius_strip_riesel.md).
Write \(P\) for the number of prime labels among the
passing addresses. Uniform point sampling has numerator
\(P\) and denominator the passing point total. Drawing an
occupied class uniformly and selecting any one of its
points gives prime mass at most \(P\) divided by the number
of occupied classes, even with ideal choice within each.
Drawing a uniform singleton class gives the corresponding
bound with the singleton count. These comparisons permit
the primes to be located adversarially among classes. They
apply to those sampling laws, leaving other rankings open.

Using the actual unrounded upper \(c_2\) in (7) and the
lower endpoint \(\mu_-\), the denominators relative to
the number of passing addresses are at least
\[
 \mu_--2^{-60},\quad \mu_-(1-c_2/2)-2^{-60},\qquad
                    \mu_-(1-c_2)-2^{-60}.
\]
The resulting relative-yield ceilings are respectively
**0.896260**, **1.124832** and **1.509898**. Uniform
point sampling actually lowers the prime probability.
The [constructive sampler](prime_norm_wheel_sampler.md)
has variation error below \(2^{-160}\) on passing points.
It also supports fixed dyadic suffixes through 37 million
bits. The [mixed extension](prime_norm_wheel_mixed.md)
fixes the entire odd part of the address and 338,404
additional dyadic bits while selecting a point. No prime
rate for a particular prescribed residue is inferred from
the aggregate bound.

### Costs

Assume Dirichlet GRH and the [reverse per-slot upper rate](prime_scalar_bands.md)
\(.26347593000/\ell\), with zero prior exclusions. Draw
independently with replacement from the indicated law over
the full interval at fixed slope and slot. Add \(2^{-160}\)
to each prime ceiling. For a ceiling \(p\), at least
\(\lceil\log(2)/(-\log(1-p))\rceil\) draws are needed to
reach 50%. The directed computation brackets the denominator
between \(p+p^2/2\) and \(p+p^2/(2(1-p))\).

| Draw | Prime probability ceiling | Optimistic tests | Calendar years, zero linear price | Calendar years, .001 s linear |
| --- | ---: | ---: | ---: | ---: |
| Uniform passing address | \(1.256352\cdot10^{-7}\) | 5,517,143 | 647,149 | 782,543 |
| Uniform passing point | \(1.126018\cdot10^{-7}\) | 6,155,741 | 722,055 | 873,120 |
| Uniform occupied class | \(1.413184\cdot10^{-7}\) | 4,904,863 | 575,330 | 695,698 |
| Uniform singleton class | \(1.896962\cdot10^{-7}\) | 3,653,986 | 428,605 | 518,276 |

These are optimistic calendars for a specific full-test
schedule at the probability ceilings. Each primary and
one independent signed replay use 553,315,605 squares
and 774,438,373 linear steps at .0066899224 projected
T4 seconds per square and the indicated linear price.
Reserve 75 days, two setup hours and 12 or 60 seconds
for proof inputs. Count 365.25 days per long year. The
365-day plan fits at most five or four primaries, with
success below \(9.485\cdot10^{-7}\) or
\(7.588\cdot10^{-7}\) even for the singleton ceiling.
This is before execution losses.

These calendars grant free generation, ideal uptime
and free access to occupied or singleton classes.
Actual direct point generation uses one large dyadic
square root and CRT, up to 5,631,900 expected small
root proposals for a first odd point, and a high-part
affine calculation. The reusable odd seed needs fewer
than ten unit trials on average at the 55-million-bit
scale. Tile selection uses fewer than 20 proposals on
average. Guard rejection costs fewer than 1.285 raw
draws per passing point under the proved bound.
There is no measured prize-height implementation.
These prices already miss the [direct calendar](prime_near_full.md).
They provide no reason to run a large search with
these sampling laws.

## Finite comparisons and reproduction

The [two-point lift checks](prime_norm_wheel_price.py)
covered 76 local cases, 83,376 coordinate lifts and
6,556 displacement checks. The 3,932 ordered passing
pairs in the block panel matched the second factorial
moment and the opposite displacement counts. Pooling
labels by their test case with repetitions, deterministic
FLINT primality tests gave the following reduced fractions.

| Law on the reduced panel | Population | Prime rate |
| --- | ---: | ---: |
| Uniform passing label | 29,028 | .229434 |
| Uniform passing point | 32,756 | .203322 |
| Uniform occupied class, uniform point within it | 30,799 | .202918 |
| Uniform singleton class | 28,851 | .202419 |

The [sampler checks](prime_norm_wheel_sampler.py) found
all 9,228 full tiles exactly once in 174,638 proposals,
including 35 ties. At 36 odd conics all 6,120 unit
rotations had the correct image multiplicities, including
72 points with a zero coordinate. All 17,472 exhaustively
enumerated coarse classes agreed with the ratio and root
construction. Across 864 tile and class combinations
the sampler recovered 2,524 ranked points, with 500 empty
high classes. Dropping a carry changed 176 high results.
The discrepancy comparison examined 349,440 intercepts
with a maximum mean absolute deviation over the worst
intercept of 3.8046875. These tiny instances check the
identities and keep their own multiplicities.

Use the [single-thread runner](prime_scalar_lift.md)
with the following commands.

~~~sh
run_scalar_check prime_norm_wheel.py
run_scalar_check prime_norm_wheel_price.py
run_scalar_check prime_norm_wheel_sampler.py
run_scalar_check prime_norm_wheel_mixed.py
~~~
