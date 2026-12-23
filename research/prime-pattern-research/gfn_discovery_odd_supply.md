# Supply for odd transform lengths in generalized Fermat tests

## Protocol before sampling · December 21, 2026

For \(N=(2^a d^r)^{2^k}+1\), take \(a>0\) coprime to odd
\(r>1\), with \(d\) odd. Check the [shift-four strip](gfn_shift_four.md#inventory-and-the-shared-calculation)
up to 333,192,839 bits, starting at the exact 100-million-digit
cut. Check all coprime shifts at \(k=23,22,21,20\) for the
odd lengths closest to exhausting supply. Remove proper powers
of the odd part for a conservative constructive count.

The pilot local-product estimate at \(k=22,r=3\) was .854065
through 32 bits. Test a base-three witness arm with \(3\nmid d\),
an expanded arm accepting also \(3\mid d,5\nmid d\) with witness
five, and the first arm with 250,000 more bits of headroom.
Draw 16,384 independent uniform eligible candidates with
replacement per arm, Python Random seeds 202612215201 through
202612215203. Screen each sample against **all** progression
primes through 32 bits. Check the first 64 per arm by scalar
modular powers. Validate the field root formula by complete
small periods with \(k=2,3,4\).

Report simultaneous two-sided Hoeffding bounds at total risk
\(10^{-8}\). Apply the [earlier diagnostic](gfn_discovery_wide_grid.md#equal-odds-comparison)
\(.90\cdot32/b\) at \(b=80+\log_2 13\). Require the lower
projected mean above 1.62 million for further consideration.
Reject a two-axis implementation of any passing arm if a
whole admissible rectangle cannot hold this many distinct
cells. Supply and the extrapolation are separate questions.
There are no target prime labels or predictor fits.

### Sparse grids and a fresh exponent

The two expanded arms passed the sampled supply gate, while the
complete rectangle bounds fell below 620,000 cells across both
shifts. Before a new screen, test whether even a sparse subset of
any **integer** product graph with at most 5,350 total keys can
deliver 1.62 million under the same retention diagnostic at k = 22.
Grant free survival through 32 bits in this upper comparison.

As a constructive control reduce k to 21, keep \(r=3\) and
\(B=2(xy)^3\). Take the first 5,350 consecutive primes starting
at the ceiling of the square root of the minimum t in the
first strip, with the first half on x and the second on y.
Check the entire product rectangle, exact 32-bit survivor count,
all positions on the diagonal by separate modular powers, and
whether the same 1.62-million diagnostic passes. A pass establishes
candidate supply only at the measured shallow depth.

### Shared seed control before the second complete screen

The prime axes passed but require 5,350 independent modular
powers. Keep the exact k = 21 first strip, exponent and grid
size. Use products of two distinct primes per axis in
\([\lceil\sqrt{t_{\min}}\rceil,\lfloor\sqrt{t_{\max}}\rfloor]\).
Take the first 2,675 lexicographic pairs with first prime in
[7,300, 8,100) for x and [5,400, 6,200) for y, allowing all
second primes. Require disjoint prime pools, the same direct
diagonal and supply controls, and fewer than 15,364 modular
products to form the keys from seed powers, including one
common signed scale on each inverse key. Use the old independent
axes as the control. No extra depth or prime calibration.

## Which bases are available

Write \(a=u+rh,\ 1\le u<r,\ (u,r)=1,\ t=2^h d\).
Then \(B=2^u t^r\) uniquely. In each band the [driver](gfn_discovery_odd_supply.py)
checks the two adjacent integers at both endpoints by repeated
multiplication with outward-rounded 160-bit integer mantissas.
The cut is \(10^{99999999}\le B^L+1<2^{333192839}\) with
\(L=2^k\). For the conservative column remove \(d=1\) and
all \(d=c^j,\ j\ge2\). This leaves the gcd of the odd
valuations of d equal to one. Consequently the gcd of **all**
valuations of B is one, since \((a,r)=1\). Its odd valuations
alone still have gcd r. Treating them as primitive in the
[earlier sign model](gfn_discovery_survival.md#a-worst-row-drawn-before-the-sample)
would give the wrong conditional probability.

| k | r | Raw, witness three | Conservative |
| ---: | ---: | ---: | ---: |
| 23 | 3 | 250 | 248 |
| 22 | 3 | 4,760,767 | 4,760,237 |
| 22 | 5 | 3,765 | 3,747 |
| 21 | 5 | 448,820,521 | 448,812,747 |
| 21 | 7 | 899,707 | 899,332 |
| 20 | 11 | 138,743,321 | 138,736,746 |
| 20 | 13 | 6,505,013 | 6,503,545 |
| 20 | 15 | 396,155 | 395,871 |

For any \(r\ge3\) at k = 23, even allowing all positive
shifts and every positive d up to the upper cut gives fewer
than \(\sum_{a\ge1}2^{(40-a)/3}<40,000\) pairs. At k = 22
and \(r\ge5\) the corresponding sum with 80 and 5 is below
441,000. These ceilings apply to each r separately.

For a fixed shift the binomial criterion over the rationals
applied to \(X^{rL}-(-2^{-aL})\) gives irreducibility.
The constant on the right is negative, its two-valuation is
indivisible by each odd prime dividing r, and when \(4\mid L\)
this valuation is zero modulo four, excluding \(-4\mathbb Q^4\).
There is no fixed prime divisor over all permissible d before
the size cut. For \(q\ge5\) use \(d=q\), and 2 and 3 never
divide a candidate. For individual bases the conservative
filter removes perfect powers even when a discarded value
might still work.

## Local factors and conditional survival

For prime \(q\mid B^L+1\) the order of B is \(2L\), so
\(q=1+2Lj\). In a cyclic group with generator coordinates
\(\ell\), the strike equation is
\[
 r\ell(t)\equiv j-u\ell(2)\pmod {2j}.
\]
Put \(g=(r,j)\). A solution requires and suffices that
\(2^{(q-1)/g}=1\bmod q\), since \(g\mid j\) and \((u,g)=1\).
There are then \(gL\) roots in one full t period. All
132 small complete-period checks matched. At k = 22 only 34
of 44 progression primes through 32 bits are compatible,
giving product \(\prod_q(1-\#\text{roots}/q)=.8540647124\).
The sampled census checks all 44 directly.

Conditioning on the quadratic sign of t gives an additional
requirement \((t/q)=(-1)^j\), since \((2/q)=1\). Given this
sign and the coordinate of two, uniform higher coordinates
give hit probability **g/j** at compatible positions. In a
grid of disjoint prime pools two distinct cells each have
one private prime. Under independent higher coordinates per
seed and progression, conditioning on the shared ones leaves
the two hits independent. The single-cell probability is
constant in those shared coordinates. This supports a variance
bound once the individual means have been established. The
empirical validity of that model, the weighted mass of the
compatible progressions and the late prime calibration are open.

### Sample at k = 22, r = 3

The canonical t bands are [70,297,934, 74,279,173) and
[55,795,507, 58,955,419). The wider upper endpoints are
75,309,192 and 59,772,946. A three-witness candidate has
\(N\equiv5\bmod12\). If \(3\mid t,\ 5\nmid t\) then
\(N\equiv2\bmod5\) because \(4\mid L\), and \(N\equiv1\bmod4\).
Thus a prime candidate has a known nonsquare, respectively
3 or 5. The expanded arm removes multiples of 15.

| Arm | Conservative | Distinct draws | Pass 32 bits | Estimated shallow count | Diagnostic jobs, interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| Three | 4,760,237 | 16,343 | 14,013 | 4,071,362 | 1,360,211–1,441,572 |
| Three or five | 6,664,332 | 16,366 | 13,970 | 5,682,417 | 1,898,278–2,012,182 |
| Three, wider | 5,991,801 | 16,361 | 14,006 | 5,122,141 | 1,711,243–1,813,653 |

The expanded sample used 4,713 fives. All 8,448 scalar
checks agreed. The uniform half-width
\(\sqrt{\log(6\cdot10^8)/(2\cdot16384)}=.02483616\)
covers the three shallow proportions jointly under the
specified sampling law. The final column applies a heuristic
retention of \(.90\cdot32/(80+\log_2 13)\). Its uncertainty
from transferring that retention to a different family is
unbounded by the sampling calculation.

## A supply bound even for sparse products

First consider integer axes \(t=xy\), with all products in
\([A,D]\). For relative axis spans \(v,w\) we have
\((1+v)(1+w)\le D/A\). If both axes have at least two
values, their cardinalities satisfy
\[
 |X||Y|\le 4x_{\min}y_{\min}vw
 \le 4(\sqrt D-\sqrt A)^2 .
\]
For the second inequality use
\(vw\le(\sqrt{(1+v)(1+w)}-1)^2\) and both endpoints.
The two original bands thus give ceilings of 219,306
and 174,063 cells. The wider pair gives 345,040 and 273,859.

Now allow arbitrary positive integer keys \(P_i,Q_j\), keep
an arbitrary subset of products \(B=P_i Q_j\) and require
only that each retained B belongs to one of the two bands.
Decompose each key uniquely as \(2^v c x^3\), where v is
0, 1 or 2, c is odd and cube-free, and x is a positive
integer. For each fixed key and each u, the partner's
v is forced modulo three and its c is determined by the
complementary odd valuations modulo three. Hence for that
key and u we have \(t=Cxy\) with a fixed positive integer C.
Deduplicate keys on each side. Charge each edge to the end
with larger cube parameter, say y, breaking ties to the left.
For fixed y and u,
\[
 A/(Cy)\le x\le\min(y,D/(Cy)).
\]
The interval length is maximized at \(y=\sqrt{D/C}\) and
is at most \((D-A)/\sqrt D\). Of the resulting
\(m=1+\lfloor(D-A)/\sqrt D\rfloor\) possible integers,
at most \(m-\lfloor m/h\rfloor\) are admissible, with
h = 3 or 15. If h divides x it also divides t, which would
exclude the candidate under the chosen witness rule.
Sum the two upper bounds per endpoint, then over 5,350 keys.

| Arm | Raw sparse ceiling | Diagnostic even with 100% shallow survival |
| --- | ---: | ---: |
| Three | 3,119,050 | 1,073,216 |
| Three or five | 4,370,950 | 1,503,975 |
| Three, wider | 3,905,500 | 1,343,821 |

This retires these particular integer joins at the stated
key budget and diagnostic. Other strip widths, more keys
and other ways to generate candidates require separate prices.

## A constructive k = 21 control with shared seed powers

Use \(B=2(xy)^3\), with \(6,226,277,160,932,773\le xy
<6,951,482,751,148,367\). Both 2,675 by 2,675 rectangles
give 7,155,625 distinct products by unique factorization.
The first uses consecutive primes, x from 78,906,781 through
78,955,369 and y from 78,955,379 through 79,004,377. The
second uses the following disjoint pools.

| Axis | Small seeds | Count | Large seeds | Count |
| --- | ---: | ---: | ---: | ---: |
| x | 7,307–7,681 | 44 | 10,273–11,399 | 116 |
| y | 5,407–5,651 | 31 | 13,967–15,413 | 152 |

The second grid has x from 78,906,913 to 83,375,147 and
y from 78,907,139 to 83,375,533. At all 96 progression
primes through 32 bits join \(2^L x^{3L}\) to
\(-y^{-3L}\), skipping nonunits. Direct exponentiation
agreed on the full diagonal. Of the 96 primes, 73 satisfy
the cubic compatibility condition.

| Grid | Exact survivors | Live diagonal | Diagnostic mean |
| --- | ---: | ---: | ---: |
| Prime axes | 5,241,852 | 1,959 | 1,803,638.52 |
| Two-prime axes | 5,241,134 | 1,971 | 1,803,391.47 |

### High-position costs

Use [the earlier scaled arithmetic](gfn_group_seeds.md#work-and-storage)
at \(2^{72}\le q<13\cdot2^{80}\) with \(R=2^{87}\).
For y encode \(p^6<R\) with one product and square 20
times. For x form \(z=(R+uq)/p\) using \(u=-R/q\bmod p\).
At a unit seed this is an integer representing the inverse.
The bound \(z^2/(Rq)< q/R+2/p+R/(qp^2)<.11\)
allows the first square. Multiply by z for the cube and
take 21 squares. For a nonunit on a composite progression
position, use the existing recovery path. The common scale
\(-2^{-L}\) starts at \(R/2^{64}\), requires 15 squares
and a negation, and attaches once to each small x seed.
Each key needs one final product. Two Proth primes
\(31\cdot2^{68}+1\) and \(25\cdot2^{78}+1\), independently
certified by the sign of three, checked all 10,700 outputs
against direct powers in the reverse orientation from the
shallow join.

The shared path uses
\[
 183(21)+160(23)+15+44+5350=\mathbf{12,932}
\]
scalar Montgomery products per passing position. A direct
independent-prime control needs \(2675(22+23)+15+2675
=123,065\) with y cubed before encoding and an individual
scale on each x. The modeled count reduction is 89.4917%
(9.5163×). Relative to the incumbent's 15,364 the reduction
per join is 15.8292% (1.18806×). Two-byte inverse tables
for the shared x primes need 3,174,656 bytes, plus indexing.
Neither comparison charges table generation, ordinary integer
arithmetic, gate costs, lookup traffic, confirmations or stalls.
At a common depth there are four times the progression
positions of the incumbent. Before any cubic rejects, equal
gate-pass rates imply **3.367×** the incumbent key work.
The actual later mix and full device timings are unknown.

## Deterministic proof and total price implications

Write \(M=N-1,\ F=2^{aL}\) and let w range over one power
of each distinct odd prime p dividing d. Put
\(W=\prod w,\ U=\prod(w/p)\) and require \(2W\mid M\).
For witness z as above compute \(H=z^{M/(2W)}\).
Require \(H^W=-1\) and \(H^{W/w}\ne-1\) for every w.
The [order proof](gfn_order_remainders.md#a-deterministic-order-bound)
applies when \(U^2<N\) and \(U\le F^2\). A failed
complement is inconclusive. In the sampled k = 22 arms
one can take the least p-power at least \(2^{37}\).
There are fewer than 27 odd factors with multiplicity and
\(U<2^{999}\). These bounds easily fit.

On the two-prime axes take \(w=p^3,\ W=(xy)^3,\ U=(xy)^2
<2^{106}\). The mixed exponent is \((xy)^{3L-3}\), followed
by \(L-1\) plain squares. This gives 330,095,557–331,095,482
mixed steps and 2,097,151 plain ones. For the terminal tree
split W into two 84-bit-or-shorter halves. Two half powers,
four complementary 42-bit powers and a final half power
cost at most \(3(166)+4(82)=826\) binary modular operations
per copy. Three copies cost at most 2,478. A uniform nonsquare
would lose at most \(\sum_p p^{-3}<1.018\cdot10^{-11}\)
on the four side conditions. The fixed witness assumption
still needs validation.

Transferring the [short-run device rates](gfn_ring_sustained.md)
gives 24.916–24.991 T4-days per main phase. Even at the
inherited nominal quota of 1,562,267 jobs that is about
106,571–106,892 T4-years before screening and other charges.
Neither the quota nor those phase rates have been established
for this layout. Retain the [current funded 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years including
generation, screens, transfers, retries, deterministic proof,
independent replay, recovery and audit. Credit 0% elapsed
savings, 1×. Further work needs a cheaper full square before
new deep screening, calibration and independently timed proof
and replay can justify a replacement total.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_odd_supply.py
~~~

The two-grid run used .51 CPU / .53 elapsed seconds and
the final shared-grid replay with both high controls .28 /
.30 seconds. The whole M4 series used 1.71 CPU / 1.83 summed
elapsed seconds, peak 50,167,808 bytes. This includes an
initial endpoint assertion at k = 21 where floating-point
rounding missed the correct integer. The final driver adjusts
the guess and checks both adjacent values with integer bounds.
No GPU, cloud, target test, prime label or full proof.
