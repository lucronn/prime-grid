# Two short weighted checks for the mixed GFN power

## Protocol · December 21, 2026

The [order certificate](gfn_order_remainders.md)
requires the first prime to survive a long mixed
power, a plain suffix and short terminal powers.
The [two direct checks](gfn_discovery.md) preserve
every unit endpoint on a normal interval. Try a
weaker intermediate property that restores the exact
decision at the terminal. The proposed weights
are small odd integers and powers of two arranged
in a rectangle. An independent hand count at the
existing spacing predicted 3,408 squares and 1,425
products before extra copy charges. Two negated
transitions at the end pass both rows with a wrong
endpoint, so a terminal argument is essential.

* Apply the new scheme only to the full mixed
  spans, including the one that may end in plain
  steps. Keep ordinary checks on the entire
  subsequent pure suffix. Fix width 1,584,
  first width 1,552, T = 662 transitions,
  b = 16, cached run width 51. Check all weight
  pairs, direct positivity and valuation bounds.
  Independently reconstruct weighted powers with
  a scalar implementation using buckets and a
  cached binary scan. Compare with individual
  positive exponents on true and arbitrary samples,
  including zeros, nonunits, saturated chunks,
  empty corrections and mixed-to-plain crossings.
  Verify counts with instrumentation.
* On small examples exhaust transition and row
  faults with combined count at most two. Test
  each prime-power component, arbitrary decoded
  seeds, rejection of zero, unit ancestry and
  saturation of lost components. Require examples
  of accepted wrong unit endpoints of both even
  and odd error order. Show what fails without
  correction, and include a fault beyond the
  guarantee. Use an independent exact control
  on the prime decision and complementary powers
  with all possible bounded errors in small
  groups. Test the order implication on composites.
* For the physical schedule bound the cost of a
  correction multiplier using only the known
  prime support of the odd base. Charge three
  independent terminal corrections, retries,
  setup, accumulator storage, copies, allocation
  allowance and the existing proof, recovery,
  screening and independent verification. Check
  the job count, width transfer and plain-tail
  limits at both densities. Require a positive
  net gain over the six conditional 50% budgets
  and report a break-even unpriced overhead.
  Report the price model separately from device
  timings. Use no GPU or cloud.

## Two weighted checks

Use \(N=1+B_0^L,\ B_0=2^s d,\ L=2^{23},\ M=N-1=FD\),
where \(D=d^L\) is odd and \(F=2^{sL}\). Retain
the same candidate lists and retained proof powers
\(w_r\), with \(W=\prod_r w_r\), as in the
[order proof](gfn_order_remainders.md).
B below denotes a transition width, separate from
the candidate base \(B_0\).

An interval has observed seed \(X_0\) and T transitions
\[
 X_i=X_{i-1}^{2^{B_i}}3^{c_i}\pmod N,
 \qquad B_1=a,\quad B_i=B\quad(i>1).
\]
A faulty transition is an incorrect output given
its observed input. For the full mixed interval take
\(a=1552,\ B=1584,\ T=662,\ b=16\). Then
\(a+(T-1)B=2^{20}\). Use the two weight rows
\[
 u_i=1+2((T-i)\bmod b),\qquad
 v_i=2^{\lfloor(T-i)/b\rfloor}.
\]
Each w among u and v has \(w_T=1\). Check the
following direct equality on separate mutable state
for each row, with the same protected inputs as the
[earlier discovery checker](gfn_discovery.md#what-is-protected).
Reject zero independently.
\[
 X_T =
 X_0^{w_1 2^a}\,
 3^{\sum_{i=1}^T w_i c_i}
 \prod_{i=1}^{T-1} X_i^{2^B w_{i+1}-w_i}\pmod N .
\]
It follows by raising the transition equations to
their weights and telescoping. For clean nonunits
the same formula follows by forward substitution
of the powers, with no division. Every internal
exponent is positive and at least
\(2^B-31>333192839\), and the two seed weights are
11 and \(2^{41}\).

### A weaker endpoint condition

Keep the [two-fault interval model](gfn_discovery.md#two-intact-equations-or-one-good-equation).
A normal attempt has at most two faulty transitions
and damaged rows combined. A damaged row can give
either decision. On a prime-power component where
an accepted endpoint is a unit, all observed
ancestors are units. If a transition failed there
is an intact direct row with positive exponents
throughout. Otherwise the assertion follows from
the exact transitions.

On such a component write the actual to intended
transition ratios in additive notation as \(z_i\).
Each intact row enforces \(\sum_i w_i z_i=0\).
With one bad transition some nonzero weight kills
its error. With two bad transitions both rows are
intact. The determinant
\[
                 u_i v_j-u_j v_i
\]
kills both errors by the two linear combinations.
It is nonzero since the fraction of an odd number
over a power of two determines both and the pairs
are distinct. Every weight and absolute determinant
is less than \(2^{46}\). Direct enumeration found
218,791 determinants, minimum absolute value one,
maximum 68,169,720,922,111.

For a uniform mathematical bound let
\(C=\operatorname{lcm}(1,\ldots,2^{46}-1)\).
There is no need to construct C. Every accepted unit
endpoint on a normal attempt differs from the
intended result by a multiplier killed by C.
Propagation through a later correct power raises
this multiplier to a power of two. Products of
all such multipliers are still killed by C.
This uses commutativity of the unit group.

The individual endpoints can be wrong. Negate the
last two transition outputs relative to their
observed inputs. At the last two positions the
weights are (3,1) and (1,1), so both rows pass
while the endpoint is negated at any odd prime.
This invalidates the uncorrected substitution of
these rows for the old ones.

### Nonunits and recovery

Let \(p^k\) exactly divide N. On an arbitrary decoded
seed a normal accepted endpoint is either a unit
or zero modulo \(p^k\). If the last transition is
exact this follows from its exponent. If faulty,
some direct row is intact. A nonunit interior is
raised to an exponent at least k, so it forces
zero. With all interiors units a unit seed gives
a unit output. A nonunit seed would require both
first and last transitions faulty, so both rows
are intact. Agreement of the two valuations
\[
        \min(k,2^a u_1 v_p(X_0)),\qquad
        \min(k,2^a v_1 v_p(X_0))
\]
forces saturation, since the weights differ.
This proves the required property including after
a contaminated restart.

A globally nonzero normal accepted state therefore
has a unit component and stays nonzero through a
clean interval. A clean rejection due to a bad
restart is possible only immediately following
an accepted overload. The old seven-extra-retries
argument, eight-attempt limit, overload replay
pairs and separate terminal and winner reserves
still apply under the same conditional incident
laws. Shared schedule or input failures retain
their old separate coverage. Each weighted row
requires its own mutable accumulators, correction
and verification state.

## Restoring the original prime decision

Use the new checks for full intervals with mixed
bits, including a full interval crossing to plain
steps. Keep all later intervals on the original
geometric checks, so their accepted unit endpoints
are exact relative to the observed seed on every
normal attempt. Write \(c=C_{\rm odd}\), and set
\[
 g=\gcd(c,D)=
 \prod_{r\mid d,\ r\ {\rm prime}}
 r^{\max\{j:r^j<2^{46}\}},
 \qquad h=c/g .
\]
Compute g by small integer powers on the already
known **entire** prime support of d, including any
omitted proof axes. No table of components of C
is needed. Each valuation in D is at least L,
whereas the exponent taken in g is at most 45
and the one in W at most 16. Thus \(Wg\mid D\),
\(\gcd(h,M)=1\) and \(g<2^{414}\) by the bound
of nine odd axes. The large h is only a proof
device.

Replace the main exponent by \(M/(2Wg)\), with
mixed bit stream \(D/(Wg)\) and \(sL-1\) plain
squarings after it. Regenerate all its chunks.
The minimum step count after the leading bit
is at least
\[
        332192807-2-372-414=332192019 .
\]
At most 310 full spans touch mixed bits and at
least 7,133,459 subsequent steps are plain, enough
to clear \(v_2(C)\le45\). The old length rule
leaves the first 316 spans full and at most two
plain tails. For m mixed steps the number of
intervals less \(\lfloor m/2^{20}\rfloor\) is
at most \(8s+1\) since the suffix length is
\(8s\cdot2^{20}-1\). Therefore all prior slow-span
limits hold. Use the actual shortened bit stream
and keep the old full pre-division primary charge.

In each of the **three independent terminal copies**,
first raise the accepted endpoint H to g and set
\(Y=H^g\). Test the original \(Y^W=-1\) and
\(Y^{W/w_r}\ne-1\) for every retained r.
Require unanimity, retrying the last interval
on disagreement. On a normal attempt one terminal
copy is intact. A full pass implies a unit endpoint,
so the unit ancestry argument reaches all the way
back to the protected seed. On this path
\[
 H=3^{M/(2Wg)}z,\quad z^c=1,\qquad
 Y^h=(3^h)^{M/(2W)}\pmod N.
\]

* At a prime every nonzero endpoint is a unit, so
  the order of z also divides M. Thus \(z^g=1\)
  and Y equals the old exact value. Every prime
  decision including an inconclusive side result
  is restored. The fixed-three miss debit still
  applies without estimating a new prime rate.
* On a full sign pass \(Y^{2W}=1\). The odd h
  is prime to \(2W\). Raising by h preserves
  minus one and every side inequality on this
  subgroup. Consequently the original deterministic
  order proof applies with witness \(3^h\).
  That implication uses the order of a unit and
  the sign and side equations. The witness can be
  any unit satisfying them. This covers composite
  inputs even though the error order need not
  divide M beforehand.

As before, an actual discovery requires the fresh
independent deterministic calculation and certificate.
Use the original exact power and verification path
for that calculation.

## Arithmetic without division

Let \(n=T-1=661\). Use 16 odd-row buckets indexed
by \(j=(T-i-1)\bmod b\) for interior i, and put
\(G_j=\prod X_i\) in that bucket. The next weight
\(w=1+2j\) gives internal exponent
\[
              (2^B-4)w+3w-2+2b\,{\bf1}_{j=b-1}.
\]
Set \(S_j=\prod_{k\ge j}G_k,\ R=\prod_{j=1}^{b-1} S_j\)
and \(J=S_0 R^2\). The complete internal product is
\[
                  J^{2^B-4}\,J\,R^4\,G_{15}^{32}.
\]
Use 645 products in the buckets, 15 and 14 in
the suffixes and their product, and one square
and one product for J. Insert the three low
factors at bits 0, 2 and 5 in the final scan.
Insert the seed at bits \(a,a+1,a+3\).

For the other row split the samples between
\(P=\prod X_i^{v_{i+1}}\) over equal consecutive
weights and Q over changes of weight. Use two
descending binary scans, squaring on a decrease
of level. The 620 and 41 samples cost 619 and
40 products and 41 and 40 squarings respectively.
With \(Z=PQ\) the internal product is
\(Z^{2^B-2}P\). Insert P at bit zero and the
seed at \(a+41\).

The [cached run](gfn_joint_rows.py) of 51 ones
needs 50 squares and eight products on each row.
Use 31 copies, then one or two trailing individual
powers and the low factors above. The maximal
corrections have 1,598 and 1,630 bits, from all
chunks saturated. Both start above all seed and
cached factors. Any smaller correction has no
larger scan count. The ordinary fused square with
optional tripling covers its bits.

| Work | Squares | Products |
| --- | ---: | ---: |
| Odd row before scan | 1 | 675 |
| Odd row finishing | 1,647 | 46 |
| Dyadic row before scan | 81 | 660 |
| Dyadic row finishing | 1,679 | 43 |
| Spare | 0 | 1 |
| Total | **3,408** | **1,425** |
| Previous mixed count | 4,595 | 1,403 |

This requires 18 streamed accumulators. At the
[96 MiB wide image](gfn_coded_live.md) size the
accumulators use 1,728 MiB, 1.50 GiB above a
two-accumulator implementation. Use emptied bucket
slots for suffixes and keep the existing wide
product scratch and scan temporaries. The maximum
correction occupies 204 bytes per row. The short
[device prototype](gfn_live.cu) uses a much smaller
integer for its correction. The scalar replay uses
arbitrary precision. A device implementation needs
the full schedule bits, adequate free memory and
separate mutable buffers for the two rows.

## Scalar verification and falsification

The [driver](gfn_rectangular_checks.py) reconstructs
both rows by the bucket method and separately from
all direct positive exponents. At three schedules,
including the full 662-transition one, it uses
moduli 25, 77 and 1,009, all-one, zero, pseudorandom
and crossing chunks, and true, arbitrary and all-zero
inputs. The seed for random data is 202612210511.
All 108 two-row comparisons agreed and clean
endpoints were recovered. The measured operation
counts agreed with the independent hand count.

For \(a=1,B=3,T=4,b=2\) the actual lcm of weights
and determinants is 60. With chunks (1,3,4,0)
take every seed modulo 5, 7, 8, 11, 20 and 25,
every set of up to two faulty transitions and every
distinct wrong value conditional on its observed
input. Count all subsets of damaged rows permitting
acceptance under the combined fault cap.

| Quantity | Count |
| --- | ---: |
| Transition patterns | 145,572 |
| Zero endpoints rejected | 15,550 |
| Accepted patterns with row masks | 2,044 |
| Saturated nonunit components | 1,296 |
| Wrong unit components | 306 |
| With even error part | 150 |
| With odd error part | 156 |

Every accepted unit component had unit ancestry
and the correct 60th power. Every accepted nonunit
component was zero on that component. The following
two controls test opposite sides of the guarantee.

* On the small schedule, use modulus 23 with seed
  one, zero chunks and transition multipliers
  \(2^{0},2^{2},2^{1},2^{-5}\). Both rows pass.
  The endpoint is 12 and its 60th power is 18,
  whereas the correct endpoint is one.
* At physical spacing the final three columns admit
  error exponents \(1,-2,1\) with both rows intact.
  In a cyclic subgroup of order \(5^{40}\), the
  endpoint error exponent \((2^{1584}-1)^2\) has
  5-valuation two. The plain suffix cannot remove
  odd torsion, g removes 19 powers of five and W
  at most 16. An error of order at least 125
  remains after the sign power. Such a subgroup
  exists at any prime in these lists with \(5\mid d\).
  Thus the overload debit is necessary.

An independent additive simulation used cyclic
orders 2 through 25. For every nonzero error x at
distance j from the end, accumulate
\((u_{T-j}x,v_{T-j}x,2^{Bj}x)\) modulo the order.
Enumerate zero, one or two sites and admissible
damaged rows. On 33,096 cases at the small spacing,
224 were accepted and all 80 incorrect endpoints
were killed by 60. At physical spacing using distances
0,1,2,15,16,17,31,32 there were 144,496 cases,
886 accepted and 350 incorrect. All were killed by
the corresponding lcm. These are constructive
fault controls, with no frequency interpretation.

Finally use \(N=1+(4d)^2\) for d from 5 through 35,
odd and prime to three. Use one copy of each prime
of d in W. These controls have the exact order
bound with index one and three plain squarings.
Enumerate every residue z satisfying \(z^{60}=1\).
For \(g=\gcd(15,d^2)\), the three prime inputs
retained the original endpoint for all errors and
all complete proofs were on primes. There were
796 roots on 11 inputs, 28 complete passes and
four changes of a prime's decision if the original
uncorrected main exponent and its error were used.
Counts include multiple roots on the same input.
The small powers test the proof implication.
They give no density or physical incident estimate.

## Equal-odds cost transfer

Use exactly the earlier [operation prices](gfn_product.md#cost-implication)
for the wide checks, with 663 conversions,
three comparisons, one spare product and ten
seconds per full mixed span. Charge another
32 wide copies at the general product tariff
and one second per mixed interval for administration
of the extra state. In addition allow 60 seconds
on every initial job for the changed exponent,
allocation and preparation. These are allowances
in a projection, and a full-width implementation
needs to verify them.

| Interval | Seconds |
| --- | ---: |
| Old mixed | 57.710212359 |
| New mixed before extra allowances | 49.779899662 |
| New mixed with copies and administration | 51.132563662 |
| Old full plain | 51.766796169 |
| Old plain tail cap | 58.055970836 |

The arithmetic projection falls 13.7416% before
extra allowances and 11.3977% with them. For the
campaign, charge **every** one of the first 316
intervals at the higher plain price. Previously
310 mixed and six plain were budgeted. Both plain
tails and the retry cap still use the same tail
price. The physical length of the mixed power is
bounded above by the same width as before.

The additional exponent g needs at most 413 squares
and 413 products. Add one conversion, one comparison
and ten seconds in each independent terminal copy.
At 17.396891201 seconds per copy the total added
per initial job is 112.190673603 seconds including
the 60-second preparation. The uniform reduction
in the full job ceiling is therefore at least
\[
 \delta=\left\lfloor
 310(57.710212359-51.766796169)
 -112.190673603-.000002\right\rfloor
 =1730\ {\rm seconds}.
\]
The small extra subtraction covers interval cap
rounding. For the 12,000 terminal retries at 5%
premium, and the 41 wide and 164 independent paths
at 10% premium, reserve an additional
1,438,901.4842952765 seconds. The independent
verification can still use the original exact
exponent. The reserve allows the change there too.

For a shorter selected list the earlier
[joint width transfer](gfn_phase_transfer.md#one-bound-for-both-savings)
with [retained sides](gfn_order_remainders.md#revised-50-upper-budgets)
discounts the quota bill by a term of form
\(D_0\min((P-\alpha)/P_0,m/m_0)\). Here \(\alpha\)
collects the existing valuation and side adjustments.
Reducing the full price P by \(\delta\) can reduce
this discount by at most \(\delta D_0/P_0\).
The four published virtual discounts are at most
4,172,822,559 seconds and \(P_0>1847545\), so
\(D_0/P_0<2300\). Hence subtract only
\[
          \frac{(n-2300)\delta-1438901.4842952765}
               {31557600}
\]
T4-years from the old upper budget at quota n.
No quota, order, admission rule or probability
assumption has been optimized using these savings.

### Conditional 50% campaign ceilings

Use the separate [shift-one list](gfn_disjoint_grid.md)
with 3,814,565 shallow survivors for archived rates
and [shift-four list](gfn_shift_four.md) with 3,717,087
for recent peaks and adverse ratios. The 40-bit
inventories are measured. The 79-bit supply,
throughput extrapolation, hazard, correlation and
conditional incident laws remain assumptions.
The four prior net scores at quota range from
.500087633096 to .5000877748815. Each uses the
existing order and independent replay charges.
The arithmetic argument preserves those scores if
the same incident assumptions cover the changed
operations and memory use.

| T4 scenario | Quota | Previous years | New upper years | Reduction, years | Percent | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Archived | 1,653,816 | 99,994.987 | 99,904.497 | 90.4895 | .090494 | 1.00090576× |
| Archived .99 | 1,670,546 | 100,986.460 | 100,895.053 | 91.4065 | .090514 | 1.00090596× |
| Recent peaks | 1,653,856 | 114,396.698 | **114,306.206** | 90.4915 | .079103 | 1.00079166× |
| Recent peaks .99 | 1,670,641 | 115,537.094 | 115,445.681 | 91.4125 | .079120 | 1.00079182× |
| Adverse | 1,653,856 | 115,810.690 | 115,720.198 | 90.4915 | .078137 | 1.00078199× |
| Adverse .99 | 1,670,641 | 116,965.235 | 116,873.822 | 91.4125 | .078154 | 1.00078215× |

The .99 rows use 99% of the modeled density. To
allow for the old table rounding, add .0005 years
before reducing the previous ceiling, round the
result up to .001 and subtract it from the old
figure less .0005. An independent decimal computation
reproduced both peak transfers. The comparison is
between two conservative cost ceilings. The actual
device speedup has yet to be measured. No prime has
been found by these tests.

At recent nominal peaks, dividing the rounded net
gain by \(310n+1.05\cdot3322566\) gives 5.532318
seconds per potentially affected mixed attempt
before the budget advantage disappears. If the
additional cost affects the entire primary stream,
the shared margin is much smaller. New allocations
and changed memory traffic can affect that stream.
A follow-up should compare the whole interval on
identical primary steps, including table traffic,
correction bits and the terminal correction.

## Reproduction and next test

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rectangular_checks.py
~~~

On one low-priority Apple M4 thread the final
run used 2.15 CPU / 2.19 wall seconds. The three
parent runs including the unpriced and first priced
controls used 6.39 CPU / 6.58 wall seconds together,
peak RSS 77,594,624 bytes. Independent cyclic tests
used .04 CPU / .06 wall seconds, peak 16,269,312
bytes. Independent decimal pricing used .03 CPU /
.04 wall seconds, peak 16,433,152 bytes. No new GPU,
cloud computation or target prime verdict.

The next inexpensive control is a streaming replay
with exact 1,630-bit corrections, independently
owned buffers, and restart at a mixed-to-plain
boundary. Count every buffer lifetime and compare
different rectangle widths under a fixed live-memory
limit. Require matching residue and incident outcomes
before a timing trial. The current projection assumes
that the extra 32 copy charges and one second cover
the new administration, that the buffers remain
resident without spills into host transfers, and
that the original conditional incident domination
also covers the longer terminal interval.
