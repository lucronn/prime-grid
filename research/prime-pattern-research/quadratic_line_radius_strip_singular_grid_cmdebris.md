# False ordinary marks on the wider five-selected populations

## Protocol · 2026-12-19

Test the [TF39 schedule](quadratic_line_radius_strip_singular_grid_cmdeep.md)
with the same prime moments and 26 answers. Bound the debit
of one false mark as a function of the next group's guaranteed
success, and test both false-count caps. Keep all correlations
between false marks, genuine primes and overloaded bins.
Measure the joint adverse moment tolerance and the largest
scaled and fixed false-count caps that still give half odds.
Use the existing answer-error debit and operation prices.

For a marked composite \(N=Pz^2\), separate \(1<z\le2^{18}\),
larger cofactors through \(2^{46}\), and those beyond. Predict
the middle range contributes less than .002 at lag 22 by
the odd ideal harmonic sum and a Selberg upper square on
the quotient. For the rest try a direct bound on medium
square divisors, isolating the still-uncontrolled range of
single large square-prime divisors. Keep the five selection
and the derivative correction at primes dividing \(z\).
Test the effect of a 5% upper allowance on the short-cofactor
prime main term, separate from the original 5% bounds on
the genuine primes. Quantify the additional large-square
rate the schedule could absorb.

On complete signed windows at lag two with \(d=4\) use
\(K=18,22,26\) first, then fresh \(K=28,32,34\). For each
take \(0\le v<\min(512,2^{K-14})\), choose the start at
five, and count every admitted position. Check exact marks
and the corresponding prime quotient, the size-adjusted
first and second prime moments and the fixed-cofactor
prediction through 127. Reject literal 5% transfer of
each diagnostic at the first fresh violation. Compare
with omitting the derivative correction and report larger
cofactors separately. These complete finite windows have
different mean counts from the target. No fitting, cloud,
accelerator, production powers or scientific claim of
statistical transfer.

## A smaller debit per false mark

Let \(Z,F\) count genuine primes and composite ordinary
marks in an attempted group. Write \(V\) for a guaranteed
continuation probability on an even root. Use \(V=0\)
when the last group is taken by default. Charge
\(L=[Z=1,F=0,\text{prime omitted}]\) for failure of
the random terminal retention. With correct answers and
\(0\le V\le3/4\), a lower bound on success is
\[
 [Z=1,F=0]+V[Z+F\ \mathrm{even}]-L
 \ \ge\ V+(1-V)Z(2-Z)-\max(V,1-V)F-L.
\]
At \(F=0\) this is the earlier
[singleton inequality](quadratic_line_radius_strip_singular_grid_cmcapacity.md).
For a single false mark, parity flips. At a true singleton
the root becomes even and earns the continuation, losing
at most \(1-V\). At an even prime count the most it can
lose is \(V\). For three or more true primes the right side
before debits is nonpositive. Two or more false marks
already pay for one full unit. This argument also applies
with \(V=0\) to the unqueried final root.

Consequently each step with \(p\le\mathbb E[Z(2-Z)]\),
\(f\ge\mathbb E F\) and an omission debit \(\eta\)
can use the nonnegative part of
\[
       V+(1-V)p-\max(V,1-V)f-\eta.
\]
Success on later independent starts is used only on an
even answer. The .002 combined acquisition-error budget
is deducted once. All computed continuation floors are
below .75. The [TF39](quadratic_line_radius_strip_singular_grid_cmdeep.md)
charges for the six groups are rounded up to
\(0,\ .000000073,\ .008604727,\ .004302362,\ .002151178,\
.002151178\). The lags are \(22,22,22,21,20,20\).
No distributional assumption relating \(Z\) to \(F\) is
required.

| False-mark cap | Old floor | New floor | Joint adverse prime error at half odds | Largest cap parameter at 5% prime error |
| --- | ---: | ---: | ---: | ---: |
| Fixed | .51043226 | .54716915 | 8.3640% | .0547345 |
| Scaled | .50357329 | .55609595 | 9.0887% | .0592519 |

The first two columns use the original .04 cap parameter
and 5% prime tolerance. Scaled means multiply the cap
parameter by \(T/21090281\), with \(T\) the admitted
count. The third column increases the first-moment
discount and second-factorial-moment inflation equally
at parameter .04. Thresholds are rounded down. They are
model sensitivity limits, not confidence intervals. For
the parameter ranges here, each recursion is increasing
in \(p\) and decreasing in \(f\), and its slope in \(V\)
is \(1-p\pm f\ge0\) before clipping.

## Separating the square cofactors

Use \(H=332192847,\ K=166096422,\ W=1180672,\ d=K-W\)
and \(M=W-75=1180597\). The progression is
\[
 x_j=1+(27+90v)2^{d-1}+j2^{K-a-1},
 \qquad N_j=2^H-x_j^2,\qquad 0\le v<2^M.
\]
At fixed lag, \(x_j=0,\pm1\bmod5\) is independent of
\(v\). Every retained label is a nonresidue modulo five
and is seven modulo eight. A composite ordinary mark
has exactly the form \(Pz^2\), \(P\) prime, \(z>1\)
odd and \(v_P(z)\) even. This follows by factoring
\(\tau(N_j)\) and requiring its two-part to be exactly
two. All prime divisors are active, \(p=\pm1\bmod8\),
since \(H\) is odd and \(2^H=x_j^2\bmod p\). The slope
in \(v\) is invertible at every active prime.

For a positive integer \(z\) supported on active primes
put \(a(z)=2^{\omega(z)}\); put zero otherwise. There
are exactly \(a(z)\) roots modulo \(z^2\). At an active
\(p\mid z\) and a root \(v_0\), the quotient at
\(v=v_0+z^2t\) has derivative \(N'_j(v_0)\) modulo \(p\),
a unit. It therefore has just one root there, and two
at all other active primes. At five, division by \(z^2\)
preserves the nonresidue and introduces no new root.

### A uniform bound for medium divisors

The multiplicative coefficients
\(b(n)=\sum_{rm=n,\ r\ \mathrm{odd}}\chi_8(m)\)
are nonnegative and majorize \(a(n)\). At an active
prime power \(p^e\) they are \(e+1\), at an inert odd
prime power they are zero or one, and at powers of
two with positive exponent they vanish. The partial
sums of \(\chi_8\) have absolute value at most one.
Summing first over \(m\) therefore gives
\(\sum_{n\le x}a(n)\le(x+1)/2\), and partial summation
gives
\[
                 \sum_{n>y}\frac{a(n)}{n^2}
                 \le \frac1y+\frac1{2y^2}.
\]

For \(2^{18}<z\le2^{46}\) use each of its root classes.
The quotient \(N_j/z^2>2^{H-25-92}\) must be prime, so
sieve it on paper through \(Y=2^{589786}\).
Apply the [odd ideal Selberg argument](quadratic_line_radius_strip_singular_grid_cmfinite.md)
directly to the quotient. The complete denominator is
bounded below by
\[
 \frac{.6232\cdot.6931(589786-20)}{2C(z)},\qquad
 C(z)\le\frac4\pi\prod_{p\mid z}(1-1/p)^{-1}<1.861 .
\]
Here remove the inert factors and one split factor
at each \(p\mid z\); the remaining positive powers at
such a prime have combined weight \(1/(p-1)\), exactly
the one-root Selberg weight. At all other active primes
the two-root domination applies. For the bound on \(C\)
the first nine active primes through 79 maximize the
product, since their product times 89 exceeds \(2^{46}\).

There are at most \(2^M/z^2+1\) arguments per class.
Each interval upper sieve has endpoint error at most
\(Y^2(1+\log Y)^2\) in count, using at most the divisor
count for the number of forbidden CRT residues. After
summing over all classes the extra one and the endpoint
errors cost less than \(2^{-930}\) per position, since
there are fewer than \(2^{46}\) classes in total.
Using the tail at \(2^{18}\), the resulting unconditional
bound for this band is **\(5.574\cdot10^{-11}\) per
admitted slot**.

Now put \(U=2^{M-128}\). At a slot the probability that
any \(y^2\mid N_j\) with \(2^{46}<y\le U\) is at most
\[
    2^{-46}+2^{-93}+2^{-128}.
\]
Indeed sum \(a(y)(y^{-2}+2^{-M})\) over this range.
Every \(z>2^{46}\) with prime factors at most
\(U/2^{46}\) has such a divisor \(y\), by multiplying
its prime factors until first exceeding \(2^{46}\).
This bound also covers larger \(z\) containing such a
medium divisor.

Finally if \(q\mid z\) for a prime \(q>2^{165506157}\),
then \(P<2^{M-64}\). For each such core there is at most
one position at this height, by [uniqueness of the
pure power above two](quadratic_line_radius_strip_singular_grid_order.md).
Specifically \(P=7\bmod8\), so the ideals above two
split in the maximal order of \(\mathbb Q(\sqrt{-P})\).
The element \((x_j+z\sqrt{-P})/2\) has odd trace and
norm \(2^{H-2}\), hence generates one pure power.
Conjugation and the two units fix \(|x_j|\). The
argument also covers \(3\mid x_j\). The sign one
modulo four and disjoint starts give at most one
\((v,j)\) per core at this lag. Thus this entire
tail costs below \(2^{-64}\) in expectation per group.

There are two unproved pieces left, the prime count on
\(1<z\le2^{18}\) and the false marks for which some
single prime satisfies
\[
               2^{1180423}<q\le2^{165506157},
                   \qquad q^2\mid N_j.
\]
Only cases outside the other bounds need be charged
in this last range. Bounding it by counting two roots
per prime with one rounding unit per root gives a
vacuous result.

## Sensitivity of the short-cofactor model

The [fixed-square Euler product](quadratic_line_radius_strip_singular_grid_wholeblock.md)
has total weight
\[
 R=\sum_{z>1}\frac{a(z)}{z^2}\prod_{p\mid z}\frac{p-1}{p-2}
 <.06999124405.
\]
All local terms apply to the five-selected starts by
the derivative calculation above. Using the whole sum
to dominate its prefix, consider a **separate hypothesis**
that the small-cofactor mean is at most
\(1.05 T\cdot3.7003R/((H-61)\log2)\), taking the
displayed upper bound for \(R\). The log bound follows
from \(N_j>2^{H-25},\ z^2\le2^{36}\).
This hypothesis concerns the combined short-cofactor
count. The two original moment hypotheses about genuine
primes do not imply it.

| Lag | Admitted | Assumed short upper | Proved medium upper | Remaining in .04 fixed |
| ---: | ---: | ---: | ---: | ---: |
| 22 | 28,471,879 | .03362563 | .00158731 | .00478706 |
| 21 | 14,235,939 | .01681282 | .00079366 | .02239353 |
| 20 | 7,117,969 | .00840641 | .00039683 | .03119676 |

The medium column includes the direct-divisor allowance.
The tiny core tail is charged separately. With the short
upper and the 5% genuine-prime assumptions, the new
continuation bound can absorb **.030539 additional
expected false marks per group** from the unresolved
range and still reach half odds. Alternatively it can
absorb .033168 times \(T/21090281\) per group. If the
unresolved range contributed zero, the short-cofactor
multiple at half odds would be 2.4482. These are
conditional budgets for the remaining error, with no
estimate of the unknown large-square frequency.

## Can changing the lags give a 25-answer plan?

For an optimistic test, allow every lag \(0\) through
22 to decode in \(a+1\) questions after its root with
**zero omission cost**. This includes the proved
gap-five, six-question actions for lags 20–22. Even
the small lags that cannot literally use gap five
receive that allowance. At each remaining budget \(q\)
take the best of stopping, the preceding optimum,
paying \(a+1\) for a default group or paying a further
question to continue at budget \(q-1\) on an even root.
For each lag use the same formula for \(p\) and \(f\).
Larger lags give nonpositive \(p\) in this formula.
At 25 answers this optimistic maximum is **.47348779
fixed or .48777858 scaled**, rounded up. Lag changes
alone therefore do not certify half odds under the
existing .04 charges and 5% prime tolerance by this
recursion. This comparison is confined to the given
post-root capacity and false-mark bound.

For actual 25-answer schedules move the TF36 action of
group two into the first group and use the TF39 action
for the others. The following floors include all the
earlier omission costs. The last two schedules extend
the prime model to additional lags. At 19 and 18 the
endpoint bounds still give \(N_j>2^{H-25}\). Transfer
the lag-20 omission bound by multiplying by the largest
ratio of new to old counts of each bin shape, adding
\(2^{-499}\) for the aggregate finite-start error.
At a fixed shape the normalized root geometry and the
distinguished-prime bound depend only on the gap and
sieve limits.

| Lags | Fixed .04 | Scaled .04 | Short and medium only | Additional fixed exceptional budget |
| --- | ---: | ---: | ---: | ---: |
| 22 22 21 20 20 | .45167038 | .47142184 | .50489808 | .00173503 |
| 22 22 21 20 19 19 | .43289248 | .47419619 | .50739675 | .00224243 |
| 22 22 21 20 19 18 18 | .42741038 | .47483766 | .50797120 | .00210957 |

The last two columns use the 1.05 short-cofactor hypothesis
and the proved medium and tiny-core charges. The first of
these columns sets the unbounded exceptional contribution
to zero. The last gives a sufficient upper bound on that
contribution per group at half odds. For the first schedule
a scaled exceptional cap of \(.00207850T/21090281\)
also suffices. With the original .04 false-mark allowances
this five-group plan would instead need adverse joint
prime error at most .8165% fixed or 2.4472% scaled.
The 25-answer price after the .78913-day sieve,
52.7231–60.9320 proof and replay days and 75 reserve
days is **9.13115–9.45951 T4-days per answer**.
The 26-answer plan allows **8.77995–9.09568**.
Actual parity acquisition remains unpriced.

## Finite checks

Take \(H=2K+3\), \(w=1+8(9+18(u_0+5v))\), and choose
\(0\le u_0<5\) to give \(w=0\bmod5\). On each signed
row the stride is \(2^{K-3}\) and the two endpoints
are \(\pm22\). Every row has 27 admitted slots. Even
at the greatest start the next endpoint lies outside
the positive-label interval. The starts differ by less
than one stride, and the chosen signs are one modulo
four. Across heights equality would require a difference
of odd squares divisible by \(2^{H_{\rm low}}\). One
of the two sum and difference factors has two-part two.
The other would need magnitude at least \(2^{H_{\rm low}-1}\),
above the largest possible sum here.

For \(A_i=3.7001/\log N_i\), compare total primes with
the sum of \(A_i\). For ordered pairs at separation \(h\)
multiply \(A_i A_j\) by
\[
 \prod_{p\le65536,\ p\ {\rm active}}
 \frac{p(p-4+2[p\mid h]+[p\mid2048-h^2])}{(p-2)^2}.
\]
All collisions are in the product. The remaining factors
are at most one and together at least \(1-4/65534\).
For short cofactors, count every actual occurrence of
\(z^2\mid N_i\) for \(1<z\le127\). At each occurrence
the plain contribution is \(3.7001/\log(N_i/z^2)\);
multiply it by \(\prod_{p\mid z}(p-1)/(p-2)\) for the
adjusted column. FLINT factorization and prime checks
supply every label and every marked composite quotient.

| \(K\) | Starts | Primes / mean | Ordered pairs / model | Short actual / plain / adjusted | Larger false |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 18 | 16 | 64 / 60.54 | 248 / 216.11 | 4 / 4.83 / 5.56 | 1 |
| 22 | 256 | 783 / 800.42 | 2324 / 2360.41 | 56 / 54.20 / 62.65 | 4 |
| 26 | 512 | 1329 / 1363.78 | 3162 / 3425.76 | 103 / 91.85 / 106.04 | 7 |
| 28 | 512 | 1189 / 1269.86 | 2510 / 2970.05 | 103 / 85.14 / 98.33 | 8 |
| 32 | 512 | 1116 / 1116.15 | 2318 / 2294.38 | 83 / 72.45 / 83.70 | 1 |
| 34 | 512 | 1046 / 1052.46 | 2034 / 2039.93 | 71 / 66.98 / 77.44 | 2 |

The exact-log mean test fails on the first fresh
window at \(K=28\), a deficit of 6.368%. The original
one-sided expression using \(H\log2\) still passes
there by **less than one prime**, 1,189 versus
1,188.146. All three fresh pair and adjusted short
false-count tests pass. The initial \(K=18\) pair
test fails. The 41,472 fresh positions contain 3,351
primes versus 3,438.47 predicted, 6,862 ordered prime
pairs versus 7,304.36, and 257 short impostors versus
224.57 plain and 259.47 adjusted. The 11 other false
marks are additional. These results reject uniform
5% accuracy of the exact-log diagnostic over all
small heights. They leave the actual large-height
moment assumptions open.

### Replay and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmdebris.py)
runs the target arithmetic with the standard library.
The optional census also uses the earlier small-root table.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmdebris.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmdebris.py --census
~~~

The first calculation, full census and 25-answer
extension used .02, 6.72 and .03 M4 CPU seconds,
total **6.77 CPU seconds**, 6.99 summed wall, peak
RSS 29,687,808 bytes. The 336 pointwise checks
covered both endpoints of the continuation range
and its change of slope. No target powers, GPU,
cloud or fitted predictor. Independent review checked
the inequalities, the medium sieve and core tail, and
reproduced both 26-answer floors and their tolerances
using 44-decimal arithmetic. Cost .04 M4 CPU seconds,
.05 wall, peak RSS 16,498,688 bytes. The FLINT census
has one implementation.
