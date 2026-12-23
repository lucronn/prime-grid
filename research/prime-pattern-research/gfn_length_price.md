# Pricing the longest eligible generalized Fermat jobs

## Question · December 21, 2026

How much can the mixed plan's upper cost fall when each power pays
for the actual length of its exponent? Fix the two-term prices for
both witnesses, the 65/70-bit screening stages, the original admission
menu, the 35,840 Mersenne jobs, and the conditional score floor
.500087571737. Require a bound valid for every outcome of the deeper
screens. Retain the absolute charges for setup, checking, every
possible witness-five correction bit, 3,848,014 worst-case retries,
proof and independent replay. [Matched comparison](gfn_compact.md#matched-portfolio-with-two-term-on-both-witnesses)

## Result

Charging the actual prefix lengths removes **82.802915 projected
T4-years** of overprovision from each upper bound. The same inputs
are admitted in the same order. No new prime probability or device
speedup enters the calculation.

| Seven checks | Maximum-length pricing | Length bound | Saved | Ratio |
| --- | ---: | ---: | ---: | ---: |
| One code | 129,371.647142 | 129,288.844227 | .064004% | 1.000640× |
| Two codes | 128,965.149159 | 128,882.346245 | .064206% | 1.000642× |

The step counts are exact. The prices still extrapolate short T4
trials. Physical survivor counts at depth 70, incident rates and
conditional prime rates remain unmeasured. The one-code checker has
a short device comparison. The two-code checker has CPU controls.
[Checking costs](gfn_coded_live.md#checking-bounds-in-seconds)

## Bound over the admitted lists

With \(L=2^{22}\), a job reads \(m(D)=\lfloor L\log_2D\rfloor\)
mixed bits of \(D^L\) after its leading one and then executes
\(53L-1=222,298,111\) plain squares. The earlier charge for every
mixed prefix was \(M=110,894,726\) steps. For each witness the price
increases with D. Therefore for a given number of admitted jobs the
sum over the longest eligible prefixes bounds the price of any
subset. Use the original 4,025,755 shallow survivors and **only
the first 583,608** shallow additions in increasing D. The latter
list ends at D = 82,162,071.

Let \(q,s\) count admitted jobs using three and five. Put
\(n=1,838,566,\ l=177,253\). The admission prices F and G are
2,206,533.442829 and 2,298,974.896701 seconds. Their full-precision
values give \(q+s\le n\) and \(Fq+Gs\le nF+l(G-F)\).
Write \(a_{\min},a_{\max}\) and \(b_{\min},b_{\max}\) for the
cheapest and most costly complete jobs in each class, allowing
the earlier maximum-length price as an upper bound. Both checkers
satisfy

\[
 b_{\min}>a_{\max},\qquad G a_{\min}>F b_{\max}.
\]

For \(s<l\), replacing one job using three with one using five
raises the bound, since \(q=n-s\) fits. For \(s>l\), the budget
forces at least \((s-l)G/F\) fewer jobs using three than at
\((n-l,l)\). Their cost exceeds the largest possible addition
from the extra jobs using five. Thus the maximum of the length
bound occurs at \((1,661,313,177,253)\) even after allowing
different lengths. This argument uses neither independence of
counts nor uniform survival within a class.
[Admission proof](gfn_witness_budget.md#shortage-proof)

| Witness | Smallest D among longest jobs | Mixed steps charged | Steps removed | Saved T4-years |
| --- | ---: | ---: | ---: | ---: |
| Three | 85,279,769 | 183,907,980,923,717 | 322,869,011,521 | 60.238904 |
| Five | 80,636,427 | 19,536,820,267,166 | 119,602,600,512 | 22.564010 |

The mixed phase prices are 5.887821911978 and 5.953599774383
ms per step respectively. The 5,563.794516 fixed years use
11,947,763,616,828 Mersenne squares in the selected prefix.
[Independent prefix count](gfn_joint_quota.md)

## Arithmetic checks

The [replay](gfn_length_price.py) enumerates the \(L\) roots
of \(X^L=-1\) at each of the 44 admissible primes below \(2^{32}\).
For \(w^L=-1\), the roots for D are \(2^{-53}w(w^2)^i\).
Splitting \(i=2048j+k\) gives two tables of 2,048 entries. Their
products fit unsigned 64-bit words. Every prime exceeds the upper
D limit, so each residue supplies at most one D. Descending primes
leave the smallest rejecting index at every position. The hash of
all 6,931,042 first marks matches the archived direct screen, as
do the class counts and the sum of original D values.
[Direct census](gfn_universal_witness.md)

For \(D=t+h\), with t a multiple of 4,096 and \(0\le h<4096\),
put \(c=L/\ln 2\). The first three terms

\[
 c\ln t+(c/t)h-\frac{c}{2t^2}h^2
\]

underestimate \(m(D)\) before flooring by at most
\(c(h/t)^3/3<3.02\cdot10^{-7}\) bits. The calculation uses
45-digit Decimal arithmetic with correctly rounded logarithms.
All scaled coefficients are below \(1.2\cdot10^{18}\), so the
\(10^{-16}\) guard in scaled units exceeds the rounding error.
Round the constant and linear coefficients down in units of
\(10^{-10}\), the quadratic magnitude up in units of \(10^{-18}\),
and its contribution up to units of \(10^{-10}\). Including the
guard, the combined bracket width is below

\[
 3.02\cdot10^{-7}+(2\cdot4096+1)10^{-10}
 +2\cdot4095^2\,10^{-18}<1.5\cdot10^{-6}.
\]

The largest scaled sum is below \(1.2\cdot10^{18}\) and the
quadratic numerator below \(9\cdot10^{15}\), within signed 64-bit
range. Five brackets straddled an integer. Resolve these by
outward-rounded integer squaring, requiring both endpoints to have
the same bit length. The same independent method agreed on 65
evenly spaced samples in each list. The complete mixed-step sums
were 444,477,478,371,848 and 64,247,994,108,010.

## Ordering and a separate admission sensitivity

The longest inputs could be the only deep survivors at the
maximizing counts. Reordering those lists alone cannot improve
the bound using only shallow eligibility. Even the optimistic
shortest subsets at these counts would remove just 273.523852
years from maximum-length pricing.

As a separate sensitivity, change the admission prices to the
maximum-length job prices including checks, \(a,b\), with retries
still pooled. Keep all other quotas fixed and assume the same
conditional rate on this revised list. Let \(r=1-a/b\) and
\(m_0=.90\cdot32\cdot4,025,755/70\). The original upper price
loss \(z=378.858288\) jobs is maintained by rounding up

\[
 n-m_0+1/r+\frac{100r m_0}{4z}-z/r .
\]

This inverts the earlier shortage bound. The adjacent smaller
premium counts fail that bound. One code requires 159,851 premiums,
saving 18.405939 years. Two codes require 160,919, saving 17.971071.
These are separate comparisons at maximum length. Combining either
with length pricing would require maximizing over its revised menu.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_length_price.py
~~~

One low-priority M4 run used 1.23 CPU seconds and 1.36 wall
seconds with 156,090,368 bytes peak RSS. The function
`exposure()` accepts updated Decimal rates in seconds per step and
checks both price inequalities before using the same maximizing
composition.
