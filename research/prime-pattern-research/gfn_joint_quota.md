# Joint quota bounds for the capped GFN search

## Protocol · December 21, 2026

The [capped schedule](gfn_screen_cap.md) holds the
generalized Fermat quota at the uncapped optimum
and adds 320,000 inputs. Test whether changing
both quotas, the shallow supply and both screen
budgets jointly can save at least .4% against
139,617.695598 projected T4-years. Use exactly
the same chord probability floor .500087571661
and both .0020021 execution debits. Include the
original class and every prefix of the [measured
base-five survivors](gfn_universal_witness.md).
These comparisons concern this model and the
same charged work. They do not lower-bound the
time of an unknown future shortcut.

* Keep the conditional 9M prefix credit and
  cost order. Permit every prefix length from
  zero to 727,173. Include integer final depth b
  from 61 to 72 and intermediate depth j from
  61 through b. Permit every physically meaningful
  GFN quota and every cap, including n greater
  than the mean bound and K below the upper mean.
  Use the uncapped accounting at K=C. Keep the
  60 s shallow rebuild and the sealed T4 prices,
  10% GFN overhead, fixed fees, 41 original wide
  paths, 82 generic powers plus one extra second
  per GFN primary when using the extension and
  100 winning years. Reserve the full final CPU
  drain whenever Mersenne work is used.
* Derive an analytic lower relaxation using the
  tangent of the allowable expected shortage
  and both moment penalties. Check independently
  against small feasible count laws and integer
  examples. Use the relaxation to rule out or
  retain a .4% improvement on the matching basis.
  Record a feasible integer schedule and the gap.
  No extension of the old convex quota optimizer
  past its proved range is assumed.
* Evaluate the separate GFN-only case with the
  [single-family execution debit](gfn_rank_budget.md)
  and with both debits held fixed. Removing the
  unused family may reduce an assumed risk allowance.
  Identify how much of the change comes from this
  choice. Stress the GFN-only calendar with lower
  supply .80, upper 1.10, dispersion 200 and rate
  .99, and double the incremental screening price.
  Confirm every reported feasible score and cost
  by high-precision replay. Vary the base-five
  price on the same candidate list. Retain the
  physical supply, replay and screening caveats.
* Independently check the agent's proposed 65/70
  plans at (C, n, K, Mersenne count) equal to
  (4616454, 1838496, 2465517, 35321) with both
  debits and (4677355, 1865895, 2496465, 0) with
  one. The agent supplied these before this driver
  was written. Search independently for feasible
  alternatives by eliminating the intermediate cap
  in closed form, then checking the rounded inputs.
  No device, new sieve or cloud work.

## Joint cost floor at the previous square prices

Keeping both execution debits, the best mixed
example costs **139,463.07 T4-years**, down
.11075% or 1.001109× from 139,617.70. The
analytic relaxation evaluates to 139,462.75
years at the cheaper of the two branches. Even
allowing a full year of numerical slack, quota
changes within this model cannot save .4%.
These comparisons hold the previous primary
price fixed. The [new square timings](gfn_tail.md)
give different prices for different witnesses
and require a separate calculation.

### Removing the old quota restriction

Write \(C\) for shallow supply, \(n\) for the
GFN reservation, \(K\) for the intermediate cap
and k for the Mersenne prefix. Set
\(\alpha=.90\cdot32/b,\ \beta=1.05\cdot32/j\),
\(m=\alpha C,\ u=\beta C,\ V=100,\ a=V/4\).
Let \(h=-\log(1-p_b)\), and let \(Q\) be the
minimum unpenalized GFN exposure at prefix k,
\[
 Q=\frac{-\log(1-\text{floor}-\text{debits})
       -[-\log(.7634)]H_k/H_*}{h}.
\]
The numerator is positive even at the full
Mersenne prefix. For a single family take k
equal to zero. Adjust the rates and supplies
as in the [stress model](gfn_screen_cap.md).

Let x and y be the two positive-part bounds on
final shortage and intermediate overflow. The
[existing chord](gfn_screen_cap.md#capping-a-nested-list)
requires
\[
 x+y\le B(n)=n-\frac{n(1-e^{-hQ})}{1-e^{-hn}} .
\]
For \(z>0\), the second derivative of
\(z/(1-e^{-z})\) has sign
\(z-2+(z+2)e^{-z}\). This expression vanishes
at zero and has positive derivative
\(1-(z+1)e^{-z}\). Thus B is concave, with
\(B(Q)=0\) and \(B'(Q)=hQ/(e^{hQ}-1)\).
The tangent gives
\[
 n\ge Q+\rho(x+y),\qquad
 \rho=(e^{hQ}-1)/(hQ)>1 .
\]
There is no condition on \(mh\) here. The earlier
condition \(mh<\log2\) was used to justify the
old optimization search. The chord holds beyond it.

The moment formulas invert exactly, even if
a gap is negative,
\[
 m=n-x+am/x,\qquad K=u-y+au/y .
\]
In particular \(m\ge Q\). With no truncation
use \(y=0\) and bill all C at the final depth.
Write \(P_j,P_b\) for the [screen prices](gfn_screen.md),
\(d=P_b-P_j,\ \lambda=(P_j+\beta d)/\alpha\),
and f for a GFN primary including its slot charges.
The variable bill is \(fn+\lambda m+d(au/y-y)\).
The last term is zero when uncapped, taking
\(j=b\). For any \(t\ge0\), write
\(\lambda m=(\lambda+t)m-tm\), substitute the
lower bounds for m and n, and use AM–GM on x
and y separately. The bill is at least
\[
 (f+\lambda+t)Q-tm+G(t)\sqrt m ,
\]
\[
 G(t)=\sqrt{V(\lambda+t)[\rho(f+\lambda+t)-\lambda-t]}
      +\sqrt{V[\rho(f+\lambda+t)-d]d\beta/\alpha}.
\]
Both coefficients inside the brackets are
positive. The agent independently derived the
change of variables and the nonnegative t
refinement, then checked the tangent proof.

For \(m\le M=\alpha C_{\max}\), any t satisfying
\(t(\sqrt M+\sqrt Q)\le G(t)\) gives a bound of
\((f+\lambda)Q+G(t)\sqrt Q\). This follows by
factoring the difference using \(\sqrt m-\sqrt Q\).
The [driver](gfn_joint_quota.py) handles every
prefix in blocks of 1,024. Use the smallest
\(\rho\) and largest Q on a block when choosing
t, iterating five times from zero and checking
the inequality. Replace \(\sqrt Q\) by its secant
between the two block endpoints. Now the lower
cost is affine in cumulative Mersenne hazard plus
its actual increasing prefix cost. One search
of the sorted price per unit hazard minimizes it
on the whole block, including both endpoints.
Omit only prefixes requiring more than M slots
even at zero loss. The final CPU drain is omitted
in the relaxation and restored in every feasible
mixed schedule.

The lower calculation uses binary64 on the
archived prices. It includes a \(10^{-9}\) outward
allowance on the feasibility cut. The reported
floor is a numerical evaluation of an analytic
bound. For the threshold decision even rounding
down to 139,461 years suffices. The original-only
branch gave 139,932.88. The extension gave
139,462.75 at 65/70. Independent small-case
checks passed 3,171 tangent and price inequalities.

### Feasible witnesses for the cost comparison

To find integer examples, for a fixed n and k
use the entire permitted loss \(y=B(n)-x\).
For \(a<x<B(n)<n-a\),
\(m=x(n-x)/(x-a)\) and \(u=\beta m/\alpha\).
The part to minimize is
\(\lambda m+d[a\beta m/(\alpha y)-y]\).
Here \(m=n-a-x+a(n-a)/(x-a)\) and
\[
 \frac m{B-x}=1+\frac{n-a-B}{B-x}
 +\frac{a(n-a)}{B-a}
 \left(\frac1{x-a}+\frac1{B-x}\right).
\]
This interior objective is convex. Bisect its
derivative for n from \(\lceil Q\rceil+600\)
through \(\lceil Q\rceil+7000\). Try the nearest
integer C and shifts ±4. Recompute x, use the
remaining y, and round \(u-y+au/y\) up, capped
at C. This search constructs examples. The lower
bound does not depend on finding the exact integer
minimum. The original branch fixes C at 4,025,755
and the extension allows up to 5,636,349.

| Plan at depths 65/70 | C | n | K | Mersenne | Net score | Projected years |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Agent mixed | 4,616,454 | 1,838,496 | 2,465,517 | 35,321 | .500087669094 | 139,463.31 |
| Mixed | 4,608,138 | 1,838,019 | 2,459,871 | 35,840 | .500087571680 | 139,463.07 |
| GFN, two debits | 4,704,131 | 1,876,672 | 2,510,602 | 0 | .500087571781 | 139,547.99 |
| GFN, one debit | 4,677,355 | 1,865,895 | 2,496,465 | 0 | .500087571688 | 138,747.57 |

Each score was replayed using 55-digit powers
and a compensated prefix sum. For the second
row \(mh=.70942\). Reducing K by one gives
.500087569133 and reducing n by one gives
.500087389824. The mixed bill in years is
133,899.90 GFN work, 2,663.24 screening,
114.02 fixed and 2,785.91 Mersenne work
including the drain. The extra 582,383 shallow
inputs are available. Adding 8,378.65 seconds
to every possible extension test would erase the
154.62-year saving against the previous price.

The [original risk model](gfn_bases.md) deducts
.0020021 per active family. For GFN alone the
one-debit case saves 870.13 years or .62322%
(1.00627×) against the old mixed example. Of
this change, **800.42 years** is the difference
between the GFN-only budgets under the two
execution allowances, with resized quotas.
Neither case measures the actual execution risk.
The one-debit price comprises 135,930.67 GFN
years, 2,702.88 screening and 114.02 fixed.
It includes both wide reserves, 100 winning years,
a 60 s rebuild and independent confirmation.
The mixed branch also pays for the Mersenne proof
and final CPU replay. With no Mersenne tests the
counterpart drain costs zero. Both branches still
need a verified base-five path and short-run
rates to hold over full powers. One debit permits
42,141.01 s extra per possible added base at the
old mixed price. The one-debit relaxation gave
138,747.31 years. A separate agent check at 65/70
split the m interval and raised the bound at those
depths to 138,747.56.

At combined stress the single-debit plan needs
5,365,430 shallow inputs, 1,885,980 tests and
cap 3,027,724, giving .500087571717 in 140,775.87
years. Doubling the incremental screening price
selects 64/69 with 5,364,252 inputs, 1,913,284 tests
and cap 3,073,436 at .500087571726 in 142,800.57
years. Both fit the measured shallow inventory.
The original-only list cannot reach the GFN-only
target in this relaxation at either debit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_joint_quota.py
~~~

One low-priority M4 invocation used 5.07 CPU
and 5.11 wall seconds, peak RSS 301,744,128 bytes.
No new cloud or GPU work. Next use the two-term
price only for base three and explicitly budget
the number of slower tests actually required.

A second agent independently reconstructed the
11,947,763,616,828 Mersenne squares in the selected
mixed prefix, with cumulative hazard .0144609018702080
of .270157697264870. Its 65-digit replay matched
both selected scores and prices. One fewer Mersenne
job gives .500087376853. Deducting both losses from
the unchanged solo allocation gives .498085471688.
The single-family model requires one execution risk
allowance covering both witness classes and all
recoveries together. This check used 3.07 CPU and
3.10 wall seconds with peak RSS 153,845,760 bytes.
