# Pricing the active family and bounding further quota gains

## Protocol · December 22, 2026

The [current 42-bit policy](gfn_discovery_prefix42.md) charges
two execution allowances although every primary is a generalized
Fermat test. The [original convention](gfn_bases.md) assigned one
.0020021 allowance per active family. Earlier work deliberately
[retained the second allowance](gfn_prefix_recovery.md#the-event-and-its-budget)
for comparisons. Keep that conservative reference for hardware
decisions. Measure the impact of using the original per-family rule
on the latest schedule. The residual risk for a single active family
has to cover the entire heterogeneous execution, including verification.

An independent preliminary calculation predicts 9,148 fewer nominal
primaries and a budget between 95,208.59 and 95,209.42 T4-years when
trimming the existing ranks. Verify all three density-specific
targets before rounding, every first crossing and both exact price
sums under the same rank limits. Retain the prefix sampling bill,
fixed proof and replay charges, retry controls and both price
stresses. Check the yield loss that would erase this adjustment.
Use only the established census through 42 bits.

Then bound the benefit of simultaneously changing quota, order,
screen depth and retry capacity. Use the 42-bit cost keys and the
existing mixed and plain step credits. Relax the ordering all the
way to the cheapest distinct primaries on the entire panel. Compare
a continuous window price from the early endpoint through the
maximum supported depth with the present depth. Keep the current
41-slot incident scoring law, exposure calibration, per-window
charges and proof and verification fees. Do this under **each**
execution allowance. Check the minimization independently and
compare the bounds with the feasible plans. This test addresses
the cost of further scheduling work under a given model.

## Result for the funded search

Even granting the cheapest distinct primaries on the entire
42-bit panel, the nominal allowance can fall by **at most 39.332
T4-years (0.0411%)** through the four scheduling choices above,
under the fixed price and score rules. At unchanged depth the
upper limit is 29.210 years. Changing the treatment of the unused
family has a larger effect than any such tuning.

At 322,930,246,719 windows, one execution allowance gives a
**conditional** 95,209.050010 T4-years. This is 541.435428 years
(0.565465%, 1.005687×) below the two-allowance comparison. The
reduction comes entirely from changing the risk model. The
measured step price and proof requirements are the same. At the
original number of jobs, a 0.574964% relative reduction in the
assumed prime frequency would use the entire gain in score.

| Relative yield | Prior target | New primaries | Retry grants | Score one job earlier | New score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .500088989126348 | 1,581,921 | 3,151,258 | .500088836660251 | .500089055950267 |
| .99 | .500088975406221 | 1,597,901 | 3,183,014 | .500088962742317 | .500089179837938 |
| .95 | .500246837910491 | 1,665,942 | 3,318,228 | .500246717223484 | .500246925471443 |

| Relative yield | Two allowances | One allowance | One, screen +25% | One, powers +5% | One, both stresses |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 95,750.485438 | 95,209.050010 | 95,554.930038 | 99,728.648453 | 100,074.528481 |
| .99 | 96,701.898831 | 96,154.961455 | 96,500.841483 | 100,720.247967 | 101,066.127995 |
| .95 | 100,753.859369 | 100,183.566063 | 100,529.446091 | 104,943.438236 | 105,289.318264 |

The old fixed deduction is
\(2(.0020021)-.001+.0000100203=.0030142203\). The .001 was
already replaced by explicit incident and retry calculations.
One active family gives .0010121203. Both plans still include
the separate dependence term \(3/(2^{22}W-1)\). For each deduction
D and target t begin at the first integer satisfying
\(1-(1-p)^n\ge t+D\). All smaller counts fail even with full
supply and no incidents. Test every integer from there to the
first passing score with its own retry budget. The nominal lower
counts were 1,591,035 and 1,581,887. The full check adds 34 in
each case.

For the active-family sensitivity trim the old schedule from the
end. The nominal final block has 81,921 slots at the same rank
3,418,894. At .99, remove the entire 7,141-slot tail and trim the
preceding block to 97,901 at rank 3,437,500. At .95 keep 65,942
in the last block at 3,594,948. Each rank still has the required
50,000 expected spare positions using .48. The forward disjoint
sums and reverse capacity sums agree. For example the nominal
repeated and distinct totals are
2935266826750659393484941 and 2885039039151446312742093.
The distinct sum is essential when charging the integration branch.

## Bound on all four scheduling choices

Consider the existing funded tariff with all n primary slots
reserved, distinct candidates from the fixed 3,603,715-cell
inventory and full common charges. Permit any order and any
positive primary and retry caps under the same 41-slot incident
certificate. Allow real W in \([2^{26},5\cdot2^{36}-1]\) and
give every job the maximum benefit of all W windows. Keep the
fixed calibration \(p=\rho c b,\ b=44+\log_2 W\), with c bounded
above by \(5.345470278820122\cdot10^{-9}\). The price covers
the whole paid list even if discovery ends a run early.

Let the sorted integer price keys be \(x_i\) and
\(Q(n)=\sum_{i\le n} x_i\). A reservation of n distinct jobs costs
at least \(Q(n)\) in the variable part of its power bill. For a
feasible reference count m use

\[
Q(n)\ge Q(m)+(n-m)x_m.
\]

For \(n>m\), each additional term is at least \(x_m\). For
\(n<m\), each removed term is at most \(x_m\). This also handles
ties. Use the signed intercept exactly, add the per-job origin
and subtract the common K discount. Since the final charge is
the larger of the pilot and integration bills, the integration
charge alone is a lower bound. It is affine after substitution.
Relax the batch count to \((W-2^{26})/64\), including setup at
.353919623 seconds per batch. This leaves a lower price
\(a+hn+rg+w(W-2^{26})\) with positive job, retry and window
coefficients h, r and w, and g funded retry grants.

Use the [incident argument](gfn_discovery_depth_floor.md#why-every-supported-quota-must-pay-for-a-long-prefix).
For \(\lambda=.00622298(1.00000002)\), write
\(u=1-\exp(-\lambda)\) and
\(F=318\lambda^3\sum_{i=0}^7u^i/6\).
If j is the largest prefix with positive score weight, its retry
bound requires \(g-286>(318j+g)u\). The total weight is at most
\(1-F\). No prefix contributes a probability higher than
\(1-(1-p)^j\) on this calibration, including the alternative suffix
formula. Dropping the positive dependence deduction and applying
\(-\log(1-p)\le p/(1-p)\) yields

\[
 H=-\log(1-(t+D)/(1-F)),\qquad
 n\ge j\ge H(1/(\rho c b)-1),\quad
 g\ge (318uj+286)/(1-u).
\]

The resulting lower price is \(C+A/b+w2^{b-44}\) with \(A,w>0\).
The derivative is strictly increasing. If it is negative at the
upper endpoint, use that endpoint. Otherwise bracket its zero
and evaluate a supporting line across the bracket. The nominal
minimum is at the upper endpoint 82.321928 bits. When late timed
work costs 25% more, the nominal two-allowance minimum is interior
at 82.122595 bits. Neither relaxed optimizer needs to be feasible.

| Yield | Allowances | Normal floor | Max saving | Max at present depth | Max under both stresses |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 95,711.154 | 39.332 | 29.210 | 31.435 |
| 1 | 1 | 95,170.677 | 38.373 | 28.839 | 31.379 |
| .99 | 2 | 96,660.667 | 41.232 | 30.076 | 31.895 |
| .99 | 1 | 96,114.729 | 40.233 | 29.671 | 31.707 |
| .95 | 2 | 100,703.626 | 50.233 | 34.676 | 36.681 |
| .95 | 1 | 100,134.513 | 49.053 | 34.115 | 35.918 |

Floors round down and saving limits round up in T4-years.
Even the largest of all 24 gaps, including each stress alone,
is below 57.088 years. The scope ends at the existing risk
certificate, supported depths, price schedule and prime model.
Faster tests, cheaper screens, different prime information and
different verification policies can change the bound.

## Verification

Run [the calculation](gfn_discovery_family42.py) with the
[offline prefix](gfn_discovery_prefix42.md#reproduction).
The support check covered 6,720 small cases. The 256-bit interval
calculation rounds coefficients downward. A second calculation
used the [expanded seconds formula](gfn_discovery_group_audit.py)
and Newton iteration on window counts. All 24 minima agreed to
within \(10^{-11}\) years. The six feasible budgets at each of
four prices agreed to within \(10^{-44}\) years. A preliminary
toy check exposed insufficient coefficient precision for comparing
the depths to \(10^{-20}\) bits. Changing the downward rounding
unit from \(10^{-24}\) to \(10^{-34}\) resolved that test.

The first census and price pass used 11.60 M4 CPU seconds and
the final one 11.55, peak 363,429,888 bytes on a single
low-priority thread. No accelerator use for this calculation.
The new estimates depend on the assumed conditional prime
frequency, survival, sustained prices and fault process. Retain
95,750.485438 T4-years as the hardware comparison budget.
