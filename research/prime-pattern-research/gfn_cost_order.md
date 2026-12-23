# A hard GFN budget for the cheapest surviving powers

## Protocol · December 21, 2026

The [doubled-grid screen](gfn_doubled_screen.md)
funds the largest trailing-zero sum possible
over any n shallow survivors, at maximum length
throughout. But the same model gives moments
of the total number S surviving to 79 bits.
If S exceeds n, the cheapest n can avoid the
S−n most expensive even when every deep survivor
comes from the expensive end of the original
list. Seek a bound valid under arbitrary
dependence and arbitrary correlations of cost
with deep survival, using only these aggregate
moments. Retain the rate floor conditional on
the chosen list, now sorted by job cost.

* Reuse the verified 6,413,294 shallow inputs,
  charges and proof, incident and verification
  assumptions. Put a job in price increments
  of \(u=L(t_{\rm plain}-t_{\rm mixed})/64\)
  seconds relative to the original zero-valuation
  price. Round the cost upward, using actual
  bit length and dyadic valuation. Verify
  every logarithm boundary with directed
  rounding. Count equal-cost jobs by D in
  ascending order. Compare aggregate valuation
  counts with the previous census and get a
  second histogram or independent boundary
  check. No training or new primality labels.
* Compare maximum prices, exact worst selection
  over rounded costs, and a hard budget for the
  n cheapest of the most expensive floor(m)
  candidates, m the assumed lower mean. Also
  price the new rule on valuations alone.
  Sort the surviving candidates before testing,
  stop at n or budget exhaustion. Keep a separate
  retry pool for n, all 39 replay pairs, lookup
  and sampling debits, the first-prime miss
  debit, the upper scaled-density screen and
  both execution allowances. Add one hour to
  prepare the new order in each plan using it.
* Bound the expected number of unfilled slots
  by price levels and one-sided moment bounds.
  Break the unsafe version which always assumes
  S at least floor(m). Check all small subsets
  and adjacent trial counts. Verify incident
  pressure at each charged upper quota. Compare
  with 110,691.45 nominal and 111,795.64 stressed
  at the same score floor. Require at least 100
  projected T4-years of further savings under
  both laws. Report how much comes from price
  rounding and length, and how much from selection.
  Hold all device rates conditional.

### Joint bound before pricing

A concurrent [prefix study](gfn_valuation_order.md)
uses moments for each cheap prefix. Here use
only the aggregate moments for S. An independent
audit suggested one quadratic for both kinds
of lost slots. Use an integer pivot a nearest
to \(n+\sqrt{(m-n)^2+Vm}\). Center the initial
budget at \(s_0=\lfloor m\rfloor\) as above,
then add just enough to cover the maximum gap
between the price-level lines including whole-job
rounding and \(Q(s)=(a-s)^2/(4(a-n))\).
Compare the sufficient price with a necessary
one at a survivor count where Q is just below
one. Keep the exact same pivot in both bounds.
Use the previous integer quotas if they clear
the floor, checking the previous integer on
the same score formula. No new pilot or
assumption about supply in a price prefix.

### Discrete follow-up

The sufficient joint bound came within .015
T4-years of the compulsory-count price on
the two joint menus. Check the exact minimum
budget for this particular pointwise quadratic
by visiting one endpoint per allowed integer
shortfall. Verify against exhaustive subset
prices on all small cases. Keep the distinction
between this minimization and the best possible
strategy knowing only two population moments.

## Prices and inventory

At the [conditional rates](gfn_suffix_stream.md)
the joint order saves **253.33 projected T4-years**
nominally and 219.79 under stress. It requires
the conditional prime probability floor on
the new order. The guarantee works for arbitrary
survivor identities given the total count.

| At the 79-bit cutoff | Nominal T4-years | Stressed T4-years |
| --- | ---: | ---: |
| Maximum length and worst valuation | 110,691.45 | 111,795.64 |
| Worst n rounded joint prices | 110,561.05 | 111,663.63 |
| Ordered by valuation only | 110,568.49 | 111,709.65 |
| **Ordered by joint cost** | **110,438.11** | **111,575.85** |

At the original quotas this gives .228865%
or 1.002294× nominally and .196597% or
1.001970× under stress. Charging actual
lengths rounded upward removes 130.40 and
132.01 years from the old bound. Allowing
selection among deep survivors removes another
122.94 and 87.78. Each revised line charges
an hour for ordering. A separate
[prefix study](gfn_valuation_order.md)
uses additional moments of survivor counts
at each price threshold. Its lower price
is conditional on those assumptions. The
two savings use the same opportunities.

Write \(r,s\) for the mixed and plain seconds
per step. Put \(u=L(s-r)/64=23.55829104\)
seconds rounded for display, and P the earlier
maximum-length price with \(v_2(D)=0\). For
each [shallow survivor](gfn_doubled_order.py)
let H be the bit length of N and
\(H_*=333192839\). Charge
\[
 P+u\left(64v_2(D)-
 \left\lfloor\frac{r(H_*-H)}{u}\right\rfloor\right).
\]
A shorter total exponent removes mixed steps
and extra trailing zeros exchange mixed for
plain. Keep the full check and terminal charges.
Division by W receives no price credit.
Rounding adds less than 1.24 nominal or 1.26
stressed years across all jobs.

For discount j the highest allowed H is
\(H_*-\lceil ju/r\rceil\). The [driver](gfn_cost_order.py)
proposes each last D with a floating exponential,
then verifies the two adjacent bit lengths
with both directed MPFR roundings. This uses
the earlier packed width at \(D^2\), shift 16.
All 249 boundaries agreed with independent
96-bit outward integer squarings. Independent
generation from the two axes and all 24
shallow strikes matched the sorted census
and both digests. The 6,413,294 prices span
1,508 occupied bins from −249 to 1,752, signed
sum −13,037,597. SHA-256 of signed bins by
ascending D as little-endian int16, followed
by contiguous counts as little-endian int64

~~~text
b5d3f429e67a9529757bced0fbf2c4b756d2cbef2586eeae95d36dd47164e351
5468d8e2fce194f73395ece639af463ba2aa2095831b995bf5ef2d23f82a3ee2
~~~

## One bound for shortage and the hard budget

Take n slots at most. At the end of screening
take the cheapest available jobs in price
order, breaking ties by D. Stop when the next
initial charge would exceed budget or all n
are filled. Charge retries and replays in their
own pools. For S survivors call the number
of unfilled slots Z. Assume only
\(\mu=E[S]\ge m=\alpha\,6413294\cdot32/79\)
and \({\rm Var}(S)\le V\mu\) for supply.
The nominal \((\alpha,V)\) are (.90,100)
and the stress pair (.80,200). Retain the
separate conditional hazard and execution
assumptions from the prior plan.

Choose integer a nearest
\(n+\sqrt{(m-n)^2+Vm}\). Enforce pointwise
for every set of s survivors
\[
 Z\le Q(s)=\frac{(a-s)^2}{4(a-n)} .
\]
This is possible because \(Q(s)-(n-s)=
(s-(2n-a))^2/(4(a-n))\) and \(Q(s)\ge0\).
At \(s=a\) all n slots must fit, so they
also fit for every larger s by dropping
excess survivors. For \(U=mS/\mu\le S\)
the loss when \(S<a\) satisfies \(Z\le Q(S)
\le Q(U)\). When \(S\ge a\), Z is zero.
This step avoids substituting a mere lower
mean into a quadratic increasing to the
right of a. Hence
\[
 E[Z]\le \frac{(a-m)^2+Vm}{4(a-n)}.
\]
The same chord argument as in the
[original quota](gfn_rectangle.md#matched-cost-results)
gives success at least
\((1-(1-p)^n)(1-E[Z]/n)\) before debits.
Here p must bound the conditional chance
on every selected test after prior misses
and observation of the list and order.

Let F be the minimum price and let \(C_j\)
count shallow jobs costing at least \(F+ju\)
for positive j. They decrease with j. The
worst cost of the cheapest k out of s, with
\(s\ge k\), is exactly
\[
 T(k,s)=kF+u\sum_j\min(k,(C_j+k-s)_+).
\]
Indeed at most \(C_j\) of the s can reach
that price and we can drop the \(s-k\) most
expensive. The s most expensive shallow jobs
attain the bound at every level at once.
For \(s<n\), padding the selected s with
\(n-s\) maximum-price placeholders gives
the corresponding upper bound \(T(n,s)\).

### A sufficient price by completing the square

Use \(s_0=\lfloor m\rfloor\). Starting from
\(T(n,s_0)\), the extra padded charge is at
most \(u\sum_j(t_j-s)_+\) for \(C_j<s_0\),
where \(t_j=\min(s_0,C_j+n)\). All higher
levels with \(C_j\ge s_0\) are already fully
funded. The positive-part sum is the maximum
of the prefix lines \(R_i-is\) for
\(R_i=\sum_{j=1}^i t_j\) on these retained
levels, including the empty prefix. For each
nonempty line the largest value of
\(F+u(R_i-is)-FQ(s)\) over real s equals
\[
 F+u(R_i-ia)+\frac{(ui)^2(a-n)}{F}.
\]
Add the maximum of zero and these peaks to
the starting budget. Whenever the padded
cost exceeds it, deleting the most expensive
jobs releases at least F apiece. The first
F in the formula covers rounding up the
number deleted. Taking the maximum with
\(n-s\) also removes every placeholder and
stays within Q. Thus both causes of loss
share one bound even under full dependence.

### Exact discrete price for this quadratic

For an allowed shortfall \(k=\lfloor Q(s)\rfloor<n\)
we need \(n-k\) jobs. The smallest possible
integer s in that level is
\[
 s_k=\max(0,a-\lfloor\sqrt{4(a-n)(k+1)-1}\rfloor).
\]
Skip an absent level or a count beyond the
population. Since \(T(n-k,s)\) decreases
with s, keeping the maximum of \(T(n-k,s_k)\)
is necessary and sufficient. Stop when
\(T(n,n)-kF\) can no longer beat the running
maximum, since even the most expensive
\(n-k\) cost at most that much. Stored prefix
sums of the level counts permit binary searches
for the top s and top \(s-n+k\) totals.

All 13,824 small subset controls satisfied the
analytic allowance, and the discrete minimum
equaled direct exhaustive pricing in every
menu and quota. Charging only \(T(n,s_0)\)
failed the pointwise requirement 2,013 times.
In the physical cases even \(k=0\) demands
more than this central charge. **One missed
slot** is the binding level in all four
unequal-rate plans. An independent search
over the possible levels matched the budgets.
The analytic joint supplements were .184110
and .124196 years. The exact calculation
removes .0006904 and .0006187 years from them.
This optimum is specific to the chosen pivot,
rounded menu, quota and pointwise requirement.

## Prices, scores and limitations

| Quantity | Nominal | Stressed |
| --- | ---: | ---: |
| n | 1,660,976 | 1,678,004 |
| Floor of lower mean | 2,338,010 | 2,078,231 |
| Pivot a | 2,338,184 | 2,078,751 |
| Smallest s forcing n | 2,336,539 | 2,077,485 |
| Binding s for n−1 | 2,335,857 | 2,076,961 |
| Initial budget, seconds rounded up | 3,356,200,081,370 | 3,391,708,273,393 |
| Expected shortfall upper | 86.321719 | 259.462815 |
| Net score one fewer | .5000873682081 | .5000875331533 |
| Net score at n | .5000875775814 | .5000877402646 |
| Retry cap | 3,304,545 | 3,338,383 |
| Incident risk upper | .000212315 | .000256321 |

Keep the full screening price of 2,727.500696
years, 39 extra independent replay pairs, both
execution debits, lookup and sampling debits,
the first-prime side-test allowance and all
[proof and replay costs](gfn_doubled_order.md).
No enrichment credit enters the selection.
A deep shortage or adverse identities at a given
count are covered by the bound. Lower conditional
prime rates on the new order would require a
separate price. No new candidate was labeled.

The [phase evidence](gfn_suffix_stream.md)
motivated a sensitivity setting both primary
rates to the mixed price and sorting by length
alone. The nominal comparison is 109,696.33
versus 109,613.85 years, saving 82.48 years
or .07519%. Under stress 110,791.58 falls to
110,721.45, saving 70.12 or .06329%. These
gains miss the 100-year target. The aggregate
selection result depends on the phase gap,
and both overall prices still need device
rates and deep population validation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cost_order.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_doubled_order.py
~~~

The local replays including the deep pilot
regression took 6.51 CPU / 6.72 wall seconds
on one low-priority M4 core, peak RSS
340,852,736 bytes. Independent census and
boundary checks took .73 CPU seconds. The
other audit used 1.20 CPU seconds for census
and numeric controls plus .652 for preliminary
estimates and exhaustive checks. No accelerator
or cloud use.
