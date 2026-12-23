# Paying for slower GFN witnesses only when needed

## Protocol · December 21, 2026

The [two-term square](gfn_tail.md) reduces projected
base-three time, while the base-five path lacks
those measurements. The fixed comparison charged
every added shallow survivor at the old price,
even though many never reach a full test.
Try a fixed budget of n fast slots plus the premium
on l slower slots. Test base three first, then
as many base-five jobs as still fit up to n.
Keep all elapsed costs even on early success.

* Use the two validated receipt hashes and the
  same slower-phase rule from the two-term trial.
  Use the old price for five. Both prices include
  10% overhead, 4,624 s and the extra one second
  for the extended list. The fixed reserves and
  two screening charges follow the [joint quota
  model](gfn_joint_quota.md). Take the original
  class first at all stages. Require a new lower
  moment condition on its own final count, using
  the same \(\alpha C_0\) and dispersion as in
  the original model. Allow arbitrary dependence
  with the other counts. Require conditional prime
  rates on this ordered, adaptively sized list.
* Prove a shortage bound accounting for expensive
  jobs, integer rounding and arbitrary count
  dependence. Check by brute force on small
  budgets. Attempt to break it by reversing the
  price order or dropping the rounding term.
  Compare against reserving every possible premium
  on exactly the same shallow cohort and at the same
  GFN and Mersenne quotas. Derive a global lower
  relaxation for this specific cost and score.
* Compare to **135,331.34** years on the capped
  original list with the new rate. Require .4%
  net saving at the same .500087571661 floor with
  both execution debits. Also report the GFN-only
  scenario at one debit and the same scenario
  resized for two. Keep the same independent
  proof path. Withhold timing credit on every
  possible base-five test. Price an hour for the
  shallow rebuild as a sensitivity and show the
  result if absolute retry and verification time
  stays fixed. Include lower supply .80, upper 1.10,
  dispersion 200 and a 1% rate cut under normal
  and doubled incremental screening prices.
* Find feasible plans by eliminating K at fixed
  n, C and l. Use the earlier tangent bound to
  choose trial depths and Mersenne prefixes.
  Check score, cost and adjacent caps by independent
  decimal arithmetic and an agent replay. This is
  offline accounting only. No new GPU or cloud run.

### Retry sensitivity after selecting the schedules

The two-term check envelope assumes a fused
base-three correction. Stress every scheduled
base-five check by paying for a separate generic
wide product on **every** possible correction bit
at spacing 3,276 and nine rows, including retries.
Use the sealed product receipt, the same independent
Poisson sensitivity and .0005 each for excess
incidents and retry exhaustion. Derive a sufficient
common rate across the largest new quota, allowing
the budget to run out of slower slots. Leave the
rest of the execution allowance to cover unresolved
replays, controller and input failures. Reject any
claim that the 10% provision suffices under this
stress if the no-retry cost exceeds it.

## A budget shared between two witnesses

The mixed schedule costs **134,637.07 projected
T4-years** at net score .500087571737. Against
the 135,331.34-year capped original plan it saves
694.27 years, .5130% or 1.00516×. A single GFN
risk allowance across both witnesses gives a
GFN-only projection of **133,921.81 years**.
Keeping two allowances on GFN alone gives
134,722.32 years. These differences depend on
extrapolating short timing blocks and on the
unmeasured supply and risk assumptions below.

### Shortage proof

In seconds let \(F=2206533.44282916\) for three,
\(G=2298974.89670127\) for five,
\(\Delta=G-F\) and \(r=\Delta/G\). The [replay](gfn_witness_budget.py)
recovers the first price from the slower of the
two measured ratios in each phase, also applying
the absolute peak floor. Each price includes
10% and 4,625 seconds. Fund \(nF+l\Delta\) for
at most n tests. The l premiums set a budget.
If there are fewer than n tests, the budget can
pay for more than l slow ones.

Take the [32-bit list](gfn_universal_witness.md)
of \(C_0=4025755\) original survivors followed
by \(E=C-C_0\) of the 1,610,594 five survivors
in increasing D. Use the same priority at each
stage. Write \(S_0,S\) for uncapped counts of
original and total final survivors and \(U,Y\)
for their counts after truncating the intermediate
list of length T at K. Each count loses at most
\(O=(T-K)_+\). Testing all available fast jobs
up to n first maximizes the number that fit by
exchange. For \(U<n\), the number of slow jobs
that fit is the minimum of \(Y-U,n-U\) and
\(\lfloor(nF+l\Delta-UF)/G\rfloor\). Including
\(U\ge n\), the exact number of unfilled jobs is
\[
 D_*=\max\{0,n-Y,\lceil r(n-l-U)\rceil\}
 \le (n-S)_++O+r(n-l-S_0+1/r)_+ .
\]
The first loss uses \(S-Y\le O\). The price
loss uses \(S_0-U\le O,\ r\le1\) and integer
rounding. Taking a maximum charges O once.
If \(l=\min(n,E)\), omit the price loss since
every possible slow slot fits.

Use the [capped model](gfn_screen_cap.md#capping-a-nested-list)
with \(m=\alpha C,\ m_0=\alpha C_0,\ u=\beta C\),
\(\alpha=.90\cdot32/b,\ \beta=1.05\cdot32/j\).
Assume \(E[S_0]\ge m_0\) on the original list,
as well as \(E[S]\ge m,\ E[T]\le u\), with
variance at most V times each actual mean,
\(V=100\). Scale each final count down to its
lower mean and shift T up to u. With
\(A(d,v)=(\sqrt{d^2+v}-d)/2\), set
\[
 x=A(m-n,Vm),\quad y=A(K-u,Vu),\quad
 z=rA(m_0-n+l-1/r,Vm_0).
\]
Use zero for y at \(K=C\) or for z at full
premium coverage. Then \(E[D_*]\le x+y+z\)
without any independence among the counts.
Use this sum in the earlier chord for the
miss probability. The conditional prime rate
\(1.781072417990198b/333192839\) must hold after
observing the counts, priority order, chosen
list and earlier misses. The Mersenne prefix
credit must hold after a miss on this GFN list.

All 228,096 small allocations gave the exact
optimum and respected the bound. Reversing
the order lost slots in 19,233 cases. Omitting
rounding failed in 2,320. The independent agent
checked 285,120 more configurations. For F = 4,
G = 5 and zero premiums, two original jobs fit
budget 8 but taking one slow job first prevents
the second test. With only one slow job and a
budget of 4, the true deficit is one and the
unrounded bound is .2.

### Numerical floor and feasible schedules

In the [joint quota relaxation](gfn_joint_quota.md),
price every extended slot at G then allow credit
\[
 \Delta(n-l)\le\Delta(m_0+x)+Gz.
\]
For partial coverage use \(z\ge r(n-l-m_0)+1\).
At \(l=E<n\), use \(n-E-m_0=n-m-(1-\alpha)E\le x\).
At \(l=n\) the credit vanishes. Substitute
\(n\ge Q+\rho(x+y+z)\) as before. Subtract
\(\Delta m_0\) from the constant and \(\Delta\)
from the x coefficient and drop the nonnegative
z coefficient \(\rho(G+\lambda+t)-G\). The
original-only branch takes price \(F-1\).
For the mixed allowance the numerical floors
are 135,074.84 original and 134,608.55 extended.
For GFN alone the extended floors are 134,693.53
with two debits and 133,893.11 with one. These
are specific to the chord score, moments, prices
and candidate sets in this comparison.

For feasible examples use the depth and prefix
from the extended relaxation. With \(a=V/4\),
invert the three interior prices at \(x+y+z=B(n)\),
\[
 m=x(n-x)/(x-a),\quad K=u-y+au/y,\quad
 l=n-m_0+(1-z)/r+ar m_0/z .
\]
The driver iterates the stationary equations to
center an integer search, varying n by up to 35,
C and l by 0, ±40, ±250 and ±1,200, and rounding
the required K up. Recompute both adjacent caps
at 55-digit precision. These are feasible points.
The independent 75-digit audit also found l minimal
at the reported nominal mixed and single-debit caps.

| Plan at j/b = 65/70 | C | n | K | l | Mersenne | Net score | Projected years |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed | 4,609,363 | 1,838,566 | 2,460,444 | 177,253 | 35,840 | .500087571737 | 134,637.07 |
| GFN, two debits | 4,705,467 | 1,877,215 | 2,511,276 | 216,076 | 0 | .500087571852 | 134,722.32 |
| GFN, one debit | 4,678,695 | 1,866,438 | 2,497,185 | 205,252 | 0 | .500087571746 | 133,921.81 |

One fewer intermediate slot gives .500087569185,
.500087569302 and .500087569190. The mixed losses
x, y, z are 808.15, 758.66, 378.86. For fixed
C, n and Mersenne prefix, reserve every possible
premium and minimize K afresh at the same floor.
For mixed this gives K = 2,433,915 at 135,800.31
years, a .8566% saving or 1.00864× from sharing.
For one debit it gives K = 2,470,582 at 135,206.05
years, a .9498% saving or 1.00959× from sharing.

The mixed price includes 129,073.28 primary years,
2,663.86 screening, 2,785.91 Mersenne including
proof and CPU drain, and 114.02 fixed. The
single-debit price includes 131,104.13 primary,
2,703.66 screening and 114.02 fixed. Both reserve
100 winning years, 41 wide paths and 82 generic
powers for proof, disputes and independent replay,
plus 60 seconds to rebuild the shallow list. An
hour for the rebuild adds .0001122 years. Keeping
the old absolute verification and retry allowance
raises the mixed and single-debit totals to
135,079.48 and 134,364.18. A higher fast price
reduces r, so the existing shortage bound remains
conservative. Removing one .0020021 debit on the
resized GFN-only portfolio accounts for 800.51
years. The [family risk assumption](gfn_bases.md)
must cover both witnesses and all their retries
jointly for this reduction.

Stress uses .80 and 1.10 supply factors, V = 200
and .99 times each rate. The last column prices
every possible premium on the same list and quotas,
resizing K as above. All net scores exceed
.500087571661, with the preceding K below it.

| Plan | Incremental price | j/b | C | n | K | l | Mersenne | Years | All premiums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed | 1× | 65/70 | 5,284,763 | 1,857,376 | 2,982,749 | 378,528 | 37,370 | 137,216.94 | 139,758.25 |
| GFN, one debit | 1× | 65/70 | 5,367,253 | 1,886,701 | 3,028,786 | 408,026 | 0 | 136,498.07 | 139,194.56 |
| Mixed | 2× | 64/69 | 5,222,407 | 1,862,177 | 2,993,097 | 361,812 | 58,368 | 139,140.51 | 141,547.87 |
| GFN, one debit | 2× | 64/69 | 5,366,104 | 1,914,013 | 3,074,435 | 413,909 | 0 | 138,460.52 | 141,136.09 |

### Joint retry sensitivity

The [nine-row checks](gfn_stream.md) use spacing
3,276 in spans of \(2^{20}\). A full mixed span
has at most 41,085 correction bits. For five
charge a generic wide multiplication at the
[observed batch maximum](gfn_product.md) of
11.020750 ms on each bit on top of the existing
price. At most 106 mixed spans add 47,995.48 s.
The check envelopes for three and five become
133,569.91 and 181,565.39 seconds. They leave
66,603.58 and 27,011.88 s per job within 10%.
A retry costs up to 12,387.21 s under these
rates with full setup, the slower main step
and worst interval including generic corrections.
This assumes the main base-five step fits its
quoted price and the two witnesses are units
on their assigned lists.

The minimum n funds at least 1,764,637 units
of the smaller slack. If t tests are filled,
each releases that slack. When t is below
\(\lfloor nF/G\rfloor\), every slot missing
below that count frees at least G seconds.
Thus 3,848,014 retries fit in any composition.
Use the maximum n of 1,914,013 to bound all
attempts including retries at 612,504,148.
The [earlier Poisson argument](gfn_stream.md)
then gives a sufficient mean of **.00622298**
or less per independent interval attempt for
one transition or check-row fault per incident.
With up to two faults per incident the sufficient
mean drops to **.000169825**. The two tails use
at most .001 total, leaving .0010021 in a single
debit for every other risk. A trusted restart,
a correct controller and a separate allowance
for common or persistent errors are essential.
An independent receipt calculation reproduced
the two prices and both bounds. The actual
incident rates and the remaining risks are
unmeasured. These arithmetic checks alone cannot
validate the execution debit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_witness_budget.py
~~~

Two low-priority M4 runs used 10.03 CPU and
10.24 wall seconds, peak RSS 301,301,760 bytes.
The separate retry reconstruction took .00652 CPU
seconds. No new GPU, cloud, deep sieve or full
power. The observed inventory ends at 32 bits.
Further gains from quota optimization alone are
limited to about 29 years within this model.
Next test whether a cheap, higher-resolution
feature can rank candidates before full powers.
