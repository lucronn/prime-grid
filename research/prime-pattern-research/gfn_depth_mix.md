# Paying for deeper generalized Fermat screening

## Protocol · December 20, 2026

The [first unrestricted odd-base calculation](gfn_bases.md)
uses 727,173 Mersenne slots and 1,330,000 generalized
Fermat slots through 61 bits. It pays for the entire
shortage event and costs 156,481.13 projected T4-years
at .500637065528. The agent reproduced that price and
estimated 147,296 years if each further screening bit
doubles cost and the Mersenne block stays fixed. Test
whether paying only for missed slots and exchanging
some Mersenne work for deeper GFN work saves **at
least 3%** under two widening prices. Charge every
input and compare at the same .500087571661 floor.

1. Retain the 4,620,694 odd bases coprime to three,
   the 4,025,755 survivors through 32 bits and
   \(m=.90\cdot4025755\cdot32/b\), variance at most
   100 times the mean at depth b. Reserve at most
   floor(m) slots in a fixed order and use every
   available one up to the reservation. Require a
   conditional slot probability lower bound given
   supply, selection and previous misses. Assume
   the conditional Mersenne hazard on all GFN misses
   scales with its archived share, normalizing the
   whole 9M block down to .2366 success. Report a
   fixed full-block control with only the original
   Mersenne group credit.
2. Rebuild the original ordering inputs. Price all
   negative jobs, the original paired-block peak
   rates, 10% extra GFN work, 41 wide paths, final
   CPU drain, 100 winning years, both execution
   debits and every raw screen. Test depths 61–72
   inclusive. Model 60 seconds per raw base at
   depth 61 doubling per bit. Beyond 64 multiply
   the **entire** screening bill by 1, 4 or 16.
   The two main widening prices are 4 and 16.
   Check the separate 600 s starting charge with
   4× widening. These prices are hypotheses.
   Confirm the primary 61-bit calculation from
   the archive and the agent's fixed-block
   Cantelli comparison at 61 and 69.
3. For the proposed positive-shortfall bound prove
   log convexity of the upper miss curve. Minimize
   the sum of the GFN bill and the increasing convex
   fractional Mersenne prefix cost by an integer
   slope search. Round the prefix up and check both
   adjacent jobs and an independent score calculation.
   Test the bound and optimizer on small exact laws
   and exhaustive grids. Show the distance from a
   perfect-supply relaxation and any small gain due
   to the stronger cross-family assumption.
4. Stress both success rates by 1%, lower the
   supply factor to .80, double dispersion and
   combine those stresses. Also use the existing
   [GRH residual-factor inequality](polynomial.md)
   for the cyclotomic field and a further 1% rate
   reduction as a sensitivity. Compare that case
   against the same assumptions at 61. Keep the
   distinction between a local density factor and
   conditional prime probabilities on a short list.
   Report the charges for fully serial CPU replay
   and independent repetition of every GFN negative.
   No new sieve, candidate labels, GPU or cloud use.
   Use one low-priority CPU thread.

### Follow-up on the loss from using a chord

The first selection puts 1,696,609 slots against
a mean lower bound of 1,730,474 at depth 67.
The agent proposed an exact worst-case two-point
law for a real-valued supply. Check its supporting
parabola over both branches, including zero supply
and a noninteger mean. Reprice all twelve nominal
depths with that law and compare the optimum and
the whole-Mersenne control to the chord. Test on
the same small laws, verify attainment directly
and compare with the agent's 1,323,079-slot
boundary on the full 9M group at 61. Recompute
the primary prefix from its individual hazard sum
and its score under each stress before any resizing.
Retain the original chord comparison as primary.

## Result and conditions

At 4× screening cost beyond 64 bits, the new plan
costs **145,261.22 projected T4-years** at .500087572854.
This is **7.1701% saved, 1.07724×**, from 156,481.13.
It uses **1,696,609** generalized Fermat slots at
67 bits and **244,527** ranked 9M Mersenne jobs.
The 16× price selects depth 64 and 148,827.39 years
for 4.8912% saved or 1.05143×. Both clear the 3%
comparison gate. An exact moment refinement below
changes the fourfold estimate to 145,223.70 years.

The [replay](gfn_depth_mix.py) uses the prior measured
T4 block maxima to estimate full jobs. Deep screening
speed, supply after screening, the conditional chance
of a prime, reliable rejection at the charged overhead,
and sustained device rates have yet to be measured
on these lists. No full generalized Fermat test ran.

### Inputs and probability model

For the [original GFN population](gfn_bases.md) define
\(S\) to be the count available at depth b from the
4,025,755 measured survivors through 32 bits.
Assume \(E S=\mu\ge m=.90(4025755)32/b\) and
\(\operatorname{Var}S\le V\mu,\ V=100\).
This is a prior on a fixed unknown count.
In increasing D order among available candidates
test up to n. Conditional on the count, the selection
and earlier misses, each filled slot has assumed
probability at least \(p=1.781072417990198b/333192839\).
Set \(h=-\log(1-p)\). The required condition on
partly filled lists is stronger than crediting only
full lists. No independence between supply and hit
rate beyond this lower bound is needed.

The progression \(D=6j\pm1\) fixes no divisor at
2 or 3. At every larger prime it is a bijection of
complete residue classes. The [polynomial density](polynomial.md)
therefore gives the ordinary rough-number normalization
after division by the local survival factors. A raw
Bateman–Horn estimate also needs the ratio of local
to actual survival and the residual polynomial factor.
The agent found .8712376111 predicted versus .8712446658
observed at 32 bits. This checks the normalization
at the measured depth only.

For a Mersenne prefix of k jobs, let \(H_k\) denote
the sum of the [archived negative log miss rates](mersenne_transform_schedule.py)
after the recorded screening. In increasing GPU cost
per unit hazard order, assume the conditional success
on GFN misses is at least
\[
 1-\exp(-A H_k/H_K),\qquad
 K=727173,\quad A=-\log(1-.2366).
\]
The group marginal from the archive is .236740879030.
The proportional allocation is a new assumption for
partial lists. Pricing the whole group requires only
its earlier conditional credit. Past screening is
already available. The lists assume access to these
exponents at execution time.

### Charging a shortage by its impact

Use the first two moments to scale \(X=mS/\mu\le S\)
to mean m and variance at most \(Vm\).
With \(\Delta=m-n\) and \(d=\sqrt{\Delta^2+Vm}\),
Cauchy–Schwarz gives
\[
 E(n-S)_+\le E(n-X)_+
 =\tfrac12(E|n-X|-\Delta)\le a=(d-\Delta)/2.
\]
The chord of \(e^{hz}\) for \(0\le z\le n\)
therefore bounds the expected GFN miss by
\[
 F(n)=e^{-hn}+\frac{1-e^{-hn}}n\,a .
\]
Pay both execution debits in full. The success score
is \(1-F(n)e^{-A H_k/H_K}-.0040042\).
At depth 67 the primary list has \(m=1730473.7910\),
\(a=1232.6220\). The no-shortage miss .544637578688
becomes .544968409041. The required Mersenne credit
is .090023898429. Summing individual hazards with
compensated arithmetic gives \(H_k=.09440143469848\)
and credit .090023900618. The prior prefix would give
.500087386089. A 55-digit power calculation reproduced
the selected score from these inputs.

### Optimizing the two lists

On \(0<n\le m,\ V>0\), the second derivative of
\(\log a\) is \(\Delta/d^3\ge0\). The other factor
\((1-e^{-hn})/n=\int_0^h e^{-tn}\,dt\) is log-convex
by Hölder. Products and sums of positive log-convex
functions are log-convex, so \(\log F\) is convex.
Also \(a'\le1/2\) and \(hm<\log2\), hence
\(F'\le-he^{-hn}+h/2<0\). For zero variance simply
use \(F=e^{-hn}\). The raw chord can exceed one below
\(V/4\). Those n cannot reach the floor even with all
the Mersenne credit. Start at \(\lceil V/4\rceil\)
or one. Neither pure list can reach this floor with
the stated quotas and prices because \(mh\) and A
separately fall below even the single-debit threshold.

Let \(T=-\log(1-.500087571661-.0040042)\).
The required share is \((T+\log F(n))/A\).
Find the first n for which the entire Mersenne list
suffices. On the feasible interval, interpolate its
price linearly between consecutive cumulative hazards.
The slope is increasing by the ordering. Composing
with the required share gives a convex function of n.
Adding the linear GFN bill preserves convexity. Find
the first nonnegative forward difference, or take the
last point if all differences are negative. Rounding
the Mersenne prefix upward adds less than .087 years
to this fractional optimum on every reported case.
This comparison holds for a fixed depth, reservation
cap, time model and chosen probability bound.

### Measured inputs and estimated costs

The 9M archive contains 255,120,574,039,043 squares.
The selected prefix uses 82,818,572,836,265. Price
each at 7.261895029 ms, adding 1% main work and
the power-10 setup, I/O and native construction
charges. The independent CPU verifier takes
293,032.424 s per job, always less than the next
GPU job. Charge one full final drain. The GFN
mixed and plain step maxima of 6.161534 and
6.309055 ms give 2,085,772.633 s per job. Add
10% for error checks and retries plus 4,624 s
per slot, including unfilled reservations. Retain
41 independent 32-day wider runs at the same
overhead and the 100-year winning allowance.

| Primary fourfold cost | Elapsed years |
| --- | ---: |
| Mersenne GPU including proof | 19,310.11804 |
| Independent final CPU drain | .00929 |
| 4,620,694 raw screens at 15,360 s each | 2,249.02590 |
| Generalized Fermat primaries | 123,598.11278 |
| Wider runs | 3.95727 |
| Winning proof and confirmation reserve | 100 |

The agent independently matched the component costs
and required conditional credit. One year is 31,557,600
seconds. The original 61-bit Cantelli calculation was
reproduced at the fixed quota. Minimizing only its
quota gives 156,230.01 years with 1,326,553 slots at
61 bits and 147,296.22 with 1,173,169 at 69 without
a widening penalty. Both matched the separate agent
calculation.

| Rate beyond 64 | Depth | GFN | Mersenne | Years | Full 9M control, best depth |
| --- | ---: | ---: | ---: | ---: | ---: |
| Depth 61 only | 61 | 1,677,268 | 406,260 | 154,766.78 | 155,977.73 |
| 1× | 69 | 1,654,351 | 238,203 | 141,674.60 | 147,043.50 |
| 4× | 67 | 1,696,609 | 244,527 | 145,261.22 | 149,586.99 |
| 16× | 64 | 1,739,449 | 277,092 | 148,827.39 | 151,521.43 |
| 4× with 600 s at 61 | 64 | 1,739,449 | 277,092 | 149,459.93 | 152,153.97 |

The fourfold costs at 66 and 68 are 146,004.56 and
145,692.31. At 67 the new method saves 6.1419%
against reoptimizing both counts at 61. Keeping the
full Mersenne group with the chord still saves
4.4057% against 156,481.13. The relaxed cost with
no supply loss through the same caps and fractional
Mersenne jobs is 145,023.98 at fourfold and 148,746.08
at sixteenfold. Fully serial Mersenne replay raises
the selected fourfold price to 147,531.80. Repeating
every GFN job independently at primary cost gives
268,859.34 years. This is the largest verification
sensitivity in the comparison.

### Fixed plan and resized alternatives

Use .99 on both the GFN slot rate and the Mersenne
group credit for the 1% reduction. Lower mean uses
.80 in place of .90, doubled dispersion uses 200.
The last row applies the 1% reduction and multiplies
the GFN rate by \(1-E_b\), where \(E_b\) bounds
\(|\log C_f(2^b)|\) under GRH for the cyclotomic
field and the rationals. Use \(d=2^{22}\),
\(\log|\Delta_K|=d\log d\) and zero tail exceptions
in the [prior estimate](polynomial.md). Outward
rational bounds checked against the original code
on every even depth give .052052801 at 61,
.018540137 at 64 and .006607272 at 67. This is
a local-factor sensitivity. Finite prime counts
and conditional hit rates require separate assumptions.

| Change | Original list score | Resized GFN | Resized M | New years at 67 | Resized at 61 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1% reduction | .49652933 | 1,698,930 | 261,653 | 146,808.70 | 156,402.69 |
| Lower mean | .46164036 | 1,517,349 | 417,682 | 146,297.62 | 154,839.32 |
| Double dispersion | .49980569 | 1,684,441 | 256,857 | 145,366.82 | 154,787.15 |
| All three | .45826244 | 1,510,341 | 445,597 | 148,092.63 | 156,571.82 |
| GRH sensitivity | .49454281 | 1,697,891 | 273,299 | 147,672.36 | 162,807.66 |

The fixed-list evaluation can have \(n>m\). The
chord itself still holds there. Each resized list
uses \(n\le m\), meets the common floor and loses
it with one fewer selected Mersenne job. In the
combined case the score is .500087686994. No
confidence level attaches to the extrapolated prices.

### A sharp real-valued moment check

The prime-researcher agent supplied the following
refinement. Let \(\sigma^2=Vm>0\) and \(0<n\le m\).
For \(u=\Delta+z\) set
\[
 G(z)=h(u+\sigma^2/u)-2(1-e^{-hz}).
\]
Use the right limit at zero. Take the first zero on
\([0,n]\), or n if there is none. The derivative
\(h(1-\sigma^2/u^2-2e^{-hz})\) is negative since
\(hn<\log2\). Put \(x=n-z,\ t=m+\sigma^2/u\).
Then the largest expected miss over nonnegative real
supplies at the stated moments is
\[
 F_*(n)=e^{-hn}\left(1+
 \frac{\sigma^2}{\sigma^2+u^2}(e^{hz}-1)\right).
\]
Indeed the two-point law on x and t with mass
\(\sigma^2/(\sigma^2+u^2)\) at x attains it.
The parabola \(e^{-hn}+c(S-t)^2\) interpolating
at x majorizes the miss. For \(S\le n\) maximize
\((e^{hy}-1)/(y+t-n)^2\) at \(y=n-S\).
Its derivative has the sign of
\(h(y+t-n)-2(1-e^{-hy})\), decreasing in y and
equal to \(G(z)\) at z. For \(S>n\) the majorization
is immediate. Take expectations after the earlier
rescaling. Equality is available at the chosen real
law. Integer counts can only improve the bound.
Each fixed law gives a log-convex miss as a function
of n by averaging \(\max(e^{-hS},e^{-hn})\).
Their supremum is log-convex and decreasing in
the weak sense, so the same optimizer applies.

At 61 bits with the full Mersenne block the sharp
law takes 1,323,079 slots, eleven fewer than the
chord. At 4× it chooses 1,701,812 GFN at 67 bits
and 239,343 Mersenne jobs for .500087575868 at
145,223.70 years. The other sharp estimates are
141,626.13 at 1× and 148,810.38 at 16×. The
gain from this refinement is small against the
uncertainty in the screening price.

### Validation and reproduction

The [offline calculation](gfn_depth_mix.py) checked 5,037
small moment comparisons, attainment of the upper
bound, 54 exhaustive convex searches and the raw
rate receipts. The independent agent checked 160,620
positive quota cases on small laws. Both archive
runs matched the original control and all common
prices. The two invocations used 9.74 CPU and 9.92
wall seconds on a low-priority M4 thread, peak RSS
298,385,408 bytes. No new cloud or GPU use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_depth_mix.py
~~~
