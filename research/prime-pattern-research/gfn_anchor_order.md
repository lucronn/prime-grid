# Price bands and signed exposure on the anchor grid

## Protocol before sampling · December 21, 2026

The [grid projection](gfn_anchor_grid.md) assumed a deep
count mean floor and priced the heaviest permitted copies of
each axis. Test a lower hard budget using physical signs and
the [existing packing inequality](gfn_valuation_order.md#a-hard-initial-budget).
Freeze the 4,669,775 shallow survivors. For each phase price
pair round each axis contribution up to a whole second and
use the exact common plain suffix. Order by total charge,
breaking ties by row-major cell. Split into 16 consecutive
strata at floor(i LIVE / 16), i=0 through 16. Round each
stratum up to its highest charge. No new candidate labels.

Use Python Random(20261221563) for 655,360 independent
proposals. Choose b uniformly among 10 through 59, then k
uniformly from its binary octave starting at \(2^b\). Reject
at or above \(5\cdot2^{57}\), otherwise retain only if a draw
uniform on [0,k) is below \(2^b\). Keep every occurrence
with prime \(q=1+2^{22}k\), checking a necessary base-two
Euler condition first. For each occurrence take one uniform
rank per stratum with replacement using Random(20261221564)
in proposal, price pair and stratum order. Count a success
if the base has Legendre symbol \((-1)^k\). Check the first
64 accepted draws with independent integer powers.

Use the full proposal count as denominator. Require each of
32 observed rates to be below .0207 with binary KL exponent
above 28, so family risk is below \(10^{-10}\). Retain all
old risk charges and charge another \(10^{-10}\) and one
T4-day. Under the grid's conditional uniform higher-lift
law, require the derived stratum mean floors to exceed
\(.90\cdot32/(81+\log_2(5/4))\) per cell. Use this latter
floor even if the observations allow more. Keep the old
variance cap with the diagonal count restricted to the
relevant prefix. Test the budget inequalities on tiny
enumerations. Price the cheapest feasible list up to a
fixed quota at the preceding discovery scores and at .99
density. Require both adjacent score checks and more than
20 T4-years of conditional savings against each matched
heavy-axis quote. Report phase break-even rates separately
from measured host results. No device timing credit.

## One proposal law for the whole progression

Every \(1024\le k<5\cdot2^{57}\) has proposal mass
\((1/50)2^{-b}(2^b/k)=1/(50k)\) after the integer
thinning. All rejections stay in the denominator.
For a stratum of c shallow survivors, let \(s_k\) be
the fraction with compatible sign at the prime
\(q=1+2^{22}k\), and put \(A=\sum_{q\ {\rm prime}}s_k/k\)
over this support. All factors of a base are smaller
than q. A strike requires
\[
 (B/q) = B^{(q-1)/2}\bmod q=(B^{2^{21}})^k\bmod q=(-1)^k .
\]
The first and last signs here are understood modulo q.
Thus the Bernoulli event in the protocol has probability
\(A/50\), even with the partial upper octave. Within a
stratum draws are independent under the usual independent
random-sampling assumption. Strata share k draws, so
use a union bound.

The [sample](gfn_anchor_order.py) retained 448,298
proposals and 24,402 prime occurrences, of which 22,130
were distinct. Keep every repetition. Among 780,864
physical sign evaluations, the first 2,048 agreed with
direct Euler powers. Earlier-price matches ranged from
12,097 to 12,258 per stratum, slower-price matches from
12,034 to 12,339. With empirical success fraction u and
\(v=.0207\), the minimum values of
\[
 655360\,[u\log(u/v)+(1-u)\log((1-u)/(1-v))]
\]
were 66.514644 and 58.409740 respectively. These clear
the fixed 28 threshold, with \(32e^{-28}<2.213\cdot10^{-11}\)
family risk. Therefore use \(A\le1.035\) for each stratum.
The risk pertains to this fixed experiment. It cannot
certify the actual higher logarithms or prime density.

In the [conditional lift model](gfn_anchor_grid.md#variance-after-fixing-all-powers-of-two)
a compatible row has strike probability \(1/k\).
Average the logarithm of each row's product of survival
probabilities, using
\[
 -\log(1-1/k)\le 1/k+1/(2k(k-1)).
\]
The correction sums to at most \(1/2046\) over **all**
integers \(k\ge1024\). Jensen's inequality gives per-cell
mean survival at least
\[
 \exp(-1.035-1/2046)>.355052803415>
 \alpha=.90\cdot32/(81+\log_2(5/4))=.35414802224556\ldots .
\]
This verifies the mean gate for every frozen stratum
within the model and, by addition, for every union of
whole strata. Use \(\alpha\) throughout. Actual observation
stops at the shallow census and the sampled signs.

### Independent checks

The program pins SHA-256 for k (unsigned little-endian
64-bit), ranks (32-bit), sorted words (64-bit whole
axis seconds above 23 bits of raw cell index) and
16-bit sign masks. An independent implementation used
raw random bits with rejection, a wheel through 53 and
FLINT to reproduce the k and rank streams. It used
whole-axis factorization, 135-bit interval logarithms,
and reciprocity on the odd part of XY to reproduce the
earlier order digest and all 390,432 sign flags. A
separate replay used the reverse join for the shallow
bitmap, trial division on the residuals, 144-bit MPFR
and integer femtosecond pricing. Its price histograms
matched all 32 edges. The expensive and inexpensive
phase prices were applied to the same census.

## A fixed budget for cheapest-first order

Write \(F\) for the first stratum's maximum total phase
price. Each later stratum adds \(\Delta_l\) over its
predecessor. Let \(c_l=\lfloor l\cdot4669775/16\rfloor\)
for \(1\le l\le15\), \(S_l\) the deep survivors of that
prefix and Z the total deep survivors. For quota j
take \(t_l=\min(j,\alpha c_l)\) and reserve
\[
 B_j=\left\lceil jF+\sum_l\Delta_l(j-t_l)\right\rceil
\]
seconds. This price includes the common plain suffix.
Primary setup, retry phase and incident costs are paid
separately. Freeze the order before actual deep testing,
then pack consecutive deep survivors until reaching j or
the phase budget. The cheapest \(K=\min(j,Z)\) survivors
cost \(KF+\sum_l\Delta_l(K-S_l)_+\) at the group maxima.
The excess over the budget is bounded by
\(\sum_l\Delta_l(t_l-S_l)_+\). Each removed job saves
at least F. From the grid covariance bound,
\(V_c=c/4+2(2400)(802)/1023\) bounds the variance
of any fixed c-cell prefix. Since \(E S_l\ge t_l\),
\(E(t_l-S_l)_+\le\sqrt{V_{c_l}}/2\) by centering and
Cauchy–Schwarz. With T paid jobs this gives
\[
 E(j-T)\le {V_{4669775}\over4(\alpha\cdot4669775-j)}
       +1+\sum_l{\Delta_l\sqrt{V_{c_l}}\over2F}.
\]
The 1 covers integer rounding. No independence between
prefix counts is used. All 1,728 small counterexample
searches passed. For the old 1,608,887 quota, direct
histogram integration reproduced the two phase budgets
3,444,906,044,981 and 3,878,526,229,936 seconds. The
new packing losses including rounding are 2.266654
and 2.130607 expected jobs.

## Repricing at equal modeled odds

Use the same prefix recovery calculation, conditional
rare-prime model, 41 recovery pairs, 12,000 terminal
retries, three proof copies, 164 independent replays
and [other charges](gfn_anchor_grid.md#conditional-results-at-matched-success).
Deduct a further \(10^{-10}\) for the sample. All
new cases include four T4-days in addition to
1,953.673724 screening years, with no credit for
the host benchmark. Pay the same initial setup even
if a slot goes unfilled. Nominal non-phase costs
excluding screening are 3,240.671746 years, including
initial, retry and fixed overhead. At .99 they are
3,272.204813 years.

| Rates | Density | Jobs | Retry starts | Expected shortage cap | Score at one fewer | Score |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Earlier | 1 | 1,608,891 | 3,204,854 | 8.787765 | .500088188985107 | .500088404928510 |
| Slower | 1 | 1,608,891 | 3,204,854 | 8.651719 | .500088231527287 | .500088447470682 |
| Earlier | .99 | 1,625,149 | 3,237,163 | 12.489256 | .500088334808339 | .500088548524413 |
| Slower | .99 | 1,625,149 | 3,237,163 | 12.353209 | .500088376925032 | .500088590641098 |

The thresholds were .500088250031 and .500088407582
respectively. Every row passed. The heavy-axis charge
and ordered totals below use the same unaccelerated
phase prices. All costs are T4-years.

| Rates | Density | Heavy axes | Ordered | Saved | Savings | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Earlier | 1 | 115,174.377 | 115,078.302 | 96.075 | .083417% | 1.000835× |
| Slower | 1 | 129,010.992 | 128,908.690 | 102.302 | .079297% | 1.000794× |
| Earlier | .99 | 116,316.643 | 116,222.437 | 94.205 | .080991% | 1.000811× |
| Slower | .99 | 130,293.056 | 130,192.588 | 100.468 | .077109% | 1.000772× |

Each matched reduction exceeds the 20-year gate. It
comes from a smaller allowance for expensive primary
operations. The independent [existing campaign](gfn_joint_exposure.md)
still has a lower price. At the assumed screening cost
the new arithmetic needs a **2.479597% / 2.425519%**
phase improvement to catch it. Even free screening
requires .701654% / .846337% phase improvements at
nominal density. Screening alone cannot justify this
change of family.

If arithmetic time followed the packed virtual count
ratio \(8834664192/9077750272\) for primary and retry
phases, nominal prices would be 112,135.804 / 125,595.839
T4-years, saving 217.819 / 312.137 (.193869% / .247909%,
1.001942× / 1.002485×) against the existing campaign.
This would tolerate 11.1492% / 15.9769% additional
screening. At .99 the corresponding prices would be
113,250.146 / 126,846.201. These are sensitivities only.
The physical screen, native arithmetic and independent
full verification on the new bases remain unmeasured.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_anchor_order.py
~~~

The signed-exposure and price run used 4.50 CPU / 5.93
wall seconds on an M4, peak RSS 141,148,160 bytes. Separate
histogram validation used .60 CPU / .73 wall seconds, peak
51,494,912 bytes. Independent stream and sign validation
used 3.86 CPU / 5.77 wall seconds, peak 204,800,000 bytes.
No cloud allocation, candidate primality test or claim.
