# A tighter limit on paid tests after a second screen

## Protocol before drawing new signs · December 22, 2026

Use the [existing order-preserving policy](gfn_discovery_compact42.md)
with three changes. Estimate mean removal probability directly for
**any** large original list, using a sample of candidate signs inside
a sample of progression primes. In the proof of the lower tail
discard every simultaneous hit of a single progression prime. Use
the resulting occupancy bound to set a deterministic cap, pricing
retry and incident limits for that cap. At overflow stop without
claiming success. Charge its probability even if the original list
contained no prime. Every actual deletion requires a verified proper
divisor. Keep the starting calibration, ranks, primary order, proof
and independent replay. Give no credit for a better post-screen
prime distribution.

* Use both consecutive ranges of screening windows, 124,768,504,415
  to 322,930,246,719 and then to \(2^{39}\). For each range use
  \(2^{19}\) proposals conditional on avoiding the odd primes
  through 19. Draw k uniformly from the half-open range of window
  counts scaled by \(2^{22}\), repeating this draw until
  \(q=1+2^{22}k\) avoids the wheel. Thin by \(K_0/k\) with a fresh
  integer draw. Count only certified prime q. Check the wheel
  size two ways. Use Python Random seeds 202612228401 and
  202612228402 respectively, with replacement.
* For each range independently sample \(2^{17}\) cells with
  replacement from the 5,801,814 canonical owner cells, using
  Python Random with the corresponding seed plus 100. Draw a
  row-major flat position in the full square until it is canonical.
  Count compatibility with the list of prime q via the signs
  \((C/q)=(-1)^k\), using only individual atoms and XOR. Use half
  the prime sample count as the reference for a normalized
  one-sided deficit. Apply one upper confidence bound on this
  deficit and one lower bound on the removal probability using
  the tangent to \(1-\exp(-x)\) at the actual mass. Each exponent
  is 30. Cover every intended subset of at least 1,550,000 cells.
  Check signs independently. Preserve the 43-bit band and all
  reserved prime labels. No full target powers.
* Check the probability argument by exhaustive finite examples
  with simultaneous hits, missing slots, multiple hits and both
  incident laws. Cover both fixed and random multiplier
  translations. Use \(e^{-22}\) for the probability of cap failure.
  Keep a separate charge for the fixed-translation replacement
  bound. Recompute the number of initial jobs needed at the
  unrounded .500088989126348… delivery level under the starting
  model. Use the first crossing of that model as the control.
  Test the original grants and a tighter payment with the
  post-deletion number of attempts. Recompute risk for this
  number of paid jobs against the original discovery probability.
  Use the prior certified ranks and their .489 mean floor, a
  50,000 buffer and the same moment budget. Charge two extra days
  for sampling, validation and compaction, splitting the batches.
* Require fewer paid tests than the [20,000 deletion policy](gfn_discovery_compact42.md#capped-result)
  and lower total cost than that policy and its control at both
  measured and 25% higher timed prices in range one. In range two
  report the break-even T4 rates for the added windows alone and
  for a common change throughout the late screen. Compare against
  simply applying the new rate at unchanged depth. Check nominal,
  .99 and .95 prime yields where the starting supply suffices.
  Keep the established budget unless a whole-search improvement
  against the incumbent is supported on the same assumptions.
  Use one low-priority offline thread for the measurements.

## Result at the original prime rate

The first extension can be budgeted at **1,593,864 paid primaries**,
24,202 below its original quota. It saves 547.137 modeled T4-years
at the measured price and 334.848 under screening stress. Compared
with the [earlier 20,000 deletion policy](gfn_discovery_compact42.md#capped-result)
this cuts the paid limit by 4,301 and the price by 268.875 years
at either price. That earlier policy added 99 initial slots over
the matched control. Both comparisons start from 80.860463 bits.

The [incumbent](gfn_discovery_prefix42.md#result-at-matched-odds)
already screens to 82.232432 bits. It costs 167.449 years less
at its own prime calibration. Starting there, extending through
83 bits cuts the paid quota by 12,999 but **adds 243.130 years**
at the measured price. Keep the 95,750.485438 T4-year reference.
The two extensions are separate comparisons. The first result
supports deeper screening under a weaker calibration assumption.
The second quantifies how fast a new implementation has to be.

| Start → end in bits | Yield | Original slots | Paid cap | Retry grants | Original years | With original grants | With resized grants | Resized savings, % | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 80.860 → 82.232 | 1 | 1,618,066 | 1,593,864 | 3,174,992 | 96,465.072 | 95,934.273 | 95,917.935 | .567187 | 1.005704× |
| | .99 | 1,634,411 | 1,609,959 | 3,206,977 | 97,432.845 | 96,887.433 | 96,870.926 | .576725 | 1.005801× |
| | .95 | 1,703,234 | 1,677,730 | 3,341,653 | 101,507.373 | 100,900.467 | 100,883.251 | .614854 | 1.006187× |
| 82.232 → 83 | 1 | 1,591,069 | 1,578,070 | 3,143,605 | 95,750.485 | 96,002.391 | 95,993.615 | −.253920 | .997467× |
| | .99 | 1,607,142 | 1,594,008 | 3,175,278 | 96,701.956 | 96,945.970 | 96,937.104 | −.243168 | .997574× |
| | .95 | 1,674,814 | 1,661,111 | 3,308,627 | 100,708.803 | 100,919.498 | 100,910.247 | −.200027 | .998004× |

Original slots are the pre-extension intent of the capped policy.
At the last sensitivity its matched control first clears the target
at 1,674,815. The tighter recovery bound permits one fewer original
slot in the capped policy. Every other intent matches its control.
Every comparison targets the same unrounded .50008898912634793664…
conditional probability of discovery and proof. No high-band screen
has been executed for these estimates. Even a precise result here
leaves the starting prime density, higher-coordinate model, complete
screen coverage, fault ceilings and sustained prices uncertain.

## Two samples and a uniform bound over large lists

Take \(N=2^{21}\), \(A=2N\), \(K_0=A W_0,\ K_1=A W_1\).
For a candidate \(C^N+1\), a possible screening prime
\(q=1+Ak\) must have quadratic character \((C/q)=(-1)^k\)
if it divides the candidate. Let \(\lambda_i\) sum \(1/k\)
over compatible primes in the band for cell i. Let W count k with
\(q\) coprime to the 4,849,845 wheel, \(b=W/K_0\). After thinning,
each such prime occurs with probability \(1/(bk)\) per proposal.
All \(q\) are above \(2^{80}\). The wheel removes none of them.

| Observation | First extension | Second extension |
| --- | ---: | ---: |
| Wheel positions W | 284,293,433,722,681,178 | 325,416,089,891,070,791 |
| Of 524,288 proposals retained | 313,720 | 397,380 |
| Certified primes H, all distinct | 32,726 | 40,576 |
| Minimum and maximum hits per sampled cell | 15,913–16,747 | 19,797–20,780 |
| Sum over 131,072 sampled cells | 2,144,733,116 | 2,659,215,079 |
| Deficit numerator | 9,492,238 | 10,531,210 |
| Fractional deficit count | 290.051885 | 259.542833 |
| Upper count L | 443 | 406 |
| Lower empirical mean y | .016599275746… | .009146557539… |
| Lower population mean u, rounded down | .015604027135 | .008654199067 |

**First layer.** Write \(f(x)=1-e^{-x}\), \(M=2^{19}\),
\(z=bH/(2M)\). With \(h_i\) hits put
\(\hat\lambda_i=bh_i/M\). By the chord on [0,z] and monotonicity,
\[
 f(\hat\lambda_i)\ \ge\ f(z)(1-Z_i),\qquad
 Z_i=(H-2h_i)_+/H.
\]
Conditional on proposals, the R = 131,072 independent uniform cells
give a sum h of variables in [0,1]. For \(D(x\Vert a)=x\log(x/a)-x+a\),
take the smallest integer \(L>h\) with \(D(h\Vert L)\ge30\). The
true whole-grid mean of Z is at most \(L/R\) except with probability
\(e^{-30}\). This is the lower-tail Chernoff inversion using
\(e^{-tZ}\le1+Z(e^{-t}-1)\). The observed h can be fractional.
For any set of at least m = 1,550,000 out of P = 5,801,814 cells,
the empirical mean of f is therefore at least
\(y=f(z)(1-PL/(mR))\).

**Second layer.** Before sampling, fix J consisting of the m smallest
true masses, with a deterministic order on ties. Write v for the
mean of \(f(\lambda_i)\) over J. For each proposal define Y as the
average over J of \(e^{-\lambda_i}\) times the indicator that this
proposal gives a compatible prime for i, zero on rejection.
The tangent at each true mass gives
\[
 \overline{f(\hat\lambda)}_J
 \le v+b(\overline Y-EY),\qquad
 EY=\overline{\lambda e^{-\lambda}}_J/b\le v/b.
\]
Here \(\overline Y\) averages over proposals. Since \(0\le Y\le1\),
the centered log moment generating function at t > 0 is at most
\((v/b)(e^t-1-t)\). For any fixed \(x>v\), the probability that
the empirical J mean exceeds x is bounded by
\(\exp[-M D(x\Vert v)/b]\). Invert at the fixed critical value for
the unknown v. On the first event y is at most the observed J
mean, so the same upper-tail test covers an excessive y. The
[implementation](gfn_discovery_strike_cap.py) chooses the largest
multiple u of \(10^{-12}\) below y with
\(M D(y\Vert u)/b\ge30\). Arb interval checks confirm the
conservative sides of both sampling inversions. The two errors
per range total at most \(4e^{-30}\) across both ranges, assuming
independent uniform pseudorandom draws within the specified samples.
Every possible large list has mean \(f(\lambda_i)\ge u\) on this
event, by choice of J. There is no independence requirement among
the cells' signs. Applying a lower bound on *mean mass* inside
the concave f would give the wrong direction.

## Paying only for distinct survivals

Freeze the original list of T jobs, \(T\le n\). Use the
[conditional model](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
at each q. Different q have independent randomness. Each compatible
cell is struck with probability \(1/k\). Keep only strikes that are
the **sole strike of that gate** for this proof. In the actual
policy, check each reported divisor with the [proper divisor
test](gfn_discovery_compact42.py), remove a job at most once,
and keep every surviving job in order. An invalid report retains
the job. The probability bound requires complete screening subject
to the existing fault allowances.

A hit lost to another at the same gate can be charged to an
ordered pair. Distinct five-sets have joint probability at most
\(1/k^2\). For the same five-set there are at most 60 other
multipliers. Fixed physical translations require \(q\mid d^N-e^N\)
for distinct \(d,e<2^{10}\). The difference is nonzero, of
absolute size below \(2^{10N}\), and therefore has fewer than
\(2^{18}\) prime divisors above \(2^{80}\). With fresh random
multiplier coordinates, average over them at each gate and use
the [difference-index bound](gfn_discovery_parity_price.py) of
\(3/k^2\) instead. Thus the total loss in strike intensity is at most
\[
 \delta=\frac{n(n-1)}{K_0-1}+\frac{60 n\,2^{18}}{K_0}<.0001 .
\]
This uses fixed physical translations or independent random ones
under the two stated laws. Arbitrary correlated translations would
need another argument.

Let X count distinct deleted cells using just singleton strikes.
For \(T\ge m\), \(EX\ge Tu-\delta\) by the product bound on survival
and \(f'\le1\). If \(p_{qi}\) is the singleton probability, then for
any set B
\[
 \Pr(\text{all B unhit})
 =\prod_q(1-\sum_{i\in B}p_{qi})
 \le \prod_{i\in B}\prod_q(1-p_{qi}).
\]
This can fail for the original hits. A gate that hits both jobs or
neither, each with probability one half, misses both twice as often
as the product predicts. Expand \(e^{-tX}\) as \(e^{-tT}\) times
the product of \(1+(e^t-1)\mathbf1_{\rm unhit}\) for \(t>0\).
Every coefficient is nonnegative. The inequality above gives
\[
 E e^{-tX}\le\exp[-(Tu-\delta)(1-e^{-t})].
\]
Set the cap \(c=n-r\ge m\). If \(T\le c\), no overflow is possible.
Otherwise overflow requires \(X\le T-c-1\). At fixed t the Chernoff
exponent \(t(T-c-1)-(Tu-\delta)(1-e^{-t})\) increases with T.
Use T = n and choose the largest r below the mean with
\(D(r-1\Vert nu-\delta)\ge22\). The nominal mean floors
are 25,248.34571659 and 13,769.42783499. Interval arithmetic
checks both sides of each integer crossing. Charge \(e^{-22}\)
for overflow and stop as a failure if the actual queue is too long.

## Recovery, price and comparison against unchanged depth

Use the starting marginal \(p\) for each candidate. As in the
[previous joint model](gfn_discovery_compact42.md#joint-model-for-the-two-screens)
independent terminal flags on extension survivors at conditional
rate \(p/s_i\) suffice, where \(s_i\) is the extension survival
probability. The product over every k gives
\(s_i\ge(K_0-1)/(K_1-1)>p\). Fixed translations cost a separate
one-gate replacement debit at most
\(1830\cdot2^{18}/K_0+1/(K_0-1)\). The union here includes
all possible multiplier pairs because different gates may use
different witnessing pairs. This larger charge covers both models.

At each of the 13 original checkpoints k the paid prefix length
on success is at most \(\min(k,c)\). Use this count in the
[recovery risk](gfn_prefix_recovery.md#incident-and-retry-bounds)
for both severity laws, conditioning on the list, screen and flags.
Keep the original k for the cumulative discovery probability.
The nonnegative prefix weights telescope and sum to at most one.
Deduct cap failure, replacement and the combined sampling error
once in addition to the original fixed debit. For original grants
use the mass policy at n plus 5,000 and for resized grants use it
at c plus 5,000. The search starts at the [necessary full-supply
bound](gfn_discovery_fingerprint_optimum.py) and checks every
subsequent quota through the first crossing.

| Start | Nominal grants, original → resized | Score one below, resized | Score with original grants | Score with resized grants |
| --- | --- | ---: | ---: | ---: |
| 80.860 | 3,223,087 → 3,174,992 | .500088820855298 | .500089034277706 | .500089035618008 |
| 82.232 | 3,169,437 → 3,143,605 | .500088778408154 | .500088996303627 | .500088996817468 |

Use the same 3,603,715 observed 42-bit survivors, full 100,000
blocks, 50,000 buffer, .489 sign floor, 22 sampled ranks and
fourth-moment allowance. Preserve the earlier 3,591,155 terminal
rank for the first nominal case and the published starting
ranks for the second range. The first range at .95 requires
18 blocks. Ranks 3,591,155 and 3,594,948 cover the last two,
with the eighteenth shortage term charged too.

Any paid subsequence of at most c slots can be moved to the
last c original deadlines, in order, relaxing its constraints.
All job prices are positive. Filling backwards with the largest
available distinct ranks gives an upper sum even for a shorter
list. For repeated prices use those same deadlines' peaks.
The script checks that this is at least as tight as subtracting
r minimum charges from the original upper sums. Use both pilot
and integration bills including all original proof, audit, retry,
sorting, sampling and preparation charges. Split the new windows
into separate batches, adding .353919623 seconds per started
batch of 64 and two extra T4-days for the new sampling and checks.
Each raw window costs .086546788 seconds times two 1.25 reserves.

| Nominal yield | Control, high screen | Resized, high screen | Control, both stresses | Resized, both stresses |
| --- | ---: | ---: | ---: | ---: |
| First extension | 96,598.663 | 96,263.815 | 101,221.621 | 100,817.656 |
| Second extension | 96,096.365 | 96,582.491 | 100,642.115 | 101,091.119 |

The screen stress multiplies timed late windows by another 1.25.
Both stresses include 5% slower arithmetic as well. For the
second extension, solve the affine prices for the largest raw
milliseconds per late window that can match the control.

| Relative yield | Added windows only | With screen stress | Entire late screen vs old price | With screen stress |
| --- | ---: | ---: | ---: | ---: |
| 1 | 64.898153 | 51.918522 | 77.613616 | 72.257653 |
| .99 | 65.608901 | 52.487121 | 77.906902 | 72.492282 |
| .95 | 68.609889 | 54.887911 | 79.145240 | 73.482953 |

The added-only limit also applies when *both* policies get the
same improved price. At half the old rate, 43.273394 ms, applying
the change at the existing depth gives 95,058.725382 years.
Going to 83 bits costs 94,815.863509, saving another 242.861873
or 121.363900 under screen stress. This is a hypothetical price.
The [CPU benchmark](gfn_discovery_fingerprint.md#host-measurements)
cannot establish it on a T4.

## Checks and reproduction

Run the [main calculation](gfn_discovery_strike_cap.py) with the
sample flag and the [independent replay](gfn_discovery_strike_replay.py)
separately in the [pinned environment](gfn_discovery_prefix42.md#reproduction).

~~~sh
python -B gfn_discovery_strike_cap.py --sample
python -B gfn_discovery_strike_replay.py
~~~

The main code checked 800 small gate laws with missing jobs and
both translation choices, including 24,380 cases of a repeated
hit. Ignoring singleton discard gave 23 counterexamples in the
two-job controls. All 3,584 affordable list and cap cases preserved
the original prime prefixes under both incident laws. All 53,467
paid subsequences fit the distinct price bounds. The independent
sample replay used wheel bytes, FLINT directly, reconstructed
numeric factors, reciprocity and vectorized small-field Euler
powers. It matched the two proposal and two cell/count hashes,
both wheel masses and all totals. It also checked 512 large-field
powers directly. A separate 65-digit Decimal calculation using
expanded fees, forward first-winner weights and closed-form
retry grants agreed on both nominal crossings, prices, stresses
and break-even rates from the supplied phase sums.

One low-priority M4 thread ran the full check in 17.52 CPU and
17.80 wall seconds at 430,587,904 peak bytes. The independent
sign replay used 9.74 CPU and 10.18 wall seconds, peak
125,452,288 bytes. The independent pricing check took .07 CPU
seconds. Earlier sampling, rank checks, quota and price runs and
finite controls used about 35 CPU seconds, including an initial
rank comparison that used a smaller deadline than the historical
control and a tiny retry test at a degenerate binomial endpoint.
The corrected versions reproduced the reference and passed.
Zero GPU time, target powers or new labels. The reserved 43-bit
outcomes and tags 7–15 stayed sealed.
