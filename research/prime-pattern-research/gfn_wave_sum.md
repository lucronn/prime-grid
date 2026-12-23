# Adding the protected likelihoods before testing the threshold

## Retrospective protocol before the schedule replay · December 21, 2026

The [two-depth replay](gfn_wave_fifth.md#repriced-schedules)
uses one of 8,400 nonnegative statistics and a separate
pair witness. A prime-researcher proposed summing each
family before comparing with the same threshold. A second
researcher recovered unsigned positive moments in the
archived sign sample. The combined scalar pilot predicts
an extra 205–208 units of total log exposure near the
reference quotas, worth about 14.5–14.7 T4-years. The
observations are reused. No new empirical holdout.

* Add every already protected product with unit weight.
  At depth 83 use all seven nonempty earlier count subsets,
  all six rounding rules, 100 sign stakes and 99 separate
  pair stakes. Keep the original two-time crossing charge,
  earlier protection at 82, and threshold \(10^9\).
  Check that the new event covers the former individual
  events, including both screening depths. Verify a small
  exact model with dependent summands. Include a control
  where taking the observed winning stake at a single
  witness's price understates the tail.
* Reproduce the positive row and pair moments using the
  archived 79–83 seeds and check the signed vectors by
  digest. Retain every repeated rank. Bound the log costs
  by three moments and the observed maximum. Check the
  old signed totals and pair sum of squares, the exact
  series remainder and a failure of truncating too early.
  Use the maximum only in the observed numerator.
* Use the common tangent to the logarithm of each sum.
  Check all 42 count alternatives by direct enumeration,
  one tangent per depth and density, with the pilot's
  Newton points verified directly at 224 bits. Round
  exposure coefficients down to 12 places. Keep the .16
  exposure floor and every earlier cost. Debit a further
  \(10^{-8}\) and a T4-day for extraction and replay.
  Require the .16 schedule's actual score on each of the
  four arms. Use the same 17 offsets, 13 delivery points,
  test one quota below and use both verifier prices.
  Require at least ten T4-years saved at both densities
  and both depths, with independent arithmetic verification.
  Include adverse and 10% cost sensitivity at wider depth.
* Prioritize the symbolic proof. Use one low-priority
  M4 thread, target ten CPU seconds each for a one-time
  digest replay and the four schedules. No GPU or cloud.

## Why one sum is covered

Write \(T=10^9\). For each of the original [protected
choices](gfn_joint_exposure.md) let \(E_{v,4}\) be its product
of count likelihoods and a sign witness. The depth index
82 or 83 refers to the end of the first region. At a fixed
depth, integrate the sign statistic given its own Gram
count, then the independent counts in that design. Only
that depth's Gram count is used in this conditioning.
Conditioning on both nested counts could constrain the
column distribution. We have \(E E_{v,4}\le1\) term by
term, even when streams or rows overlap between choices.

Sum the 4,200 products at depth 83 to obtain \(Z_4\).
Continue each choice by the [same fifth-stream rule](gfn_wave_fifth.md#one-confidence-charge-for-two-observations-in-time)
and sum again to obtain \(Z_5\). Under the ideal archived
draw law \(E(Z_5\mid\mathcal F_4)\le Z_4\) by linearity.
Splitting on the first crossing thus costs at most
\(4200/T\) for either \(Z_4\ge T\) or \(Z_5\ge T\).
Reserve another \(4200/T\) for the protected depth 82
choices. Use \(198/T\) for the two depth-specific sums
of disjoint pair witnesses. This totals .000008598,
within the previously debited .00001. All individual
crossings at T are covered since each summand is
nonnegative. Neither independence across alternatives
nor a data-chosen set of mixture weights is required.
The protection is limited to the specified designs,
with the original sampling and extension assumptions.

The [finite controls](gfn_wave_sum.py) checked 12 exact
paths and all six attained thresholds with four dependent
summands and a second law depending on the first draw.
On two equiprobable outcomes take the two statistics
\((7/4,1/4)\) and \((1/4,7/4)\). Each has expectation
one. Their maximum always hits \(7/4\), so charging
the winning choice alone would give a false tail of
at most \(4/7\).

## Sharper costs from the same observations

Use \(m=71719,\ n=65536,\ r=n/2\), the same
[79–83 draws](gfn_progression_holdout.md#exact-distribution-of-the-sample)
and sign convention \(R_{ij}=+1\) on a mismatch.
Form signed row sums and inner products of consecutive
disjoint pairs. For each signed vector take positive
parts x and record \(S_j=\sum x^j,\ L=\max x\).

| Vector | Length | \(S_1\) | \(S_2\) | \(S_3\) | L |
| --- | ---: | ---: | ---: | ---: | ---: |
| Row | 65,536 | 7,064,441 | 2,387,618,613 | 1,026,070,991,249 | 1,077 |
| Pair | 32,768 | 3,527,955 | 1,190,047,453 | 510,966,138,771 | 1,061 |

The two implementations used the archived Python seed
20261225012 and PCG64 seed 20261225013. There were
64,924 different ranks with maximum multiplicity three.
All columns were distinct. The earlier rank and position
hashes, opposite row sum 6,957,103 and total pair square
sum 2,352,463,704 matched. These SHA-256 digests refer
to the product vector as little-endian u64, then the
two signed vectors as little-endian i32 in draw order.

~~~text
products be82c9d5290e6010a74d5ae6b0c8f54a1e7ae55997d0a4b55049f6a7117c71e9
rows     e227939f243803d965b92b9b439a47bd263ec3da46443912c14ab60726ad8290
pairs    82b23f8d9c6ad9e61aed908b4ae696435951b6b555d0a8e9c760cbd6b5210069
~~~

For \(0<aL<1\) bound the negative log of the observed
product by
\[
 -\sum\log(1-ax)\le
 B(a)=aS_1+a^2 S_2/2+a^3S_3/[3(1-aL)] .
\]
Use \(1/j\le1/3\) for every term from degree three on
and sum the geometric tail. The 576 finite checks all
failed with the cubic alone and passed with this tail.
The maximum constrains only the measured factors.
Unsampled rows may still have the full range of signs.

For a random pair given the columns let \(U\) be the
positive normalized inner product. The [column moment
argument](gfn_joint_exposure.md#moment-from-disjoint-pairs)
gives \(\overline{X^2}\le E U/4\). For
\(\eta=.01,.02,\ldots,.99\), sum lower bounds on the
pair products. At \(v=E U/4\) that sum is at least
\[
 \sum_\eta\exp[-B_{\rm pair}(\eta/m)-r\log(1-4\eta v)].
\]
This expression increases in v and crosses T between
.000521868243457862 and .000521868243457863 by interval
evaluation. Take the latter value for V. At one protected
stake .98 the analogous endpoint is .000536935404204.
The former bound using all squared inner products and
Cauchy–Schwarz was .001105762389966018.

For the [first-region sign deficit A](gfn_wave_fifth.md#what-the-fifth-count-measures)
and \(\lambda=.01,.02,\ldots,1\), the safety cap
\(1.95n/m\) is inactive at this count. Bound the observed
row product with \(a=\lambda/(2n)\). The earlier linear
cancellation and column log bound give the following lower
bound on the log of the sum over the 100 sign choices,
\[
 S(A)=\log\sum_\lambda
 \exp[m\lambda A-B_{\rm row}(\lambda/(2n))-m\phi_\lambda V],
 \qquad \phi_\lambda=-4[\log(1-\lambda/2)+\lambda/2].
\]
The pair and row data are shared. The preceding simultaneous
events allow the substitution of V for every stake.

## One support plane for all count choices

For each of the six alternatives b use twice the logarithm
of the bit endpoint ratio in each region, either analytic
or rounded down consistently to three through seven
places. For each nonempty subset of the three first-region
counts include the quarter count and, at the wider screen,
the fifth count. This gives 42 sums \(L_v\) of the [binomial
log ratios](gfn_wave_fifth.md#one-confidence-charge-for-two-observations-in-time).
Because the sign choices occur in a Cartesian product with
these count choices,
\[
 \log Z_d\ \ge\ C(u)+S(A),\qquad
 C(u)=\log\sum_{v=1}^{42}\exp L_v(u).
\]
Each stream has its own true mass coordinate in u.
The three earlier coordinates are at most H, including
the trimmed stream. The last two are J and K respectively.

Both C and S are convex. Their second derivatives consist
of the weighted mean Hessian and the covariance of the
gradients, with weights proportional to the exponentials.
Evaluate at a common mass t within each region and a sign
point a. Write \(g_i=-\partial C/\partial u_i\) and
\(d=S'(a)\). Verify every \(g_i>0\) by checking the
individual included derivatives. With \(G_j\) the sum of
the \(g_i\) for region j, certify \(0<G_j<M\) for all j.
On the event \(Z_d<T\) the sum of true regional masses
is then at least \(I_d+s_d A\) with
\[
 I_d=\frac{C(t)+S(a)-\log T-ad+\sum_jG_j t_j}{M},
 \qquad s_d=d/M .
\]
The use of a common point allows the earlier subsets to
have different slopes. Only their weighted sum needs the
regional upper bound M. Every tangent holds pointwise.

For choosing certificate points the independent pilot set
\(\beta=(C_0-B)/(7200000H_0-s(B-Q))\), with the
[earlier control caps and boundaries](gfn_wave_fifth.md#turning-the-bound-into-a-job-count).
It solved \(M=\beta S'(a),\ G_j=M,\ C(t)+S(a)=\log T\).
The first equation balances the uncertainty in A. For
fixed M the regional derivatives determine the tangent.
Along this path the derivative of the ideal unrounded
intercept with respect to a equals
\((\log T-C(t)-S(a))M'(a)/M^2\). The last equation
therefore identifies a stationary point. The certificate
only needs the inequalities above. The [replay](gfn_wave_sum.py)
records all supporting points, verifies \(0<M-G_j<10^{-7}\)
and the last equation within \(10^{-12}\), then rounds
the actual intercept and slope down.

| Depth and density | a approximately | M | \(I_d\) | \(s_d\) |
| --- | ---: | ---: | ---: | ---: |
| Original 1 | .000764926054 | 21337.563010088 | .104393272572 | .450508538268 |
| Original .99 | .000762895792 | 21351.502098633 | .104396767697 | .445933247353 |
| Wider 1 | .000763573670 | 21109.195790303 | .113422380362 | .452492049544 |
| Wider .99 | .000761537088 | 21122.760998105 | .113425885783 | .447895123592 |

Use the [successive differences and endpoints](gfn_wave_fifth.md#turning-the-bound-into-a-job-count)
at all 13 checkpoints. Keep the maximum with the .16
bound. The largest combined slope with width credit is
below .059962550 and hence .06. At the respective .16 quotas the additional
log exposures are 204.997282, 206.298624, 206.982166
and 208.393569. These are sums of log lifts and do not
measure actual additional primes.

## Projected cost at matched discovery and proof probability

Use the [previous sample, supply and hardware assumptions](gfn_wave_fifth.md#what-the-fifth-count-measures).
The 3.6 million distinct products have 3,129,803 measured
46-bit survivors. The expected wider survivor floor remains
1,673,666.78 under the 79-bit conditional model. The
wider cut charges the incomplete tail, every batch and
setup. Retain mixed / plain sustained prices 6.480088699 /
6.519932732 ms, all width, valuation, retry and delivery
limits, the inherited verifier with serial launch, all
preparation days, 41 recovery pairs, 164 independent powers,
100 audit years, proof and independent replay. Add one day
and \(10^{-8}\) beyond the .16 controls. Search the same
17 offsets at each quota and verify both pricing routes.
Each adjacent lower quota misses its own score target.
Recovery jumps limit these comparisons to local crossings.

| Quantity | Original 1 | Original .99 | Wider 1 | Wider .99 |
| --- | ---: | ---: | ---: | ---: |
| .16 T4-years | 112704.012655 | 113827.528445 | 112650.591451 | 113769.160335 |
| New jobs | 1569554 | 1585421 | 1562600 | 1578397 |
| Offset | 0 | −.75 | −.75 | −.25 |
| Width credit | 825289062642 | 828213207801 | 818907970923 | 822216503815 |
| Block cap | 8195425 | 8245008 | 8167609 | 8223936 |
| Retry starts | 3126681 | 3158213 | 3112862 | 3144255 |
| Slow cap | 1009721 | 1018536 | 1005858 | 1014634 |
| Expected missing jobs ceiling | 3.235518 | 3.203066 | 3.077425 | 3.547280 |
| Best score one job below | .500088219727496976 | .500088313933107360 | .500088066240592234 | .500088434434090945 |
| Required score | .500088275419649492 | .500088517396226797 | .500088270532322573 | .500088544035748614 |
| Selected score | .500088279838344679 | .500088533032967353 | .500088288561906570 | .500088583123267515 |
| **Total T4-years** | **112689.499736** | **113812.933800** | **112635.956366** | **113754.417073** |
| Saved T4-years | 14.512918 | 14.594645 | 14.635085 | 14.743262 |
| Percent saved | .012877020% | .012821718% | .012991574% | .012958927% |
| Speedup | 1.0001287868× | 1.0001282336× | 1.0001299326× | 1.0001296061× |

All four ten-year gates passed. The wider screen now saves
53.543370 / 58.516727 T4-years over the revised original
depth, .047514072% / .051414830% or 1.0004753666× /
1.0005144128×. At the adverse transfer price it saves
45.292701 / 50.266058, and at 10% surcharge 9.760279 /
14.733636. The break-even premium is 12.229235% /
13.365143% or 2.098208 / 2.293099 seconds per extra batch.

Against the [original matched schedules](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
the new original-depth saving is 15.468494 / 15.177410
years, .013724766% / .013333622% or 1.0001372665× /
1.0001333540×. Including the wider screen gives 69.011864 /
73.694137 years, .061232317% / .064741597% or 1.0006126983× /
1.0006478354×. The wider interval still lacks direct elapsed
measurements. Actual survival, terminal prime rates and
sustained execution also remain conditional. No qualifying
prime was tested or discovered.

## Reproduction and checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_sum.py
~~~

Append `--moments` to rebuild just the observations.
The M4 checks used 4.56 CPU / 4.89 elapsed seconds for
the four schedules, peak 93,814,784 bytes, and 7.52 /
7.74 seconds for the one-time moment reconstruction,
peak 304,807,936. No GPU or cloud use.

The independent extraction used small-prime root tables,
little-endian masks and Python integer counts. The replay
uses Euler signs, big-endian packing and GMP Hamming
distances. Both start from the same census and position
generator. The independent pilot and sample cost 8.16 CPU /
8.65 elapsed seconds. The second researcher evaluated the
subset likelihood by \(\prod_i(1+\exp L_i)-1\) for the
first region and used 57-digit Newton steps and quadratic
inversion for the other regions. The pilot and checks
took 1.51 CPU / 1.74 elapsed seconds. A third researcher
used the [cumulative width grid](gfn_wave_quantile_audit.py)
and [independent fee sum](gfn_wave_prefix_audit.py) with
an explicit verifier correction. It matched the four
schedules and neighbors to 18 score decimals and the
prices to \(10^{-8}\) year in 1.08 CPU / 1.10 elapsed
seconds. These checks share the underlying recovery law.
