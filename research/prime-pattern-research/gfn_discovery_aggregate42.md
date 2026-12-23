# Sensitivity of the 82-bit price to prime-rate transfer

## Protocol before the confirmation sample · December 22, 2026

Start with the [80.860463-bit calibration](gfn_discovery_compact42.md#joint-model-for-the-two-screens).
For each survivor of the additional screen, use the specified
conditionally independent terminal probability equal to the earlier
rate divided by its modeled survival through the extension. This
extra assumption permits selecting the cheapest deep survivors.
Check the [82.232432-bit plan](gfn_discovery_prefix42.md) against
the resulting prices, keeping the proof, independent replay, failure
and shortage allowances. The target is the original .500088989126348…
score before rounding. Require lower cost at both ordinary and 25%
higher screening prices for a new planning credit.

* Freeze m = 791,069, the shortest original delivery checkpoint.
  Among the 3,603,715 cells surviving 42 bits, use the mean of the
  m smallest sign counts. Use one Chernoff lower count at exponent
  27 for the fixed set of m smallest true masses. Check the induced
  probability bound for every possible intended prefix including
  short lists. The earlier minimum-count result is the control.
* Confirm on 262,144 new proposals with Python Random seed
  202612228231 and the [same thinning and certified-prime gate](gfn_discovery_compact42.md#follow-up-protocol-before-the-late-sign-sample).
  Count signs only. Verify with separate Euler powers and different
  accumulation. Charge exp(−27) and one extra day per sampled plan.
  Separately check the [conditional character bound](gfn_quarter_band.md#conditional-check-under-grh)
  at the actual endpoints with h = .0001, δ = .07, T = 14/h.
* Reuse the 16 rank limits and verify at least 50,000 expected
  spare positions at each. Search from 1,591,069 to 1,600,000
  primary jobs. Check the previous quota and bound the incremental
  cost independently. Report the cost of 1% and 5% lower yield and
  where the earlier 112,524.691365 T4-year comparison breaks down.
  Use local low-priority CPU runs and preserve the 43-bit outcomes.

## Result

The whole-list estimate gives **96,012.208052 T4-years** at
50.0089173% modeled delivery. It closes part of the gap to the
current estimate, which is still 261.72 years lower. All four
transfer cases below reuse the earlier calibration with an explicit
assumption about prime labels conditional on the entire deep screen.
The current plan calibrates the deep rate directly.

| Basis for the rate | Relative rate | Primary jobs | Retry grants | T4-years | Higher screen price | Modeled delivery |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Current plan | 1 | 1,591,069 | 3,169,437 | 95,750.485438 | 96,096.365466 | .500088989126 |
| Archived minimum | .996854519446 | 1,596,090 | 3,179,415 | 96,047.660156 | 96,393.540184 | .500089074010 |
| Fresh minimum, diagnostic | .996462024068 | 1,596,719 | 3,180,665 | 96,084.887939 | 96,430.767967 | .500089139152 |
| Fresh whole-list bound | .997229043714 | 1,595,491 | 3,178,225 | 96,012.208052 | 96,358.088080 | .500089172652 |
| Conditional on RH and Dirichlet GRH | .999970506435 | 1,591,116 | 3,169,531 | 95,753.267382 | 96,099.147410 | .500089004643 |

On the same new draws the whole-list calculation reduces the
minimum-based budget by 72.679888 T4-years (.075641%, 1.000757×).
The same-sample minimum is a retrospective control. The gain over
the predeclared older minimum is 35.452104 years (.036911%,
1.000369×). The [earlier capped plan](gfn_discovery_compact42.md#capped-result)
keeps the starting list and pays its original retry grants.
Selecting directly from all deep survivors requires a stronger
assumption on labels across that larger pool. No extra time saving
is credited against the current plan.

## Uniform lower bound on mean sign mass

Take \(A=2^{22}\), \(K_0=124768504415 A\) and
\(K_1=322930246719 A\). For each of the 3,603,715 actual candidates
surviving 42 bits define \(\lambda_i\) as the sum of \(1/k\) over
compatible primes \(q=1+Ak\) for \(K_0\le k<K_1\). In each of
\(M=262144\) independent proposals, the chance of a compatible
prime for row i is \(\lambda_i K_0/(K_1-K_0)\). Assume uniform
draws with replacement under the seeded sampling model.

Before drawing, fix the set J of m smallest **true** masses with
deterministic tie breaking. Each proposal contributes its fraction
of hits in J, a variable X in [0,1] including zero for rejection.
The same proposal serves the entire grid. For \(t>0\),
\(e^{tX}\le 1+X(e^t-1)\), giving the Poisson Chernoff upper
tail for the sum with mean \(L_* = MK_0\overline\lambda_J/(K_1-K_0)\).
The observed mean h of the m smallest **sample counts** is at most
the observed mean on J. Inverting

    h log(h/L) − h + L ≥ 27,    L < h

therefore gives a lower confidence bound L on \(L_*\) with failure
allowance \(e^{-27}\). Every subset of size at least m has mean
true mass at least \((K_1-K_0)L/(MK_0)\) on that event. The bound
is simultaneous for all subsequent choices of order, survivors and
quota. It avoids any independence assumption across siblings. The
predeclared whole-list bound uses one debit. Quoting simultaneous
coverage for all three sampled summaries would cost at most
\(3e^{-27}\) by a union bound.

Of the new proposals 156,357 passed thinning and 5,464 distinct
primes passed certification. The 42-bit population had 9,845,332,181
compatible signs in total and counts from 2,545 through 2,926.
The smallest 791,069 counts summed to 2,121,801,401, ending at
2,703. The mean 2,682.195106874369 gives L = 2,319 and a mass
floor of .0140499788170561. The fresh minimum gives L = 2,192.
The old all-cell minimum gives L = 2,257. These observations count
necessary signs. The number of actual high-band divisors is unknown.

## Transfer to every discovery checkpoint

Assume the [higher-coordinate survival model](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets).
For any cell surviving the earlier screen let \(s_i\) be its
probability of surviving the extension. Then
\((K_0-1)/(K_1-1)\le s_i\le e^{-\lambda_i}\) by the product over
all k and the product over compatible primes respectively.
Conditional on the full screen and signs, assume independent prime
flags on survivors with probabilities \(p_i=p_0/s_i\), where
\(p_0\) is the common earlier calibration. This preserves each
earlier marginal and is feasible since \(p_0<.38636\). It extends
the assumption to **every** shallow survivor eligible for selection.
Neither the sign observations nor GRH establishes this law.

Let b be the mass floor, \(p=p_0 e^b\), \(G_p(t)=1-(1-p)^t\),
n the paid quota, T the actual list length, and k a delivery
checkpoint. The queue depends on the screen and cost order, before
terminal flags and faults. If \(\ell=\min(T,k)\ge m\), convexity
of the exponential gives mean \(p_i\ge p\) in this prefix. The
arithmetic-geometric mean inequality bounds the product of failure
probabilities by \((1-p)^\ell\). Concavity gives
\(G_p(\ell)\ge(\ell/k)G_p(k)\ge(T/n)G_p(k)\).

If \(T<m\), every checkpoint includes all T rows. The program checks
\(G_{p_0}(m)/m\ge G_p(n)/n\) in every case, so
\(G_{p_0}(T)\ge(T/m)G_{p_0}(m)\ge(T/n)G_p(k)\).
Taking expectations recovers the [original fill bound](gfn_prefix_recovery.md#first-prime-distribution)
at all 13 checkpoints. For gross \(fG_p(n)\), \(0\le f\le1\) and
\(p_*\ge p\), the suffix expression
\(1-(1-fG_p(n))/(1-p_*)^{n-k}\) is at most \(fG_p(k)\).
Thus the chord is the quantity used by the existing recovery code.
The conditional incident assumptions and original small replacement
debit are retained. Applying Jensen directly to the concave deletion
probability \(1-e^{-\lambda}\) would reverse the desired inequality.

All 16 original rank limits fit. The weakest [sampled survival
floor](gfn_discovery_prefix42.md#survival-calculation) exceeds .489.
Even at 1,600,000 jobs the last rank of 3,418,894 has over 71,800
expected spare slots at that floor. The original shortage bound
therefore applies. The earlier and selected quota margins against
the unrounded target were −3.428e−8 and +1.835e−7 for the new
whole-list case. A separate calculation added the cheapest and
most expensive permissible extra jobs to the archived sums. It
bracketed the nominal whole-list bill in [96,011.875612, 96,012.423534].

## Conditional character check

Use the [character projection and inward smoothing](gfn_quarter_band.md#conditional-check-under-grh)
with \(X=AK_0\), \(Y=AK_1\), \(Z=Y e^{-.0001}\).
The odd squarefree kernel d of each even base is below \(2^{158}\).
Its prime divisors are far below X. The mean log conductor of
ordinary characters is \(21\log 2\). The signed twists have
conductor \(2Ad<2^{181}\). Thus the equal mixture has mean log
conductor below \(101\log2\). Both families are parity balanced.
Assume RH for zeta and GRH for the primitive characters in the
mixture. The [kernel calculation](gfn_quarter_grh.py) gives a
coefficient below 340.649321. The two zero sums, inward ramps,
squares, higher powers and even arguments together cost less
than .000029494 in harmonic mass. Hence every cell has

    λᵢ ≥ log(log Y / log X) − .000029494.

The log ratio cancels the ratio of calibrated bit depths, leaving
the relative rate floor exp(−.000029494). This conditional result
adds 47 jobs and 2.781943 years to the current projection.

## Practical sensitivity and reproduction

Power arithmetic accounts for 90,914.999509 T4-years including
retries, 94.95% of the projection. Holding every other price and the
older reference fixed, an 18.4504% increase in arithmetic time
(15.5765% throughput loss) reaches 112,524.691365 T4-years. Reducing
the prime rate by 1% or 5% at fixed quota gives 49.660167% or
48.240593% modeled delivery. Repricing the corresponding 17-block
plans gives 96,701.899 or 100,753.859 years at comparable odds.
The measured [connected arithmetic comparison](gfn_discovery_signed_middle.md#connected-t4-result-and-sanity-check)
covers 6,364 of 332,504,890 steps on a known composite.

The [guaranteed intervals](gfn_discovery_cadence_cost.py) already
cover 312,013,152 mixed and 1,048,234 plain steps per primary.
Even transferring the larger phase discount of .073470391 ms to
every other primary step at the maximum 332,825,253-bit height
would save under 73.21 T4-years at fixed order and quota. The
guaranteed mixed steps alone cost 84,730.48 years. A 1% reduction
in their elapsed time would be worth 847.30 years before overhead.

Run the [driver](gfn_discovery_aggregate42.py) with the
[offline Python environment](gfn_discovery_prefix42.md#reproduction).
An independent Euler-power implementation reproduced the sorted
little-endian uint16 digest and count sum. The first and final
local runs used 10.86 and 10.78 M4 CPU seconds, at most 375,439,360
resident bytes. The independent sign replay used 9.75 CPU seconds
and 163,692,544 bytes. The original prefix, cap and quarter-band
regression checks used 10.12, 9.56 and .09 CPU seconds respectively.
Zero GPU or Colab use. The 43-bit test band is reserved.
