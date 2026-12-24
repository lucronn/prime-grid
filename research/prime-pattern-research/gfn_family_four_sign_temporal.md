# Can signs across consecutive squares identify a better prime test?

## Protocol before extraction · December 24, 2026

The [single-state table](gfn_family_four_early_words.md) lost
on transfer. Test correlations between four successive states
using the literal witness three. This tests a different score
from the [cutoff mixtures](prime_thirteen_four_thresholds.md).
The [support proof](gfn_family_four_sign_layers.md) varies the
witness at a fixed prime. Any remaining statistical effect here
would need to persist across powers with the witness fixed.

* Use the [published reduced proofs](gfn_family_four_yield.md)
  for $P=(4z^4)^n+1$ after the common 14-bit screen. Reproduce
  every screening and positive digest. Train at n = 2 on odd
  zero-based indices of the sorted 40-bit source inventory.
  Evaluate at n = 2 on indices 2, 4 and 6 modulo 8, then n = 4
  on multiples of eight. Include endpoints. Verify disjoint
  z and odd parts. These are previously studied labels and a
  retrospective comparison. No new labels or target outcomes.
* Use $v=n(2+4v_2(z))$, $\omega=(2z^2)^{n/2}$ and
  $X=3^{2^{v-4}}\bmod P$. Take all eight Jacobi symbols
  of $X-\omega^j$ at $0\le j<8$, then the four odd-indexed
  symbols at each of $X^2,X^4,X^8$. These require the same
  $v-1$ squarings as the previous predictor. Recover even
  indices by products, and the old octet by rotating the final
  state by four. Verify direct signs, intermediate identities
  and the old word independently every 1,024 rows. Mark any
  zero as missing on the entire row.
* Use all 144 products of two signs from different states.
  Give missing rows the all-zero feature vector. Let $A$ be
  this matrix and y the prime indicator minus its training
  stratum mean. With m training rows use the fixed coefficients
  $(A^\top A + mI)^{-1}A^\top y$. Raw products, no intercept
  or tuning. Rank largest score first, rounded to 12 decimals.
  As a negative control fit the same regression after permuting
  training outcomes within each stratum by PCG64 seed 20261224600.
* Match by height $\lfloor z/2^{30}\rfloor$ and valuation
  $v_2(z)$. Keep the first $\lfloor9m_s/10\rfloor$ of the
  $m_s$ rows in each evaluation stratum. Use a shared PCG64
  shuffle of each stratum in ascending order, seed 20261224600+n,
  for ties and the random control. Compare with the previous
  trained table and direct screening through 16 bits, filling
  any empty slots in that control from the struck rows in
  the same random order. Record selection hashes before
  attaching evaluation labels. Freeze both comparisons
  with the same fitted model.
* Compare hits, misses, recall, prime yield per slot and lift
  over the exact matched random mean. Use the
  [existing resampling](gfn_family_four_lines.py) with seed
  20261224700+n for 19,999 within-stratum hypergeometric draws
  and 9,999 resamples of consecutive 4,096-row blocks for
  percentile 95% lift intervals. These assume exchangeable
  labels within strata and representative blocks respectively.
  Different blocks may share factors and the training fit is fixed.
* As in the [early-power study](gfn_family_four_early_words.md),
  charge $n\log_2(4z^4)$ units per completed test and $v-1$ per
  rejected sign row. Compare cost per recovered prime with the
  ratio of expected matched work to expected matched hits.
  Also charge all prefixes again for a restart sensitivity.
  These arithmetic proxies give away sign computation and
  model fitting. Measure actual CPU costs separately. The direct
  control gets its screening arithmetic free and pays for every
  reserved slot in the proxy. Report any known failures used
  to fill slots.
* Continue only if the temporal score on **both** evaluation
  panels saves at least 1% per hit with free continuation,
  has a lower lift limit above one, upper shuffle tail below
  .025 and at least as many hits as every control. A win
  would still require independent confirmation, candidate
  supply and full integrated pricing. Use one low-priority
  M4 thread offline. Award no projected search saving here.

The 90% quota reflects a supply constraint. The
[conditional 85-bit supply](gfn_family_four_even_census.md)
has a lower bound of 1,844,326 on its modeled mean. Retaining
90% of that number gives about 1.66 million rows before
rounding, compared with about 1.55 million primary jobs.
This scale comparison does not guarantee an available
list. If costs were equal and prefixes cost 5.5% of a full
test, retaining 90% would require at least 91.465% recall
to save 1% per prime, or 95.316% to save 5%.

## Which observations are new?

Write $\chi$ for the Jacobi symbol modulo P. Since
$\omega^4=-1$ and $P\equiv1\bmod4$, for any of the first
three states Y,

$$
\chi(Y^2-\omega^{2j})
=\chi(Y-\omega^j)\chi(Y-\omega^{j+4}).
$$

Thus four signs of each new octet follow by multiplication.
This identity holds even at composite P. Any zero propagates
to the last octet and every zero in a reconstructed position
has a zero parent. Rotating the final octet by four gives
the symbols of $-X^8-\omega^j$ since $\chi(-1)=1$.
This is exactly the old state $-3^{2^{v-1}}$. A missing
word therefore coincides with a missing old octet. The
new score uses correlations between the retained rows.
Their widths give $8\cdot12+4\cdot8+4\cdot4=144$ pairs.
No probabilistic independence between signs is assumed.

The [implementation](gfn_family_four_sign_temporal.py) builds
the two regressions in 8,192-row batches, verifies the normal
equations and requires the original octet fit digest. At n = 2
it restores the full archived prime list to verify its hash
and exposes just the training rows to the fit. It forms both
evaluation selections before scoring either and restores the
n = 4 prime list afterward. The independent sign checks use
integer modular powers and quadratic reciprocity. A separate
development check on the 331 seeds below 500 coprime to three
and indivisible by 128 at each power confirmed all direct
signs and all product columns, including 210 missing words.

## Results

The temporal score retained **31,355** primes against a
matched expectation of **31,350.52** at n = 2 and **7,862**
against **7,835.64** at n = 4. Both lift intervals contain
one. Even with free sign evaluation and full reuse of the
power on retained rows, the arithmetic cost per recovered
prime increased by **.594%** and **.292%**. Both panels
failed the continuation rule. Retire this regression.

Training used 587,518 rows, including 46,041 proved primes
and 135 missing words. The evaluation sets had the following
sizes. The random expectation weights each known prime
by its own stratum's selected fraction.

| n | Rows | Missing | Primes | Strata | Slots | Matched hits | Mean prefix share |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 442,195 | 89 | 34,848 | 338 | 397,814 | 31,350.52 | 5.437% |
| 4 | 220,990 | 97 | 8,713 | 335 | 198,730 | 7,835.64 | 5.600% |

“Shuffled” uses permuted training outcomes. “Uniform” is
one random draw, which itself landed in the upper 1.46%
of the comparison at n = 2. Use the matched expectation
for evaluating each score. “Direct” prioritizes 16-bit
survivors after the common 14-bit screen.

| n | Rule | Hits | Misses | Recall | Primes per slot | Lift | 95% interval | Upper p |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | temporal | 31,355 | 3,493 | 89.976% | 7.882% | 1.000143 | 0.996636–1.003588 | 0.47330 |
| 2 | shuffled | 31,321 | 3,527 | 89.879% | 7.873% | 0.999058 | 0.995662–1.002431 | 0.71465 |
| 2 | octet | 31,348 | 3,500 | 89.956% | 7.880% | 0.999919 | 0.996265–1.003776 | 0.52400 |
| 2 | uniform | 31,467 | 3,381 | 90.298% | 7.910% | 1.003715 | 1.000642–1.006811 | 0.01460 |
| 2 | direct | 34,846 | 2 | 99.994% | 8.759% | 1.111497 | 1.111395–1.111601 | 0.00005 |
| 4 | temporal | 7,862 | 851 | 90.233% | 3.956% | 1.003364 | 0.996712–1.009624 | 0.17385 |
| 4 | shuffled | 7,819 | 894 | 89.739% | 3.934% | 0.997877 | 0.991276–1.004519 | 0.73635 |
| 4 | octet | 7,834 | 879 | 89.912% | 3.942% | 0.999791 | 0.992875–1.006486 | 0.53095 |
| 4 | uniform | 7,791 | 922 | 89.418% | 3.920% | 0.994303 | 0.988301–1.000109 | 0.94795 |
| 4 | direct | 8,711 | 2 | 99.977% | 4.383% | 1.111716 | 1.111373–1.111981 | 0.00005 |

The direct screen retained 387,571 and 193,823 rows.
Stratum quotas left 67 and 77 surviving rows outside its
selections and required 10,310 and 4,984 known composite
fillers. The two missed primes in each panel were among
the unused survivors. Every proved prime passed the
screen itself.

## Arithmetic per recovered prime

The matched reference used 4,026.08 and 16,094.10
squaring equivalents per expected prime. “Free” charges
only selected slots. “Continue” charges the signs'
prefixes on discarded rows too. “Restart” charges that
prefix again on selected rows. The uniform and direct
controls require no sign prefix. Negative savings are
increases in cost. These timings and arithmetic weights
are specific to the reduced panels. They give no basis
for revising the 100-million-digit search price.

| n | Rule | Free | Continue | Restart |
| ---: | --- | ---: | ---: | ---: |
| 2 | temporal | 0.0143% | -0.5935% | -6.0288% |
| 2 | shuffled | -0.0943% | -0.7027% | -6.1439% |
| 2 | octet | -0.0081% | -0.6160% | -6.0524% |
| 2 | uniform | 0.3702% | 0.3702% | 0.3702% |
| 2 | direct | 10.0312% | 10.0312% | 10.0312% |
| 4 | temporal | 0.3353% | -0.2922% | -5.8711% |
| 4 | shuffled | -0.2128% | -0.8438% | -6.4533% |
| 4 | octet | -0.0209% | -0.6507% | -6.2495% |
| 4 | uniform | -0.5729% | -0.5729% | -0.5729% |
| 4 | direct | 10.0489% | 10.0489% | 10.0489% |

## Reproduction

Use the [40-bit inventory](gfn_family_four_even_census.md#replay)
with the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_temporal.py live.bin
~~~

SHA-256 of selected temporal rows in ascending order as
little-endian unsigned 64-bit z, indexed by power.

~~~text
2 40cdd8ad857693e280b832e96b1a3986c5cc5773cc6a7699cd23771ab7089236
4 b125284c3ef8f114106d326f3e2961e9fa10b0ea7860f9db4e01314d7c67bf3d
~~~

The complete M4 run used 60.28 CPU seconds and 60.70
elapsed seconds with peak RSS 336,445,440 bytes. The
small development check used an additional 1.14 CPU
seconds. The following CPU measurements exclude startup
and the sampled direct arithmetic checks.

| Stage | Training | n = 2 evaluation | n = 4 evaluation |
| --- | ---: | ---: | ---: |
| Temporal extraction, including old octet | 10.647 | 7.961 | 8.759 |
| Fit both ridges and old table | .187 | | |
| Four selections including uniform | | .149 | .073 |
| Direct screen and selection | | .497 | .165 |
| Scoring and resampling | | .407 | .455 |

Loading, screening and splitting took another 1.064 CPU
seconds. Restoring the complete archived prime lists
took 15.241 and 12.486 seconds. Original inventory and
proof production were shared prior costs. No GPU or cloud
resources were used.

## Follow-up bound after seeing the direct hits

Could a better model beat the direct method at these same
quotas? Give the model every prime and the cheapest allowable
slots simultaneously. Give it free symbols and training.
Charge each rejected row only through X, before any of the
three subsequent squares. Also check the original full-prefix
charge. Compare with the measured direct hit count, keeping
the earlier free-screen convention. Derive a bound using only
strata, quotas and the total hit counts. Verify it against
the explicit cheapest-slot calculation on the independently
generated copy of the 40-bit inventory. This is a retrospective
test specific to the present panels.

Let M be the number of rows, S the number of slots, H the
proved primes and D the direct hits. Write $W_d$ for the
total direct full-test price. All seeds satisfy
$2^{39}\le z<2^{40}$, so each price $n\log_2(4z^4)$ is
below $162n$. In a height bin of width $2^{30}$ the prices
differ by less than

$$
4n\log_2(1+2^{-9}) < 3n/256
$$

by $\log(1+x)\le x$ and $\log 2>2/3$. Within a stratum
both prefix charges are constant, since the power of two
in z is fixed. Any other matched selection can exchange at
most $M-S$ rows with the direct selection, pairing rows
within strata. Its full-test bill is at least
$W_d-3n(M-S)/256$. Its rejected prefix work B is exactly
the charge on the direct method's discarded rows if they
had also been advanced to that power.

When $B>3n(M-S)/256$, even granting H hits, the alternative
cost per hit divided by the direct cost per hit is at least

$$
\frac DH\left(1+\frac{B-3n(M-S)/256}{162nS}\right).
$$

The verifier computes this bound by rational arithmetic.
As a check it also picks the smallest z values within every
stratum, using their actual logarithmic prices. It gives that
selection credit for every prime, regardless of which seeds
it picked. Both comparisons favor the hypothetical model.

| n | Rejected cost per row | B | Extra per hit, lower bound | Extra using cheapest slots |
| ---: | ---: | ---: | ---: | ---: |
| 2 | $v-4$ | 634,136 | .4854% | .4963% |
| 2 | $v-1$ | 767,279 | .5887% | .6018% |
| 4 | $v-4$ | 727,264 | .5408% | .5533% |
| 4 | $v-1$ | 794,044 | .5927% | .6062% |

Hence even a perfect predictor that computes X for every
row loses at the fixed quotas under this arithmetic proxy.
The result allows stopping immediately after X. It also
allows perfect reuse of that power. It applies to the two
reduced panels under the free direct-screen assumption.
For example, a fee of .48% of the direct full-test bill
would still leave the bound positive on both panels. A
cheaper feature available before X, a different quota or
a different screen requires its own calculation.

A repeat on the separately constructed inventory matched
the temporal selection hashes, hit counts, confidence
limits and controls. This repeats the same outcomes.
The run including the bound took 60.15 CPU seconds and
60.65 elapsed seconds, peak RSS 329,646,080 bytes.

~~~sh
probe gfn_family_four_sign_temporal.py check-live.bin
~~~
