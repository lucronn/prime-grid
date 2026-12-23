# Timing and distinct phase lengths on the parity grid

## Protocol before repricing · December 21, 2026

The [parity price](gfn_discovery_parity_price.py) charges every
primary the largest of 61 bills at fixed rates, and retries at
the plain rate. The [two earlier V trials](gfn_discovery_direct_stress.md#what-the-two-t4-receipts-measure)
had slower mixed means on both devices. The parity receipt CLI
also discards its returned comparison result. Preserve the source
manifest and the preregistered gates, price both orders explicitly
and propagate the combined decision through the CLI. Check both
densities on the mean and worst round or half in each phase.
Use the original stress with 25% extra screening, 1 ms per redraw
and export and 160.2131 ms per span import. Report an extra
[integration sensitivity](gfn_discovery_middle_rates.md) with 5 ms
per redraw and export, 1 s per plan and 2 ms per additional exit.
Use 683 draws and 684 exports on every span of a primary or retry.
The original gate controls whether to seek a matched replication.

Separately charge the most expensive **distinct** primary jobs
over every possible subsequent screen and order. Keep all retry,
selection, proof and independent replay costs and both quotas.
Predict that this recovers over ten projected T4-years at the
inherited V rates. Precompute the two axes of the exponent with
directed rounding and verify the ambiguous cases at full precision.
Require the exact maximum for all 61 multipliers to match the prior
calculation. Compare with independent sums at inherited rates and
at 6.20 mixed, 6.10 plain ms. Check allocation ties, exhaustive
small prefixes, swapped phases, warmup drift, mispriced retries
and paired decisions that flip when pooling the two phases.
Use one low-priority CPU thread. The latest Colab request returned
Service Unavailable before assigning a device. Synthetic timings
are tests of the decision rule only.

## Cost bound for any distinct primary list

The [new calculation](gfn_discovery_parity_rates.py) saves 112.460242
and 113.946818 T4-years of excess provision at the two quotas.
That is 0.096962% and 0.097285% of the parity budgets at inherited
prices, or cost ratios of 1.000971× and 1.000974×. The same jobs
execute. The estimate gives zero measured time savings.

For a base \(C=dS\), write \(d=2^s u\), u odd. Let H be the
product of the [small proof sides](gfn_discovery_parity_price.py)
for u. The mixed and plain lengths are
\[
 x=\lfloor(N-2)\log_2 S+N\log_2 u-\log_2 H\rfloor,
 \qquad y=sN-1,\qquad N=2^{21}.
\]
The [census](gfn_discovery_parity_grid.md#census-and-candidate-supply)
assigns each distinct base to one position. Split S as the product
of the unscaled pair and triple. Put the last two logarithmic
terms on the pair axis. Round each axis down in units of
\(2^{-32}\) using 192-bit Arb enclosures. The fractional error
is below two units, so only the last bin before an integer can
require a second calculation. Zero positions needed this fallback.
All 61 minima and maxima agreed with the direct endpoint formula.

At positive rates m and p in ms per step each candidate costs
\(mx+py\) ms. For each of the six y values store the count
\(H_y(t)\) with mixed length at least t. Thus the count priced
at least z is
\[
 \sum_y H_y(\lceil(z-py)/m\rceil).
\]
Convert m and p to a common integer scale. Bisect to the largest
integer z with at least J jobs, for the funded quota J. Sum the
strictly more expensive jobs by the tail identity
\(t H_y(t)+\sum_{v>t}H_y(v)\) for the total mixed length at or
above t, and fill the remaining quota at z. This yields the exact
maximum \(L_J(m,p)\) over distinct J-element subsets, including
ties. Any shorter list also fits because costs are positive.
No assumptions about deeper survival within a price group enter.

Let \(a=1.05A\) for A retry grants. Repeated work is charged
separately at the slower phase, including a full span per grant.
The arithmetic price in T4-years is
\[
 \frac{L_J(m,p)+2^{20}a\max(m,p)}{31,557,600,000}.
\]
The old maximum calculation replaces \(L_J\) with J times the
largest bill. With a common rate multiplier both arithmetic
prices scale linearly. An independent implementation using
26 fractional bits grouped by total length and 2-adic valuation
agreed on all four reductions to twelve decimal places. At
inherited rates the last price groups used 9 of 11 and 4 of
6 equal bills, respectively.

## Matched prices

The [same two conditional schedules](gfn_discovery_parity_chain.md#comparison-with-the-revised-survival-estimate)
use 1,600,004 / 1,616,168 primaries and 3,187,193 / 3,219,315
retry grants. Comparison prices are 112,524.691365 / 113,642.000729
T4-years. All fees still include preparation, screening, recovery,
proof, 164 independent replays, and audit. Existing assumptions
about prime density, future screens, sustained performance and
incident rates apply.

| Price at 6.480088699 / 6.519932732 ms | Nominal | .99 density |
| --- | ---: | ---: |
| Repeated maximum, years | 115,983.717368 | 117,127.188281 |
| Distinct, years | 115,871.257126 | 117,013.241462 |
| Distinct with pilot stress, years | 116,564.669953 | 117,706.904676 |
| Distinct with integration stress, years | 116,655.127122 | 117,798.275667 |
| Uniform phase cut to tie, repeated maximum | 3.142137% | 3.134238% |
| Uniform phase cut to tie, distinct | 3.043088% | 3.034876% |
| With pilot stress, distinct | 3.673620% | 3.659329% |
| With integration stress, distinct | 3.755874% | 3.741583% |
| Hypothetical margin at 5% cut, integration stress, years | 1,368.198861 | 1,397.891105 |

Stress adds 25% to the full parity screen and 160.2131 ms per
import. Charge 1,367 redraws and exports per span for \(318J+a\)
spans with 1 ms excess per operation in the pilot and 5 ms in the
integration sensitivity. Integration adds \(J+a\) plan seconds
and 2 ms per extra partial-slice exit. The first 298 spans are
entirely mixed and their full 1,584-step intervals divide into
33-step slices. For the other 20 spans use 683 intervals and
one more exit for a possible phase split. A retry starting mixed
has space for that split within 683. The total cap is
\(13959J+683a\). [Exit bound](gfn_discovery_direct_stress.md#standalone-exits)

At 6.20 mixed and 6.10 plain ms the costliest multiplier switches
from 544 to 538 and distinct jobs remove 113.305905 / 114.783682
years of reserve. In an adverse synthetic example charging all
retries as plain shows a 17.349044-year surplus where the complete
calculation misses by 5.063834 years. At .99 density the same
error gives a 17.523775-year surplus versus a 5.114991-year miss.
Pooling observations in 33:32 proportions also reversed decisions
in both directions at both densities.

## Receipt and device decision

The [receipt command](gfn_discovery_parity_receipt.py) now returns
failure when either relative timing or the absolute campaign gate
fails. It reprices every d for pooled and upper phase observations
and reports the distinct integration price separately. The
preregistered gate uses the larger repeated-maximum bill with
pilot stress. At inherited phase proportions that requires a
uniform cut exceeding 3.772024% at nominal density, approximately
6.235658 mixed and 6.273999 plain ms.

The C and D controls execute parity with separate kernels. R uses
cooperative boundaries. All three share parity arithmetic, and the
pilot can qualify only a matched replication. For example, a stable
6.20 / 6.10 ms cooperative path with controls at 6.50 ms clears
both gates but runs slower than the two historical V means. A new
same-device comparison needs the incumbent V trajectory, a shared
pair of external controls, sustained warmup, independent checks
and charged checkpoint costs. The archived absolute rates and
ratios to the faster paired control should both be tested on the
same device. [Earlier sustained protocol](gfn_ring_sustained.md)

The second request (local file `budget.json`)
closed after 64.550 seconds with zero metered CU, zero assignments
and zero CU/hour. All 18 archived sources matched the pinned
manifest. The service returned no endpoint or timing report.
An independent meter read confirmed release.

The [offline commands](gfn_discovery_survival.md#reproduction-and-resources)
use the same low-priority prefix and the arguments below.

~~~text
gfn_discovery_parity_price.py
gfn_discovery_parity_rates.py
gfn_discovery_parity_receipt.py --self-test
~~~

The price, rate and final receipt runs used 3.37, 3.94 and 3.56 M4
CPU seconds, 10.98 summed elapsed seconds, peak RSS 175,128,576
bytes. The first receipt run used another 3.52 CPU seconds.
The independent price check used 1.98 CPU / 2.13 elapsed
seconds and 110,870,528 bytes peak. The tests covered 1,134 small
prefix sums, five invalid quota or rate controls, 24 damaged receipt
inputs, an unstable timing and a stable relative win that missed
the absolute budget.
