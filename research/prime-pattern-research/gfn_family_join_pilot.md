# What does a matched arithmetic pilot tell us about the fourth-power search?

## Protocol fixed before assignment · December 24, 2026

A [public trial](gfn_family_peer_t4.md) obtained a free T4 after
the earlier allocation failures. Permit one new supervised zero-balance
request with automatic release and the existing 840-second work window.
Use the [optimized worker](gfn_family_join_timing.py) with manifest
`9e7af9a6a3ab4f0af33bae503382cc9c65a8f1adc4696c5a17f5159869371e71`.
Hold the [eight-pair schedule](gfn_family_four_timing.md), all source
and device pins, 48 fault controls, 18 ordinary checks and thermal
and drift rules fixed. Both inputs are known composites. End the device
test on unavailability, an incomplete receipt or a failed check.

Use [mixed intervals](gfn_family_four_timing_score.py) 2 and 3 only
for a relative price. The pilot's K uses the staged B mixed control
from the [recent comparison](gfn_family_peer_t4.py). The plain
intervals 4 through 7 also use this staged control. The
[budget for plain work](gfn_family_column_coverage.md) instead
comes from the historical K implementation. Treat plain results
as diagnostics. Check clock sums independently. Flag any scored
temperature below 74 °C or drift over 2% on either clock in either
phase. Keep all observations.

Use the [matched terminal model](gfn_family_join_height.md) at both
relative yields and all 49 depths with the width screen. Preserve
the original class ordering, delivery and retry budgets, proof and
independent replay. Compute the additional funding required if only
eligible mixed time changes. Charge positive overruns above the
static projection on any distinct subset of the public inventory.
Also test a 3% premium over the incumbent on every other arithmetic
rate including retries. Report break-even and 1% saving thresholds
against the matched incumbent even if allocation fails.

For device evidence use the worse of pooled GPU and host ratios
and separately the worse order or peak step time relative to the
incumbent price. Charge overruns for setup and boundaries. Hardware
confirmation needs an independent allocation, representative long
runs and a matched plain control. Adoption also needs screen and
prime yield evidence. Use only one low-priority numerical thread locally.

## From a mixed-step rate to a total cost

The [cost replay](gfn_family_join_pilot.py) reuses all 49
[terminal-model plans](gfn_family_four_roots_price.py) at each
of the two assumed yields. Each plan funds $k$ primaries. Use
the original order and charge positive overruns in a separate
reserve. This avoids assuming that the price order stays fixed
when only one phase changes.

For each of the 337 classes let $m_i$ be its eligible mixed
charge before the multiplier, $o_i$ its other primary arithmetic
and $u_i$ the count of uncovered mixed steps. For any one of
these quantities v, let $L_k(v)$ be the sum of its k largest
values across the 4,093,353 distinct shallow survivors. If t is
the kth largest value, then

$$
L_k(v)=kt+\sum_i n_i\max(v_i-t,0),
$$

where $n_i$ is the class size. This follows by assigning t to
each slot and adding the excess for every entry above t. The
calculation checks the identity against direct allocation in
descending order. The quantities are nonnegative, so the bound
also covers partially filled lists. Taking a separate maximum
for each component can overstate the reserve.

Write $a=492295285250/489359784594$ for the static ratio, $r$
for the eligible mixed multiplier and $s\ge a$ for all other
arithmetic including raw retries. With incumbent mixed and raw
prices M and R in milliseconds, fund the following extra primary
time rounded up to a whole second.

$$
L_k(m)(r-a)_+ + L_k(o)(s-a) + L_k(u)(rM-sR)_+ .
$$

The last term covers even the case where the mixed price
exceeds the raw charge on uncovered steps. Each retry uses
the raw worker. Charge the retry increment separately at
$1.05$ times the number of grants times $2^{20}R(s-a)$.
Every measured setup excess is reserved once per primary and
premium retry. For boundary overruns, allow 683 draws with
refresh, 684 publications and one restore for every one of
318 primary intervals and each premium retry.

Each fixed-depth funding requirement is monotone in r. Deduct
fixed costs and retain only the whole seconds of headroom for
extra primary work. Invert the two linear segments meeting at
$r=sR/M$. Take the largest affordable r across the depths.
The replay checks the bill there and $10^{-15}$ above, or
checks all 49 bills at the static floor when the target is
already out of reach. The floor grants no credit for faster
mixed work. All estimates below depend on sustained rates,
deep supply and prime probabilities.

### Why use paired intervals?

Four earlier 9,504-step runs on the same d = 484 composite
used the incumbent mixed kernel. The GPU totals were
[35,616.147949 and 30,063.307617 ms](gfn_family_column_middle.md),
[39,661.030763 ms](gfn_family_ordinal_t4.md) and
[33,942.949220 ms](gfn_family_peer_t4.md). They span
3.163–4.173 ms per step. The planning price of 5.269105334318
ms comes from applying successive time ratios to an earlier
charge. Comparing a new absolute rate to that price would
assign the proposal the benefit of a potentially faster device.
The same GPU, schedule and checkpoint boundaries make the
within-run ratio more informative. These short runs still
cover only a small part of a full test.

## What happened on the T4

**The trial failed both timing checks.** All 18 comparison
endpoints agreed, all 48 deliberate faults were caught and
the device images matched. The scored mixed phase went from
51 to 58 °C and the plain phase from 58 to 69 °C. Every scored
reading was below 74 °C. Proposal mixed time rose 2.819% between
halves. Plain times rose 6.143% on the control and 5.266% on the
proposal. The limit was 2%. Keep the current planning estimate
of **93,490.705158 conditional T4-years**.

The [complete timing output](gfn_family_join_pilot.txt) includes
both warm-up pairs. Below, elapsed time includes draw, refresh,
export and restore only in the last two columns. Times are ms.
K is the current mixed worker and B the fourth-power proposal.

| Phase | Steps per arm | K GPU | B GPU | K host | B host | K inclusive | B inclusive |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed | 3,168 | 9,471.465332 | 9,532.265137 | 9,471.302637 | 9,532.096796 | 9,527.478284 | 9,588.737885 |
| Plain | 6,148 | 19,614.910156 | 19,769.052734 | 19,614.542723 | 19,768.678360 | 19,737.287095 | 19,891.193291 |

The mixed GPU premium was **0.641926%** and the host premium
0.641877%. The staged plain GPU comparison gave 0.785844%.
With setup included, the entire scored script took 1.083903%
longer on the proposal. Its 302.420918 ms setup exceeded the
204.122262 ms allowance by 98.298656 ms. Draw plus refresh,
export and restore peaked at 22.574132, 6.152286 and 7.721973
ms respectively, within the existing charges. The largest mixed
proposal reading was 3.050738 ms per step.

### How large is the order effect?

The proposal used **0.415% less** GPU time when it went first
and **1.692% more** when it went second. Both pairs replay the
same mixed interval with separate draws. A diagnostic after
seeing the drift shows why pooling cannot settle the sign.

Suppose the only nuisance is a common nondecreasing time per
step and a constant proposal multiplier r. For observed times
$(B_1,K_1,K_2,B_2)$, removing that multiplier must leave

$$
B_1/r \le K_1 \le K_2 \le B_2/r .
$$

Since $K_1\le K_2$, every r from $B_1/K_1$ through $B_2/K_2$
fits exactly. The implied GPU premium interval is −.414930%
to +1.691552%. On the host it is −.415083% to +1.691609%.
Both include zero and cross the 1% campaign saving threshold
at nominal yield. This is a compatibility calculation under
a simplified slowdown assumption. It assigns no probabilities.

### Conditional campaign sensitivity

These are costs of the reserved schedules if each short-run
multiplier transferred to sustained work. The paired control
under the same height and terminal assumptions costs
**93,289.870675 T4-years** for 1,578,848 primary jobs. The
fourth-power schedule at 84.375 bits uses 1,548,532 primary
jobs and 3,084,904 retry grants at nominal yield, or 1,564,182
and 3,116,006 at .99 yield. All scenarios choose that depth.
The modeled delivery target is .500089126765061.

| Relative yield | Other premium | Break-even mixed premium | Mixed premium to save 1% | Pooled T4-years | Saving | Speedup | Adverse T4-years | Saving | Speedup |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .599866% | 2.004513% | .892038% | 92,147.233130 | 1.224825% | 1.012400× | 93,027.476374 | .281268% | 1.002821× |
| 1 | 3% | 1.739895% | .627420% | 92,369.136457 | .986961% | 1.009968× | 93,249.379701 | .043403% | 1.000434× |
| .99 | .599866% | .911173% | Below floor | 93,061.838680 | .244434% | 1.002450× | 93,950.841075 | −.708513% | .992965× |
| .99 | 3% | .647346% | Below floor | 93,285.280044 | .004921% | 1.000049× | 94,174.282439 | −.948026% | .990609× |

At the static charge for other phases, the pooled sensitivity
saves 1,142.637545 T4-years at nominal yield. The adverse order
still saves 262.394301 years. If relative yield is 1% lower, that
same adverse comparison costs an extra 660.970400 years. The old
reader's pooled relative flags both passed. They omit the failed
temperature and drift gates.

The [trial](gfn_discovery_rotated_trial.cu) performs both long
independent checks after timing. A subsequent experiment could
compute and cache reference images before timing, then compare
each cold restart against the corresponding image. This would
use the existing verification work to warm the device. Four
distinct reference endpoints per arm suffice for the nine
checks per arm. The device still needs to reach steady state.
This scheduling idea has no timing credit.

## Reproduction

Use the [40-bit inventory and both rank files](gfn_family_four_even_census.md#replay)
in the [pinned single-thread environment](gfn_direct_sass.md#reproduction).
The first command checks all public timing rows and recalculates
the prices offline. The second additionally checks source,
native images, dispatch constants and metering with access to
the original local archive and google-colab-cli 0.8.1.

~~~sh
nice -n 19 python -B gfn_family_join_pilot.py live.bin ranks.bin check-ranks.bin --trial gfn_family_join_pilot.txt
nice -n 19 python -B gfn_family_join_timing.py --verify b18e8ab3ad8c466396e8ee5f5f21471a
~~~

* Source manifest `9e7af9a6a3ab4f0af33bae503382cc9c65a8f1adc4696c5a17f5159869371e71`
* Archived report `d0787310823152889be0d182108dd1589043a42f20fdadaa5681ed75fa6937b0`
* Public timing log `803a8a4437fa77269fce94b63ae5ed74a99425e5a2479c1632ecee0190407bdc`

The 73-line log matches the verified report's trial field
byte for byte. Both readers agreed on GPU and host totals.
The seven control text digests all match the current mixed
build. The local preflight passed 8,192 coefficient checks,
4,733 reduced transitions and 40 damaged log controls.

One supervised free T4 took 29.222 seconds to build and
554.029 seconds for the trial including verification. The
report arrived at 596.235 seconds. The endpoint cleared before
the account meter. The same assignment reconciled at 925.329
seconds with 162 recorded checks, zero assignments, zero rate
and zero balance. The elapsed estimate was .339287 CU including
the delay. Actual metered usage was zero.

On one low-priority M4 thread, preflight took 9.28 CPU /
11.57 wall seconds. The request including another preflight
and supervision took 74.38 / 675.86 seconds to the initial
release timeout. Reconciliation used a further 1.75 CPU
seconds. Offline verification used 1.38 / 1.59 seconds.
The pricing pass used 21.23 / 21.88 seconds and 440,729,600
peak resident bytes. Development checks, the separate
slowdown calculation and repeated runs are additional.
