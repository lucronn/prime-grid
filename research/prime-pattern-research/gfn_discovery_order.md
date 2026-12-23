# Order effects in matched three-way T4 measurements

## Diagnostic protocol · December 22, 2026

The [compact T4 protocol](gfn_discovery_middle_nine.md) was
fixed before launch. Its eligibility rules and execution order
stand. Before reading that result, define an additional check of
the assumption that one implementation leaves no timing effect
on the next. In a round of three distinct arms, an arm never
follows itself in slots two or three. Equal counts of each
permutation can still leave a systematic difference if thermal
or cache effects carry into the next measurement.

For each clock use the log of the duration at each of 18 scored
positions. Compare the six-pair equal-log result with two linear
fits. Both allow an arbitrary level in each round, slot effects,
a separate linear trend within each reversed pair of rounds,
a common quadratic trend in run position and a previous-arm
effect inside a round. The second fit also lets the previous
arm matter after a redraw, with separate coefficients. Give
each model constant effects for B and N relative to K. Use the
last warm-up arm as the predecessor of the first scored arm.

For a future measurement, minimize the larger squared weight norm
of the two second-fit contrasts. Require all six permutations,
opposite orders at each depth, equal first and second moments
of position and the same number of calls. Enumerate the previous
warm-up arm too. Check both contrasts with exact rational arithmetic.
Use equal-variance independent log errors for design comparison.
Check the earlier signed and current compact timings as diagnostics.
The fit with redraw effects has only one residual degree of freedom.
Use the original pooled timing and price tests for both decisions.

## Exact order comparison

For a future three-arm comparison with K ending warm-up, use

`BKN NKB NBK KBN KNB BNK`

in place of `KNB BNK NBK KBN BKN NKB` if measuring both
predecessor effects. The proposed order keeps all six paired
draws and the opposite order within each depth. It also keeps
the slot and position balances used in the original timing
checks. This change costs zero extra calls.

The [enumeration](gfn_discovery_order.py) checked every permutation
of the six orders. Twelve retained all constraints. Each of three
choices for the last warm arm gives a full-rank model, with six
ties for the minimum worst variance across the 36 settings.
An independent integer elimination reproduced the ranks, count
and optimum. The table gives the variance of each estimated log
ratio divided by the common per-observation log variance for
independent errors. Both rows use K at the end of warm-up.

| Order | Within-round predecessor only, B and N | Both effects, B | Both effects, N | Largest absolute weight with both |
| --- | ---: | ---: | ---: | ---: |
| Original | 7/15 | 29/8 | 13/8 | 7/8 |
| Proposed | 7/15 | 5/9 | 5/9 | 5/18 |

The worst variance falls by a factor of 6.525 **for the additional
diagnostic**. Both orders have variance 1/3 for the ordinary equal
log contrast under independent equal-variance noise. The result
concerns measurement precision. It gives zero credit against the
cost of a primality test.

### Calculation

Start the design matrix X with the indicators for B and N, then
six round indicators and two slot indicators. Add two within-depth
slopes in centered slot coordinates. The third slope is redundant
because their sum is already in the slot and round terms. Add
squared run position, then two indicators for predecessor identity
inside rounds and optionally two more at the start after redraw.
K supplies the reference for each predecessor term.

Use the first two rows of \((X^T X)^{-1} X^T\) for the two effects.
Multiplying these rows by X recovers the identity in the first
two columns and zero in every nuisance column. Every unbiased
alternative for a given coefficient differs by a vector orthogonal
to the columns of X, so its squared norm can only increase.
The implementation checks these identities as rational numbers.

### Additional sensitivity to serial correlation

Keep these ordinary least-squares weights fixed. For a stationary
error process with unit variance and lag-h correlation \(r^h\),
a row w has variance

\[
 V_w(r)=\sum_i w_i^2+2\sum_{h=1}^{17}r^h\sum_{i=0}^{17-h}w_iw_{i+h}.
\]

For every \(0\le r<1\), the proposed order minimizes the larger
of the two variances among the twelve orders ending warm-up with
K. Its B variance is at least its N variance. For each competing
order, at least one variance exceeds or equals the proposed B
variance throughout the interval. Each comparison is a polynomial
difference vanishing at 1 because contrast coefficients sum to
zero. Divide by \(1-r\), then expand in the degree-16 Bernstein
basis. Nonnegative coefficients certify the sign. The same test
shows the original B and N variances are at least 5 and 117/40
times their proposed values respectively. The minimum coefficients
in those comparisons are 29/216 and 0.

Unequal noise across slots can reverse the design choice. Under
independent errors with variances (1,4,1) in each round, the
proposed worst variance is 4/3. With K ending warm-up,
`BNK KNB NKB BKN KBN NBK` gives 2/3. The actual device noise
process is unknown.

## Observed sensitivity

The [earlier signed trial](gfn_discovery_signed_middle.md) used
the original order after renaming E to B and M to N. E's GPU
saving moves from +0.260102% with equal log weights to +0.088103%
allowing a previous-arm effect within each round and −0.051524%
allowing both effects. M gives −0.165368%, −0.138145% and
−0.180565%. The change of sign for E illustrates the wide range
of estimates supported by a single device trajectory. A model
with one residual degree of freedom offers weak evidence of any
particular cause. The original 0.5% timing decision stands.

The [compact trial](gfn_discovery_middle_nine.md) produced the
following percentages. Each entry gives a saving relative to K,
except the final row which compares N to B.

| GPU comparison | Equal log | Within rounds | Within and after redraw |
| --- | ---: | ---: | ---: |
| B vs K | −0.210908 | −0.152864 | +0.073810 |
| N vs K | −0.016372 | +0.054048 | +0.167897 |
| N vs B | +0.194127 | +0.206595 | +0.094157 |

Both implementations miss the timing threshold in every column.
N beat B directly on each of six scored draws. The fitted sizes
depend on how the experiment models the preceding arm. In
particular, the most flexible model reverses both signs relative
to K. These data cannot identify a sustained advantage over K.

### Reproduction

Use the [offline setup](gfn_discovery_prefix42.md#reproduction).
The order enumeration and prior signed check ran in 1.02 M4 CPU
seconds with peak 80,560,128 bytes. Independent checks used 0.13
CPU seconds. The two-receipt replay took 0.93 CPU seconds
with peak 80,379,904 bytes and reused the same timed data.
No additional device call.

~~~python
from hashlib import sha256
import json
from gfn_discovery_duration42 import RACE, TIMED
from gfn_discovery_order import search, sensitivity
import gfn_discovery_signed_middle_receipt as signed
import gfn_discovery_middle_nine_receipt as compact

search()
for name, reader, rename, pin in [
    ("discovery-signed-middle-484", signed, {"E": "B", "M": "N"},
     TIMED["discovery-signed-middle-484"]),
    ("discovery-middle-nine-484", compact, {},
     ("3b54c810ab954a5b9807eb309297b583",
      "8268cd73504d89d58f8a8995b2a52733df092c4726b4ccb8f3751a0c22033f13")),
]:
    attempt, digest = pin
    payload = (RACE / ("cuda-gfn-" + name) / attempt / "report.json").read_bytes()
    assert sha256(payload).hexdigest() == digest
    report = json.loads(payload)
    reader.read(report)
    sensitivity(report, rename)
~~~
