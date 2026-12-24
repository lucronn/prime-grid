# Independent checked visits on six matched prime candidates

## Protocol before the independent visits · December 24, 2026

The [million-step tests](gfn_family_four_sign_spans.md) alternated
primary steps and shared one measurement of the two check rows.
Their 42.22% elapsed saving includes that charge. They used smaller
moduli and only the two weighted signed inputs. Apply the same
optimization to the [matched fourth powers](gfn_family_four_sign_match.md)
with their specialized scalar arithmetic. Compare the two families
after both have received the speedup.

* Use all three signed weights and all three previously matched
  scalar controls. For each take its **own** first 12,641 Euler
  exponent bits at target size with two interval precisions. Replay
  after the leading one on 64 and 4,096 words. Use the first 1,552
  steps and seven more intervals of 1,584. This has the ordinary
  spacing but a short final verification program relative to a
  million-step span. Keep the sign, radix and all field sizes.
* Each visit builds fresh primary and verifier machines. Include
  plans, entry, primary, draws, sample copies, both live check rows,
  protected save and restart after the fourth interval, decode and
  verdict. Run the eight intervals consecutively. Compare the prior
  four-octet square, the four-column carry on that square, then
  also the four-column square in the second check row. Keep the
  first row and general products on the original arithmetic. Give
  the second row its own tables. Its upside at full spacing is
  limited by the .581323 seconds outside the primary in 48.437603
  seconds on the old two long replays, at most 1.201%.
* Compare all eleven fields and parity at every primary boundary
  and both verifier endpoints. Reject damaged checkpoint, zero and
  altered endpoints in the controls. Use UBSan on 64 words and
  verify the full prefix power by GMP there. At 4,096 words
  independently verify one additional square after each boundary
  using its actual next bit and exact quotient arithmetic. Use both
  ideal equations for signed inputs. These local tests supplement
  the two complete check equations.
* Rotate the first mode with weight and family, alternate the first
  family with weight and reverse all orders for a second pass.
  Require 10% lower primary and total CPU and elapsed time separately
  on all six inputs in both orders for the change to primary alone.
  Retain the checker optimization for timing only if its check
  time falls for every input on both clocks in both orders and
  pooled total time also falls on both clocks in each order. Report
  the family price ratios even if the modeled substitution fails.
  Weight by the published mix and also report the individual cases.
* Run one low-priority M4 thread with no new screening outcomes,
  GPU or cloud runs. Treat the results as CPU comparisons, keeping
  family supply, unknown prime yield, actual device execution and
  end-to-end proof costs separate.

## Measured result

Both orders passed both timing criteria. Across the six inputs and
two orders, the three independent visits took **47.019856,
31.835886 and 28.806740 elapsed seconds** in total per mode. The
primary change saved **32.293%** of visit time, and also using the
new square in one verifier saved **38.735%** against the original.
The scalar family benefited almost as much as the signed one.
On these inputs the signed arithmetic costs more than the scalar
control after both upgrades.

In the [comparison](gfn_family_four_sign_visits.cpp), Prior uses
the four-octet transform with the earlier carry, Primary adds the
[four-column carry](gfn_family_four_sign_carry.md) and Second row
uses the primary change plus a second set of fold tables to square
in the weight-two verifier. The [row interpreter](gfn_family_four_sign_interval.h)
takes its arithmetic as a template argument. Existing callers use
the original type. Each check row has its own mutable state.
Row time includes copying all eight samples, which are retained
for the external comparison. Total visit time includes constructing
and destroying the machines, both final verifier state copies,
setup of the per-visit fold tables, range checks and final verdict.
The input field list, labels, lift constants and compiled programs
are shared immutable inputs. The clock excludes program generation,
external comparisons and export of samples.

In the table the first three numbers are total visit seconds.
The next columns show reductions for primary arithmetic and total
visits going from Prior to Primary, then row time from Primary to
Second row. The last two compare total visits from Prior to Second
row. Each percentage uses pooled times.

| Clock | Family | Prior | Primary | Second row | Primary work | Visit | Rows | Combined | Speedup |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU | Signed | 24.415670 | 16.356920 | 14.883686 | 43.684% | 33.006% | 26.503% | 39.040% | 1.6404× |
| CPU | Scalar | 22.531467 | 15.459876 | 13.907786 | 41.975% | 31.385% | 26.681% | 38.274% | 1.6201× |
| CPU | Both | 46.947137 | 31.816796 | 28.791472 | 42.866% | 32.228% | 26.590% | 38.673% | 1.6306× |
| Elapsed | Signed | 24.464285 | 16.359731 | 14.898272 | 43.798% | 33.128% | 26.504% | 39.102% | 1.6421× |
| Elapsed | Scalar | 22.555571 | 15.476155 | 13.908468 | 41.971% | 31.387% | 26.710% | 38.337% | 1.6217× |
| Elapsed | Both | 47.019856 | 31.835886 | 28.806740 | 42.923% | 32.293% | 26.604% | 38.735% | 1.6323× |

A verifier did 3,215–3,216 squares and 94–96 products across both
rows for 12,640 primary updates. The million-step visit instead
pays for 3,850 check squares and about 1,380 products. The much
larger relative cost here explains the extra saving when changing
a verifier. It would be incorrect to apply that incremental saving
to a full span. The first row retains the older square, both rows
use the earlier product and one row shares the new primary square
implementation. A common software defect could affect both new
paths.

## Matched family costs

The [driver](gfn_family_four_sign_visits.py) prints each timing and
the original mix from the [matched comparison](gfn_family_four_sign_match.md).
Below use the [updated full-inventory scenario](gfn_family_four_sign_margin.md)
of 578,146, 773,155 and 179,093 jobs. The first three ratios in
each row are signed over scalar **total** times at each k. The
last two use this mix on the ratios of total and primary times.

| Order | Clock | Mode | k = 0 | k = 1 | k = 2 | Total mix | Primary mix |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Forward | CPU | Primary | 1.056586 | 1.062288 | 1.055895 | 1.059386 | 1.060070 |
| Forward | CPU | Second row | 1.061624 | 1.080195 | 1.089253 | 1.074239 | 1.079743 |
| Forward | Elapsed | Primary | 1.056606 | 1.062037 | 1.056003 | 1.059279 | 1.060098 |
| Forward | Elapsed | Second row | 1.061632 | 1.082527 | 1.092695 | 1.075823 | 1.082002 |
| Reverse | CPU | Primary | 1.054400 | 1.056453 | 1.062565 | 1.056393 | 1.051159 |
| Reverse | CPU | Second row | 1.062172 | 1.067149 | 1.060574 | 1.064499 | 1.063317 |
| Reverse | Elapsed | Primary | 1.053847 | 1.051614 | 1.062555 | 1.053738 | 1.047235 |
| Reverse | Elapsed | Second row | 1.062168 | 1.067341 | 1.060574 | 1.064595 | 1.063324 |

The smallest observed mixed premium on total time was 5.374%
elapsed, above the assumed 1.1852% advantage from one more bit
of screening even before charging the screen. This is a host
test of a proposed family substitution on three pairs. It
estimates neither GPU throughput nor prime yield. Selecting a
different subset for a cheaper screen would also change the mix.

## Correctness and resources

Let $P$ be the smaller test modulus. For each scalar control use
$C=4z^4$, $P=C^n+1$ and the leading bits of $C^{2^{21}}/2$.
The signed controls use the [two embeddings](gfn_family_four_sign_connected.py)
of their actual target norm. The extractor uses 12,833 and 12,961
bits of precision, including one additional step for audit. The
same input bits drive both lengths. All six endpoint sequences
matched in both orders at 4,096 words. The raw primary states
and both raw verifier endpoints agreed between the three modes
within each visit group. Each check used a distinct draw table.
Each primary restarted from the same seven protected planes
after update 6,304, discarding its live copy first.

Undo the shift and the unit weight using the [balanced tree](gfn_family_four_sign_spans.py).
The decoded X represents U times the ordinary residue. For the
next decoded Y check $UY=3^b X^2$ in the quotient, where b is
the next bit. At the scalar radix require the radical part to
vanish and the ordinary difference to be divisible by P. On the
signed cases test both ideal membership equations without assuming
an invertible radical coefficient. Adding one to Y failed the
check at every boundary. At 64 words, an independent GMP power
also checked every chunk and the entire prefix in all six cases.
At 4,096 words the 48 extra checks per order verify one step
each, alongside the two resident equations over each whole visit.
The tests cover the initial segments of six target exponents
on smaller moduli. All six target primalities remain open.

| Process | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Initial 64-word controls | 7.48 | 8.03 | 277,118,976 |
| Forward including controls | 64.81 | 65.30 | 274,317,312 |
| Reverse | 57.82 | 57.88 | 217,071,616 |

The two optimized batches used .018962 and .021379 CPU seconds
of Python preparation, then 1.520048 and 1.520014 CPU seconds
to parse and check the results. The process times include builds.
The repeated visits share a machine, so these are paired timings
with possible cache and frequency effects. Their timing criteria
are printed separately from assertion failures. Reproduce in
the [one-thread environment](gfn_family_four_flags.md#reproduction)
on Apple silicon. Pilots and additional replays cost extra.

~~~sh
probe gfn_family_four_sign_visits.py
probe gfn_family_four_sign_visits.py --reverse
~~~
