# Compact roots, carry conversion and a second witness

## Protocol · 2026-12-21

The current [matched price](gfn_coded_live.md#matched-cost-results)
charges 2,085,772.63 primary seconds for witness five. The
[two-term square](gfn_tail.md) has so far been timed with
witness three. Try transferring that improvement to five
and accelerating both with smaller tables and a cheaper
carry. At the mixed plan's worst composition, a 4% saving
on five alone would remove about 1,540 T4-years before
changes to the worst composition. A 2% saving on both
primaries would remove about 2,300 T4-years.

* Use D = 82,162,053 and then 77,137,917 with witness five.
  These are ranks 583,607 and 1 of the added 32-bit survivors.
  Recheck the input exponents with GMP and FLINT. Independently
  check the packed root reconstruction, both butterfly
  directions, and the conversion to the CRT weights. Test
  the new signed digit converter against ordinary division.
  Check the [widened reference bias](gfn_fused_scalar.md),
  scalar dispatch and accepted digit ranges. Stop on any
  arithmetic discrepancy.
* Compare the paired reference, two-term tail, two-term
  tail with ceiling-compressed roots and deferred final
  normalization, then the latter with the new digit converter.
  Keep six fields on every path. Use a separate 31-bit
  arithmetic engine as a reference and record its times.
  Confirm step 27 by direct GMP powering, and step 28 by
  an exact square and optional witness multiplication of
  the bounded step-27 representative. Check all lazy fields
  and parity after initialization, steps 27 and 28 and
  every timed block. Check against the wide reference at
  initialization, both seed steps and after blocks 1, 4
  and 8 of each phase. Reject altered parity and fields.
* Time eight 48-step blocks using actual exponent bits
  from step 28 to 412. On the resulting dense input time
  another eight blocks of plain squaring. These last blocks
  sample the long suffix. Use balanced four-arm orders in
  each half and reverse order on the second input. Use
  one supervised T4 per input, 145 seconds maximum each.
  Check the receipt, source hashes, device, order, steps,
  positivity, check lines and released state offline.
* Require at least seven wins out of eight per phase and
  at least 2% lower weighted time in each half relative
  to paired with lower maxima in both phases. Require a
  compact variant to beat the two-term arm by at least
  1% in each weighted half, six wins per phase and lower
  maxima. Advance successful variants to a second input.
  If compression passes the two witness-five trials,
  check it at witness three on D = 90,999,989 and then
  77,137,957, with the same independent gates. Require
  both trials for any timing credit on each witness.
* Weight mixed and plain by 110,894,726 and 222,298,111
  steps. As in the earlier study, take the largest observed
  block time, historical paired time scaled by the mean
  ratio and historical paired time scaled by the peak ratio
  for each phase across both runs. Select the qualified
  version with the lowest resulting weighted cost. For
  three also require the same floor relative to its
  adopted two-term rates. Require a lower resulting cost
  to replace an existing price. Keep admission quotas,
  proof, screening, worst retry prices and all previous
  verification charges including a generic product for
  each possible base-five correction bit. Recompute the
  worst mix of admitted jobs. Report separately the effect
  of adding 2% to the new primary time. No extrapolation
  of candidate yield from these prefix checks.

## Separate carry trial · before witness-three timings

On the first witness-five input the compact table by
itself lost to the two-term control. Adding the faster
converter improved every block relative to compression
alone. The combination missed the required gain over
the two-term control. Retain the original table for a
separate comparison on D = 90,999,989 with witness three.
Compare paired, two-term, two-term with the fast converter,
then the same converter with deferred normalization.
Keep the controls, order balance, block lengths, input
checks and pricing above. For each new arm require both
the paired and two-term gates. Report the direct difference
between the two new arms as a diagnostic.

Only if at least one new arm passes, repeat with reversed
order on D = 77,137,957. Require the same arm to qualify
on both. Apply the absolute peak and both sets of ratio
floors before choosing the lower cost. Preserve any
replicated two-term saving on five, without transferring
the converter gain across witnesses. A 2% change on three
alone would affect about 1,570 T4-years at the former
mixed composition.

## Arithmetic

For one of the six odd primes \(q<2^{30}\), let
\(R=2^{32}\) and \(0<w<q\) be a transform root. The
[compact table](gfn_compact.cuh) stores \(k=\lceil Rw/q\rceil\).
Since \(q\) is odd, \(Rw/q\) cannot be integral. It follows
that \(\lfloor kq/R\rfloor=w\), and \(k-1=\lfloor Rw/q\rfloor\)
is the original floor quotient used by the folded square.
The ceiling fits a word because \(w\le q-1\). This fits all
six root arrays in 48 MiB compared with 96 MiB for the pairs.

Let \(0\le x<R\). The product
\(y=xw-\lfloor xk/R\rfloor q\) lies strictly between
\(-q\) and q. Indeed \(xk/R\) exceeds \(xw/q\) by less
than one, and rounding down loses less than one.
The unsigned machine subtraction gives y modulo R.
On a forward butterfly take \(a,b\in[0,4q)\) and set
\(c=(a\bmod 2q)+q\). The outputs \(c\pm y(b)\) lie
in \([0,4q)\), so unsigned wrap returns the intended
values. On the inverse side \(a,b\in[0,2q)\). Use
\((a+b)\bmod 2q\) and \(q+y(b+2q-a)\), both below
\(2q\). These give the original butterflies modulo q.

Keep the final inverse values below \(2q\) until the
carry. In the archived weight operation, the high words
of \(x\cdot\mathrm{scale}\) and \(m q\) are both below
q for any unsigned x and m because the scale is below q.
Their difference lies in \((-q,q)\). With
\(m=x\cdot\mathrm{scale}\cdot q^{-1}\bmod R\), the two
low words cancel and the existing conditional correction
returns the canonical residue. This removes 25,165,824
normalizations per step. A [second conversion](gfn_fast_residue.md)
after the carry splits each digit at bit 53 and removes one
wide product and one correction per field.

The [root controls](gfn_compact_host.py) used all 12,582,912
roots, 12,697,356 forward and 12,608,256 inverse butterflies,
228,888 signed two-term squares and 25,216,512 weight
comparisons. The run exercised 5,295,948 negative products
and 16,060,961 noncanonical outputs. All matched, and all
wrong floor decodes and perturbed CRT inputs failed.
Independent vector checks agreed. The new converter matched
156,384 exact residues.

The [witness adaptation](gfn_five_sources.py) changes the
seed, selected multipliers, validator and wide bias in the
generated payload. The [driver](gfn_compact.cu) explicitly
uses the chosen witness in every timed block. At D divisible
by three and coprime to five, the test number is 17 modulo
20 and five has Jacobi symbol minus one. Step 27 already
exceeds N on both witness-five inputs. Direct unreduced
powers at this step occupy 385,051,866 and 369,410,775 bits
respectively, each below the corresponding \(N^2\) size.
Step 28 is checked using the decoded representative from
the previous step to keep the difference below \(32N^2\).
The wide carry uses a \(2^{25}\) third-digit bias while the
lazy bias stays \(2^{24}\). Six generated payloads agreed
with the earlier [host-verified carry](gfn_fused_scalar.md).
The host dispatch checks covered 81 calls including wrong
scalar requests. Full GMP powers checked using FLINT matched
the 413-bit exponent heads for all four planned inputs.

## Witness-five timings

The first two runs used full-width arrays on a Tesla T4.
Each row gives the mean milliseconds per step for eight
mixed blocks followed by eight plain blocks, with 48 steps
in each block. Both inputs passed the GMP seeds, the 19
field and parity comparisons, all nine comparisons with
the separate wide engine and the mutation controls.

| Engine | 82,162,053 mixed | Plain | 77,137,917 mixed | Plain |
| --- | ---: | ---: | ---: | ---: |
| Paired | 5.481658 | 5.579118 | 5.491596 | 5.626016 |
| Two-term | 5.230924 | 5.336895 | 5.252886 | 5.394452 |
| Compact table and deferred reduction | 5.338481 | 5.429212 | 5.360265 | 5.480394 |
| Compact with fast conversion | 5.156834 | 5.291557 | 5.204681 | 5.344223 |

Two-term won all 32 blocks, saving 4.41806% and 4.19155%
against paired. Compression and deferred reduction together
cost 1.83697% and 1.74062% relative to two-term. The new
converter saved 2.82082% and 2.62172% against the compact
arm alone, winning 32 of 32. Against two-term the combined
changes saved 1.03568% and .92673%. They won 5/8 and 6/8
blocks in the first run and 6/8 and 5/8 in the second.
The weaker weighted halves saved .92488% and .75062%.
Reject the compressed table for timing credit.

The first allocation request returned HTTP 503. The
supervisor reconciled the empty assignment list before
retrying. The first successful run recovered a timed-out
poll from the same worker. On the low input, the assignment
disappeared from the list before the usage meter cleared.
The controller exited during reconciliation. The saved
report arrived at +93.759 s by local file time. An
independent review confirmed all 19 source hashes against
the original assignment and both local hashes of the
report agreed. The controller lost its in-memory live
meter checks, received timestamp and report digest.
Exclude this run from calibration. The supervisor now
persists the receipt before attempting release. A simulated
release failure retained the timestamp, checks and digest.

With the incomplete receipt included for sensitivity only,
the witness-five primary would cost 2,006,903.87 seconds,
giving 128,970.74 T4-years in the mixed two-code model.
Use a fresh complete repeat of the same case for pricing.

### Accepted replication

The fresh run at 77,137,917 gave the following pairs of
mixed and plain mean step times, in ms.

| Paired | Two-term | Compact | Compact with converter |
| --- | --- | --- | --- |
| 5.768518 / 5.929228 | 5.516725 / 5.673367 | 5.598843 / 5.771910 | 5.494195 / 5.681577 |

The repeat passed the same arithmetic checks. Two-term
won 8/8 in each phase, saving 4.33149% overall and
4.21673% and 4.44400% in the two halves. Compression
cost 1.65581% against two-term. Adding the converter to
compression saved 1.66420% against compression alone and
.03595% against two-term. It lost five plain blocks and
its worst plain block was slower than the control.

For the two accepted runs the first input's peak ratios
set both floors, 5.95359977438 and 6.05351673548 ms.
The [offline replay](gfn_compact_replay.py) and independent
calculation give **2,005,908.151 primary seconds** on five
compared with 2,085,772.633. That saves 79,864.48 seconds
or 22.18 GPU-hours (3.82901%) per maximum-length power
in the model. The archive checks rejected altered order,
two altered comparison lines, an altered plain word and
a missing completion marker.

### Matched portfolio with two-term on both witnesses

Keep the [original admission prices](gfn_witness_budget.md#shortage-proof)
and [pooled retry charges](gfn_coded_live.md#matched-cost-results).
At the new execution costs the worst mixed allocation moves
from (1,237,935, 583,607) to (1,661,313, 177,253).
The base-five job costs more in absolute terms but less per
unit of admission budget. Thus the maximum occurs exactly
at the premium quota. If the execution cost of five ever
falls below three, n jobs of type three maximize the bound
since each replacement costs less. The [integer calculation](gfn_retry_pool.py)
also allows this corner. Direct enumeration confirmed the
change in maximizing allocation. Taking savings times the
previous number of five jobs would overstate the effect.

| Mixed check schedule | Previous T4-years | Revised | Saving | Speedup | +2% on new primary |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nine separate | 133,035.27 | 132,040.95 | .7474% | 1.00753× | 132,300.22 |
| Nine joint | 131,636.20 | 130,645.48 | .7526% | 1.00758× | 130,901.16 |
| Seven, one code | 130,147.15 | 129,371.65 | .5959% | 1.00599× | 129,596.98 |
| Seven, two codes | 129,761.73 | 128,965.15 | .6139% | 1.00618× | 129,190.49 |

The two-code design has CPU checks. The one-code design
also has a short GPU comparison. The mixed plan keeps
35,840 Mersenne tests and up to 1,838,566 generalized
Fermat tests. Its modeled probability floor .500087571737
includes the same two execution allowances. The fixed
5,563.79 years cover the Mersenne plan, screening, proof
and independent replay. The worst composition fits the
32-bit inventory. Its deeper supply, the prime probabilities,
throughput over entire powers and incident rates remain
unmeasured. Each T4 comparison covers 384 actual exponent
steps after initialization and 384 plain benchmark steps.
Neither completes a power.

## Isolating the carry on witness three

At D = 90,999,989 the four engines agreed at all
19 checkpoints and passed the independent wide, GMP
and mutation controls. Times are mean ms per step.
The last columns compare with the original two-term
engine using the full table.

| Engine | Mixed | Plain | Wins, mixed / plain | Weighted saving |
| --- | ---: | ---: | ---: | ---: |
| Paired | 5.275323 | 5.363333 | 0 / 0 | |
| Two-term | 5.025824 | 5.120037 | | |
| Two-term with converter | 5.212818 | 5.269878 | 2 / 2 | −3.18759% |
| Converter and deferred normalization | 4.987526 | 5.068347 | 5 / 4 | .92820% |

The combined changes beat paired by 5.48540%. Against
two-term the weighted halves saved .88318% and .97292%.
The mixed peak increased from 5.1984215 to 5.1991086 ms.
Both variants missed the required gates, so stop after
one input and keep the existing price on three.

Deferring normalization saved 3.98865% relative to the
converter alone, winning all 16 blocks. This comparison
holds the new converter fixed. The untested combination
is the original two-term carry with just the inverse
normalization deferred. The arithmetic argument above
applies to it as well. Measure it directly before assigning
any time saving.

## Trial records

The [T4 supervisor](gfn_compact_t4.py) recorded zero
assignments and zero CU/hour after each release. The
full interval from request to confirmed idle includes
reconciliation. The controller's ceiling-rate estimates
sum to .262348 CU including .023532 for a failed request
that never received a GPU. The paid balance stayed at
zero, with zero metered CU. The three admitted reports
have 19 checked source hashes each.

| Case | Seconds to idle | Build | Trial | Live meter checks | Estimated CU |
| --- | ---: | ---: | ---: | ---: | ---: |
| Allocation failure | 64.179 | | | | .023532 |
| Five | 138.365 | 11.609 | 68.013 | 15 | .050734 |
| Five low, excluded | 328.556 | 11.194 | 66.074 | unavailable | .120471 |
| Five low, repeat | 103.023 | 12.331 | 68.291 | 31 | .037775 |
| Carry three | 81.371 | 11.030 | 57.751 | 27 | .029836 |

The archived case names identify directories under
`race/cuda-gfn-compact-<case>`. Report SHA-256 values
are listed with attempt IDs. The excluded run uses the
independently computed local digest.

~~~text
five e93840bd23864dcf9c59f2c898d5e6f1 616f89897d09f7e1c7f8829e41541eade8803720dafc9dbb7c6d9cfcbc2e1828
five-low 122e8968160f4ddeb9f513dfff67ef3e 38cd5e64790ea6e5b91bdf0788d365094fc901cdd7aca7e2cdc4af490ee11e9c
five-low fb1227fa0d4343daae272ce09133ae68 6e1f667d8b07f6608beec2c38b2bde83e1137055ac2d80dd122c3a0fd022b6fb
carry-three ac0e6f3674d64a4a8eb71a8707f57945 d588eb05060cec96f9ac94cab1b2ad122d58bdc0728e5efd287a72e161be9778
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_compact_replay.py --five e93840bd23864dcf9c59f2c898d5e6f1 --five-low fb1227fa0d4343daae272ce09133ae68 --carry-three ac0e6f3674d64a4a8eb71a8707f57945
~~~
