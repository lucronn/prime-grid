# Fewer transform stages per generalized Fermat square

## Protocol · December 21, 2026

The [current mixed search](gfn_screen.md) spends about 120,520 of
141,860 projected T4-years on generalized Fermat jobs. The
[capped extension](gfn_screen_cap.md) also spends most of its time
there. Test a change that applies to the repeated square in both
parts of the proof exponent. Hold the six fields, transform length,
row order, digit bound and carry kernel fixed. Use D = 90,999,989
and the [previously checked exponent prefix](gfn_prepare.py).

The primary change replaces the final two splitting levels, individual
squares and first two inverse levels with four-coefficient squares.
The [reference](../eff-prime-search/quartet_lazy.cuh) already folds
one level. Also test a two-coefficient version to separate the effect
of accumulating products before reducing. Keep the same 256 threads
and launch bound of three blocks per multiprocessor. Compare time
per whole step including both column kernels and carry.

* Check both implementations on the host against integer polynomial
  squares on all six fields, using boundary pairs, random lazy
  representatives, both signs and wrong-answer controls. A separate
  review checked 240 triples of transform roots and 5,760 four-term
  squares against the original butterflies. Reject any discrepancy.
* Run one supervised Tesla T4 comparison with a 145-second ceiling.
  Recheck the archive offline. Compare every output field and parity
  byte against the paired reference at steps 27, 28 and after each
  timed block. At steps 27, 28, 92, 412, 476 and 796 check for
  equality modulo the full integer with a second engine using the
  six 31-bit fields. Require GMP to verify the initial two states.
  Reject a field mutation and a parity mutation. Verify release.
* Time six 64-step blocks from the actual exponent through step 412,
  then six 64-step plain blocks on the dense residue. The second
  phase samples suffix cost. Use all six orders per phase. In each
  three-block half, each engine appears in each timing position
  once. Weight the two phase means by 110,894,726 and 222,298,111
  steps. Require at least 2% less weighted time in each half, at
  least five wins in six per phase and a lower maximum in both
  phases to advance a variant to replication. A second assignment
  with independent inputs is required to adopt a timing improvement.
* Reprice the fixed 69-bit plan at each set of observed peak block
  times, including the baseline from this same device, fixed costs
  and 10% verification provision. Also show the effect of the paired
  ratios on the reference prices. Keep the original budget pending
  validation. These timing blocks provide zero completed prime tests.

## Arithmetic

For R = 2^32 and one field q below R/4, set t to the signed parent
root in the packed table. The final four entries are the coefficients
of a polynomial modulo X^4 − t. Write C = tc and D′ = td in the
field. The [four-term implementation](gfn_tail.cuh) computes

~~~
a² + cC + 2bD′
2(ab + cD′)
b² + 2ac + dD′
2(ad + bc)
~~~

Apply Montgomery reduction to each accumulated sum and double
the result. The doubling restores the scale of the skipped
unnormalized inverse level. Each consecutive pair of groups uses
the two signs of one parent weight. The two-term control uses
a² + b(tb) and 2ab without doubling after reduction.

Canonicalize a and b in the four-term version. Keep c and d
below 2q. For a negative root, use 2q−x before applying the
positive Shoup weight. For an input y at most 2q, the quotient
truncation leaves a residual below q(1+y/R) < 1.5q. Thus the
four unsigned sums are below (7,8,8,8) times q² respectively.
For the two-term version even a,b below 2q give both sums below
8q². In both cases the high word is below 2q. Since q is 1
modulo 2^22, its inverse modulo R is 2−q. Subtracting the high
word of the low-word correction after adding q leaves a value
below 3q. One subtraction of 2q when necessary restores the
inverse input range. The four-term version reduces again to
below q before doubling. No change to the CRT scale is needed.

## First trial and replication protocol

All fourteen saved checkpoints passed on D = 90,999,989. The
two-term and four-term methods won 12/12 blocks each against
the paired control, with 4.3523% and 4.2010% less weighted mean
time respectively. The two-term method leads on mean time, the
four-term method on weighted peaks. Both cleared every replication
criterion. The T4 was released with zero metered compute units.

Repeat both on a new assignment for D = 77,137,957. This input
passed the 40-bit screen and has 109,894,697 mixed steps. Use its
own independently regenerated 413-bit prefix. Reverse the three
engines within every timing block. Retain the six orders per
phase, all correctness checks, time limit and gate. Keep the
same upper-end step weights for model comparisons across trials.
Recompute the timing percentage at the actual input weights too.

For a variant that passes both trials, take the **largest** of
the ratios to paired mean and paired maximum, separately for
each phase, over both assignments. Apply those ratios to the
historical paired rates, with the slowest absolute observed peak
of the variant in each phase as a floor. Select the lower weighted
time among qualifying variants. Also price the original and
extended [capped lists](gfn_screen_cap.md) at fixed quotas. For
the latter withhold speed credit for all 320,000 possible extra
base-five inputs. Hold the 10% provision and all fixed reserves,
and check that the existing five-error recovery calculation still
fits. Require a drop in total modeled cost at matched odds.
Use this as a conditional projection based on short blocks.

## Replicated results

Both assignments passed all 14 state comparisons, all six wide
comparisons, the independent GMP seed checks and the two damaged
state controls. The [host oracle](gfn_tail_host.py) checked 27,360
polynomial squares and 82,080 coefficients, rejecting 48 mutations.
The 413-bit prefixes also matched independent full GMP and FLINT
computations of both odd powers. The second input has exactly
100,000,000 decimal digits and the first has 100,301,039.

| Odd base D | Method | Mixed mean ms | Plain mean ms | Mixed peak ms | Plain peak ms | Weighted reduction |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 90,999,989 | Paired | 5.68311 | 5.80441 | 5.75738 | 5.87966 | — |
| 90,999,989 | Two terms | 5.43005 | 5.55464 | 5.50162 | 5.62240 | 4.3523% |
| 90,999,989 | Four terms | 5.46536 | 5.55009 | 5.53008 | 5.59373 | 4.2010% |
| 77,137,957 | Paired | 5.73980 | 5.91325 | 5.85459 | 6.01251 | — |
| 77,137,957 | Two terms | 5.47601 | 5.67107 | 5.56667 | 5.78236 | 4.2587% |
| 77,137,957 | Four terms | 5.49843 | 5.67837 | 5.63363 | 5.76700 | 4.0481% |

The two-term method won 24 of 24 blocks against the paired method.
The four-term method also won 24 of 24. Each block contains 64
steps. In trial order the half-sample reductions were 4.474%,
4.232%, 4.473% and 4.048% for two terms and 4.092%, 4.310%,
4.161% and 3.937% for four. The low-end input's own phase weights
give 4.2577% and 4.0477%. Blocks within a session share state and
device conditions. These observations do not establish independent
sampling across blocks or across physical GPUs.

At the observed phase peaks the 69-bit price from the first device
is 133,771.46 / 128,838.15 / 128,652.66 projected T4-years in
paired, two-term and four-term order. On the repeat the corresponding
prices are 136,096.17 / 131,304.70 / 131,535.97. Absolute controller
and device rates vary. Applying the within-session phase mean ratios
to the previous rates gives 136,625.68 and 136,807.19 for two and
four terms on the first run, 136,737.38 and 136,991.04 on the second.

### Fixed-cost comparison

Using the predeclared slower ratios gives 5.887822 / 6.067557 ms
for mixed / plain with two terms and 5.928990 / 6.058454 ms
with four. **Select two terms.** Its principal saving comes from
combining products before the Montgomery reduction. Per pair it
uses two reductions instead of three. It needs 2,001,734.95
projected seconds per maximum-length power compared with
2,085,772.63 previously, a 4.0291% saving. Four terms cost
2,004,276.61 s. There is little separation between them.

The [five-error check](gfn_stream.md) at spacing 3,276 takes
133,372.05 projected seconds, bounded by 133,569.91 or 6.6727%.
At the same 10% allowance this leaves 66,603.58 s per job
for retries and other overhead. The underlying incident model,
streaming overhead and sustained rate require measurements.

| Fixed nominal plan | Net modeled odds | Previous T4-years | Revised T4-years | Saved | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| 69-bit original | .500087674914 | 141,860.41 | 137,014.34 | 3.4161% | 1.03537× |
| 70-bit capped original | .500087694922 | 140,114.58 | **135,331.34** | 3.4138% | 1.03534× |
| 70-bit capped extended | .500087584681 | 139,617.70 | 135,415.97 | 3.0095% | 1.03103× |

The original capped plan uses 1,632,901 GFN and 237,256 Mersenne
slots. It leads the extended plan by only 84.63 projected years
when withholding the credit on 320,000 possible base-five jobs.
The gap is smaller than uncertainty about sustained speed. All
prices depend on the [supply assumptions](gfn_screen_cap.md),
conditional prime probabilities and proof and retry allowances.
Only the first 412 steps in each run follow the test exponent.
No candidate was classified by these timing runs.

### Receipts and reproduction

The two T4 assignments lasted 74.44 and 73.29 s, with 24 meter
checks each. Both reported zero assignments and zero CU/hour on
release. Metered charge was zero on both. Time-based estimates
were .027296 and .026872 CU. The Mac controllers used 10.31 and
9.83 CPU s. The [combined replay](gfn_tail_replay.py) used 4.71
CPU s and 4.84 wall s with peak RSS 301,465,600 bytes. A separate
calculation checked both receipts, time ratios, prefixes, quotas,
verification charges and revised prices. The parser rejected six
changed records. The [GPU comparison](gfn_tail.cu) and the
[repeat driver](gfn_tail_repeat.py) reproduce the two orders.

Report SHA-256 digests in run order

~~~text
a9cc71db173e557e65d5af91a11428f9be56d66fcb34fdf2069fa79331abfba0
83dc0b57f447ccd56a89fe3b6d95e4dda3f6ae583d547fc2ddebcb012a651ec6
~~~

~~~sh
rtk proxy nice -n 19 python3 -B gfn_tail_host.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_tail_replay.py 932f5a09c9284f46ace571f7724290d0 ae04665d49b549f19eb760eb468e9b7c
~~~

## Sensitivity protocol

Repeat the earlier combined stress with the 0.80 final supply factor,
1.10 intermediate factor, dispersion 200 and 1% lower rate in both
families, once with standard and once with doubled incremental
screening. Use exactly the capped study's original price to select
depth and size in each scenario, including its frozen GFN reservation
at each depth. Apply the new price to those same jobs. Preserve the
full number of possible base-five jobs at the prior price. Also
check the case of no reduction at all in absolute verification and
retry cost, and the amount of added time that would erase the gain.

### Sensitivity results

Each row uses its own stress-adjusted quotas and exactly the same
quotas on both sides of the timing comparison. All four net scores
exceed .500087571661. The fixed-overhead column keeps the old
208,577.26 seconds for checking and retries per original job.

| Stressed plan | GFN / Mersenne jobs | Previous | Revised | Saved | Fixed overhead |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 1,450,181 / 442,952 | 143,712.76 | 139,464.75 | 2.956% | 139,850.94 |
| Extended | 1,562,009 / 329,259 | 142,724.94 | 139,086.73 | 2.549% | 139,417.47 |
| Original, twice incremental | 1,469,898 / 444,091 | 145,265.72 | 140,959.96 | 2.964% | 141,351.39 |
| Extended, twice incremental | 1,582,672 / 330,927 | 144,397.89 | 140,699.15 | 2.561% | 141,035.40 |

Under the nominal supply assumptions and fixed absolute overhead,
the original and extended lists cost 135,766.18 and 135,797.95
projected T4-years. At the selected rate a further 92,441.45 s
per improved slot beyond the new 10% allowance would erase
the saving. That corresponds to 14.6181% total overhead relative
to main arithmetic. The additional offline replay used 4.80 CPU s,
4.88 wall s and peak RSS 301,498,368 bytes.
