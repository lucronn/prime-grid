# Testing every parity of the candidate index

## Protocol fixed before scoring

Use the [sieve through the shared-factor cutoff](proth_cm58wrappartition.md).
The initial set \(P\) has 12,775,884 labels, and the surviving
set \(T\subset P\) has 11,664,712. For every nonzero 26-bit mask \(b\),
let \(\chi_b(i)=(-1)^{\operatorname{popcount}(b\mathbin{\&}i)}\).
Compute
\[
       a_b=|P|\sum_{i\in T}\chi_b(i)-|T|\sum_{i\in P}\chi_b(i).
\]
Select independent rows over the binary field greedily by decreasing
absolute value, preferring smaller masks on ties. At a row predict the
side favored among survivors relative to the starting set, i.e. the
character is positive for a nonnegative score. This defines an
invertible linear recoding and a hint. Rank remaining indices by
Hamming distance in this code, ties by lower index. No prime
outcomes enter training.

Evaluate the method on numbers small enough for known prime labels
using disjoint 4,096-label blocks. Use the same procedure on the
12 variable bits of each block, starting with a sieve through \(2^{12}\)
and extending it through \(6\cdot2^{12}\). Rank twelve per exponent.
Compare with uniform ordering and with the same order after a further
sieve through \(12\cdot2^{12}\). Use seed 2026121799. Freeze both
lists before evaluating either using the base-three Proth test.
Verify every selected outcome independently with FLINT.

| Block | Inclusive \(u\) | First index |
|---|---:|---:|
| Test | 136–167 | 19,173,376 |
| Replication | 230–261 | 48,525,312 |

Require at least 1.5 times matched expectation, within-exponent
hypergeometric upper tail at most 0.01, and more prime hits than
the deeper sieve expectation on both blocks. Also measure the actual
mean fraction of decoded bits matching the hint across prime indices
and the expectation for a matched uniform draw from the survivors.
The [previous channel calculation](proth_cm58wraphint.md) assumed
independent errors in the ordinary index. This test allows arbitrary
dependence among the measured bits. [Replay](proth_cm58wrapwalsh.py)

## Further full-size check fixed after the reduced experiment

Freeze the 26 masks and their signs on the 11,664,712 survivors.
Use the next interval of trial primes from 402,656,251 exclusive
to 805,312,502 inclusive as a held-out source of known composites.
Compare average agreement with the hint among distinct newly
excluded labels to the average among all survivors at entry.
Report the standardized difference under uniform sampling without
replacement. A useful hint should have lower agreement among
future exclusions. This measures factor prediction on a particular
interval. Prime labels are available only in the reduced experiment.

## Results

The predictor selected **47 primes in 768 tests**. Matched random
selection has mean 46.45409 and central 95% range 34–60. The
upper tail at 47 is 0.48850. Neither block met the criteria.

| Measurement | Test | Replication |
|---|---:|---:|
| Survivors | 44,710 | 44,871 |
| Actual primes | 3,291 | 2,126 |
| Hits in 384 selections | 28 | 19 |
| Matched expectation | 28.265 | 18.189 |
| Upper tail | 0.5490 | 0.4559 |
| Random ordering | 24 | 22 |
| Further sieve | 28 | 23 |
| Further sieve expectation | 30.163 | 19.416 |
| Prime agreement | 51.8080% | 51.8971% |
| Matched agreement | 51.8129% | 51.8428% |
| Standardized difference | −0.021 | 0.181 |

The variance for agreement treats each candidate's Hamming distance
as a single observation. Given \(h\) prime positions among \(n\)
indices, the sum of distances has null variance
\(h(n-h)\operatorname{Var}(d)/(n-1)\), using population variance.
Sum these variances over exponents. This accounts for dependence
of the bits within each codeword.

The full 26-bit transform tested 67,108,863 masks. The first 26
in order of absolute score were already independent. The strongest
single bit was 19 with score −27,491,697,920. Mask 65,072,783 gave
the largest absolute score, −74,945,703,152 signed. Its favored
side gained **0.025145 percentage points** in population share.
The 26-bit agreement rate went from 50.000001% to 50.022771%.
The [additional interval](proth_cm58wrapprefixrank.md) eliminated
388,863 distinct labels. Their mean agreement was 50.017259%,
0.357 standard deviations below the starting average. This gives
no reliable basis for prioritizing the remaining candidates.

### Verification

For each of eight choices of the high three frequency bits,
sum the eight corresponding signed blocks of each mask, then
transform the weighted difference along the remaining 23 axes.
Retain the 128 largest absolute values per block including ties.
Check Parseval modulo 1,000,003 and recompute every selected
score by literal bitwise population counts. An independent C++
calculation reproduced the basis and the 26 signed scores and
checked Parseval with 128-bit arithmetic.

The following SHA-256 values cover picks in increasing exponent
order, twelve little-endian unsigned 32-bit indices each for
the model, random ordering and deeper sieve in that order.

~~~text
6e9c5ca7be2f3075faa85da72acba67c003081453c8c8c5bb0f990c98fee1e47
93ca91c4b82a0cc873c9cb69c6e0ff689437ed4f2fc03514e0d5d5e58c627d86
~~~

The primary replay used 9.40 internal CPU seconds, including 6.37
for the full transform and its checks. It used one low-priority
thread and 386 MB peak resident memory. The later factor holdout
runs in the prefix replay.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapwalsh.py
~~~
