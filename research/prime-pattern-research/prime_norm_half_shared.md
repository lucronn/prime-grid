# Sampling the same centered factors across a row

## Protocol · 2026-12-19

Test recovery of **one prime position** by maximizing a noisy
slot score on actual arithmetic progressions. Estimate ordinary
survival under a specified additional finite sieve. The
[public history majorant](prime_norm_half_square.md) used a
different event, namely absence of further reports across a
whole row after conditioning on a record. Here each random
term estimates the survival of individual labels.

Use the wheel through seven, \(N_i=127+3360(a+i\Delta)\),
\(0\le i<8\). For row \(j\), draw \(a=128j+U\) with
\(0\le U<32\) and \(1\le\Delta\le10\), independently
uniform. Use rows 0 through 31 as the arithmetic panel,
then take 1,024 through 1,279 as one disjoint holdout.
Reserve 4,096 through 4,351 untouched for a subsequent
change. Every row occupies its own interval of 128
positions since \(31+7\cdot10<128\). Keep every slot,
including any row without a prime. Use independent streams
of Python's generator seeded at 20261219 through 20261223
for rows, tie orders, shared draws, independent draws and
shuffling respectively. Use deterministic FLINT primality
only for the scored labels. Do not train or choose settings
from those labels.

For the eight primes \(11\le p\le37\) let
\(I_{pi}=[p\mid N_i]\), \(d_p=1/p\).
Draw a subset \(T\) by independent inclusion with probabilities
\(d_p\). Set
\[
        Y_i(T)=\prod_{p\in T}(1-pI_{pi}).
\]
On each row use two consecutive batches of eight draws
each. Reuse each subset across all slots in the shared
version, computing the unique struck index by modular
arithmetic. In the independent version draw separate
subsets and test directly for each slot. Rank by

* the average of all 16 values,
* the product of the two separate batch averages
  (primary endpoint).

Return one maximizer, breaking ties with the first slot
in a common pre-drawn random permutation. Compare with
that permutation alone, a full conventional sieve,
a deterministic ascending-prime prefix costing as many
modulus visits as the shared draw up to the band size,
and deletion of all hits actually observed by each
method. On an empty conventional list abstain. Compare
all methods on exactly the same candidates. The shared
and independent sampling laws use equal numbers of
random terms per slot, with different setup, random-bit
and modular evaluation costs. Compare success, ties,
prime recall, errors against exact survival and measured
resource use. Count empty samples, unchanged observations,
zero scores and extreme terms. Repeat scoring on one
common within-row random permutation of the prime labels.

Before viewing outcomes, predict identical conditional
laws of the two sampling variants on these rows and
pointwise dominance by deleting the observed hits.
Reject either claim on one exact counterexample.
Exhaust all 256 subsets for the actual hit profiles to
check survival and second moments, check the effect of
squaring a single batch, and deliberately permit one
whole-row hit outside the main design. The primary
sample contrast is the shared minus independent
two-batch prime hit rate on 256 whole rows. Give a
95% bounded-difference interval and report the other
comparisons descriptively. Require an improvement
over the matched conventional control before any
calendar credit. These are small-label arithmetic
and recovery checks, without physical-scale labels.

## Exact law and comparison

Write \(H_i=\{p:I_{pi}=1\}\) and \(s_i=[H_i=\varnothing]\).
The centered factor is \(Z_{pi}=(d_p-I_{pi})/(1-d_p)\).
Its full expansion gives
\[
 s_i=\prod_p(1-d_p)\sum_T\prod_{p\in T}Z_{pi}=E\,Y_i.
\]
Indeed the probability of \(T\) is \(\prod_p(1-d_p)\)
times \(\prod_{p\in T}d_p/(1-d_p)\). At each actual hit
the random factor equals one with probability \(1-1/p\),
otherwise \(1-p\). It has mean zero and second moment
\(p-1\). Thus
\[
 E Y_i^2=\prod_{p\in H_i}(p-1),\qquad
 E(Y_iY_j)=[H_i=H_j]\prod_{p\in H_i}(p-1)
\]
for shared draws. The second equality follows from a
mean-zero factor on the symmetric difference.

Here every sieve prime exceeds the width and is a unit
on the slope. All the \(H_i\) are disjoint. Conditional
on the entire real row, each slot uses a disjoint subset
of the independent random coordinates. **The complete
joint laws of all slot scores agree** for shared and
independent sampling. This covers any common decoding
rule, including noisy interval sums. For fixed interval
weights \(w_i\) and \(V_i=\prod_{p\in H_i}(p-1)-s_i\),
the two mean-square errors of the estimated total are
\[
 \sum_i w_i^2 V_i/16,\qquad \sum_i w_i^2 V_i^2/64 .
\]
The latter uses independence of the two batches and
the deterministic one at clean slots. Squaring a single
batch instead has positive bias \(V_i/8\) on every
dirty slot. A shared whole-row strike at 11 breaks
the disjointness condition. With the same sole hit on
two slots their shared cross moment is 10, versus
zero under independent sampling.

For either score, every slot with no **observed** hit
receives exactly one after normalization. This includes
every true prime. If a prime wins, it is therefore the
first slot in the tie order among all slots with no
observed hit. Deleting the observed hits and choosing
the first remaining slot recovers that very same prime.
Deleting the full band also preserves it. This is
pointwise dominance for both ranking rules, for every
number of draws and even if hit sets overlap. It does
not depend on a statistical model of the labels.

## Held-out recovery

The 32 preliminary rows contained 66 primes. On the
256 held-out rows, 451 of 2,048 labels were prime in
220 rows. There were 1,332 full survivors and 125 labels
with multiple distinct hits. The first two columns below
count rows. Recall is the fraction of all 451 primes
returned. There were no abstentions.

| Method | Prime chosen | Shuffled prime chosen | Rows tied at top | Recall | Hits / random |
|---|---:|---:|---:|---:|---:|
| Tie permutation alone | 58 | 60 | 256 | 12.86% | 1.00 |
| Complete sieve | 85 | 60 | 256 | 18.85% | 1.47 |
| Ascending sieve, shared probe allowance | 79 | 60 | 256 | 17.52% | 1.36 |
| Shared mean | 73 | 62 | 248 | 16.19% | 1.26 |
| Shared two batches | 51 | 62 | 179 | 11.31% | .88 |
| Shared observed-hit deletion | 75 | 59 | 256 | 16.63% | 1.29 |
| Independent mean | 74 | 62 | 249 | 16.41% | 1.28 |
| Independent two batches | 56 | 61 | 180 | 12.42% | .97 |
| Independent observed-hit deletion | 75 | 64 | 256 | 16.63% | 1.29 |

The shared minus independent two-batch contrast was
\(-5/256=-.01953\). Under independent row and sampling
coins, the two-sided 95% Hoeffding interval for the
average difference is \([-.18930,.15024]\), using
half-width \(\sqrt{2\log(40)/256}\) for variables in
\([-1,1]\). The exact law gives zero expectation. The
pointwise comparisons passed all 1,152 checks across both
panels. The shuffled control used one random arrangement
per row shared by all methods, with expected total
\(451/8=56.375\) hits for each method.

The [replay](prime_norm_half_shared.py) summed all 256
subset weights exactly for each of 50 distinct hit
profiles including the controls. The held-out average
per-slot squared error predicted by the full sums was
5.31189 for the mean and 15,224.04 for the two-batch
product. The realized errors were 2.262 and 70.57
under sharing, 2.657 and 143.71 independently. A slot
with multiple hits contributes the product of their
individual second moments, so a small sample of terms
can substantially understate the true error.

## Work

Both estimators used 32,768 held-out slot observations.
For the shared draws 2,668 of 4,096 subsets were empty
and 31,890 observations equaled one. For independent
draws 21,397 of 32,768 subsets were empty and 31,956
observations equaled one. Neither design saw a zero term
or zero final score. Peak absolute terms were 616 and 660.

| Held-out operation | Random inclusion tests | Modulus visits | M4 CPU ms |
|---|---:|---:|---:|
| Shared draws and decoding | 32,768 | 1,702 | 8.262 |
| Independent draws and decoding | 262,144 | 13,621 | 35.024 |
| Ascending sieve and decoding | 0 | 1,565 | .488 |
| Complete sieve and decoding | 0 | 2,048 | .571 |

The shared modulus visit solves for the struck position.
An independent visit checks one supplied slot. The
ascending prefix uses the number of shared probes,
capped at eight per row. It is given that count for
free. The two observed-hit deletion lists are computed
within their respective sampling runs. Common prime-list
setup took .010 ms, row and tie generation .467 ms,
and the held-out audit including labels, support checks
and shuffling 6.774 ms. These are single-run Python
timings on small integers. No training or inference
model was fitted. Each successful search would still
require a full deterministic proof and independent replay.

For scale, consider a slot with a single hidden hit at
\(p\) against a slot with no hit, with all other data
identical in the observation model. A run of \(r\)
draws includes \(p\) with probability at most \(r/p\).
Even a half chance of seeing this hit needs at least
\(p/2\) draws. For \(p>2^{70}\), one bit of explicit
traffic per draw at 320 GB/s already takes over 7.30
years. This cost is conditional on detecting that hit.
The frequency of such rows remains open. The
pointwise deletion comparison already rules out a gain
from these two noisy rankings at any depth, even before
charging the repeated sampling. The
[direct calendar](prime_near_fraction.md) therefore
receives no credit from the estimator.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_shared.py
~~~

The whole replay including the preliminary panel used
.13 M4 CPU seconds, .17 wall seconds and 29,048,832 bytes
peak RSS, with no GPU or cloud work.

