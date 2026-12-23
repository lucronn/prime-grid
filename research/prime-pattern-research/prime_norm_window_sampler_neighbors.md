# Do adjacent strikes predict the next prime?

## Experiment fixed before generating labels

Use 256 reproducible toy rows, each 1,023 positions wide. Draw
independent starts and slopes below \(K=2^{17}\) with NumPy
PCG64 seed 332192840. At position \(i\) use
\(n_i=1+210(2^{35}+x+i y)\). Count strikes from primes 11
through 31 and then 37 through 251. A slot is eligible if
both counts vanish. Give every rule the same two reports.
Use the last band's strike count \(h_i\), with zero outside
the row, to score
\[
 S_i=h_{i-1}+h_{i+1}+
        (h_{i-1}-h_{i+1})\cos(2\pi(x+i y)/K).
\]
The rule favors gaps with many strikes immediately to one
side. The phase chooses how much to favor each direction.

Keep the highest 32 eligible scores per row with an independent
random tie order. Compare with that order alone, the exact
conditional mean under shuffling eligible labels inside each
row and one realization of that shuffle. Count prime positions
retained, aggregate recall and enrichment over the conditional
mean. Use exact small primality verdicts only after ranking.
Reject as a first-cut shortcut if recall falls below .95 or if
the rule misses the .81450625 cumulative [ranking target](prime_norm_window_sampler_cascade.md).
The comparison tests this fixed rule on toy rows. Transfer to
the prize population requires a separate argument.

Check the underlying phase expansion by direct complex sums at
small moduli. Time the scoring and selection on a synthetic
300 by 32,767 grid after strike counts have been received.
Use an independent illustrative survivor probability .625 and
Poisson late counts of mean \(\ln(52/32)\). Measure scoring
separately from count generation and charge no speedup from
skipping the actual acquisition of the records.

## Measured results

The [replay](prime_norm_window_sampler_neighbors.py) found 2,726 primes
among 8,000 choices, against 2,748 from the random order alone and
2,701 after shuffling. The conditional random expectation was
2,690.82 with standard deviation 40.77, computed by summing the
individual hypergeometric means and variances. The excess was
0.86 such standard deviations. The ratio to expectation was
1.0131 and recall was 6.9954%. Six rows had no eligible slot.
An initial run assumed every row had 32 choices and stopped at
the first short row. The replay now keeps every eligible slot
on a short row, including empty rows.

There were 38,969 prime positions among 115,884 eligible positions.
Even perfect knowledge on this miniature could retain at most
8,000/38,969 of them. Its high density makes absolute recall a
poor transfer test. The informative comparison here is the small
difference from random selection at **equal** screening depth.
The [separate progression bound](prime_norm_window_sampler_resonant.md)
tests the target size directly.

For one strike at prime \(p\), the complete numerator average
\[
   \frac1p\sum_{a=0}^{p-1}
       \exp(2\pi\mathrm i(a n_{i\pm1}/p+(x+i y)/K))
\]
is the strike indicator times the shared phase. Taking its real
part and combining the two neighbors gives the varying part of
the score. The fixed part uses zero displacement. The collapsed
formula passed 1,809 direct complex-sum comparisons. It uses
one shared phase per position even if the number of primes in
the band is large.

With synthetic strikes and 32-bit starts and slopes, producing
the phases, ranking and keeping 1,024 per row cost 0.257 CPU
seconds for 9,830,100 positions. Including simulated input
generation and the checksum took 0.472 seconds. These are single
M4 timings. The [earlier sweep](prime_norm_window_sampler_cubic.md)
estimated over 122 CPU-years just for the per-line roots in the
next real band. The upper bound grants those records for free.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_neighbors.py
~~~
