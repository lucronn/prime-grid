# Extending the sieve by column spacing

Direct divisibility checks eliminated **1,352,472 more candidates** from
the [original shift grid](grid_affine_word_shifts.md). Of 42,467,328
numbers, 34,895,242 now have a known small divisor and **7,572,086**
remain unresolved. The earlier Proth certificate applies to each survivor.

The independent density model places the 50% crossing at **4,728,740
tests**, down from 5,692,519. This is a **16.93%** reduction in modeled
test count. The verifier checks a divisor for every rejection, and the
probability estimate assumes generic prime density beyond the new cutoffs.
With each test priced by its own length, the fastest separate-test
schedule reaching 50% takes about **84,818 device-years** even in a
model charging only for memory transfers. The best modeled chance in
one device-year is about **0.001258%**.

[Replay](grid_affine_word_bands.py) · [Native sieve](grid_affine_word_bands.cpp) ·
[Independent density and deep cuts](grid_affine_word_density.md) ·
[Repeated divisors](grid_affine_word_column_gcd.md) ·
[Full-size split square](grid_affine_word_split.md) ·
[Two-digit checkpoint](grid_affine_word_orientation.md) ·
[Early pixel prediction and its cost](grid_affine_word_predict.md) ·
[Possible color patterns](grid_affine_word_pixels.md) ·
[Dense batching bounds](grid_affine_word_allocation.md)

## Which grid pattern transfers?

A row b and a column k specify \(n=1+b^D2^{16k}\), \(D=2^{24}\).
On row 917504 the 863 positions \(k=176\bmod608\) all have divisor
12,451,841. This follows from the congruence at 176 and
\(2^{16\cdot608}=1\bmod12451841\). Of these, 496 had passed the original
sieve. The [short-period search](grid_affine_word_column_gcd.md)
accounts for 9,239 exclusions across four primes, all included in
the new total. Its column gcd proof rules out another single divisor
eliminating an entire even column across all 81 rows.

Group columns by \(g=v_2(k)\), with \(1\le g\le19\), and write
\(k=2^g(2i+1)\). Put \(Q=2^{g+6}\). The
[order condition](grid_affine_word_shifts.md#an-exact-spacing-rule)
requires every trial prime p to have the form \(1+Qj\).
Use \(j<2^{19}\) across all groups, reaching \(p<2^{25+g}\).
This keeps the prime sieve at 524,288 entries even at \(2^{44}\).
For every odd sieving prime r, doubling Q replaces the first index
\(-Q^{-1}\bmod r\) with its modular half. All tested p exceed the
largest sieving prime, so striking multiples cannot erase a tested prime.

At each p put
\[
 t=-2^{-Q/4}\pmod p,\qquad c=\frac{p-1}{\gcd(p-1,D)}.
\]
The divisor condition is \(b^D=t^{2i+1}\bmod p\). All D-th powers
of units lie in the subgroup of order c. The order of \(t^c\) divides
the power of two \((p-1)/c\), so an odd power can equal 1 only if
\(t^c=1\). This skips 543,761 of 864,558 prime and group combinations.

A table holds the 81 values \(b^D\bmod p\). The target starts at t
and advances by multiplication by \(t^2\). Two periods for this walk
are \(c/\gcd(c,2)\) and \((p-1)/Q\), the latter because 2 is a square
modulo p and \(t^2=2^{-Q/2}\). Walk the smaller period or stop at the
end of the group. For each matching table entry, remove every repetition
within the row. The table compares the full residues, including when
several rows occupy one bucket. Four interleaved walks advance by
\(t^8\) for long periods.

## Counts and checks

The earlier screen ended at \(2^{23}\) for \(g\le14\) and \(2^{32}\)
otherwise. The new cutoff is \(2^h\).

| g | h | Before | Newly excluded | After |
|---:|---:|---:|---:|---:|
| 1 | 26 | 4,268,931 | 486,208 | 3,782,723 |
| 2 | 27 | 1,908,267 | 281,598 | 1,626,669 |
| 3 | 28 | 1,169,598 | 210,582 | 959,016 |
| 4 | 29 | 770,151 | 163,907 | 606,244 |
| 5 | 30 | 446,592 | 107,121 | 339,471 |
| 6 | 31 | 107,377 | 28,184 | 79,193 |
| 7 | 32 | 121,753 | 32,350 | 89,403 |
| 8 | 33 | 65,246 | 19,340 | 45,906 |
| 9 | 34 | 32,127 | 9,794 | 22,333 |
| 10 | 35 | 17,161 | 6,177 | 10,984 |
| 11 | 36 | 9,344 | 4,289 | 5,055 |
| 12 | 37 | 3,450 | 1,328 | 2,122 |
| 13 | 38 | 2,359 | 841 | 1,518 |
| 14 | 39 | 1,111 | 524 | 587 |
| 15 | 40 | 514 | 102 | 412 |
| 16 | 41 | 289 | 58 | 231 |
| 17 | 42 | 147 | 33 | 114 |
| 18 | 43 | 76 | 19 | 57 |
| 19 | 44 | 65 | 17 | 48 |

One run took 6.36 CPU seconds for 4,393,259,227 shared recurrence steps
and 1.31 CPU seconds for direct verification. The entire single-threaded
replay used 11.36 CPU seconds, with compiler time in a separate process.
A one-lane version had taken 18.12 CPU seconds in the native sieve.

* The verifier recomputes \(b^D\) and \(2^{16k}\) using ordinary
  modular powers for every recorded divisor. The replay also checks
  one endpoint per group against its full list of trial primes.
* An independent run used segmented prime progressions and matched
  \(2^{16k}\) against \(-b^{-D}\), scanning each applicable strip to
  its end without using the period cutoff. The full 42,467,328-byte
  array matched the native sieve. The SHA-256 digest for ascending
  b, then ascending k, using byte 1 for survivors and 0 elsewhere, is
  `26557296da74b379e9efc84c805c1924bba19ea896f245ff674f34eec0500974`.
* The [independent deep-column check](grid_affine_word_density.md)
  reproduced the coordinates of all 862 survivors in the 16 columns
  with \(g\ge15\). The local model predicted 7,572,608.17 survivors
  overall. That comparison tests trial divisibility over these bands.

## What the extra screen buys

For each survivor use the [earlier approximation](grid_affine_word_shifts.md#what-the-odds-assume)
\(p_i=28.39506469\,(25+g)/(23\log(n_i-1))\). Assuming independence,
the expected number of primes is 1.08133 and the probability of at
least one prime anywhere in the remaining grid is 66.086%.
Every prime would survive each cutoff. The small change from the
previous estimate reflects the approximation.

Rank by descending \(p_i\) and sum \(-\log(1-p_i)\). An independent
partition by \(\log(n_i-1)/(25+g)\) placed the same crossing at
\((b,k)=(923648,218818)\). The cumulative sums before and after this
candidate were 0.69314706761 and 0.69314720544, bracketing \(\log 2\).
Charging every candidate the shortest Euler chain gives the earlier
estimate of 83,515 device-years. It understates the cost of the longer
candidates. The following calculation uses the [two-digit
checkpoint](grid_affine_word_orientation.md) for each label and charges
32D bytes per square for two transforms at 320 GB/s. It omits arithmetic,
setup, extra memory passes, retries and independent verification.
The split transform reduced the time per update by a factor of
2.10 to 2.33 in two full-size CPU comparisons. The device-year
scenario uses the specified transfer rate independently of CPU timing.

### Ranking by probability or by time

Let \(x_i=-\log(1-p_i)\) and \(c_i=\lfloor D\log_2 b\rfloor+16k-(g+6)\).
The latter counts binary squares after initializing the leading bit.
Reaching 50% requires \(\sum x_i\ge\log 2\). The model uses 365.25 days
per year. The time column is the budget to complete the entire prefix.

| Ranking | Tests | Device-years |
|---|---:|---:|
| Largest \(p_i\) first | 4,728,740 | 84,821.199 |
| Largest \(x_i/c_i\) first | 4,729,817 | 84,817.640 |

Allowing a fraction of the last test gives a lower bound of 84,817.631
device-years. With fractional tests, spending any available work on a
higher ratio before a lower one maximizes the sum of the \(x_i\).
Rounding up gives the second row. The close bounds concern ordering
alone. They do not measure uncertainty in the density or hardware model.

### One-year budget

The first 55 by probability take 364.798 days and give **0.00125823%**
modeled discovery probability. The first 56 take 371.341 days.
Even with the shortest length, 57 exceed one year. To check every
alternative 56, let \(B\) be the annual budget in squares and
\(\lambda=1.706\times10^{-15}\). For any 56 fitting the budget,

\[
 \sum x_i \le \lambda B + \sum_{\text{56 largest}} (x_i-\lambda c_i)
 = 1.25755045\times10^{-5}
 < 1.25823588\times10^{-5}.
\]

The last value is the sum for the top 55. Thus no shorter set of 56
beats them under these assumptions.

For 56 independent tests at equal rates to reach
50%, each needs probability \(1-2^{-1/56}=0.01230134\ldots\).
Even at the minimum digit threshold, extrapolating the same linear
dependence on cutoff bits would require a cutoff near \(2^{2294315}\).
This scale illustrates the limit of extending trial division alone
under the model. The extrapolation has no validation at such depths.

## Replay and coordinates

Use `rows, flags = screened_bands()` from
`grid_affine_word_bands.py`. The original row and column identifiers
are stable, with `flags[r,k-1]` corresponding to base `rows[r]`.
The [two-moment decoder](grid_affine_word_orbits.md) uses ordinal indices
in the original 8,924,558 entries. Use the original indices when
replaying its examples.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_bands.py
~~~
