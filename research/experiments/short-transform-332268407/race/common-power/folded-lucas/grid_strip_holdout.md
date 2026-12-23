# Does a prime twelve cells away improve selection?

On 128 held-out strips, knowing \(n\) was prime gave **116,651** prime
targets \(n+12\) from 221,545 picks. A matched draw after small-prime
screening gives **116,766.65** on average. The respective rates were
52.653% and 52.706%. The apparent 2.73-fold excess before screening
fell to **0.99901 times** the matched expectation.

[Replay](grid_strip_holdout.py) · [Prime grid](<../../../../../../Explore Prime Grid.html>)

## The selected strip and the held-out strips

With zero-based coordinates, take \(n=536838145-32767y-x\) and
\(x=19640,\dots,19645\). Moving twelve columns left adds twelve.
The positive rows run from 0 through 16,382. Of 98,298 cell pairs,
942 were prime at both ends. The replay independently trial-divided
both entries in all 942. Within rows 10,362 through 10,410 the five
source cells were (19640, 10362), (19640, 10372), (19641, 10401),
(19642, 10382) and (19642, 10406).

The screenshot determined the spacing and width. Its counts are
descriptive. For the test, translate the source and target together
by \(21j\) columns in either direction, taking the first 64 positive
\(j\) in each direction preserving the following geometry.
The width \(32767=7\cdot31\cdot151\) fixes these three residues down
each column. Translation by 21 preserves the gap at source offset 4,
whose target is a multiple of 7. Skip strips with any additional
source or target multiple of 31 or 151. All source and target columns
across all 129 strips are disjoint. No outcome enters this selection.

Predict that \(n+12\) is prime when \(n\) is prime. The raw comparison
uses all cell pairs. The adjusted comparison requires **both** numbers
to pass trial division through 251, so the source's small-factor mask
is available to the baseline too. The replay hashes each column's
adjusted eligibility and picks before completing its target sieve.

| Region | Screen | Eligible pairs | Picks | Both prime | Matched expectation | Observed / expected |
|---|---|---:|---:|---:|---:|---:|
| Screenshot strip | Raw | 98,298 | 6,269 | 942 | 337.44 | 2.79160 |
| Screenshot strip | Through 251 | 3,312 | 1,762 | 942 | 957.01 | 0.98431 |
| Left holdout | Raw | 6,291,072 | 400,325 | 58,262 | 21,344.53 | 2.72960 |
| Left holdout | Through 251 | 211,643 | 110,818 | 58,262 | 58,345.23 | 0.99857 |
| Right holdout | Raw | 6,291,072 | 400,406 | 58,389 | 21,360.06 | 2.73356 |
| Right holdout | Through 251 | 211,182 | 110,727 | 58,389 | 58,421.42 | 0.99945 |

Within each source column and block of 256 consecutive rows, let
\(s\) count eligible pairs, \(a\) picks and \(b\) prime targets.
Drawing \(a\) distinct positions uniformly gives mean \(ab/s\) and
variance \(ab(s-a)(s-b)/(s^2(s-1))\). Empty blocks contribute zero
and singletons have zero variance. The adjusted holdouts together
fell 0.75 standard deviations below the reference for independent
draws across blocks. This quantifies the comparison against random
selection. The underlying primes and their positions are deterministic.

## What scales with the sieve

For a finite wheel of primes \(q\nmid32767\), rows sampled uniformly
over a complete period give independent residues by the Chinese
remainder theorem. A prime \(q\mid12\) removes one residue from the
pair, otherwise it removes two. Relative to the product of the two
marginal survival rates the local multiplier is
\[
 \frac q{q-1}\quad(q\mid12),\qquad
 \frac{q(q-2)}{(q-1)^2}=1-\frac1{(q-1)^2}\quad(q\nmid12).
\]
Only 2 and 3 increase the ratio. Their combined multiplier is 3.
Through 251 the wheel gives 2.72087 on the unblocked columns.
Beyond 251 any finite extension contributes between 0.996 and 1,
since the sum of its losses is at most
\(\sum_{k\ge251} k^{-2}\le1/250\).
These are exact wheel ratios on complete periods. Extrapolating them
to true primes in a finite strip requires a distribution assumption.

## Selection ceilings for the prize search

For a separate test, let the target be an exponent \(p\) on the
[7,321,880-entry Mersenne list](mersenne_grid_selection.md) and
consider selecting it when \(p-12\) is prime in the same row.
A prime exponent is only a prerequisite for primality of \(2^p-1\).
If the list contains any winners, a uniform draw within a subset of
size \(k\) has at most \(7321880/k\) times the full-list probability,
even if every winner is in the subset.

* With the six target columns fixed, 264 of the 942 pairs have a target
  exponent between 335,544,235 and 500,000,000. Removing archived entries
  and rechecking the earlier \(2bp+1\) screens through \(b=19\)
  leaves 230 before the [sparse-word exclusions](principal_mersenne_words.md).
  Charging all 55 of those exclusions here leaves at least 175.
  The relative probability is therefore at most **41,840 times**.
* Across all columns a separate odd-number sieve counted 1,102,418 such
  pairs among 8,287,943 prime exponents. Even losing all 966,063
  previously excluded exponents from these pairs leaves at least
  136,355. This gives a **53.70-fold ceiling** for the general rule.

Both ceilings concern one uniform draw under the specified rule on
that archived list. Each falls below the 110,000-fold selection
improvement sought for the prize. Additional ranking within the
subset and the cost of testing require separate evidence.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_strip_holdout.py
~~~
