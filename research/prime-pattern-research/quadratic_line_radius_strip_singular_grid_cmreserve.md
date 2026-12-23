# Does the terminal sieve tend to discard more primes than predicted?

## Protocol · 2026-12-19

The [26-answer schedule](quadratic_line_radius_strip_singular_grid_cmfour.md)
needs an extra upper bound on the expected number of
primes missed by uniform retention of four survivors
in each terminal bin. Check that calculation on entirely
enumerated short sequences, including all starts and
all bins in each miniature group. Use \(d=5,\ a=3\),
\(u=u_0+5v,\ 0\le v<256,\ w=0\bmod5\), and
\(K=23,24\) first, then \(27,29,30\) for further
tests. Include all positive labels from the signed
progression. Use every admissible slot exactly once per
height, with the outer selected residue classes at five.
The short height controls concern the screening law,
independently of the sparse proof.

Sieve through \(2^{12}\) at primes equal to \(\pm1\bmod8\).
Use FLINT proved primality for the labels. For each
gap \(a-b=0,1,2\), sum \(p(r-4)_+/r\) on the actual
bins with \(p\) primes among \(r\) survivors, zero
at \(r=0\). Compare with two expected costs:

1. The finite analogue of the pair and triple upper
   charge in the schedule. Compute the actual complete
   wheel local products at this short cutoff, divide by
   the single-position wheel density and use \(1.05\)
   times the per-group upper one-position estimate from
   the smallest label and the singular constant 3.7003.
2. A tighter test of a possible simplification. At each
   discarded position use its own inverse logarithm and
   the same constant and tolerance, averaged over the
   observed survivors. This checks the projection after
   the sieve without the pair and triple relaxation.
   Also compare predicted and measured prime totals.

Record any window with excess omitted primes. The
first mismatch rejects a uniform finite-window transfer
at the stated tolerance. Keep fresh windows separate
and make no claim of production confidence from the
small sizes. Compare the old independent-companion
guess with actual local factors. The samples are
deduplicated within each height, with overlapping
refinements, no ranking or tuning.

## Calculation

The [replay](quadratic_line_radius_strip_singular_grid_cmreserve.py)
takes every \(x=w+j2^{K-4}\) inside the two endpoints,
keeping \(2^{2K+3}-x^2\) nonsquare modulo five. The
signed residue \(x=1\bmod4\) chooses a unique sign.
The full span of starts translates \(w\) by less than
the stride even at \(K=23\), so all labels within
each height are distinct. The exact start cutoff and
endpoints are used independently at each height.
Every label exceeds 4096.

The 274 active primes give single-position survival
\(P=.24911533650\ldots\). A single gcd with their
product checks survival. The expectation over uniform
four-subsets on an observed bin with \(r>4\) survivors
and \(p\) primes is exactly \(p(1-4/r)\) omissions.
Let \(J_B\) be the complete-wheel upper bound on
\(\mathbb E(R_B-4)_+/P\) from pairs, triples and
the trivial capacity, as in the [schedule](quadratic_line_radius_strip_singular_grid_cmfour.md).
The calculation at this small cutoff uses **all**
active primes in the product. For primes exceeding
the collision threshold the forbidden positions are
distinct and the joint factor is exactly \(1-2s/q\)
for \(s\) positions at prime \(q\). The replay compares
each such product with independent survival.

The schedule-style charge for one group is
\(1.05(3.7003/\log N_{\min})\sum_B J_B\).
The alternative estimate, conditional on the actual
survivor lists, uses
\[
 \frac{1.05\cdot3.7003}{P}
   \sum_{B:r_B>4}\left(1-\frac{4}{r_B}\right)
                 \sum_{j\ {\rm surviving\ in}\ B}\frac1{\log N_j}.
\]
Both are projections. Only the counted primes and
their retention probabilities are exact.

## Results

| \(K\) | Slots | Survivors | Proved primes | Sum of \(3.7003/\log N\) |
| ---: | ---: | ---: | ---: | ---: |
| 23 | 13,917 | 3,524 | 1,593 | 1,546.19 |
| 24 | 14,010 | 3,513 | 1,442 | 1,496.08 |
| 27 | 14,080 | 3,480 | 1,325 | 1,342.80 |
| 29 | 14,080 | 3,508 | 1,250 | 1,253.18 |
| 30 | 14,080 | 3,518 | 1,232 | 1,212.72 |

For each refinement, divide total expected omissions
of actual primes by the total charge in that window.
The gaps use overlapping input positions.

| Gap \(a-b\) | Initial / wheel | Fresh / wheel | Initial / alternative | Fresh / alternative |
| ---: | ---: | ---: | ---: | ---: |
| 0 | .118751 | .194096 | .913665 | .948153 |
| 1 | .646888 | .632885 | .952713 | .958721 |
| 2 | .787896 | .795496 | .945811 | .956146 |

All 15 individual height and gap checks passed the
schedule-style charge. The tighter projection failed
twice at gap zero. At \(K=27\) the exact expected
omissions were 8.53333 against 8.45371, and at \(K=30\)
they were 5.66667 against 5.44792. Only 19 and 14
bins respectively exceeded four survivors there.
Pooling heights hides both misses. All 1,017 distinct
tested offset tuples had a complete-wheel product
different from independent survival.

These are finite censuses at a smaller cutoff and
different heights. In particular, the large number
of overlapping bins does not supply a confidence
interval for the production prime model. The results
leave the explicit omitted-prime assumption in the
26-answer schedule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmreserve.py
~~~

One M4 run took .28 CPU seconds and .33 wall seconds,
peak RSS 31,014,912 bytes. No large powers, cloud,
accelerator or model fit.
