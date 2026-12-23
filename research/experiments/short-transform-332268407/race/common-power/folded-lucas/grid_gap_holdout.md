# Testing the 30,030-column shift beyond the grid

On 38,338,560 new cell pairs, requiring a prime at the other end of
the shift gave 547,551 prime targets. After the same small-prime
screen, matched random picks give a mean of 547,361.23. The ratio
is **1.000347**, or 0.52 standard deviations above that reference.
The 30,030 shift offers no demonstrated predictive gain beyond the sieve.

[Replay](grid_gap_holdout.py) · [Previous twelve-column test](grid_strip_holdout.md)

## A new set of rows

The best six-column pair from all 10,948,860 complete pairs between
the purple multiples-of-seven lines started at zero-based columns
1,062 and 31,092. It had 1,844 matches. All ten highest scores had
shift \(h=30030=2\cdot3\cdot5\cdot7\cdot11\cdot13\). Freeze the shift
and the winning pair. Add 16,384 complete rows above the grid, taking
\(n=536838145+32767(16384-y)-x\) for \(0\le y<16384\).
These integers all exceed the original maximum.

There are 390 starts \(a=5+7j\) with \(a+h+7\le32767\). Take \(x=a,\ldots,a+5\)
and compare \(n\) with \(n-h\). The columns are disjoint. Match
within each source column and block of 256 consecutive rows, using
the [hypergeometric reference](grid_strip_holdout.md) for random
selection without replacement. The screen requires both endpoints
to avoid all primes up to 251. One replay sieved a contiguous
odd-number array per block. An independent column progression sieve
reproduced the counts and expectations for both sets.

| Rows tested | Screen | Eligible | Picks | Hits | Expected | Ratio |
|---|---|---:|---:|---:|---:|---:|
| All pairs | Raw | 38,338,560 | 2,186,582 | 547,551 | 124,526.66 | 4.397059 |
| All pairs | Through 251 | 2,309,104 | 1,124,883 | 547,551 | 547,361.23 | 1.000347 |
| Original winner | Raw | 98,304 | 5,870 | 1,544 | 345.76 | 4.465553 |
| Original winner | Through 251 | 6,469 | 3,177 | 1,544 | 1,503.79 | 1.026738 |

The original winner was 2.07 reference standard deviations high after
screening. In the new rows 57 pairs had more raw hits. The new maximum
was 1,612 at \(a=866\). The predicted raw wheel ratio is 4.397364
on the unblocked columns, using the previous product with \(h\)
in place of 12. Every prime above 251 has local multiplier below one.
This last statement is for uniform residues over a complete period.

## Applying the rule to the prize

No prize-size Mersenne candidate with prime exponent can itself sit
in either endpoint of these 390 pairs. The [eight possible columns](mersenne_grid_selection.md)
are 1, 8193, 14337, 16129, 16257, 16369, 16381 and 16383.
The left bands run only from 5 through 2733 and the right bands start
at 30035. Also every [common-radix candidate](proth_binary_radix.md)
is 1 modulo \(7\cdot31\cdot151\), placing it at 16383.

Applying the rule to the **exponent** instead leaves the following
minimum counts among the archived 7,321,880 candidates. For each
endpoint, the replay removes the same archived exclusions and checks
each previous k from 1 through 19 at \(2kp+1\). It then charges all
55 earlier sparse exclusions to each subset separately. If the list
has any winners, even placing every winner in the subset gives an
upper bound on the improvement per uniform draw of list size divided
by the minimum remaining subset size.

| Endpoint | Minimum count, all 390 | Ceiling | Minimum count, original band | Ceiling |
|---|---:|---:|---:|---:|
| Left | 157,533 | 46.48× | 413 | 17,729× |
| Right | 157,297 | 46.55× | 409 | 17,902× |

This rules out the required 110,000-fold selection gain from those
four uniform rules on that list. The result leaves the computational
cost of shared primality testing open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_gap_holdout.py
~~~
