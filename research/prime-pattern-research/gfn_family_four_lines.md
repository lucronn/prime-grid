# Do dense lines on the candidate grid stay dense at the next cutoff?

## Protocol before scoring the lines · December 23, 2026

Use the [released fourth-power census](gfn_family_four_even_census.md)
for $P=(4z^4)^{2^{21}}+1$, $z=xy$. On the two increasing axes take
the first row-major occurrence of each distinct 32-bit survivor.
Leave the other positions empty. Keep those coordinates through all
three cuts. Each 36-bit survivor is a prediction target. Use only
the transition from 32 to 36 bits for its neighbors. Freeze the
predictions before loading the 40-bit survivor list. The published
endpoints make this a retrospective check. The later cuts and
reserved prime outcomes stay sealed.

Use horizontal, vertical and both diagonal directions. Compare
the whole line to the six positions on either side of the center,
with no wrapping. Omit the center in every case. If $n$ neighbors
were present at 32 bits and $a$ survived to 36 bits, rank by
$(a-pn)/\sqrt n$ with $p=4542689/5051947$. Score empty lines zero.
Round scores to millionths. Check the vectorized counts against
direct enumeration on a small grid and on sampled real lines.

Stratify by $(\lfloor z/2^{30}\rfloor,v_2(z))$. Shuffle within
each stratum once with PCG64 seed 20261223820 to resolve ties.
Take the top half rounded down. Test the bottom complement as
well. Use matched random quotas and charge for all 16 directions
of the tests. Include one unranked shuffled list. Report recall,
matched lift, one-sided permutation tails with 19,999 draws and
95% intervals resampling 9,999 sets of whole height blocks.
Compare with using the actual 40-bit screen at the same quotas.
Keep the direct screen's cost and the number of definite removals
separate from the ranking.

Require at least 1% relative enrichment, one-sided p below
$.05/16$ and a lower block endpoint above one to justify another
panel. Any actual shortcut would also need independent replication,
a saving after feature cost and evidence of transfer to primality.
Use one low-priority thread offline. No cloud usage.

### Follow-up protocol after the half-list test

The largest half-list excess was 0.02689% on full rising
diagonals. A high score can also occur beside a gap. Test the
more literal pattern separately. Require all 12 neighboring
locations on a centered line to be present and survive to 36
bits. Count the centers individually in each direction and
in the union, then test the same next-cut endpoint. Compare
with all 36-bit survivors using the same strata and block
procedure. Independently intersect the 13 shifted board masks
including the center. Use one-sided upper tails with seeds
20261223822 through 20261223826, 19,999 draws per comparison.
Require 1% enrichment, a lower endpoint above one and p below
.01 across these five follow-ups. These are exploratory tests
on the same data.

## The centers passed at the ordinary rate

Of 4,542,689 candidates surviving at 36 bits, **237,366** centered
at least one complete 13-cell line. At the next cutoff 213,819
of these centers survived, against 213,876.23 matched. The rate
was **90.0799%** against **90.1040%**. The difference was
−0.0241 percentage points. The rule retained only 5.224% of
the 4,093,353 survivors at 40 bits.

| Complete line | Centers | Passed | Matched | Relative survival | 95% block interval | Upper p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Row | 64,190 | 57,725 | 57,835.39 | .99809 | .99523–1.00096 | .93115 |
| Column | 66,749 | 60,065 | 60,145.17 | .99867 | .99629–1.00108 | .85465 |
| Falling diagonal | 57,683 | 52,029 | 51,975.09 | 1.00104 | .99855–1.00349 | .22770 |
| Rising diagonal | 58,145 | 52,489 | 52,390.85 | 1.00187 | .99912–1.00474 | .08635 |
| Any, counted once | 237,366 | 213,819 | 213,876.23 | .99973 | .99854–1.00091 | .66075 |

These are runs of **screen survivors** on the 2,675 by 2,675
product grid. The original 13-prime line used a different
integer layout. The current cuts refer to the size of divisors
already checked. The candidate numbers themselves have
100,000,048 to 100,300,478 decimal digits. Every remaining
candidate has unresolved primality in this experiment.

### Can a less restrictive density score choose a better half?

Across 343 strata the top list holds 2,271,257 candidates.
It would retain 2,046,597.70 survivors on average under matched
random selection. The randomizations gave mean 2,046,598.54
and standard deviation 321.60. The most favorable result,
the whole rising diagonal, gained 550.30 survivors or 0.02689%.
Its one-sided p of .04285 becomes .6856 with the 16-way
Bonferroni correction. Its interval includes equal survival.
Every top list retained between 49.98% and 50.02% of survivors.

| Direction | Window | Top hits | Top ratio | 95% by block | Upper p | Complement ratio | Complement p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Shuffled | — | 2,046,304 | .999856 | .999580–1.000135 | .81945 | 1.000143 | .18130 |
| Row | Full | 2,046,704 | 1.000052 | .999741–1.000357 | .37365 | .999948 | .62800 |
| Row | 13 | 2,046,549 | .999976 | .999656–1.000299 | .56025 | 1.000024 | .44115 |
| Column | Full | 2,046,230 | .999820 | .999549–1.000118 | .87310 | 1.000180 | .12750 |
| Column | 13 | 2,046,362 | .999885 | .999615–1.000165 | .76790 | 1.000115 | .23320 |
| Falling | Full | 2,046,894 | 1.000145 | .999783–1.000506 | .18170 | .999855 | .81920 |
| Falling | 13 | 2,046,262 | .999836 | .999487–1.000205 | .85165 | 1.000164 | .14900 |
| Rising | Full | 2,047,148 | 1.000269 | .999948–1.000585 | .04285 | .999731 | .95745 |
| Rising | 13 | 2,046,157 | .999785 | .999515–1.000047 | .91485 | 1.000215 | .08560 |

For a stratum with $m$ centers, $h$ survivors and $k$ selected,
the matched mean is $kh/m$. Draw a hypergeometric count independently
in each stratum and sum. The bottom set is the complement, so
its upper tail uses the top set's lower tail. Add one to both
the extreme count and the draw count. Resample the paired total
hits and expectations of 49 height blocks. These intervals are
pointwise. The randomizations assume exchangeability within strata,
and blocks can share axis values. No line rule cleared either
the effect or significance criterion.

The direct 36 to 40 bit extension removed **449,336 definite
composites**. Every stratum had enough survivors to fill its
top quota. Even the best density list retained 224,109 candidates
the direct extension rejected. This comparison uses the direct
screen as an oracle for its own endpoint. The published grid
already counts those removals. The complete 32 to 40 bit
[census](gfn_family_four_even_census.md#replay) cost 6.98 CPU
seconds including its build. The [line replay](gfn_family_four_lines.py)
took 8.79 CPU and 8.86 wall seconds on one M4 thread including
input reconstruction and inference, with 596,115,456 bytes peak
resident memory. Forming the rankings and checking lines took
2.339 CPU seconds. The timings cover different work and give
no discount on the remaining full tests.

### Reproduction

Use the [released live array](gfn_family_four_even_census.md#replay)
and the same environment as the census. The earlier half-list
run and this follow-up produced identical selections and scores.
Each direction was checked at every 8,191st real center and every
live center on a small board. All 13-cell intersections agreed
with the neighboring counts. The half lists include the shuffled
control. The complete masks include the union. Each digest uses
concatenated packed bits in the row order of its table.

~~~text
Half lists   ef301d633b5eb2749d7ab5c95b9b4e1bca2d26b35ff1035ba543748086f0079c
Full lines   722265acd364b06090a592628bd1a9f336833ebedd67603321a02c1c7d4cb897
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_family_four_lines.py live.bin
~~~
