# Early exclusions on the 100-million-digit Proth boards

## Protocol · December 24, 2026

Use the 4,732 paired sites and the overlapping list of five million
in [the shared-power study](prime_thirteen_shared_power.md).
Write $P$ for the product of all primes from 5 through $10^8$,
$F=P2^{187940951}$ and $N_i=1+iF$. All entries have exactly
100 million digits and cleared all primes through $10^8$.
The previous [130-digit proofs](prime_thirteen_shared_power.md#two-pairs-at-130-digits)
used different numbers. The new sieve interval on these two
physical populations has not been used to fit a rule.

1. For a fair positive comparison perform ordinary prime sieving
   **before** the long power. Use every prime in
   $(100000000,200000000]$. Measure the first and second halves
   separately at 150 million. The density ratio predicts about
   3.6% fewer tests than stopping at 100 million. Require complete
   event lists including multiple hits to match an independent
   implementation. Verify direct substitution at each strike,
   the count of distinct removals, overlaps and least divisors.
   Mark remaining numbers unresolved. For the list compute the
   least uniform sample size maintaining at least the old coverage
   at every possible fixed prime count, including a single prime.
   Use the 4,865,910 matched quota and 4,915,061 at .99 yield.
   Require at least 1% fewer forward jobs at both points for a
   meaningful family-specific saving. Include setup and verification.
2. Use the actual line spacing to compare two ways to check both
   13 by 14 by 13 grids. Give both the same prime stream, modular
   arithmetic and list strikes. The control already removes the
   13 horizontal positions by one congruence per row. In the new
   method index 13 possible B positions by a small table of
   integer buckets. Probe once per A position and check every
   possible residue exactly. Include wrap and colliding buckets.
   Alternate order in blocks, recording CPU costs separately for
   the two bands. Require a 5% reduction in total screening cost
   and a gain in each band and order to claim a faster algorithm.
   Keep a real reduction in proof count separate from timing.
3. For the fixed squaring tail, try a one-sided filter on bits
   and quadratic signs of prefix states. Look for observations
   impossible under the prime sign condition. Require a proof for
   every exclusion. Test the difference between a varying admissible
   base and the prescribed base three on small, completely enumerated
   controls. Include a second wheel. If no exclusion is possible
   from a proposed set of necessary conditions even at zero price,
   retire that form before doing any large powering. Check the
   highest affordable prefix at matched odds.

The list uses zero-based indices j with
$i=100000000014933623+6j$. For the two boards use
$i=c(100000000014933623+30030x+363836195652930a+445167407594910b)$
with $c=1,4$, $0\le x,b<13$, $0\le a<14$. Use the index
$2366[c=4]+13(13a+b)+x$. Record SHA-256 of little-endian
32-bit prime values in order, then of the 32-bit pairs
(prime, index) sorted by prime and index on each population.
For least prime events put the same pairs in order by index.

One low-priority M4 thread per replay. Target under 60 CPU
seconds and 1 GB peak per scan. No GPU, cloud, target-length
power or adaptive search for an interesting board.

## Which positions fell?

[Explore the two boards and inspect the divisors](https://lucronn.github.io/prime-grid/shared/#sieve)

The tenth prime on the original line is **15,203,893**. Its
100-million-digit image on the first board has least prime divisor
**172,181,431**. The other 25 outer values along this line still
have open primality status. All 13 middle values are divisible by
3 by construction.

There are exactly **three positions** where this screen has now
established compositeness of all three copies. The column counts
from one. A and B count from zero.

| A | B | Column | Original seed | Least divisor of N | Of 2N − 1 | Of 4N − 3 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 4 | 5 | 4,691,359,210,656,823 | 172,942,529 | 3 | 122,455,577 |
| 11 | 4 | 2 | 5,782,867,797,525,523 | 129,871,349 | 3 | 105,141,301 |
| 13 | 8 | 9 | 8,291,209,819,421,233 | 173,111,899 | 3 | 111,428,131 |

At A = 5, B = 12, column 9, the seed **7,161,189,884,577,433**
gave two [proven primes at 130 digits](prime_thirteen_shared_power.md#two-pairs-at-130-digits).
At 100 million digits its first copy has least divisor
**197,013,743**. The other outer copy and both outer copies at
the other paired position remain unresolved. This supplies a
counterexample to the idea that these prime pairs always persist
at the larger scale.

## Accounting for every exclusion

Both implementations visited all 5,317,482 primes above 100 million
through 200 million. Each prime can divide at most one candidate
in a given horizontal row because its step is invertible modulo
that prime and the row is shorter than the prime. The same argument
applies to the list. We solve for the position modulo the prime,
check that the position is in range and substitute it back into
the defining formula. All candidates are much larger than the
divisors found.

| Population | Divisor hits | New composites through 150M | Further composites through 200M | Total composites found | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Two outer boards | 179 | 104 | 68 | 172 | 4,560 |
| Five-million list | 184,086 | 107,396 | 73,353 | 180,749 | 4,819,251 |

The first board lost 82 candidates and the last lost 90.
Seven of the 172 had two divisors in the interval. On the list
3,252 candidates had two, 41 had three and one had four. The
four at $j=3229573$ were 102,848,749, 124,187,537, 160,388,161
and 176,646,307.

Exactly 13 candidates occur in both populations. They are the
first board's original line at $j=5005x$. All other rows and the
entire last board start beyond the list. Only $j=45045$ fell
in both scans, the tenth position above. Across **5,004,719**
distinct candidates we proved **180,920** composite and left
**4,823,799** unresolved.

## How many long tests can we skip?

Take a uniform sample without replacement from the five-million
list. The old size is $n$ from $M=5000000$ entries. Sample
$n'=\lceil nS/M\rceil$ from the $S=4819251$ survivors. If
there are $k$ primes, the old probability of missing all of
them is zero when $k>M-n$ and otherwise equals

$$
\prod_{r=0}^{k-1}\left(1-\frac{n}{M-r}\right).
$$

With the new sample the corresponding factors can only decrease,
since $n'/(S-r)\ge n/(M-r)$ while the factors are positive.
If $k>S-n'$ the new miss probability is zero. The case $k=1$
requires $n'/S\ge n/M$, so this is the smallest uniform sample
that works for every possible prime count. The same argument
applies to any fixed subset of primes that would yield a verified
result under the same testing conditions.

| [Earlier modeled quota](prime_thirteen_shared_power.md#price-at-equal-modeled-probability) | New quota | Tests saved | Reduction |
| ---: | ---: | ---: | ---: |
| 4,865,910 | 4,690,009 | 175,901 | 3.615% |
| 4,915,061 at 99% relative yield | 4,737,383 | 177,678 | 3.615% |

The reduction exceeds the 1% threshold in both cases. It applies
to the number of scheduled tests on this particular list. The
absolute probability of success still depends on how many primes
it contains. This study supplies neither a new prime nor a measured
reduction in the cost of the separate GPU search.

## Reproduction and cost

On macOS with Clang, Python 3.12, NumPy 2.5.5, gmpy2 2.3.2
and python-flint 0.9.0, run these commands in this directory
with assertions enabled.
The [independent replay](prime_thirteen_tail_verify.py) reconstructs
the common multiplier and checks an exhaustively divided small
example. Compare its prime digest and four event digests against
the constants in the [main scan](prime_thirteen_tail_sieve.py).
The main scan compiles [both row methods](prime_thirteen_tail_rows.cpp)
and checks their complete outputs against each other and the
digests. The optional `--save` writes the two event arrays
`grid` and `series` to `prime_thirteen_tail_hits.npz`.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B -W error prime_thirteen_tail_verify.py
/usr/bin/time -l nice -n 19 python3 -B -W error prime_thirteen_tail_sieve.py --save
~~~

All five digests agreed. The two methods shared 29.5693 CPU
seconds of setup, list work and checks. Indexing the B positions
cut the board loop from 1.1074 to 0.4263 seconds, winning in
both intervals and both execution orders. Including shared work,
the totals were 30.6768 and 29.9956 seconds, a **2.22%** reduction
(1.023×). This missed the 5% threshold for changing the algorithm.
The combined run of both methods including export took 33.41
seconds elapsed and peaked at 885,063,680 bytes on one M4 thread.
The independent replay used 28.1515 CPU seconds internally,
28.83 elapsed and 749,813,760 bytes peak. Charging that replay
to both methods gives 58.83 versus 58.15 CPU seconds (1.16%).
Both programs together took 62.24 seconds elapsed.

The counts here come entirely from prime divisors. The third
protocol question about signs addresses a separate possible filter.
