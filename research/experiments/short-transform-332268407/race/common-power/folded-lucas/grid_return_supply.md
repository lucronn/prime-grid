# Does a 360-step return shorten a prime test?

The return is exact. It compares two points **360 squares apart**,
but reaching the first takes **332,192,809 squares** by direct iteration.
In this grid of 50,331,648 candidates a small-divisor screen eliminated
35,080,222. The remaining 15,251,426 include a composite whose entire
early pattern of signed comparisons agrees with that of a prime.

The [extended sieve](grid_return_mixed.md#extending-the-product-grid)
through 65,536 and the extra signed-comparison controls now leave
11,459,326 unresolved. The counts below refer to the original cutoff.

[Offline replay](grid_return_supply.py) · [Prime Grid holdout](grid_scan_sanity.md#a-third-sample-with-all-195-placements) · [General cycle argument](grid_return_cycle.md) · [Base two](grid_return_two.md) · [Single-bit output](grid_return_word.md)

## Construction

Take \(m=332192810,\ k=360,\ H=2^k-1\). Form products d from the
26 blocks in the replay. Use 5 zero, one or two times and every other
block at most once. The product of all blocks with 5 twice is exactly
\(H/27\). Pairwise coprimality makes the choices injective, including
the two blocks that are composite. Toggling 11 swaps residues 1 and 2
modulo 3. Keeping \(d=1\bmod3\) leaves \(3\cdot2^{24}\) choices.
The smallest is 1. The largest is \(H/135\), since \(H/27=2\bmod3\)
and 5 is the smallest removable block. Thus \(d<2^{353}\).

The numbers \(n=1+2^m d\) have 100,000,001 to 100,000,107 decimal
digits. The endpoint logarithms of \(n-1\) are 100000000.1539057
and 100000106.3943704. All n are 17 modulo 24, so 3 is a unit
and is a quadratic nonresidue whenever n is prime.

Write \(x_i=3^{2^i}\bmod n\). Then
\[
 n\text{ prime}
 \iff 3^{2^{m-1}H}=-1\bmod n
 \iff x_{m-1+k}=-x_{m-1}\bmod n.
\]
For a prime use Euler's criterion raised to the odd power \(H/d\).
Conversely, every prime divisor of a passing n must have the order
of 3 divisible by \(2^m\), so each is at least \(2^m+1\).
Two such divisors counting multiplicity would exceed n.
The last equivalence follows by multiplying by the unit \(x_{m-1}\).

## Screening the grid

The first 13 blocks give 6,144 row multipliers a after the residue
filter. The last 13 give 8,192 column multipliers b, all 1 modulo 3.
For \(d=ab\) and each prime q the row excludes exactly those columns
with \(b=(-2^m a)^{-1}\bmod q\) when the inverse exists. Otherwise
nothing is excluded. Masks of columns with the same residue let us
remove every matching grid position together.

| Row group | Survived through 719 | Survived through 4,096 | Retained |
|---|---:|---:|---:|
| Densest 614 at 719 | 2,535,972 | 2,013,849 | 79.4113% |
| Remaining 5,530 | 16,671,383 | 13,237,577 | 79.4030% |
| Total | 19,207,355 | 15,251,426 | |

I sorted rows by the number remaining at 719, breaking ties by
increasing a. The next primes gave a difference of 0.0083 percentage
points in retention. The comparison measures further screening only.
A second column-first sieve reproduced all four group totals using
Fermat inverses of b and row residues \(2^m a\bmod q\). Direct
primorial gcd checks agreed at 18,432 sampled positions per stage.
The two mask passes together took 3.43 CPU seconds in one local run.
No full-size modular exponentiation was needed for the screen.

## A full-size false lead

At zero-based sorted row 1,850 and column 105 take
\(a=182755573,\ b=10583839351,\ d=1934255625131953123\).
This d has \(\operatorname{ord}_d(2)=360\).
The 100,000,019-digit n passes division through 4,096.
It has divisors 5,903, 6,871 and \(q=1331864399\).
The last divisor proves a stronger obstruction than compositeness alone.

Set \(s=332966099,\ r=2s+1,\ q=2r+1\).
Trial division and FLINT agree that all three are prime.
The identities \(3^r=1\bmod q,\ 2^s=1\bmod r\) give exact orders r
and s since neither base is 1 in its respective field.
An equality \(x_i=x_j\bmod n\) for \(i<j\) would hold modulo q,
requiring \(s\mid j-i\). A negative equality modulo q is impossible
because the ratio has odd order. Here \(s>m+k\).

At a prime, the order of 3 has 2-part exactly \(2^m\).
Either signed equality at \(i<j\), once squared, requires
\(2^m\mid 2^{i+1}(2^{j-i}-1)\), hence \(i\ge m-1\).
The composite therefore gives the prime answer to **every** comparison
of those two signs with \(i<m-1,\ i<j\le m-1+k\).
This rules out early signed repeats as a complete decision rule.
Other information, including ordinary small divisors, can distinguish
this example.

## Performance check

Trial division, ordinary Proth proofs, direct Python modular powers
and shared returns agreed on 468 comparisons for \(k=12,24,360\) and
\(3\le m\le13\). There were 370 distinct inputs including 85 primes.
The timing sample uses the eight products of the largest eight rows
and columns paired in descending order. For each group the return
uses one product modulus and projects the final sum onto each member.
All decisions agreed with FLINT. Times below are medians of five
runs in milliseconds for all eight inputs in one replay.

| m | Individual Proth | Shared in pairs | Groups of four | All eight |
|---:|---:|---:|---:|---:|
| 512 | 0.992 | 1.725 | 3.373 | 5.191 |
| 2,048 | 17.873 | 31.795 | 43.651 | 70.477 |

For t distinct labels, every pairwise gcd divides the nonzero
difference of the two multipliers and is below \(2^{353}\).
The product divided by the lcm divides the product of all pairwise
gcds, by comparing prime valuations. Thus
\[
 \log_2\operatorname{lcm}(n_1,\ldots,n_t)
 > tm-353\binom{t}{2}.
\]
At t = 386 this exceeds 128 billion bits. A larger batch contains
a subset of this size. With one 16 GB register per batch, at most
385 candidates fit and the dense width per input is at least
332,125,034 bits. Charging one full write per square at 320 GB/s for
332,193,169 squares uses 11.97 hours per input, at most 731 complete
tests per 365-day year. This accounts only for writes in this dense
implementation. Arithmetic, reads and verification add costs.

For scale, assigning each survivor the rough-integer probability
\(1/(m\ln 2\prod_{q\le4096}(1-1/q))\) over primes q gives about
one chance in 15.51 million. Assuming independence would require
10,750,339 tests for 50%, or 2.93 seconds per test in a year.
The corresponding dense writes alone exceed 14,691 T4-years.
The structured multipliers have no established probability model.
These figures describe a hypothetical screening schedule. They
supply no evidence for improving the [Mersenne estimate](grid_census.md).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_supply.py
~~~
