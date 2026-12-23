# Checking the strongest overlaps on the next two sieve intervals

The earlier diagonal advantage disappeared. At the next complete screen,
**96.439%** of the starts with a partner at (24, 24) survived, against
**96.440%** of all starts. On the latest grid, 14 positions had all
eight partners. A deeper screen proved two of the 14 centers and two
of the 112 partners composite.

The same translations let us share calculations across all nine
positions. This made the trial division loop **1.15–1.17× faster**
in two runs. All 122 remaining positions in the sample still need
primality checks. Of the whole grid, **61,548,266 are proven
composite and 5,560,598 remain unresolved**.

[Mask and replay](grid_parallel_pelldiskmiddenserectstar.py) ·
[Two native calculations](grid_parallel_pelldiskmiddenserectstar.cpp) ·
[Original ranking](grid_parallel_pelldiskmiddenserectoverlay.md) ·
[Input grid](grid_parallel_pelldiskmiddenserectcatalog.md)

## Did the diagonal advantage repeat?

Keep the four displacements chosen on the screen through \(2^{26}\),
including the opposite direction of each. Work on the complete masks
through \(2^{27}\) and \(2^{28}\) to compare uniform coverage. For
each displacement, start with every position open at the first stage
whose partner was also open. Test whether the starting position alone
survived to the second stage. Exclude partners outside the grid.

| Offset | Starting pairs | Starts kept | Kept |
|---|---:|---:|---:|
| (15, 0) | 1,237,316 | 1,193,416 | 96.452% |
| (−15, 0) | 1,237,316 | 1,193,168 | 96.432% |
| (0, 15) | 1,226,352 | 1,182,693 | 96.440% |
| (0, −15) | 1,226,352 | 1,183,009 | 96.466% |
| (24, 24) | 1,386,409 | 1,337,041 | 96.439% |
| (−24, −24) | 1,386,409 | 1,336,926 | 96.431% |
| (−15, 15) | 1,210,953 | 1,167,768 | 96.434% |
| (15, −15) | 1,210,953 | 1,167,572 | 96.418% |
| All positions | 5,776,074 | 5,570,463 | 96.440% |

At \(2^{27}\), 24 centers had all eight partners. Of those, 22 centers
and 14 complete groups reached \(2^{28}\). The extra exclusions in
the small patch and the GIMPS archive preserved the same 14 groups.
A row-wise bit intersection and an independent pixel comparison in
overlapping 256-row strips gave the following centers in zero-based
(column, row) coordinates.

~~~text
(2113,  720)   (5182, 2778)   (5026, 3056)   (3541, 3423)
(4891, 3704)   (1526, 3967)   (1348, 4223)   (5479, 4857)
( 171, 5539)   (8113, 5628)   (7490, 5746)   (  97, 6369)
(3223, 7037)   (2617, 7140)
~~~

## Using the same offsets to screen nine positions together

The 126 positions are distinct and outside the earlier
[deep patch](grid_parallel_pelldiskmiddenserectspot.md). Each label is
\(1+2^{A+4i}3^{B+4j}\) with \(A=166096406,\ B=104795165\).
Of the 13,561,907 primes between \(2^{28}\) and \(2^{29}\),
6,780,428 are one modulo six. Every prime divisor of a grid label
has that residue, since the label is coprime to six and has the form
\(1+3t^2\).

At each eligible prime p, set \(R=24\) and compute one residue for
each center and one for each offset, including (0, 0).
\[
 L_{ij}=2^{-(A-4R+4i)}(-3)^{-(B-4R+4j)},\qquad
 T_{uv}=2^{4(R+u)}3^{4(R+v)}\pmod p.
\]
Because B is odd, \(L_{ij}=T_{uv}\) exactly when p divides the label
at \((i+u,j+v)\). This uses 14 center values and nine targets, with
126 equality comparisons. In the direct calculation we evaluate
the two forward powers at all 126 addresses and check for a product
of minus one. Both programs use the same primes and split each
13-bit coordinate into two four-bit digits and one five-bit digit.

| Run | Shared CPU seconds | Direct CPU seconds | Direct / shared |
|---|---:|---:|---:|
| 1 | 6.562 | 7.659 | 1.17 |
| 2 | 6.290 | 7.242 | 1.15 |

These times measure the native screening passes on one low-priority
thread. Generating the common list of primes and compiling the code
are outside the timings. Both methods reproduced all 210 hits from
direct Python powers on a one-column-shifted control through 4,096.
For the actual sample both returned the four rows below. Direct
substitution and separate primality checks verified each divisor.

| Column | Row | Divisor | Offset from center |
|---:|---:|---:|---|
| 97 | 6,369 | 496,064,167 | (0, 0) |
| 171 | 5,539 | 385,574,983 | (0, 0) |
| 171 | 5,554 | 477,763,093 | (0, 15) |
| 5,002 | 3,032 | 389,537,653 | (−24, −24) |

Twelve centers and 110 partners passed, leaving 11 complete groups.
The small sample gives no reliable basis for favoring centers in a
prime search. The combined mask in little-endian row order has SHA-256
~~~text
f2e4cbb2a562acd187aae4c7e744b3a4a6351923cbf7ee6e88fa32ec57d63da8
~~~

## Revised one-year estimate

Use the [independent midpoint model](grid_parallel_pelldiskmiddenserectcatalog.md#effect-on-the-search-estimate).
The product of \((1-1/p)^{-1}\) over all primes in the added interval
is 1.03571266641314. Thus 121.66 of the 126 were expected to survive.
The model credits only the deeper trial checks. The 277 earlier
positions through \(2^{30}\) get rate \(r_{30}=1.60826640859\cdot10^{-7}\),
the new 122 through \(2^{29}\) get \(r_{29}=1.55465738722\cdot10^{-7}\),
and the other positions get \(r_{28}=1.50105085863\cdot10^{-7}\).

In descending cutoff order, the 50% threshold becomes
\[
 399+\left\lceil\frac{\log(1/2)-277\log(1-r_{30})-122\log(1-r_{29})}
                        {\log(1-r_{28})}\right\rceil
 =4{,}617{,}722.
\]
This saves five modeled tests, with 6.83 seconds available per full
test on one device over a year. The whole grid gives 56.60% under
the model, or 48.71% at 20% lower rates. These probabilities depend
on the assumed rates and independence. Actual prime counts are unknown.

The default replay verifies the four divisors and rebuilds the final mask.
Append the flag shown to repeat both native sieve passes as well.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectstar.py --rebuild
~~~
