# Following the center diagonal beyond the image

The subsequent [rising-diagonal pass](grid_proth_rising.md) verified
230,238 more exclusions and saved the updated list of **7,152,386**
candidates. Use **grid_proth_rising.remaining_mask()** for that list.

Extending the diagonal and its parallel lines produced **15,821 new
divisor matches** on **15,805 distinct 100-million-digit candidates**.
Sixteen candidates have two new divisors each. The search list falls from
7,398,429 to **7,382,624**, a 0.2136% reduction at this step. The full
list began with 8,388,608 candidates. The known exclusions now total
1,005,984. The prime count among the survivors is still unknown.

[Interactive grid](<../../../../../../Explore Prime Grid.html>) · [Overlap image](<../../../../../figures/Diagonal overlap test.png>) · [New divisors](grid_proth_diagonal.tsv) · [Replay](grid_proth_diagonal.py)

## Reading the grid

Moving one step up and left adds one row width plus one, or 32,768.
Both rays from the middle along this diagonal read
\(1+32768k\), for \(1\le k\le16383\). The visualizer's progression
sieve, the individual cells on both halves, the upper image pixels
and FLINT all gave the same 1,697 prime positions. Count each once.

Write a diagonal value as \(n=1+2^m h\) with odd \(h\). Choose odd
\(m\) and \(h=5\bmod6\). Here \(15\le m\le25\), \(h<2^m\), and
\(n=17\bmod24\). These are small Proth numbers with the same base-3
test as the [prize candidates](proth_binary_interval.md). The grid
contains 3,636 such positions, including 558 primes.

For each \(m\), let \(H\) be the lcm of all eligible \(h\), multiplying by
five if necessary to make \(H=1\bmod3\). All the ratios \(H/h\) are odd.
Start with \(r=[3^{-H}]_n\), using least nonnegative residues. Repeatedly
square modulo \(n\). At the end of \(m-1\) squarings every prime has
\(r=n-1\). A divisor of \(n\) satisfying the minus-one condition has
the order of 3 divisible by \(2^m\) when the divisor is prime. Such a
prime factor is one modulo \(2^m\), as is its cofactor. Since \(n<2^{2m}\),
the cofactor must equal one. Verify a proposed prime by the individual
Proth congruence \(3^{(n-1)/2}=-1\bmod n\).

## Trying to read matches early

For the [mirror test](proth_interval_mirror.md) with \(T=1\), mark the
pixel if \(1+r-n=0\bmod 3^s\). The picture follows the diagonal in order
of increasing \(n\), wrapping every 101 eligible positions.

| Squarings left | Primes matching at 3 trits | Composites matching at 3 trits |
|---:|---:|---:|
| 14 | 30 | 123 |
| 7 | 13 | 156 |
| 3 | 19 | 144 |
| 2 | 19 | 140 |
| 1 | 25 | 154 |
| 0 | 558 | 136 |

One step early the prime fraction among matches was \(25/179=13.97\%\),
below \(558/3636=15.35\%\) overall. Even a perfect prediction of these
early matches would discard 533 known primes. At the end all 558 primes
passed ten trits and every composite failed on these particular inputs.
The per-label common-exponent loop with history took 0.88 CPU seconds
following construction of the six exponents. Direct Proth powers took
0.0023 seconds. The common exponents at this scale reach 14,186 bits.

I applied the same rule to the next 16,384 diagonal positions beyond
the image, recomputing the common odd multiple within each new group.
Of the 3,643 eligible numbers, 525 were prime. One squaring early
the three-trit matches included 22 primes and 148 composites, a
12.94% prime fraction compared with 14.41% overall. At the final
step the matches included all 525 primes and 130 composites. Again
ten trits separated these particular cases exactly.

A different observation gives a usable exclusion on the original grid.
One step early, 462
composites already had \(r=1\), and 2,730 had \(\gcd(r-1,n)>1\), including
the 462. Any divisor where the residue has reached one keeps it through
every remaining squaring. A prime must still reach minus one. The next
calculation uses divisors with this property directly.

## Which new divisors does this detect?

The original grid stops at \(Z=536838145\). Extend the diagonal to
\(2^{30}-1\) and use all 1,024 parallel progressions with offsets
\(32r,\ 0\le r<1024\). Equivalently take primes
\(q=1+32d\) with \(Z<q<2^{30}\). This choice ensures
\(d<2^{25}<N=50331647\). It also includes the partial strip at the edge.

In the [full interval](proth_binary_interval.md) put
\(L=\operatorname{lcm}_{k\le N,\,(k,6)=1}k\),
\(m=186964201,\ Y=2^mL^2,\ A_j=6j+5,\ n_j=1+Y/A_j\).
Write \(q-1=2^a3^c u\) with \((u,6)=1\). Then \(a\le29,\ c\le15\),
and \(u\mid L\). Thus
\[
        3^{\,2^{29}3^{15}L^2}=1\bmod q .
\]
Multiplying the common exponent by \(3^{15}\) leaves the prime's final
minus-one condition intact since this multiplier is odd. At \(b\) steps
of squaring after the odd exponent, the unmodified test has reached
one modulo \(q\) exactly when \(3^{2^b u}=1\bmod q\). The modified
test uses \(3^{2^b3^c u}\). This follows by taking the gcd of each
exponent with \(q-1\). These small tests apply to known divisors.
The expensive initial power modulo each large candidate is avoided.

| Squarings after the odd exponent | New indices covered with \(L^2\) | With \(3^{15}L^2\) |
|---:|---:|---:|
| 5 | 5,629 | 10,514 |
| 10 | 9,788 | 15,650 |
| 15 | 9,917 | 15,801 |
| 29 | 9,919 | 15,805 |

For the actual sieve compute \(a=q-[Y]_q\). A match requires
\(a\le N,\ a=5\bmod6\). Then \(j=(a-5)/6\), and \(q\mid Y+a=a n_j\).
Because \(q>N\), it divides \(n_j\). The extension of the center line
alone supplied 19 matches, 15 new. One example is \(q=553353217\),
\(j=4859464,\ A_j=29156789\). Offsets on the other lines gave the
remaining exclusions.

A sieve at stride 32 found 1,638,006 primes. A scaled remainder tree
computed all their remainders. The 17,959 matching pairs involve
17,943 indices. The earlier [grid and archive mask](grid_run_projection.md)
already covered 2,138 of them. Direct FLINT division through a remainder
tree using the full \(Y\) checked all matching pairs. A second
implementation sieved all odd numbers in the interval, found 26,208,930
primes before the stride selection, and independently reduced \(Y\)
through groups of 32 primes. Both calculations agreed on every pair.
A low-priority single-thread run of the projection with verification and
file output took 6.46 CPU seconds. The hardware cost of this small sieve
gives no estimate for solving the remaining primality tests.

For scale, assigning each \(q\) an independent uniformly random nonzero
residue of \(Y\) would give \(7398429\sum_q1/(q-1)=15677.2\) new pairs
with standard deviation 124.6. The actual count is 1.15 reference
standard deviations higher. The [square in the real input](proth_interval_density.md)
restricts the possible residues. This comparison is descriptive.

## Using the exclusions

The TSV has zero-based indices and prime divisors. Calling
**grid_proth_diagonal.refined_mask()** verifies the original mask,
the new pairs and the final packed bit checksum, then returns a Boolean
array of the remaining indices. The SHA-256 of the new pairs sorted by
index then divisor as little-endian uint32 pairs is
**367c641eb69b372a5ff571c8b7900e6701565d23b1e8a2168cc4a6cd25362612**.
The final mask packed least significant bit first has SHA-256
**e9bf7fc2c47b3e21442544bd815498f12d4dc230c350867a3018745c70f2478d**.

Replaying the conventional common power on this mask would still
take \(7382624\cdot332192840=2452454833212160\) full-width squarings.
Three further experiments tested [splitting the binary index](grid_proth_split.md),
[linear recurrences](proth_interval_recurrence.md) and
[sharing powers within square classes](proth_interval_paths.md).
The latter two use the preceding mask for reproducibility.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_diagonal.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_figure.py
~~~
