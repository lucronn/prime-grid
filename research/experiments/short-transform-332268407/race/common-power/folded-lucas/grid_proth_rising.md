# Rising diagonals through 2³⁰

Extending the rising diagonals ruled out **230,238** more 100-million-digit
candidates, or 3.119% of the 7,382,624 left by the
[falling diagonal](grid_proth_diagonal.md). The combined screens have
proved 1,236,222 of the original 8,388,608 candidates composite.
**7,152,386 remained at this stage**. The subsequent
[32-exponent scan](grid_proth_windows.md) removed another 2,639.
Use **grid_proth_windows.updated_mask()** for the 7,149,747 current labels.

The [grid's strongest diagonal shift](grid_run_projection.md) was 2,310.
Among 5,223,718 pairs of eligible primes at that spacing, both primes
ruled out surviving candidates in 476 cases. A reference model predicted
494.6 with a standard deviation of 22.2. The shift gave no evidence of
improved selection in this interval.

[Overlap image](<../../../../../figures/Prime factor overlap.png>) · [Common spacing pattern](grid_proth_neighborhood.md) · [Replay](grid_proth_rising.py) · [Surviving candidates](grid_proth_rising.bits)

## How a diagonal pixel eliminates a candidate

On the upper half of the 32,767-wide grid, moving up and right adds
32,766 to the value. Since \(32766=6\cdot43\cdot127\), writing
\(q=6k\pm1\) and \(k=5461r+c\) gives 5,461 parallel progressions per
sign, each with \(0\le c<5461\). Sieving consecutive blocks of \(k\)
covers both families, including partial progressions at the ends.
The interval \(536838145<q<2^{30}\) begins beyond the image.
Of 26,208,930 primes, the previous pass covered the 1,638,006 with
\(q\equiv1\bmod32\). That leaves 24,570,924 to check.

The [Proth interval](proth_binary_interval.md) uses
\(N=50331647\), \(L=\operatorname{lcm}_{1\le i\le N,\,(i,6)=1} i\),
\(Y=2^{186964201}L^2\), and \(A_j=6j+5\). Candidate \(j\) is
\(n_j=1+Y/A_j\), with zero-based indices. Compute \(a=q-(Y\bmod q)\).
The only possible match has \(a\le N\) and \(a\equiv5\bmod6\).
Then \(j=(a-5)/6\). Since \(q\mid Y+a=a n_j\) and \(0<a<q\),
the prime \(q\) divides \(n_j\).

The first pair of useful divisors at spacing 2,310 illustrates the rule.

| Prime divisor \(q\) | Label \(j\) | Offset \(A_j\) |
|---:|---:|---:|
| 536,862,419 | 831,482 | 4,988,897 |
| 536,864,729 | 5,291,308 | 31,747,853 |

A useful divisor hits a label still in the list at the start of this pass.
Both signs use the same initial list.

The [image replay](grid_proth_overlay.py) runs the [viewer's](<../../../../../../Explore Prime Grid.html>)
diagonal sieve with the upper limit extended. It aligns two 81-by-41
regions at these divisors. FLINT agreed on all 6,642 prime and composite
positions. The 44 green pixels each indicate two primes. The circle
identifies the pair above, separately verified by constructing both
100-million-digit candidates and dividing them by the two primes.

| Family | Primes checked | Skipped | Matches | Distinct labels | Useful divisors | New exclusions |
|---|---:|---:|---:|---:|---:|---:|
| \(6k+1\) | 12,285,507 | 818,876 | 133,405 | 132,390 | 117,076 | 116,174 |
| \(6k-1\) | 12,285,417 | 819,130 | 133,556 | 132,504 | 116,801 | 115,896 |
| Combined | 24,570,924 | 1,638,006 | 266,961 | 262,770 | 233,877 | 230,238 |

Both signs hit 1,832 of the new exclusions. Of the 230,238 distinct
candidates removed, 226,635 had one new divisor, 3,567 had two and 36
had three.

## Comparing the shifts

The five comparison shifts are odd multiples of 2,310 with the same
distinct prime factors and the same gcd with 32. For each sign, partition
the interval into groups of \(128\cdot5461=699008\) consecutive values
of \(k\), retaining the partial group at the end. Omit the last
\(25410/6=4235\) left endpoints per group for every shift, so each pair
stays in its group. Count an edge when both endpoints are eligible primes.

| Shift | Edges | Both useful | Reference mean | SD | Standardized difference |
|---:|---:|---:|---:|---:|---:|
| 2,310 | 5,223,718 | 476 | 494.63 | 22.19 | −0.84 |
| 6,930 | 5,220,965 | 494 | 494.42 | 22.18 | −0.02 |
| 11,550 | 5,223,750 | 527 | 494.73 | 22.19 | +1.45 |
| 16,170 | 5,223,040 | 480 | 494.51 | 22.19 | −0.65 |
| 20,790 | 5,220,772 | 536 | 494.51 | 22.19 | +1.87 |
| 25,410 | 5,221,388 | 501 | 494.54 | 22.19 | +0.29 |

The reference model assigns each group's \(K\) useful flags uniformly
among its \(P\) eligible primes, independently across groups. Put
\(p_i=\prod_{t=0}^{i-1}(K-t)/(P-t)\). If the group contains \(E\) edges
and \(B\) unordered pairs of edges sharing an endpoint, the mean is
\(E p_2\) and the variance is
\[
 E p_2(1-p_2)+2B(p_3-p_2^2)+\bigl[E(E-1)-2B\bigr]\, (p_4-p_2^2).
\]
Sum the means and variances over groups. These statistics describe
the observed spacing under a local randomization model. Actual useful
flags come from the deterministic residues of \(Y\).

## Verification and replay

A scaled GMP remainder tree located the matches. FLINT primality checks
and an independent remainder tree on the full 332,192,842-bit \(Y\)
verified every one of the 266,961 pairs. The single-thread, low-priority
run reported 46.82 CPU seconds, 49.03 seconds elapsed and 1,243,250,688
bytes peak resident memory with 22 groups per block. A second full run
with 19 groups per block took 44.35 CPU seconds, 44.91 seconds elapsed
and 1,213,644,800 bytes peak resident memory. It reproduced the pair
digests and survivor bitset exactly.

The 1 MiB bitset stores label \(j\) at bit \(j\bmod8\) of byte
\(\lfloor j/8\rfloor\), least significant bit first. A set bit means
further testing is required. Calling **grid_proth_rising.remaining_mask()**
checks the length and SHA-256 before returning a Boolean array.
The pair digests cover rows sorted first by label, then by divisor,
with both fields encoded as little-endian unsigned 32-bit integers.

| Data | SHA-256 |
|---|---|
| All pairs | 5bbb1f02e63f4e26c769ade5af56809c4c21a3eb4b39e8c1477e9b27a9d8e19f |
| Useful pairs | 57796f8b13f3c2341eaf646a9db162cad766c12faef705e09d61320d0ce7362a |
| Survivor bitset | f253cf098239524b4cda2bbaae2e22ace35f41cc9ca7a675e92adcf51d39102e |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_rising.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_overlay.py
~~~
