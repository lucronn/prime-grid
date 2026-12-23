# Sharing one prime grid calculation across 512 distinct rows

A single table reproduced all the marks on **8,371,200 distinct small
integers**. The 23-bit decoder nominated the composite 14,935,096,657,261.
Using the table to search the first row directly proved 839,693,989.
Even when charging the table just once to find **512 primes**, the same
512 proofs took **23.920 ms with the grid and 5.113 ms directly**.
The shared calculation was 4.68 times slower in that comparison.

The [earlier benchmarks](grid_order_new_theta36_axisrounds.md) had
8,371,200 slots each but only 4,098,400 and 964,650 distinct integers.
These tests measure arithmetic on short labels. The 53.3174% lower
bound in the earlier analysis concerns fresh draws at prize size
given exact answers. The small grids have hundreds of thousands of
marks per group, while the full-size analysis expects fewer than one.

[Replay](grid_order_new_theta36_axisjoin.py) ·
[Period reader](grid_order_new_theta36_axisperiod.cpp) ·
[Independent divisor sieve](grid_order_new_theta36_circle.cpp)

## A single progression for all starts

Write \(Q=S/24,\ c_*=(Q-1)/2,\ d=QB\). Every row has the form
\[
 c_i+jd = c_*+Q(A_i+jB),\qquad 0\le A_i<B,\quad 0\le j<w.
\]
Use the [period calculation](grid_order_new_theta36_axisperiod.md)
once with start \(c_*\), spacing Q and length \(Bw\). XOR adjacent
prefixes to recover individual marks. Reshape the result into w blocks
of B positions and take position \(A_i\) from every block for row i.
This handles repeated starts and both groups with one sweep.

XOR the first group to get the pilot. For each group's position word,
first XOR slots congruent modulo 511 or 8191 separately, then weight
the folded bits by the corresponding register states. Combining the
two remainders gives the [same 22-bit word](grid_order_new_theta36_axisrounds.md#one-pilot-bit-and-a-position-word)
because the respective powers of u have those periods. This reduction
uses all marks first. The periods concern the tags, with no periodicity
assumption on primes.

## Controls and measurements

Use \(W=6\), so \(Q=q\). The last test uses \(q=28001,\ X=2^{29}\),
\(K=799,\ B=1750,\ L=35\). Choose 512 distinct starts without replacement
from the 549 screened choices in \([799,1598)\), using seed 2310.
Since the starts are distinct modulo B, all the selected numbers differ.
This deliberate sampling change tests reuse on a grid without duplicates.

| Total rows | Width | B | Distinct labels | Previous two reads, ms | Shared calculation, ms |
|---:|---:|---:|---:|---:|---:|
| 96 | 87,200 | 210 | 4,098,400 | 201.076 | 31.921 |
| 512 | 16,350 | 210 | 964,650 | 70.548 | 12.778 |
| 512 | 16,350 | 1,750 | 8,371,200 | Outside reader range | 39.601 |

The previous implementation accepts \(d\le 2^{23}\). On the first
two grids the shared calculation returned both words and the pilot.
It was 6.30× and 5.52× faster than the previous reader returning
the pilot and just the chosen word. All three nominations were composite. The last
grid gave 643,906 and 644,905 marks, pilot zero, words 0x77e3d and
0x231ac6, and decoded slot 3,707,799 of the second group.

A separate sieve counted divisors on every label of all three expanded
progressions. It agreed on **50,358,000 of 50,358,000** marks including
the unused rows. Direct summation over the sieve's marked indices
verified both registers in all six words.

### Comparing searches that prove the same prime

The table already holds individual marks. Scan the first row in order,
skipping unmarked positions and trying the same base-two order proof
as in the direct search. This comparison omits the position words.
The direct method begins at column zero.

| Distinct labels | First prime proved | Direct attempts | Direct ms | Shared table and proof ms |
|---:|---:|---:|---:|---:|
| 4,098,400 | 934,132,477 | 6 | 0.068 | 14.724 |
| 964,650 | 54,057,301 | 1 | 0.014 | 2.478 |
| 8,371,200 | 839,693,989 | 1 | 0.016 | 22.875 |

The first position on the distinct grid happened to be prime.
Searching from the start of **each** of the 512 rows took 2,444
direct attempts, averaging 4.77 per row and 0.0783 ms per search
with the general proof routine. Filtering by the shared table gave
the same first certified prime in every row. FLINT independently
verified all 512 primes.

The 512-proof timing at the top uses the specialized single-factor
order proof on both sides. This removes the general product tree and
its redundant cross-checks for a one-prime q. One shared table serves
all rows in that comparison. The first two timing tables use the general
routine for comparability with the earlier runs. These are single-thread
CPU medians over three grid runs, 21 first-row direct runs, five general
direct batches and seven specialized batches per method. Times include
table construction when used, reading and proof attempts. They exclude
compilation, choosing inputs and independent verification.

## Why this approach stops at reduced sizes

At prize size, \(X=2^{332192810},\ K>2^{221243920},\ B\ge2K\).
The full shared prefix has \(Bw>2^{221243934}\) bits even at the
smaller width of 16,350. The native implementation caps it at
\(2^{25}\) bits.

**Partial sharing.** Suppose instead one uses a period table at any
spacing D on a progression containing an entire row. Since the first
and last required coefficients are \((w-1)d\) apart, the table needs
at least \((w-1)d/D+1\) prefix bits. The period reader also indexes
at least D residue buckets. Even at one bit per bucket, peak storage
in this implementation is bounded below by
\[
 \max(D,(w-1)d/D)\ \ge\ \sqrt{(w-1)d}
 \ \ge\ \sqrt{16349\,X/12}\ >\ 2^{166096410}\ \text{bits}.
\]
Here \(d=SB/24\ge X/12\). This rules out tuning the amount of
sharing within this period-table design.

**Checking only compatible pairs.** If the full table is skipped,
one might enumerate all positive \(x,y\) satisfying
\(x^2+12y^2\equiv1\bmod Q\), then check the requested starts.
Even the square \(R\le x,y<2R,\ R=2^{166096409}\) contributes
more than \(2^{221243928}\) pairs. Indeed the labels there are below
\(52R^2=13312X<2(w-1)X\), inside the common progression's range.
For each prime \(p\mid Q\) there are \(p-\left(\frac{-12}{p}\right)\)
solutions modulo p. This follows by summing the quadratic character
of \(1-12y^2\), using that \(u^2-v^2=a\) has \(p-1\) solutions for
nonzero a modulo an odd prime. The squarefree Q is coprime to six.
Combining residues gives at least \(\varphi(Q)>Q/2\) pairs modulo Q,
since the factors from \(W/6\) contribute a ratio above 0.513 and
the remaining 216,697 primes are at least \(2^{511}\).
Each class gives at least \(R/(4Q)\) choices per coordinate after
requiring x coprime to six and y odd. Hence the count exceeds
\(R^2/(32Q)>2^{221243928}\) using \(Q<2^{110948885}\).
This bound applies when the start test follows enumeration modulo Q.
It leaves open algorithms that combine contributions before visiting
individual pairs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisjoin.py
~~~
