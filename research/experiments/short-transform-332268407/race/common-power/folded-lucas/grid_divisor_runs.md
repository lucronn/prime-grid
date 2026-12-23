# Fourfold spacing across the Prime Grid

The grid prime **50,342,597** divides six 100-million-digit candidates on
layers 11 through 16. The gap between their labels quadruples each time.
Three other primes also give six consecutive hits. Across this entire
32-layer family, six is the longest run for one prime divisor.

[Full-size image](<../../../../../figures/Fourfold spacing in Prime Grid.png>) · [Viewer](<../../../../../../Explore Prime Grid.html>) · [Scan and mask reader](grid_divisor_runs.py) · [Saved residues](grid_divisor_runs.u32le)

## What the pattern removed

The scan found **4,151,695 new composites** in layers 1 through 31.
Of those, **549,207 distinct positions** follow directly from a match
on the preceding layer. The other 3,602,488 have a divisor in the
scanned interval without needing a consecutive match. Every exclusion
has a specific prime divisor. A prime pixel represents that divisor.

| Quantity | Count |
|---|---:|
| Grid primes searched | 937,994 |
| Matches between a divisor and a candidate | 4,321,891 |
| Distinct composite candidates | 4,287,513 |
| Already excluded in layer zero | 134,287 |
| Already excluded in layers 1–31 | 1,531 |
| New exclusions in layers 1–31 | 4,151,695 |
| Unresolved in layer zero | 7,149,747 |
| Unresolved in layers 1–31 | 255,797,744 |

The higher layers started this pass with 259,949,439 unresolved
candidates. The reduction is **1.60%**. The original layer already
had a deeper divisor scan. Use **grid_divisor_runs.surviving(t)**
for each layer's current Boolean mask. A true entry needs further
testing. The [earlier screens](grid_proth_windows.md) and this
interval cover different divisor ranges on the higher layers.

## From one pixel to a run

The [candidate family](grid_proth_windows.md) uses
\(N=50,331,647,\ A_j=6j+5,\ 0\le j<2^{23}\), with \(L\) the least
common multiple of all integers through \(N\) coprime to six.
Set \(Y=2^{186964201}L^2\). The candidates are
\[
 n_{j,t}=1+\frac{4^tY}{A_j},\qquad 0\le t<32.
\]
All are odd and 2 modulo 3. Every other prime through \(N\) divides
\(L^2/A_j\). Hence every prime divisor \(q\) of a candidate exceeds
\(N\). For a fixed \(q\) and layer \(t\), the only possible matching
offset is the least nonnegative residue \(A=[-4^tY]_q\).
It is usable exactly when \(A\le N\) and \(A=5\bmod6\).

If the same prime divides a candidate on the next layer at offset \(A'\),
then \(q\mid4A-A'\). The difference lies strictly between \(-q\)
and \(4q\), and is 3 modulo 6. Since \(q\) is coprime to 6, the
only possible quotient is 3. This forces
\[
 A'=4A-3q,\qquad q-A'=4(q-A),\qquad j'=4j-(q-5)/2.
\]
If \(4A-3q\ge5\), this always gives another match within the layer
range, because \(A'<A\le N\) and \(A'=5\bmod6\).
A subsequent label difference is four times the previous one.

For any adjacent pair the same equation gives the finite bound
\[
 N<q\le(4N-5)/3=67,108,861 .
\]
This makes the search exhaustive for shared factors on adjacent
layers, even though much larger factors can occur on individual layers.

| Run length | Maximal runs |
|---:|---:|
| 1 | 3,250,407 |
| 2 | 493,868 |
| 3 | 25,827 |
| 4 | 1,472 |
| 5 | 71 |
| 6 | 4 |
| 7–32 | 0 |

In total 385,969 different primes give 550,242 adjacent pairs.
A run of length six contributes five adjacent pairs.

| Prime divisor | First layer | Last layer | Initial \(q-A\) |
|---:|---:|---:|---:|
| 50,342,597 | 11 | 16 | 31,194 |
| 50,346,137 | 16 | 21 | 17,136 |
| 50,351,149 | 16 | 21 | 34,604 |
| 50,348,273 | 21 | 26 | 22,332 |

The first prime is at zero-based column 3,899 and row 14,847 in the
upper grid. Full integer divisions gave zero remainder on all six
labels 8,385,233, 8,369,636, 8,307,248, 8,057,696, 7,059,488 and
3,066,656. Their successive gaps are 15,597, 62,388, 249,552, 998,208
and 3,992,832.

## Reproduction

The scan ran the viewer's **primeProgression** over all odd positions
in the interval, spanning rows 14,335–14,847. The reflected copy has
the same numbers. A separate sieve recovered the identical ordered
prime list. A GMP remainder tree first computed \(L\bmod q\), then
squared it and included the power of two. An independent FLINT tree
reduced the complete \(Y\) and verified every residue. The common
projection took 1.28 CPU seconds and the replay took 6.91 CPU seconds
on one low-priority thread. A separate pass iterating \(A\mapsto4A\bmod q\)
reproduced the totals and all four longest runs.

The table stores \(Y\bmod q\) as one little-endian unsigned 32-bit
integer per prime in increasing order. The reader checks the SHA-256
digest. To recover each witness at layer \(t\), call **q,u = read_table()**
and **i,j = layer(q,u,t)**. Then **q[i]** gives the divisors of
the labels **j** in the same order. The plot checks every pixel of its
crop against FLINT.

[Drawing code](grid_divisor_picture.py) · [Separate test of early power patterns](grid_prefix_bands.md)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_divisor_runs.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_divisor_picture.py
~~~
