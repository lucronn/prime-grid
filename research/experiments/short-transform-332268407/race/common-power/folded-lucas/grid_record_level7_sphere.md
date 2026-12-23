# Predicting prime counts beyond Prime Grid

Three groups of signed labels have repeating parity. After removing
the effect of square divisors, the rule gave the correct odd or even
prime count in **96 of 96 groups** spanning **97,683 numbers** above
the [visualizer's](<../../../../../../Explore Prime Grid.html>)
limit of 536,838,145. An independent primality pass counted 21,133 primes.

At the edge of the grid the groups were small enough to reconstruct
26 individual classifications with five small divisibility witnesses.
The six primes were **536,846,263**, **536,852,143**, **536,868,103**,
**536,868,511**, **536,869,951** and **536,870,791**. The edge
example was explored during development. The four larger checks
computed the complete predictions before the independent primality pass.

[Results in the visualizer's colors](<../../../../../figures/Beyond Prime Grid.png>) ·
[Original three bands](<../../../../../figures/Three bands in Prime Grid.png>) ·
[Prediction replay](grid_record_level7_predict.py) ·
[Rotation proof](grid_record_level7_rotation.md)

## How the bands work

Write \(e=2m+3,\ N=2^e-t^2>0\). Choose the sign of each odd \(t\)
to make it 1 modulo 4 and require \(3\nmid t\). This counts each
value once, including where the viewer mirrors the two halves.
For the three rows and eight columns use
\[
       c=2^{-m}t\bmod7\in\{0,2,5\},\qquad
       t\bmod32\in\{1,5,9,13,17,21,25,29\}.
\]
These are groups of labels selected from the grid. Two labels in
one group differ by a multiple of 224.

Mark \(N\) if it has an odd number of positive divisor pairs.
At \(e=17\) to \(25\), every column in row zero changes mark
parity. From \(e=19\) to \(27\), row zero repeats and the other
two rows flip all eight columns. Starting at \(e\ge21\) each
advance of eight repeats all three rows. The [general rule](grid_record_level7_rotation.md)
also works with a rotation for larger numbers of columns.

The [initial comparison](grid_record_level7_picture.py) checked
6,155 values against the visualizer in both directions and an
independent integer tree. The three rows contained 2,638 values,
842 marks and 819 primes. The prime-only changes agreed with the
mark changes in 35 of the 48 cells. The 23 composite marks explain
all 13 discrepancies.

## Correcting for squares

An odd number of positive divisor pairs occurs precisely for
\(N=p s^2\) where \(p\) is prime and \(v_p(s)\) is even.
Indeed \(N=7\bmod24\) is nonsquare and the divisor count must
be 2 modulo 4. Exactly one odd-exponent prime has exponent 1 modulo 4.
The case \(s=1\) is exactly primality.

Every prime \(q\mid N\) is \(1,7\bmod8\), since \(e\) is odd and
two is a square modulo \(q\). The chosen rows exclude seven, so
\(q\ge17\). In addition, any integer cofactor \(N/q^2\) is 7 modulo
24 and prime to seven, hence at least 31. This makes the correction
possible with the viewer alone through \(e=37\).

1. For each eligible prime \(q\le\sqrt{2^e/31}\), lift the two
   roots of \(t^2=2^e\bmod q^2\). Visit those progressions and
   strip every available copy of \(q^2\). Accumulate \(s\) for
   each affected label.
2. For a nontrivial \(s\) the remaining \(p=N/s^2\) is at most
   \(2^{37}/17^2<536838145\). Check the corresponding pixel and
   the parity of \(v_p(s)\). This accounts for every composite mark.
3. XOR the source prime parity with the source composite marks,
   apply the row rule, then XOR away target composite marks and
   target primes still visible in the viewer. The result is the
   prime-count parity above the viewer's limit in each group.

The five calculations together requested 8,312 distinct visible
pixels. The replay uses the HTML's numberAt and smallFactor functions,
checks both coordinates and records each number just once.
It checks the estimates by a separate enumeration of congruence
classes and FLINT primality tests on every number above the limit.

| Source \(e\) | Target \(e\) | Values beyond the grid | Verified primes | Odd groups | Nonempty groups matched |
|---:|---:|---:|---:|---:|---:|
| 21 | 29 | 26 | 6 | 6 | 21 / 21 |
| 23 | 31 | 5,733 | 1,391 | 9 | 24 / 24 |
| 25 | 33 | 12,820 | 2,941 | 15 | 24 / 24 |
| 19 | 35 | 26,273 | 5,861 | 11 | 24 / 24 |
| 21 | 37 | 52,857 | 10,940 | 16 | 24 / 24 |

At \(e=29\), 16 groups were singletons. Five more contained two
values each. A factor 47, 113, 17, 31 or 41 settled one member of
each pair. The parity then gave the other member's classification.
At the four larger exponents an odd group certifies at least one
prime. An even group can also contain many primes. The experiment
measures exact parity recovery. It gives no measured speedup for
identifying an individual prime at the larger sizes.

## The two prize-scale powers

For \(N=2^{D+2}-t^2\), take \(D=2m+1\). The [surviving strip](grid_record_normscan.md)
at \(D=332192839\) has \(m=166096419\), divisible by three.
All 13,075,787 survivors occupy five rows, since \(c=\pm1\)
would force a factor of seven. We can now group all five rows into
**1,024 columns each** by \(t\bmod4096\). The two extra rows
\(c=3,4\) also admit a [separate calculation](grid_record_level7_lift.md).

| Normalized row \(c\) | Strip survivors at first degree | Odd cells at \(D=332192839\) | Odd cells at \(D=332192849\) |
|---:|---:|---:|---:|
| 0 | 2,615,244 | 510 | 524 |
| 2 | 2,615,503 | 504 | 534 |
| 5 | 2,614,387 | 489 | 513 |
| 3 | 2,615,305 | 515 | 499 |
| 4 | 2,615,348 | 524 | 544 |
| Total | 13,075,787 | 2,542 | 2,614 |

The last two columns count odd groups of **marks after removing
lower ideal orders**, over the full interval \(t^2<2^{D+2}\).
The rows for the second degree correspond to physical residues
\(0,1,6,5,2\bmod7\), respectively. At the first degree all
survivors have \(t=1\bmod4096\). Only row 2 has odd parity there
after the order restriction. Restricting to \(1\bmod2048\) gives
rows 0 and 4 instead. All these groups contain many unrelated labels.
The result supplies **zero further exclusions** on the trial strip.

Across the two degrees the table forces at least 5,156 distinct
primes \(p>2^{53}\) occurring in \(N=p s^2\). This follows from
the [order and class-number argument](grid_record_level7_order.md)
because each \(p\) contributes at most one signed trace at a
degree and its exact order distinguishes the degrees. Its value,
the size of \(s\), and its membership in the strip are unknown.

For clarity, the extension of order removal to all five rows
uses \(7\nmid N\). In the trace recurrence
\(V_0=2,\ V_1=t,\ V_{j+1}=tV_j-2^d V_{j-1}\), powering by \(k=D/d\)
sends a trace at \(d\) to \(V_k\) at \(D\). On the five allowed
rows the two roots modulo seven are distinct. Raising to \(k\) is
bijective on the group of order 48 since \(\gcd(k,6)=1\).
Thus the rows are permuted, and the exclusion of zero trace modulo
three is preserved by the same reasoning over the field of nine
elements. The prime \(p\) is 7 modulo 24 and differs from seven,
so it divides neither production degree. Its valuation in the
square factor is preserved. The degree-one trace gives only \(p=7\)
and drops out. For all other divisors evaluate \(V_k\) modulo 4096
by doubling, retaining the determinant even at \(d=11\). XOR the
permuted tables for squarefree ratios \(k\), as in the order proof.

## Computing the higher-resolution tables

The [integer tree](grid_sphere_tree.md) starts at \((u,y,z)=(1,1,1)\)
and branches to \((z,2\sigma u-y,2\sigma u+3y)\) for both signs.
At depth \(m\), it records \(t=z\) and
\(4u^2+3y^2+z^2=2^{2m+3}\). For \(4P=2^h\) and \(2m+3\ge h+1\),
put \(a=u/y\bmod 2P,\ b=z/y\bmod4P\). The norm gives
\[
              b^2=-3-4a^2\bmod8P,\qquad b=1\bmod4.
\]
This determines \(b\) uniquely because the sum of two such roots
has valuation one. The square \(4a^2\bmod8P\) needs only
\(a\bmod 2P\). Track the 56 colors
\(2^{-m}(u,y,z)\bmod7=(x,v,w)\) lying on \(4x^2+3v^2+w^2=1\).
The child updates are
\[
 a'=b/d_\sigma\bmod2P,\quad y'=y d_\sigma\bmod4P,\quad
 d_\sigma=2\sigma a-1,\qquad
 (x',v',w')=(4w,\sigma x-4v,\sigma x+12v)\bmod7 .
\]
There are \(P/2\) slopes. At each slope and color a \(P\)-bit word
stores the parity at each \(\log_5 y\bmod P\). Each child rotates
the word, and at output we rotate by \(\log_5 b\) to read \(z\).
Slopes differing by \(P\) have the same \(b\), and their \(d_\sigma\)
differ by \(2P\). Thus the words can be combined after a half
rotation for the transitions. The replay checks that every target
slot receives exactly one combined word and each sign permutes all
colors.

At \(P=1024\) the complete state at depth 2,060 recurred at 3,084.
The deterministic update makes reduction of every larger depth
exact. The \(P=128\) and \(P=1024\) calculations took 0.86 CPU
seconds together in a sample run. They agreed on 422 projected
tables. Direct factoring checked 130,195 smaller traces, including
lower-order removal. The independent [finite-field transfer](grid_record_level7_lift.py)
agreed on 16,640 entries for the last two rows modulo 256 at 130
degrees, including both production degrees.

For the trial strip, even the initial condition \(t=1\bmod2^{166096393}\)
requires \(P=2^{166096391}\). A complete state uses \(28P^2\)
bits. The scalar sequence for **one column** also resists a short
constant-coefficient linear recurrence in depth. For any fixed
normalized row and column in (1), XOR the sequence with its shift
by \(P\) depths. Since \(\gamma^P=1\bmod4P\), telescoping (1)
makes the last one occur at \(P-1\) for row 0 or \(P\) for rows
2 and 5. From depth \(m_0\) before this point the shifted difference
has binary recurrence order at least \(P-m_0\) by its final one.
A recurrence for the original sequence would hold for its difference
too. The [other two rows](grid_record_level7_lift.md) have their own
recurrence obstruction. These bounds apply to the raw mark sequences.
An isolated calculation for one exponent remains open.

[Limits of lower-degree substitution](grid_record_level7_degree.md) ·
[Limits of combining residue filters](grid_record_level7_mask.md) ·
[Native transfer](grid_record_level7_sphere.cpp)

## Replay

Run from the directory containing these files. The two figure scripts
add the viewer's embedded Inter fonts to their plots.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_level7_predict.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_level7_sphere.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_record_level7_picture.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_record_level7_edgeview.py
~~~
