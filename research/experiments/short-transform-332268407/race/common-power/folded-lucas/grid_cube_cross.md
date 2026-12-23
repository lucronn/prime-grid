# Every fourth diagonal in Prime Grid

Prime pixels supplied verified divisors for **851 more candidates** in the
[100-million-digit search](grid_translate_family.md), reducing the trial
pool from 15,797,851 to **15,797,000**. That is a 0.00539% reduction.
They also settled 70 previously ambiguous composite terms in the parity
calculation. The two parity answers and the winning prime remain open.

The [subsequent full grid scan](grid_record_normscan.md) extended this
calculation to all 13,556,203 eligible prime pixels above 16,777,215.
It eliminated another 2,721,213 candidates, leaving **13,075,787**.

[Full-resolution plot](<../../../../../figures/Every fourth diagonal in Prime Grid.png>) ·
[Interactive visualizer](<../../../../../../Explore Prime Grid.html>) ·
[921 factor records](grid_cube_cross.tsv) · [Replay](grid_cube_cross.py) ·
[Plot code](grid_cube_cross_picture.py) · [Both axes at the prize exponent](grid_cube_axes.md)

The [two-axis cancellation bound](grid_axis_local.md) limits how much
these overlays can narrow the search. A [different strip](grid_twist_thirteen.md)
uses the multiplier 13 and gives an odd total at every odd exponent
from five onward.

## Finding the two pixels

At column 33, row 36 in the **regrouped** plot, five pairs land in
the same cell. In one pair both numbers are prime. Search for
**58005223** and **515468189** in the original viewer. Their upper
coordinates are (8751, 14613) and (5872, 652), counting from zero.
Their lower copies repeat the same numbers.

For odd \(e=2m+3\), generate the [integer sphere](grid_sphere_tree.md)
from \((1,1,1)\) by \(m\) steps, taking both signs at each step.
\[
 (u_0,y_0,z_0)\longmapsto
 (u,y,z)=(z_0,2s u_0-y_0,2s u_0+3y_0),\quad s=\pm1 .
\]
Every normalized solution of \(4u^2+3y^2+z^2=2^e\) with \(u,y,z=1\bmod4\)
occurs once. Pair the column value \(2^e-z^2\) with the row value
\(2^e-3y^2\). At the highlighted point \(e=29,\ |u|=3025,\ y=-2671,\ z=-21883\).

Group the points by column \(Z=(z-1)/4\) and row \(Y=(y-1)/4\),
reducing each modulo 64 for display. On the last step
\[
                 Z-Y=y_0=1\bmod4.
\]
This forces three empty diagonals between successive allowed ones.
Moreover, changing the last sign moves both coordinates by the same
odd integer \(u_0\). Every full diagonal has even occupancy since
siblings stay together. Clipping to visible numbers can split pairs.
The spacing applies to every point, including composites.

The plot keeps the highest number of primes **in a single pair** in
each bin. Of 4,096 bins, 1,023 contain visible pairs. There are 173
green bins, 15 with two prime pairs and 158 with one. Combining a prime
row from one pair with a prime column from another would inflate the score.

## Reading primes along both axes in one pass

Count on the full signed axes before folding or clipping. The column
criterion is [one point and \(\gcd(u,y)=1\)](grid_sphere_tree.md#reading-primes-without-other-prime-tests).
For the row the corresponding criterion is **one point and
\(\gcd(u,z)=1\)**. To prove it, write \(n=2^e-3y^2=5\bmod24\).
A representation \(n=(2u)^2+z^2\) has one odd coordinate and the
other twice an odd integer by reduction modulo eight. Each choice of
absolute coordinates in this order has one pair of signs giving
\(u,z=1\bmod4\). Since \(n\) is a nonsquare there are no axes.
The two-square theorem, dividing by eight for signs and order, gives
zero points if any prime \(3\bmod4\) has odd valuation, and otherwise
\[
                  \frac12\prod_{p=1\bmod4}(v_p(n)+1).
\]
One point forces one prime \(1\bmod4\) to exponent one and permits
only a square of primes \(3\bmod4\) alongside it. Any such prime
divides both coordinates. Conversely a common factor supplies a
square divisor. The parity alone equals the parity of the number
of divisor pairs. If a prime \(3\bmod4\) has odd valuation, at least
two do because \(n=1\bmod4\).

The replay ran the HTML's numberAt on both halves and smallFactor on
each distinct displayed value. Independent FLINT primality and divisor
counts agreed throughout. There were **4,659 primes in 25,108 distinct
visible positions**. The single-point rule alone at \(e=29\) left
39 false column matches and 23 false row matches. Both gcd checks
together removed all 62.

| \(e\) | Columns | Prime columns | Rows | Prime rows | Pairs fully visible | Both prime | Expected from marginals |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 1,931 | 425 | 1,672 | 313 | 2,048 | 68 | 64.95 |
| 27 | 3,862 | 803 | 3,344 | 582 | 4,096 | 120 | 114.10 |
| 29 | 7,662 | 1,447 | 6,637 | 1,089 | 8,060 | 188 | 191.84 |

For the reference, randomly permute row flags across fully visible
points and keep column flags fixed. At 29 the mean is
\(1437\cdot1076/8060\). The excess changes sign across samples.
The useful information for the search is the divisor carried by a
column, including columns whose partner is composite.

## Turning a pixel into a divisor

Take \(R=166096393,\ B=27,\ E=2R+2B+1\). For a displayed column prime
\(q=2^e-x^2\) with \(x=|z|\), we already have a root of 2 modulo \(q\),
namely \(x2^{-\lfloor e/2\rfloor}\). The two progressions of labels
where \(q\) divides \(N_j=2^E-(1+2^Rj)^2\) are exactly
\[
            j=-2^{-R}\ \pm\ x\,2^{B-\lfloor e/2\rfloor}\pmod q .
\]
Squaring the offset gives \(2^{55}\) modulo \(q\). A row prime is
5 modulo 8, where 2 is a nonsquare, so it can never divide any \(N_j\).

For \(q=58005223\), the center is 32,971,271 and the offset 5,249,867.
The negative branch contains **−146,294,265** and **−30,283,819**.
Both survived the [24-bit screen and earlier paired factors](grid_strip_lift.md).
The labels differ by exactly \(2q\). The factor occurs once at each label.

Of the 2,451 column primes above the old cutoff, the two progressions
hit 7,073 distinct eligible labels. Of these, 6,152 already had a
zero-parity witness. The remaining 921 labels had 677 distinct
divisors. At every hit, direct evaluation modulo \(q^2\) gave valuation
one. The [class-order bound](grid_sphere_order.md) then implies parity
zero since \(q<2^{53}\).

| Source \(e\) | Newly excluded trial survivors | Of those, paired with a prime row | Previously composite terms resolved |
|---:|---:|---:|---:|
| 25 | 339 | 58 | 25 |
| 27 | 308 | 43 | 26 |
| 29 | 204 | 25 | 19 |
| Total | 851 | 126 | 70 |

There are now 7,899,228 trial survivors at \(j=1\bmod4\) and 7,897,772
at \(j=3\bmod4\). Another 551,751 and 552,701 respectively have a
known square part and unresolved parity. This leaves **16,901,452**
terms across the two sums.

The tab-separated fields are \(j,q,e,x\), a flag for a visible prime
partner, and prior status (0 trial survivor, 1 known square part).
To reproduce the update, start from the 24-bit and mirror masks and
clear all recorded labels from both masks. The replay checks both
original digests first. A separate trial-division check proved all
677 divisors prime and evaluated \(A^2(2^{55}-j^2)-2Aj-1\) modulo
\(q^2\) with \(A=2^R\) for each record. SHA-256 digests in order of
factor records, updated trial mask and updated unresolved mask follow.

~~~text
954da0980fc0480729b9b2ed99b2d6fbe469eac4f70038a055eecc76ac4a58cc
bca1d060f183379f10807642d7b158ceba4415d7e1bd716d7383a318cffe21e2
e1f64fcb96ba7bfffe29976d5b72cfd006357a73031cb382542d7a581c168eb9
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_cube_cross.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_cube_cross_picture.py
~~~
