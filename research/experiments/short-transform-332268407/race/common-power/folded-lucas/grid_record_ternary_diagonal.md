# Prime Grid shifts that produce repeated matches

In **Both halves**, choose **Select band → 30,030 apart**. The six columns starting at 1,062 overlay the six starting at 31,092. The viewer counted **3,348 prime matches**. Hover a lime cell to read its two numbers. Use **Next match** to jump to another. [Open Prime Grid](<../../../../../../Explore Prime Grid.html>)

For a five-prime example, look up **4,078,409** in the upper half. Move 15 pixels right and 15 down four times. The five primes are divisors of **132 distinct 100-million-digit candidates** that had survived trial division through 65,535. [Magnified overlay](<../../../../../figures/Five primes on a diagonal.png>)

## Which shifts work?

For grid width \(W=32767\), a translation \((u,v)\) within the upper half subtracts \(d=u+Wv\) from the number. When a prime \(p\) divides \(d\), the two positions have the same remainder modulo \(p\). One residue out of \(p\) then gives a multiple of \(p\) at either position. Otherwise two residues do. Thus the exact number of starts avoiding all prime divisors through 13 at both positions, over one full period of 30,030 integers, is

\[
 S(d)=\prod_{p\in\{2,3,5,7,11,13\}}(p-2+[p\mid d]).
\]

This is a way to choose promising shifts. For a high match rate maximize \(S\). For many total matches maximize \(S(W-|u|)(16383-|v|)\), accounting for the edges. Break ties in favor of the smaller displacement. The count of true prime matches below comes from the HTML sieve. It uses all **536,821,761 pixels** in the upper 16,383 full rows, with 28,189,198 primes. No wraparound or repeated lower copy enters these counts. [Shift replay](grid_record_ternary_shifts.py)

| Direction | Steps chosen for total | Matches | Steps chosen for density | Matches | Fraction of placements at that spacing |
|---|---:|---:|---:|---:|---:|
| Horizontal | 2,310 | 6,483,168 | 30,030 | 636,379 | 1.4192% |
| Vertical | 330 | 7,079,515 | 4,290 | 5,767,693 | 1.4556% |
| Down-right | 1,155 | 6,189,215 | 15,015 | 374,400 | 1.5417% |
| Down-left | 385 | 6,909,963 | 5,005 | 4,563,793 | 1.4448% |

For example the down-right steps of 15,013 and 15,015 gave 96,918 and 374,400 matches on 24,322,980 and 24,284,736 placements, respectively. They differ by only two steps. The second displacement preserves all six remainders. These are measured results for shifts picked by the formula. Establishing a maximum over every possible shift would require further comparisons.

For the six-column example the calculation includes both displayed halves and the center row. It sums the intersections separately in every column, then slides a width-six window over starts between the upper ×7 lines. Each test covers every complete aligned band at that shift. Replaying the winning pairs through the viewer's primeLine function and checking each number with FLINT gave the same counts.

| Shift | Starts compared | Source column | Destination column | Best overlap |
|---:|---:|---:|---:|---:|
| 14 | 4,678 | 17,666 | 17,680 | 1,100 |
| 2,310 | 4,350 | 15,657 | 17,967 | 3,096 |
| 30,030 | 390 | 1,062 | 31,092 | 3,348 |

The last pair has 1,844 matches above the middle row, one on it and 1,503 below it. The viewer starts near 13 matches in rows 15,609 through 15,636. Coordinates start at zero. Selecting a single half uses the upper pair or its reflected copy.

## Fifteen diagonal steps

The diagonal changes the number by \(W+1=32768\) at each pixel. This preserves the remainder modulo eight. The [candidate family](grid_record_ternary_center.md) has \(N_j=2^E-(x+2Qj)^2\), with odd \(E=332192859\) and \(Q=3^{104795162}\). Any odd prime divisor \(p\) needs a square root of two, so only the diagonals at \(1,7\bmod8\) can supply divisors.

On those diagonals, compare displacements 1 through 16. Require both endpoints in the same window without wrapping. The starting number \(a\) is prime and the other position has number \(a+32768k\). A gap of **15** won by raw count in the first window and again in the second.

| Pixel numbers | Valid prime starts at 15 | Pairs at 15 |
|---|---:|---:|
| 65,536–2,097,151 | 57,419 | 14,391 |
| 2,097,152–4,194,303 | 53,998 | 12,629 |

Restricting the second window to the **same 52,889 starts** for all 16 displacements gave 12,369 matches at 15 steps and 4,697 at one. Since the numerical gap \(491520=2^{15}\cdot3\cdot5\) is divisible by 3 and 5, all starts at 15 survive those tests at the second position. At one step 19,828 survive. The corresponding match rates after that filter are **23.39% and 23.69%**. This check gives no evidence of an extra predictive advantage at 15 beyond the simple divisibility effect.

In the second window there are 12,629 starts for a two-prime run, 1,906 for three, 203 for four and eight for five. Longer runs also supply shorter runs. The first of the eight five-prime runs by increasing low endpoint is shown below. Coordinates refer to the upper half.

| Column | Row | Prime | Example rejected \(j\) | Rejected after the initial sieve |
|---:|---:|---:|---:|---:|
| 1,083 | 16,259 | 4,078,409 | −86,136,831 | 18 |
| 1,098 | 16,274 | 3,586,889 | −84,717,988 | 18 |
| 1,113 | 16,289 | 3,095,369 | −87,593,563 | 20 |
| 1,128 | 16,304 | 2,603,849 | −92,502,628 | 39 |
| 1,143 | 16,319 | 2,112,329 | −91,642,191 | 37 |

The [plot replay](grid_record_ternary_view.py) verifies the 71 × 71 region, all five divisors, the earlier sieve status of each hit and the disjointness of these five lists. The center is the only prime overlap common to all five 11 × 11 windows.

## Using the pixels as divisors

For each eligible prime pixel choose \(w^2=2\bmod p\). The two classes
\[
 j=(\pm 2^{(E-1)/2} w-x)(2Q)^{-1}\pmod p
\]
give all candidates it divides. The [scan](grid_record_ternary_diagonal.py) verifies both roots by direct substitution before visiting their progressions. Each eliminated candidate counts once.

| Pass | New exclusions | Remaining |
|---|---:|---:|
| Start | 0 | 186,293,400 |
| Trial primes through 65,535 | 151,423,658 | 34,869,742 |
| 23,352 distinct pixels from second-window pairs | 531,990 | 34,337,752 |
| Other eligible pixels through 4,194,303 | 8,959,065 | 25,378,687 |

The two windows together ruled out **9,491,055** more candidates, 27.22% of the initial survivors. The paired exclusions are part of this total. The full gain comes from extending trial division. The cost of certifying an individual survivor is still open at this scale. This family is separate from the [earlier binary family](grid_record_normscan.md).

An independent implementation used a fresh Eratosthenes sieve, column and row lookups, separate product groups for remainders, and direct array strikes. It reproduced the same 8,461,362, 8,460,084 and 8,457,241 survivors by \(j\bmod3\) and the same complete mask digest. The mask has one byte per signed index in increasing order, 0 for eligible and 2 for composite. SHA-256 is
~~~text
a37a2dac0ebca9d7422da6cf049afd2f03699629831c9d76056c2a6509e6daa6
~~~

The [packed center](grid_record_ternary_diagonal.bits) stores \(x\) modulo the product of all 144,642 eligible pixels in the two windows as 371,986 little-endian bytes. Its SHA-256 is
~~~text
4b26031429d472e08de2bf4a22033c1eeabe48686659d67693afca8e52f0f967
~~~

The extended lift solves for \(v=x+kQ\) through precision \(Q\,3^{18}\). This also recovers the carry \((2^E-1-x^2)/Q=2kx\bmod 3^{18}\) needed to address the [ternary groups](grid_record_ternary.md). It agreed with the saved small-prime residue and 160-bit size check. The default scan uses the packed files. Append --lift to repeat the extended calculation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_shifts.py
rtk proxy nice -n 19 env MallocLargeCache=0 MallocSpaceEfficient=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_diagonal.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_record_ternary_view.py
~~~
