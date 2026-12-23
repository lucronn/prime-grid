# Ten primes on a line

In **Prime Grid**, open the menu next to **Trace ×5 ray** and choose **10 primes · columns and diagonals**. The arrows visit each divisor. The first column starts at 166,462,721 and ends at 17,831,609. Each of the ten primes is \(1,317,041 + 165,145,680/d\), for \(d=1,\ldots,10\). [Interactive grid](<../../../../../../Explore Prime Grid.html>) · [High-resolution chart](<../../../../../figures/Ten primes on a line.png>)

![Ten primes and ten shifts, with multiples of 11 in amber](<../../../../../figures/Ten primes on a line.png>)

Moving the ten pixels sideways by any of the ten even shifts shown in the chart makes **exactly one** divisible by 11. The amber cell visits each divisor once. Other composites can appear at the same shift. This observation saves work when looking for complete patterns. In a separate experiment it gave no measurable improvement for individual primes after ordinary trial division.

## Which lines were checked

Write \(n_d=A+T/d\) for integer A and nonzero integer T. A column or either 45° diagonal has number step \(s=32767,32766,32768\) respectively within a given half. Require the ten positions to lie on **one straight line**. The two halves repeat the same numbers.

Since \(n_1-n_2=T/2\) is divisible by s, so is T. Then \(n_1-n_d=T-T/d\) forces every \(T/d\) to be divisible by s. Therefore \(T=2520sj\) for an integer j, as 2,520 is the least common multiple through 10. The distance between the extremes is \(9|T|/10\), at most \(536838145-2\). This leaves exactly \(1\le|j|\le7\) for each step. Extending to divisor 11 would require at least \(32766\cdot27720\cdot10/11\) positions of numerical span, exceeding the range in either half. Ten is the maximum for this family on these three directions.

The scan covered 42 signed spans and 10,062,188,640 possible integer offsets including those outside the picture whose ten labels all fit. It generated the allowed residues of A through 23, screened the repetitions through 251 and tested the 9,430 survivors with FLINT. It separately tested all 10,500 placements with a minimum label of 2 through 251. Of 22 prime tuples, four wrap to the opposite edge. The visualizer's coordinate map and sieve confirmed the remaining **4 columns, 6 rising diagonals and 8 falling diagonals**. Two independent enumerations agreed. All 1,980 pixels at the eleven shifts were distinct and matched FLINT. Chromium and WebKit each passed all 180 tour stops in the combined view and in each individual half. [Enumeration and viewer checks](grid_reciprocal_ten.py) · [Chart](grid_reciprocal_ten_view.py)

No T in these 42 cases is divisible by 11. As d runs from 1 to 10, \(T/d\bmod 11\) runs through every nonzero residue exactly once. If A is nonzero modulo 11, one entry is a multiple of 11. The possible exception of an entry equal to 11 was included in the small-label checks and produced no complete run. **Only one in eleven offsets needs consideration** once the minimum exceeds 11. The gcd of the 18 successful offsets is exactly 11.

## Test on fresh numbers

Take \(T=32767\cdot2520\cdot8\), outside the fitted range, and \(738197505\le A\le743964672\). The ten resulting intervals are disjoint, all above the visualizer's maximum. Select offsets divisible by 11. Compute comparison counts within 640 groups defined by d and consecutive blocks of 90,112 offsets.

| Selection pool | All prime / eligible | Prime / selected | Selected rate | Rate among the other eligible labels |
|---|---:|---:|---:|---:|
| Entire holdout | 2,795,656 / 57,671,680 | 279,233 / 5,242,880 | 5.32595% | 4.79970% |
| Coprime to 11 | 2,795,656 / 52,428,800 | 279,233 / 5,242,880 | 5.32595% | 5.33300% |
| Screened through 251 | 2,795,656 / 5,784,679 | 279,233 / 578,567 | 48.26286% | 48.33594% |

The selected group contained 279,233 primes against a local reference of 279,614.37 after screening. An independent unit-stride sieve reproduced the totals. All 14,300 sampled labels agreed with FLINT and a separate gcd check. [Holdout replay](grid_reciprocal_ten_holdout.py)

## Applying the pattern at 100 million digits

Each of the 1,980 pixel values u determines a translated row of 5,000 candidates. Take the previously saved, hash-checked q from the grid seed experiment. Put
\[
 W_0=\left(\prod_{p\le150000000}p\right)\operatorname{lcm}(1,\ldots,5000),
 \qquad D=qW_0,\quad R=2^{4945900}D,\quad n_{u,d}=1+Du+R/d .
\]
The bit lengths of \(q,W_0,D,R\) are 110,852,886, 216,394,049, 327,246,934 and 332,192,834. Every d divides \(W_0\) with the entire primorial left over. Every candidate is 1 modulo every prime through 150 million. Each has 100,000,001 through 100,000,008 digits. For two different d the distance between the unshifted centers is at least \(R/(5000\cdot4999)\), greater than the entire range of pixel shifts \(Du\). Thus all 9,900,000 candidates are distinct. [Saved step](grid_radial_walk.py) · [Full-width replay](grid_reciprocal_ten_screen.py)

For any of the next 2,048 primes p through 150,038,267, the potential strike is
\[
              d\equiv-2^{4945900}(u+D^{-1})^{-1}\pmod p .
\]
A zero denominator gives no strike. Each p can eliminate at most one d per row since \(p>5000\). Reducing D once modulo the product of trial primes shares the large-number work. One run took 2.85 CPU seconds to prepare the parameters, 0.73 to screen and 0.10 for checks. These times cover the small-divisor test.

The screen proved **143 composites**, including 18 from the 316 prime pixels. All **9,899,857 survivors** have unknown primality. A reverse scan iterated d first and matched the same 143 triples. Three direct full-length divisions also confirmed the following exclusions.

| Pixel u | Divisor index d | Prime divisor | Candidate bits |
|---:|---:|---:|---:|
| 190,037,119 | 1,672 | 150,000,437 | 332,192,824 |
| 289,832,379 | 3,785 | 150,020,753 | 332,192,822 |
| 258,553,101 | 1,717 | 150,038,087 | 332,192,823 |

The fixed pixel experiment has unknown prime content. A [fresh random version of this translated template](grid_reciprocal_template.md) uses one complex correlation to encode up to two prime locations. Its central computational challenge is evaluating the correlation cheaply.

## Replay

Run in this folder with assertions enabled. The chart uses the same environment with an additional --with matplotlib argument.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_ten.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_ten_holdout.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_ten_screen.py
~~~
