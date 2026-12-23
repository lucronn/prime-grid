# Sixteen equally spaced primes in Prime Grid

The [radial scan](grid_radial.md) extended the divisor search to
18,005,071,521 and verified 1,515 more exclusions. Use
**grid_radial_transfer.remaining_mask()** for the 4,788,964 survivors.

For a two-dimensional example, select **Trace 3×3** to visit the
[nine-prime lattice](grid_circle_nine.md).

For gaps that grow by two, select **Trace 7 primes**. The
[curved-path experiment](grid_quadratic_paths.md) compares the
prediction on fresh grid pixels and the actual prize sieve.

Select **Trace 16 primes** below [Prime Grid](<../../../../../../Explore Prime Grid.html>), then **Next prime in run**. The first stop is **53,297,929**. Each step goes **658 pixels left and 296 up** in the upper half. In the lower half both directions reverse. The sixteenth prime is **198,793,279**.

[All sixteen magnified stops](<../../../../../figures/16 equally spaced primes.png>) · [Viewer search](grid_straight_runs.py) · [Independent check](grid_straight_check.py) · [Image replay](grid_straight_view.py)

The [random grid calculation](grid_circle_cube.md) now has a rigorous 52.97% lower bound for selecting a genuine prime if 27 aggregate parities can be evaluated. The [distinct-position test](grid_circle_windows.md) checked 16,777,216 smaller labels. In one [prize-size window](grid_circle_rays.md), 20,869 angular regions were evaluated exactly. Computing the complete parities within budget remains open.

Two exhaustive searches found exactly one such 16-term run up to reversal and reflection. The search covers every constant integer displacement that stays on the grid and within a single half. A longer straight run would contain at least two 16-term windows.

## What the spacing saves

The grid has width 32,767. At the upper pixel \((x,y)\) its number is \(536838145-x-32767y\). The step adds
\[
 d=658+296\cdot32767=9699690=2\cdot3\cdot5\cdot7\cdot11\cdot13\cdot17\cdot19.
\]
All sixteen numbers have identical residues modulo each of these eight primes. They start at \((30364,14756)\) and finish at \((20494,10316)\). The step immediately before the run gives \(43598239=4391\cdot9929\). The next one after it gives \(208492969=2063\cdot101063\).

For a 16-term prime progression with increasing values, its start a must exceed 13. Otherwise the term at index a is \(a(1+d)\), a composite. Every prime through 13 must divide the step, since otherwise the progression visits a multiple of that prime. This cuts **35,789,208 possible positive gaps to 1,191** multiples of 30,030. The displacement \(d=\Delta x+32767\Delta y\) must have \(15|\Delta x|\le32766\), which leaves **162** gaps. This calculation cuts the number of displacement choices for a sixteen-way overlap search. A search for a single prime has no such restriction.

The [independent search](grid_straight_check.py) combined residue classes by the Chinese remainder theorem, screened through 251 and handled small starts separately. Only 8,495 starts required individual trial checks. The [viewer search](grid_straight_runs.py) used a different approach. It packed every prime bit at the 5,760 coprime positions per 30,030 entries, using the actual HTML sieve. For runs of length 13 the same step restriction applies once the exceptional start 13 is handled. All candidate steps align whole blocks. Bitwise intersections for lengths 2, 4, 8 and then two eights offset by five locate every 13-term window. The search checked physical boundaries and joined consecutive windows.

| Maximal length along the chosen step | Runs | First example | Gap |
|---:|---:|---:|---:|
| 16 | 1 | 53,297,929 | 9,699,690 |
| 15 | 2 | 346,712,393 | 3,243,240 |
| 14 | 9 | 92,942,137 | 2,522,520 |
| 13 | 30 | 46,684,039 | 1,081,080 |

The 58 windows form 42 maximal runs. FLINT verified every term. For the image, the viewer computed all 3,312 pixels across sixteen windows, verified coordinates on both halves and matched FLINT. Only the center pixel was prime in all sixteen windows.

## Transferring the pattern to the prize candidates

The [previous mask](grid_circle_overlay.md) had 4,792,240 eligible inputs. The [new replay](grid_straight_transfer.py) screened every prime in
\[
 17718804481<q\le17873999521.
\]
For each \(1\le r\le9699690\), the sixteen values \(17718804481+r+i\,d\), \(0\le i<16\), are one group. Only 1,658,880 groups can avoid all primes through 19, since the exclusions are shared. Among the new groups the maximum was 13 primes, attained once. Translating the original winning residue gave four primes.

For each prime q the single possible multiplier is \(k=-2^{-332192807}\bmod q\), because \(q>3\cdot2^{26}\). When \(k=2+3t\) and t is eligible, this gives a verified divisor of \(1+k2^{332192807}\). There were **1,761 distinct exclusions**, or **0.03675%** of the previous mask. The remaining **4,790,479** entries still require primality decisions. The scan evaluated small modular powers only.

| Prime positions in the group | Divisors tested | Expected matches | Verified matches |
|---|---:|---:|---:|
| At least 1 | 6,574,601 | 1,770.43 | 1,761 |
| At least 4 | 4,982,705 | 1,341.76 | 1,314 |
| At least 8 | 306,202 | 82.46 | 72 |
| At least 10 | 17,825 | 4.80 | 5 |
| At least 12 | 289 | 0.08 | 0 |

The reference model treats the multiplier as uniform modulo each q and sums \(4792240/q\). Rows are nested. Requiring eight or more primes in the group would miss **1,689 exclusions**. The [seven-prime neighbor test](grid_circle_neighbors.md) also found that the apparent predictive advantage disappeared after accounting for small divisors. The [single-coefficient test](grid_circle_score.md) recovers the prime flags at small scale but costs more than direct testing.

For a concrete hit, the group starting at 17,727,736,123 had eleven primes. Its second position \(q=17737435813\) excludes \(t=6953525\), a 100,000,007-digit candidate. Direct verification gives
\[
 2^{332192807}\bmod q=16920349336,\quad
 1+20860577\cdot16920349336=19899621q .
\]

## Verification and reuse

A separate [odd-only sieve and modular halving calculation](grid_circle_verify.cpp) reproduced all 6,574,601 primes by count and sum, every divisor pair byte for byte and the final mask hash. The Python replay checks primality of each recorded divisor and verifies its positive modular power. The [pair file](grid_straight_transfer.pairs) contains a little-endian unsigned 32-bit t and 64-bit q in order of increasing q. Its SHA-256 is **bf890b8ca855d96384fc596c0bf0d458641bc7b1168f10d6537b53e522f8d336**.

~~~python
from hashlib import sha256
from grid_straight_transfer import remaining_mask

mask = remaining_mask()  # Index t is bit t%8 in byte t//8.
assert int.from_bytes(mask, "little").bit_count() == 4_790_479
assert sha256(mask).hexdigest() == "7583f9be9061dbc607bb0dc89dd76158093cf9458190ef11f1af7e955292a423"
~~~

Use Python 3.12 with NumPy 2.5.5, python-flint 0.9.0 and Matplotlib 3.11.2 for the picture. The viewer search uses Node and RTK. The transfer replay uses macOS clang++ and CommonCrypto.

~~~sh
python -B grid_straight_runs.py
python -B grid_straight_check.py
python -B grid_straight_view.py
python -B grid_straight_transfer.py
~~~
