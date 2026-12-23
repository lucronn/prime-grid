# Prime patterns under magnification

The [factor-step search](grid_radial_box.md) found a 16-prime pattern
and verified another 424 exclusions in two progressions. Use
**grid_radial_box_model.remaining_mask()** for the 4,788,540 survivors.

Open the chevron beside **Trace ×5 ray** in [Prime Grid](<../../../../../../Explore Prime Grid.html>).
Under **7 primes · row wraps**, choose **×5/3 · 6,766,579** or
**×5/3 · 6,992,569**. Click **Next ×5/3 wrap** to follow either run.

[Aligned pixels and a test beyond the grid](<../../../../../figures/Seven prime pairs in Prime Grid.png>) ·
[Search](grid_radial.py) · [Figure](grid_radial_view.py) ·
[Prediction](grid_radial_predict.py) · [Divisor scan](grid_radial_transfer.py) ·
[86-bit prime locator](grid_radial_trace.md)

The scan proved **1,515 more entries composite** on the prize-size
[Proth list](grid_straight_runs.md). The new list has **4,788,964**
survivors. Testing a pair of smaller numbers predicted survival at
2.110 times the matched rate. After a modest initial divisor screen
the ratio was 1.002. The two-pixel filter would discard many survivors,
so only proved exclusions changed the list.

## Two sequences with the same ratio

The centered count is \(n=1+|x+32767y|\), with x and y measured
from the central pixel. Each step below multiplies \(n-1\) by
\(5/3\). When the column reaches an edge the count wraps into another row.

| Step | First run | Second run | Difference |
|---:|---:|---:|---:|
| 1 | 6,766,579 | 6,992,569 | 225,990 |
| 2 | 11,277,631 | 11,654,281 | 376,650 |
| 3 | 18,796,051 | 19,423,801 | 627,750 |
| 4 | 31,326,751 | 32,373,001 | 1,046,250 |
| 5 | 52,211,251 | 53,955,001 | 1,743,750 |
| 6 | 87,018,751 | 89,925,001 | 2,906,250 |
| 7 | 145,031,251 | 149,875,001 | 4,843,750 |

For any increasing constant ratio \(a/b>1\) in lowest terms and
length L, the distance at the start must be divisible by \(b^{L-1}\).
Thus all such runs have labels
\[
         n_j=1+k a^j b^{L-1-j},\qquad
         1\le k\le\left\lfloor536838144/a^{L-1}\right\rfloor .
\]
For each coefficient c and prime p through 251, exclude the starts
\(k=-1/c\bmod p\) if p does not divide c, keeping the special case
\(1+ck=p\). This tests entire progressions of starts together.

| Length | Combinations of ratio and start | Left after the screen | All prime |
|---:|---:|---:|---:|
| 7 | 10,334,348 | 397 | 8 |
| 8 | 4,788,142 | 51 | 0 |

A second search used the HTML sieve on both endpoints of every
seven-step combination and trial division on the interiors. It found
the same five runs at ratio 2, one at 4 and two at 5/3. An eight-step
run would have to extend one of these eight. Each extension fails
integrality, the grid limit or primality. Seven is the maximum for
this rule in the displayed range, counting each reflection once.

The paired runs have \(k=9282,9592\). Their difference 310 was chosen
after seeing the hits. Comparing \(k\) and \(k+310\) at each step
gave one seven-way match among 34,047 comparisons in the visible
range. In 240,210 further comparisons, with both starts between 34,358
and 274,877, the maximum was five simultaneous pairs, at \(k=75084\).
Each of the 2,618 enlarged neighborhood pixels in the figure was
also checked by FLINT.

## Straight rays

For an integer scale a, require both displacement components to
multiply by a at each step, without wrapping. A five-stop run fits
exactly when the initial absolute components are at most
\(s=\lfloor16383/a^4\rfloor\), with a nonzero start. There are
\(2s(s+1)\) starts up to reflection, including the horizontal ones.
The viewer and FLINT agreed on 10,935,120 prime flags in 2,187,024
windows. There are 18 hits at scale 2, two each at 3 and 4 and one
each at 5 and 6. Five continue numerically by at least one step past
the edge of the straight ray. Two of those reach seven primes.

The default ray begins 14 pixels left and 16 up. Its five primes are
524,287, 2,621,431, 13,107,151, 65,535,751 and 327,678,751.
Every doubling ray found starts at 1 modulo 30. The powers of 2
visit every nonzero residue modulo 3 and 5 within four steps.
All these starts exceed 5, so any nonzero initial distance modulo
either prime would force a composite.

## Testing an actual prize projection

Let \(m=332192807,\ h=2+3t,\ N_t=1+2^m h\).
Predict whether \(N_t\) survives the verified screen through
\(B=18005071521\). Use prime pixels \(1+2^j h\) for two odd j
chosen from 1 through 11. Rank all 15 pairs by shared divisibility
through 4,096 before reading any target flags. The winning pair
is **7 and 11**, a factor of 16 in distance from the center.
For example, the primes **459,521** and **7,352,321** point to
\(t=1196\), which is still eligible.

For a prime \(p>3\) let s be the number of distinct residues of
\(2^j\bmod p\) among the predictors. The earlier pixels exclude s
different residues of h. If \(2^m\) is one of those powers the
target already avoids p. Otherwise its conditional survival
probability over a full period is \(1-1/(p-s)\). Dividing by
\(1-1/p\) and multiplying over the primes gives **2.10672** for
the winning pair. This is an exact complete-period model for avoiding
small factors. It assigns no primality probabilities to the fixed list.

The first block has both labels on the grid. The extension keeps the
first on the grid and allows the second to reach \(2^{32}-1\).
The viewer and FLINT agreed on every smaller prime flag. Within
successive blocks of 4,096 indices, the reference takes the same
number of eligible targets uniformly. The measured outcome is
survival through B in every row.

| Addresses t | Target screened through | Eligible | Picks | Survived | Matched mean | Ratio |
|---|---:|---:|---:|---:|---:|---:|
| 1,024–87,375 | 3 | 86,352 | 2,942 | 456 | 210.53 | 2.1660 |
| 1,024–87,375 | 251 | 25,988 | 1,809 | 456 | 430.34 | 1.0596 |
| 1,024–87,375 | 4,096 | 17,411 | 1,213 | 456 | 430.82 | 1.0585 |
| 87,376–699,049 | 3 | 611,674 | 15,981 | 2,402 | 1,138.42 | 2.1099 |
| 87,376–699,049 | 251 | 184,102 | 9,902 | 2,402 | 2,343.71 | 1.0249 |
| 87,376–699,049 | 4,096 | 123,696 | 6,809 | 2,402 | 2,398.17 | 1.0016 |

In the extension, 15.03% of the paired picks survived against 7.12%
overall. The last row differs from its mean by 0.10 reference
standard deviations. Using just the **33 shared prime divisibility
rules** through 4,096 on all \(2^{26}\) original addresses leaves
31,128,316 positions, including every current survivor. These
eliminations already belong to the original screen.

### How much more can the shared rules explain?

For a prime \(p>B\) to give positive gain in the complete-period
model, it must divide \(2^{m-j}-1\) for some j. Write d for the order
of 2 at p. It divides \(m-j\). For fixed d, all these primes divide
\(2^d-1\), hence there are at most \(K=\lfloor d/34\rfloor\). Their
values \(p-1\) are multiples of \(r=\operatorname{lcm}(2,d)\) and
at least B. When \(K>0\), their total log gain is at most
\[
 \sum_p\frac1{p-1}\le
 \min\left(\frac K B,\quad\frac1B+\frac{\log(1+rK/B)}r\right).
\]
The second bound follows by summing \(1/(B+ir)\) and integrating
after the first term. Summing over all divisors for both j and
exponentiating bounds the additional positive relative gain by
**0.003066%**. Even all odd j through 27 give under 0.01014%.
The bounds concern these shared residues over complete periods.
The finite prize list could behave differently.

## Verified extension of the divisor screen

Three successive fivefold stretches carry \(1+2b\) to \(1+250b\).
The 524,288 starts with
\(17873999521<1+250b\le18005071521\) give 55,612 primes at the last
step. Requiring all three earlier labels to be prime gives 90 prime
completions, with 91.64 expected after controlling for small factors
through 4,096. Of the 20 new exclusions at \(q=1\bmod250\), none
had all three earlier labels prime.

The scan covered **all** 5,551,872 primes in the interval. Each q
exceeds every h, so there is at most one address with
\(h=-2^{-m}\bmod q\). Checking the multiplier class and the old
mask gave **1,515 distinct exclusions**, or 0.03163% of the old
list. For example \(t=2358003\) gives a 100,000,007-digit number
with divisor \(q=17953674001\). Directly,
\[
 2^m\bmod q=4205533731,\qquad
 1+7074011\cdot4205533731=1657042q.
\]
A full 332,192,830-bit reconstruction also gave remainder zero.

The viewer row sieve and a native modular-power kernel used the
[previous mask](grid_straight_runs.md). An independent odd-only
[C++ sieve](grid_circle_verify.cpp) with modular halving produced
the identical [divisor file](grid_radial_transfer.pairs) byte for
byte. Each entry stores t as a little-endian unsigned 32-bit integer
followed by q as a little-endian unsigned 64-bit integer. Python
checked each q for primality, recomputed the positive modular power
and verified both hashes. Call **grid_radial_transfer.remaining_mask()**
for the updated low-bit-first packed mask.

| Data | SHA-256 |
|---|---|
| Divisor pairs | 0424c3a5056bc133aad37f8c4d415a49833abc9ff066f2b5967516a857781321 |
| Eligibility mask | 62dde671362fdadee3a496472182eedf831b7d88dc11b29218722d4b6700894f |

Run the scripts in this directory with Node, macOS clang++, RTK,
Python 3.12, NumPy 2.5.5 and python-flint 0.9.0. The figure also
uses Matplotlib 3.11.2. Use one thread and low scheduling priority.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_transfer.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_predict.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_radial_view.py
~~~
