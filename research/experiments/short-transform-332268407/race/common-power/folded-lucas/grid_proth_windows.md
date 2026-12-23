# Prime spacing and a 32-way divisor scan

The [Prime Grid](<../../../../../../Explore Prime Grid.html>) supplied
two tests. A peak at an exponent gap of 12 survived a second sample. Its
advantage disappeared after controlling for four small primes. A binary
pattern let us check 32 exponents together and **rule out 2,639 more
original candidates**. The original list has **7,149,747** unresolved
numbers. Another 97,409 composites belong to 31 higher exponents.

The [full-width square](grid_layers_fold.md) uses the layer spacing to
replace a large remainder with two smaller products. A [common coefficient](grid_layers_series.md)
also gives a formula for all 32 layers. Extracting that coefficient is open.

[Figure](<../../../../../figures/Prime spacing and divisor matches.png>) · [Grid and power tests](grid_companion_powers.py) · [Divisor scan](grid_proth_windows.py) · [Binary kernel](grid_proth_windows.cpp) · [Verified divisor table](grid_proth_windows.u32le)

## Which spacing repeated?

Moving up and left on the grid adds 32,768. Use the visualizer's
primeProgression function to read every sixth step of parallel lines
\[
  32768 k+u,\quad u=1,\ \pm3^a,\quad 1\le a\le16.
\]
Choose the range of \(k\) so all 33 lines stay inside the image.
First use \(k=5\bmod6\), then test the result on \(k=2\bmod6\).
All 33 offsets differ modulo 32,768, so these two sets are disjoint.
FLINT separately checked all 151,305 pixels, including 23,640 primes.

For each exponent difference \(d\) from 1 to 15, pair offsets
\(\pm3^a\) and \(\pm3^{a+d}\) with the **same sign**. Compare
the count of prime pairs with the product of their local prime rates.
Gap 12 gave the highest ratio in both samples. The adjusted comparison
uses only positions where the first number avoids 5, 7, 13 and 73.

| Sample | Pairs at gap 12 | Both prime | Local expectation | Ratio | Eligible after filter | Adjusted expectation | Adjusted ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| First | 18,336 | 725 | 448.12 | 1.618 | 11,446 | 717.79 | 1.010 |
| Second | 18,344 | 685 | 454.90 | 1.506 | 11,454 | 728.53 | 0.940 |

The difference is \(\pm3^a(3^{12}-1)\), and
\(3^{12}-1=16\cdot5\cdot7\cdot13\cdot73\). For each of these
four odd primes the two numbers share their remainder. One divisibility
check covers both. At prize size the [construction](grid_proth_neighborhood.md)
already avoids all four divisors at every one of the 33 positions.
There is no residual positive signal in the second sample.

For reproducibility, partition each sample into 12 contiguous blocks of
almost equal size. For each pair of lines and each block with \(n\) eligible
positions and \(a,b\) prime pixels, the reference mean is \(ab/n\).
Under independent random permutations within lines and blocks, the
variance is \(ab(n-a)(n-b)/(n^2(n-1))\). At gap 12 the eight line pairs
are disjoint. The reference standard deviations after filtering are 20.01
and 20.12 pairs. These are descriptive comparisons under that model.

## What the binary pattern tests

Let \(N=50,331,647,\ A_j=6j+5,\ 0\le j<2^{23}\) and
\(Y=2^{186964201}L^2\) from the [original interval](proth_binary_interval.md).
Here \(L\) is the lcm of all integers through \(N\) coprime to six.
Use the following 32 layers, distinct from the additive neighbors above.
\[
  n_{j,t}=1+4^tY/A_j,\qquad 0\le t<32 .
\]
Layer zero is the original list. The valuation
\(v_2(n_{j,t}-1)=186964201+2t\) identifies \(t\), and the odd part
\(L^2/A_j\) identifies \(j\). Every number exceeds 100 million digits.
All remain Proth numbers congruent to 17 modulo 24. The odd part is
smaller than the power of two. Therefore primality is equivalent to
\(3^{(n_{j,t}-1)/2}=-1\bmod n_{j,t}\) by quadratic reciprocity and Proth's theorem.

Extend the visualizer's rising diagonals by 256 rows of stride 32,766
starting just above \(2^{30}\). The full strip contains **403,216 primes**
with \(2^{30}<q\le1,082,129,920\). An independent sieve verified the strip.
For each such \(q\), put \(r=[-Y]_q\) and choose \(w\in[0,6q)\)
congruent to \(r\bmod q\) and to \(2\bmod6\). Let \(s=w/2\) and
\(s_t=[4^t s]_{3q}\). Since \(2s_t=2\bmod6\), the only possible match is
\[
 A=2s_t-3q,\qquad 0<A\le N .
\]
Indeed \(A=5\bmod6\), \(A=-4^tY\bmod q\), and \(q>N\).
Conversely any matching label forces \(2s_t=A+3q\) by the two congruences.
The corresponding index is \(j=(A-5)/6\).

On a hit,
\[
 \left\{4^t\frac{s}{3q}\right\}=\frac12+\frac{A}{6q}
       \in\left(\frac12,\frac12+2^{-7}\right).
\]
Its first seven binary digits are **1000000**. The scan looks for this
word at bit offsets \(2t\), then checks the exact inequality for every
match. For a 32-bit prefix \(v=\lfloor2^{32}s_t/(3q)\rfloor\), the exact
recovery \(s_t=\lceil 3qv/2^{32}\rceil\) works since \(3q<2^{32}\).
Three 32-bit divisions of a shifted remainder produce a 96-bit stream.
Two overlapping 64-bit windows cover all 32 positions. The six required
zeros also show that any two hits for one divisor are at least four
steps apart.

For example, **1,074,115,531** divided four full-size numbers. Direct
construction and division verified all four, plus two original exclusions.

| Prime divisor | Layer \(t\) | Original index \(j\) |
|---:|---:|---:|
| 1,074,115,531 | 4 | 3,211,229 |
| 1,074,115,531 | 15 | 2,433,894 |
| 1,074,115,531 | 23 | 1,575,443 |
| 1,074,115,531 | 28 | 2,081,188 |
| 1,079,902,711 | 0 | 10,137 |
| 1,079,576,651 | 0 | 14,699 |

A separate remainder tree reduced the full 332,192,842-bit \(Y\)
modulo every prime in the strip. Directly iterating \(r\mapsto4r\bmod q\)
and checking the label range and residue class reproduced all 12,902,912
binary decisions. Another 1,920 synthetic vectors checked both ends
of the interval, both residue classes of \(q\) and all 32 exponents.

The table holds 100,515 matches for 100,497 distinct integers.
In layer zero, 3,089 matches cover 3,088 distinct labels. Of these,
449 were already excluded by [previous passes](grid_proth_rising.md).
Read **grid_proth_windows.updated_mask()** for the current original list.
**grid_proth_windows.exclusions()** checks the table digest and returns
pairs of little-endian unsigned 32-bit integers \((2^{23}t+j,q)\).
Only layer zero incorporates the prior screens in the updated mask.

## Measured costs

The two native kernels had the same precomputed residues and wrote one
32-bit match mask per prime. Twelve alternating comparisons gave
21.17 ms for the scalar recurrence and 3.22 ms for the binary scan,
**6.57× faster**. Two earlier runs measured 6.58× and 6.70×.
Adding the shared reduction of 675.42 ms and decoding of 16.31 ms
gives 712.90 versus 694.95 ms, **about 2.5% less CPU time** for these
stages. The comparison omits the common setup, independent checks,
display and file output.

I also tested whether sharing the long power speeds up the 33 additive
positions. Write \(n=Y/A+u\) and use \(D=2\) at the center,
\(D=2^{v_2(u-1)}\) elsewhere. The [weighted strong test](grid_companion_digit.md)
starts from \(3^{A(n-1)/D}\), with \(D\mid64\). For
\(c=\lceil A(1+3^{16})/64\rceil\), compute one power
\(R=3^{Y/64-c}\bmod\prod n\) per group. Each starting residue is
\[
  R^{64/D}3^{(64c+A(u-1))/D}\bmod n .
\]
The margin keeps corrections nonnegative. The center needs a minus-one
return. Neighbors use strong probable-prime checks that can accept composites.
All grid results agreed with individual powers and the independent sieve.
The larger tests used \(L=\operatorname{lcm}_{i\le47,\ (i,6)=1} i\)
and the four exponent and label pairs in the replay.

| Center bits | Direct ms | Pairs ms | Groups of 3 ms | Groups of 11 ms | All 33 ms |
|---:|---:|---:|---:|---:|---:|
| 252 | 0.259 | 0.336 | 0.427 | 1.150 | 2.200 |
| 515 | 1.280 | 1.934 | 2.538 | 6.308 | 14.198 |
| 1,026 | 6.661 | 11.597 | 18.284 | 38.519 | 65.234 |
| 2,050 | 42.638 | 86.882 | 104.383 | 209.795 | 346.422 |

Each row uses medians from five rotations, including products, powers,
reduction, corrections and final decisions. All 33 starting residues
agreed in every run. The larger modulus outweighed the saved powers
at every tested width. The long primality calculation remains the
dominant cost.

Using the [previous shared-residue model](grid_proth_returns.md) and
its GRH assumption, replace the previous cutoff \(X\) by 1,082,129,920.
With the original archive allowance \(B=1,790,584\), the upper rate is
\[
 p_{\max}=\frac{1.20\cdot10^{-7}M_+(X)}{M_-(N)}
 \exp\left(\frac1{N-2}+\frac{2B}{X-3}+\eta(X)\right)
 <1.414942\cdot10^{-7},
\]
using the interval bounds from the [original budget](proth_interval_budget.py).
The model still requires at least **4,898,768** individual tests
to reach 50%. That is a model bound on this search strategy. No prize-size
prime has been verified.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_companion_powers.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_windows.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_patterns.py
~~~
