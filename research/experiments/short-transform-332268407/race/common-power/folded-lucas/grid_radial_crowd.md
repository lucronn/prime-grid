# 351 primes and 47 matched pairs

Open [Prime Grid](<../../../../../../Explore Prime Grid.html>).
Use the arrow beside **Trace ×5 ray** and select **47 matched pairs**
under **Shared span · 367,567,200**. Press **Show match** to jump to
the partner and **Next pair** to continue. **All 351 primes** walks
through the same family from the largest prime down. Green numbers
have a prime partner. The same labels appear on both halves.

[Full resolution factor grid](<../../../../../figures/47 prime pairs in one span.png>) ·
[Viewer search](grid_radial_crowd.py) · [Independent verification](grid_radial_crowd_check.py) ·
[Image replay](grid_radial_crowd_view.py) · [Transfer and updated mask](grid_radial_crowd_transfer.py)

## The alignment

Set \(T=367\,567\,200=2^5\,3^3\,5^2\,7\,11\,13\,17\). For every
divisor d of T, read the pixel at \(1+d\). This yields **351 primes**
in 1,152 positions. For 94 of those primes the opposite position
\(1+T/d\) also gives a prime. One example is
\[
       (307-1)(1\,201\,201-1)=367\,567\,200.
\]
There are **47 unordered pairs**, 257 unpaired primes and 801 composites.

The picture arranges the original pixel values by their factors. Its
rows are the 24 divisors of 864 and its columns the 48 divisors of
425,425. The two numbers are coprime with product T. A cell in row a,
column b shows the prime flag of \(1+ab\). Turning this arrangement
through 180 degrees maps the two factors to \(864/a,425425/b\). The
green overlap therefore has the stated multiplicative meaning.
The main viewer retains the original row-by-row numbering.

## Scope of the maximum

Of all integers \(1\le T\le536\,838\,144\), this is the **only** T
maximizing the number of primes p for which \(p-1\mid T\). Each prime
counts once. The maximum concerns the count of prime pixels. The
[earlier 16-prime set](grid_radial_box.md) required every pixel in
a specified divisor family to be prime.

If T is odd only 2 can contribute. Write an even T as \(2n\).
Every odd prime stop has the form \(1+2d\) for \(d\mid n\). A direct
test of the winning span gives a lower bound of 350 odd primes, so
every n capable of tying or beating it must have at least 350 divisors.

For any multiset of positive prime exponents the smallest n results
from assigning the largest exponents to the smallest consecutive
primes. This follows by swapping any out-of-order pair and closing
any gap in the prime list. There are 290 such sorted exponent lists
whose minimum product fits and whose divisor count reaches 350.
The search then assigns every distinct permutation to increasing
primes. After each assignment, putting the remaining exponents on
the next consecutive primes in descending order bounds the extension
from below. Deleting the smallest exponent gives a lower bound on
the product remaining after removing any one prime power. Hence
the largest possible prime is at most 2,485 across these lists.

This leaves **72,666** even spans. The HTML progression sieve
supplied the odd prime flags for the count. An independent program
used trial division and FLINT with a separate prime cutoff from
\(350\le\tau(n)\le2\tau(n/p)\le4\sqrt{n/p}\) for every prime
\(p\mid n\). It found the same unique maximum. All 1,152 final labels
were checked again by both coordinate maps and FLINT.

## Does a prime partner predict a prime?

We tested another span divisible by the grid winner,
\(W=\operatorname{lcm}(1,\ldots,70)\), the [96-bit common multiple](grid_radial_common_density.md).
Set \(B=18\,005\,071\,521\). For every \(d\mid W\) with
\(B<1+d\le8B\), retain the positions where \(1+d\) and \(1+W/d\)
are both odd. We compared all targets with the subset selected
because the opposite position was prime. The last column uses a
target screen by primes through 4,096.

| Target interval | Both odd | Target primes | Prime partners | Both prime | Relative rate after screen |
|---|---:|---:|---:|---:|---:|
| B to 2B | 100,863 | 15,200 | 11,997 | 1,795 | 1.00328 |
| 2B to 4B | 113,052 | 16,858 | 13,484 | 1,938 | 0.98542 |
| 4B to 8B | 125,546 | 18,513 | 15,237 | 2,254 | 1.00389 |

The raw prime fraction was 50,571/339,461 (14.90%). At positions with
a prime partner it was 5,987/40,718 (14.70%). After screening those
fractions were 50,571/84,710 (59.70%) and 5,987/10,055 (59.54%).
This test gives no evidence of a selection advantage. Using only
paired positions would have discarded 44,584 of the 50,571 primes.

## Actual prize-size exclusions

We also tried each prime \(q=1+d\) from the span as a potential
divisor of \(1+(2+3t)2^{332192807}\), \(0\le t<2^{26}\). Since q
exceeds the multiplier range, only \(h=-2^{-332192807}\bmod q\)
can match. Require \(h=2+3t\) and a set bit in the previous mask.
For each span the replay splits the prime powers between two lists
and uses binary search in the second sorted list to enumerate all
products in the requested interval.

| Span | Interval | Distances | Prime divisors tried | Matches before old mask | New exclusions |
|---|---|---:|---:|---:|---:|
| lcm through 70 | B to 8B | 476,742 | 57,253 | 77 | 0 |
| lcm through 100 | B to 2B | 820,354 | 86,578 | 220 | 15 |

The second interval shares divisors with the first. The 15 new
exclusions are distinct. One comes from the following pair of primes
with \((q-1)(r-1)=\operatorname{lcm}(1,\ldots,100)\).
\[
 q=22\,527\,113\,071,\qquad r=3\,094\,953\,845\,753\,146\,795\,233\,527\,406\,241.
\]
The replay certifies each n in this pair with base 11. It checks
\(11^{n-1}=1\bmod n\) and
\(\gcd(11^{(n-1)/l}-1,n)=1\) for every distinct prime l in the
complete factorization of \(n-1\). Thus 11 has order \(n-1\) modulo
every prime divisor of n, forcing that divisor to be n.

At \(t=55\,775\,744\) the multiplier is 167,327,234. The following
identity verifies the factor using small integers.
\[
 2^{332192807}\bmod q=4\,046\,542\,084,\qquad
 1+167\,327\,234\cdot4\,046\,542\,084=30\,056\,967q.
\]
Dividing the actual 100,000,008-digit number by q also gave zero
remainder. **4,788,525** candidates remain, a reduction of 0.000313%
from the [preceding mask](grid_radial_box.md). These are selective
checks beyond the continuous trial cutoff B.

[Divisor records](grid_radial_crowd_transfer.pairs) use little-endian
unsigned 32-bit t and 64-bit q per row. The replay checks the
positive modular power at every row. Use
**grid_radial_crowd_transfer.remaining_mask()** for the new low-bit-first
mask with SHA-256 **346a2e4fd5b45c663e603dd1f5e0cfb751a995f23d972455bc4e5daaeb92aa1a**.

An [exact test using the complementary divisors](grid_radial_crowd_window.md)
also gives a short way to report prime positions in the larger
probability construction. Producing the report efficiently remains open.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_crowd.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_radial_crowd_check.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_crowd_transfer.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_crowd_view.py
~~~
