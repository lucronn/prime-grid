# Where the decimal digits split in the Pell groups

## Protocol before the decimal comparison · December 24, 2026

Use only the 311,037 public groups and their existing divisor results below
2³⁸. Compare the two signs at shift zero. Choose a group whose scale is a
multiple of 1,000, one sign has a certified divisor and the other is open.
Prefer a hit by 167,772,161, then the lowest group number. Count all such
groups and verify the chosen group independently. Also inspect the opposite
stripes in groups 102,170 and 103,694 at their common height.

The two signs have the same main term H^(2m) with m = 2²². A common
scale of 1,000 forces at least 3m matching final digits. Test whether
at least 24 million leading digits agree for the selected sign pair,
and whether the two alternating groups agree through at least 18 million
leading digits across all 36 numbers. To count a prefix require exact
integer bounds on both extremes of the interval, including the possibility
of a carry across the decimal boundary. Require the first differing
digits and a matching suffix boundary checked by two methods. Recompute
the example divisors in the quadratic ring and in split coordinates.
Reject any mismatch. Keep decimal windows small and reproducible. This
is a descriptive test on known screens, with zero credit for prime
prediction or discovery speed. Use a single low-priority CPU thread,
no reserved labels or GPU.

## The first split and the last carry

The panel has 625 groups with scale divisible by 1,000. At shift zero
286 have just one sign left, including 84 where the first divisor hits.
The first of those is [group 23,458](https://lucronn.github.io/prime-grid/pell/#23458).
The two numbers each have 100,002,636 digits. The negative sign passed
all 628 checks. The positive sign has both 167,772,161 and 116,031,225,857
as prime divisors. The first and last digits give identical evidence about
both candidates even though their outcomes here differ.

| One-based decimal positions from the left | Length | What the rows show |
| --- | ---: | --- |
| 1–24,956,785 | 24,956,785 | Equal, then [8 versus 4](https://lucronn.github.io/prime-grid/pell/#mirror-split) |
| 28,975,975–28,975,981 | 7 | [Seven sums of nine](https://lucronn.github.io/prime-grid/pell/#mirror-seven-a) |
| 36,685,834–36,685,841 | 8 | [Eight matching digits](https://lucronn.github.io/prime-grid/pell/#mirror-eight) |
| 49,670,989–49,913,570 | 242,582 | [Short mirror](https://lucronn.github.io/prime-grid/pell/#mirror-short) |
| 49,913,571 | 1 | [Nine plus two carries one](https://lucronn.github.io/prime-grid/pell/#mirror-eleven) |
| 56,961,356–56,961,362 | 7 | [Seven more sums of nine](https://lucronn.github.io/prime-grid/pell/#mirror-seven-b) |
| 62,253,901–74,836,811 | 12,582,911 | [Matching block](https://lucronn.github.io/prime-grid/pell/#mirror-match) |
| 74,836,812 | 1 | [A 1 above a 2](https://lucronn.github.io/prime-grid/pell/#mirror-bridge) |
| 74,836,813–74,958,103 | 121,291 | [Nine above zero](https://lucronn.github.io/prime-grid/pell/#mirror-start) |
| 74,958,104–87,419,723 | 12,461,620 | [Changing digits that still sum to nine](https://lucronn.github.io/prime-grid/pell/#mirror) |
| 87,419,724 | 1 | [Two plus eight carries one](https://lucronn.github.io/prime-grid/pell/#mirror-carry) |
| 87,419,725–100,002,636 | 12,582,912 | [Zeros followed by a single one](https://lucronn.github.io/prime-grid/pell/#mirror-end) |

Let m = 2²², L = 3m, B = 10^L, H = 834,148,000,000 and K = H^m.
The group starts at 22,000 + 646,000√2. Write
(22 + 646√2)^m = X + Y√2. After raising the full starting number
to the power m the radical coefficient is y = BY. For sign σ = ±1
the integer in the viewer is

$$
P_\sigma=(K-2\sigma y)^2+(2y+\sigma)^2
=K^2+1+4\sigma y(1-K)+8y^2.
$$

This follows by multiplying the two conjugate values of
Z² + σ√2 Z + 1 at Z = B(X + Y√2). Their underlying Z values
have product K. Since B² divides K, both candidates are 1 modulo B.
Modulo B² the expression reduces to 1 + 4σBY. Direct integer
powering gives 4Y with 12,461,621 digits and final digit 8.
Since 0 < 4Y < B, the next L-digit blocks are exactly B − 4Y
and 4Y. They add to B. The rightmost column adds to ten.
Every other column adds to nine, propagating one carry. The initial
121,291 pairs are nines and zeros because 4Y has that many fewer
digits than the block width. Immediately to the left the common
coefficient 8Y² ends in 2. The minus block borrows one there.
Thus that pair gives 1 and 2, fixing the exact left boundary.

## The short mirror

Write $T=834148^m$ and $V=4Y$, so $K=B^2T$. Adding the two
rows cancels the terms with opposite signs.

$$P_-+P_+=2B^4T^2+B^2V^2+2.$$

The first digits of $V$ are 39364258. It has 12,461,621 digits,
so its square has exactly 24,923,242 digits. This leaves
$2L-24{,}923{,}242=242{,}582$ zero places in the sum just below
the $B^4$ boundary. That gap is twice the 121,291 leading zeros
of the padded $V$ in the longer mirror.

At position 49,913,571 the two rows give 9 and 2. The next pair
to their right is 2 and 2, so no carry enters the 9 and 2.
Their sum of eleven sends one into the rightmost zero of the gap.
With a carry of one, two digits can leave a zero only by adding
to nine. They send the same carry one position left. This repeats
until position 49,670,989. The preceding digits, 7 and 4,
end the run. [Inspect the carry](https://lucronn.github.io/prime-grid/pell/#mirror-eleven)

The full scan found 16,533,189 sums of nine. Exactly four maximal
runs reach seven columns, with lengths 7, 242,582, 7 and 12,582,911
in reading order. These measurements describe this pair of integers.
The divisor results for the two signs still differ.

## Two runs of the same length

The full scan found **53,825,551** equal pairs. Apart from the shared
prefix and suffix, two maximal runs reach eight places. One reads
22884222. The other matches the long mirror in length, down to a
single column. [Compare the two runs](https://lucronn.github.io/prime-grid/pell/#mirror-bridge)

Write $V^2/2=BC+r$ with $0\le r<B$. Since $1<BV<B^2$, the integer
parts after removing the last two blocks of length $L$ are

$$
\lfloor P_-/B^2\rfloor=B^2T^2+B(C+TV)+r-1,
\qquad
\lfloor P_+/B^2\rfloor=B^2T^2+B(C-TV)+r.
$$

Here $r$ ends in 2. The borrow only changes that digit. The preceding
$L-1$ positions match exactly because $2TV$ is nonzero modulo ten,
so the next digits to the left differ. In group 23,458 they are 3
and 7. To the right of the 1 and 2, the blocks $B-V$ and $V$ give
$L-1$ consecutive nines followed by the carry.

**A sufficient condition.** Take any of the 5,625 scaled sign pairs
in the [census](gfn_family_four_sign_pell24_census.py). Let $x,y$
be the shifted coordinates after removing 1,000. Check that
$5\nmid xy$ and $|x|+|y|\sqrt{2}<1000$. Exactly 202 pass these
conditions, all at shift zero with positive coordinates.

For these inputs set $T=(x^2-2y^2)^m$ and take $V$ to be four
times the radical coefficient of $(x+y\sqrt{2})^m$.
The positive integer $(1000-x)^2-2y^2$ is at least one, so
$u=x+y\sqrt{2}<1000-1/2000$. The even power gives
$0<V\le\sqrt{2}u^m<B$, since
$\sqrt{2}\exp(-m/2000000)<1$. The census checks the final
digit of $V^2/2$ by trace doubling and verifies $5\nmid T$.
The final digit is 2 in every case, forcing the same boundary.

The recorded 628-divisor screens leave both numbers open in 79
pairs, just the negative sign in 46, just the positive sign in 46
and neither in 31. A separate evaluation from the full coordinates
using the sum of two squares reproduced every result. The condition
predicts the decimal pattern. It gives neither row an advantage
on these screens. Primality remains unknown for each survivor.

## Leading digits across two groups

The [opposite stripes](https://lucronn.github.io/prime-grid/pell/#stripes)
use inputs 92,208 + 649,524√2 and 124,752 + 652,236√2.
Multiplying either by (1 + √2)^j for j from −4 to 4 preserves
the absolute norm H = 835,260,537,888. All 36 signed candidates have
100,007,492 digits. Their common prefix stops at digit **18,332,081**.
The extremes at shift +4 of group 103,694 have 6 and 7 next.
The first divisor hits ten cells on one board and eight on the other.
Of the remaining 18 cells, the positive sign at shift −2 on the
second board has divisor 469,762,049. The other 17 pass the screen.

The [perfect inverse](https://lucronn.github.io/prime-grid/pell/#inverse)
uses groups 4,751 and 640, which have different heights. Each has a
hit by 167,772,161 exactly where the other passes all checks.
For this prime choose ρ = 41,086,686 with ρ² ≡ 2. A shift multiplies
the two powered embeddings by w = (1 + ρ)^m and its inverse.
In these examples their product H^m is 1 modulo the prime. The two
embeddings are reciprocal, so both signs fall together exactly when
the fourth power of the first embedding is −1. As w⁴ = −1, each
step flips the hit status. This explains the alternating columns.

## Checks and reproduction

The prefix calculation takes the exact integer quotient of H^(2m)
by a decimal power 10^c. It bounds the much smaller signed corrections
individually with 384-bit Arb intervals at that same scale. Adding
the two floors can miss a carry of one. Four guard places are discarded
only after checking that either carry choice gives the same result.
The minimum and maximum prefixes then fix the common prefix for the
whole group. A second method uses trace doubling and exact sums of
two squares to form the four extreme integers, checking the entire
common prefixes and the following twelve digits.

From this directory, use Python 3.12 with gmpy2 2.3.2 and
python-flint 0.9.0 for the comparison. The C build uses GMP.

~~~sh
nice -n 19 python3 -B gfn_family_four_sign_pell24_digits.py --verify
cc -O2 -Wall -Wextra -std=c11 gfn_family_four_sign_pell24_mirror.c -lgmp -o /tmp/pell-mirror
nice -n 19 /tmp/pell-mirror mirror
~~~

The [generator](gfn_family_four_sign_pell24_mirror.c) forms both
complete rows. Above the last two blocks, the integer is
$(BT-\sigma V/2)^2+(V/2)^2$ with a borrow of one for the negative
sign. The generator checks every column, every run of at least
seven nines and every match of at least eight places. The viewer
loads one slice per jump, with
up to 131,072 columns plus 15 places of overlap. Identical slices
share one copy. The [browser tests](../../tests/check_magic.py)
also stream both rows, verify every overlap and check each full
residue modulo $10^{40}-87$ by independently squaring the original
coordinates in the quadratic ring.

SHA-256 of the full zero-padded positive mirror block, including the
final 8 and without a newline, is

~~~text
d2ced7e03996934f17face41dd99ea1ef2b54d069c5121bb6f6cb6c2790ecb0b
~~~

The exact verification took 13.97 CPU seconds and 14.23 elapsed seconds
on one low-priority M4 thread. Peak RSS was 572,211,200 bytes. The
full two-row build and scan took 18.24 user and 0.24 system seconds,
18.91 elapsed, with 579,993,600 bytes peak RSS.
The negative sign still requires a primality test. The result earns
zero discovery speedup.
