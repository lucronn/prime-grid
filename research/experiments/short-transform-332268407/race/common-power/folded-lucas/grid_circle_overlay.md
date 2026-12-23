# A 2,310-pixel shift and six aligned primes

The [longest straight run](grid_straight_runs.md) has **16 primes**. Its spacing led to a further 1,761 exclusions and **4,790,479** eligible labels. Select **Trace 16 primes** in the viewer to follow the pattern.

At the original spacing, [27 seven-prime runs](grid_circle_neighbors.md) survived an exact chain screen. [Reciprocity](grid_circle_reciprocity.md) tested 535,390 eligible pairs. The [two-coefficient](grid_circle_sections.md) and [single-coefficient](grid_circle_score.md) calculations reproduce the prime flags on the visible diagonal. A [randomly translated grid](grid_circle_offset.md) permits a one-bit screen with a rigorous bound on false hits.

In [Prime Grid](<../../../../../../Explore Prime Grid.html>) enter **49,202,117** in **Go to number**. From that pixel move up and left by 2,310 pixels on each axis. Then return to the starting pixel and try 8,193 pixels on each axis. All three numbers are prime. Adding 17,181,966,336 to each number produces three further primes. The first of these supplies a verified divisor of a 100,000,008-digit candidate.

[Six magnified windows and overlap maps](<../../../../../figures/Six matching primes on the diagonal.png>) · [Grid replay](grid_circle_overlay.py) · [Picture replay](grid_circle_overlay_view.py) · [Independent verifier](grid_circle_verify.cpp) · [Verified divisor pairs](grid_circle_overlay.pairs)

| Up and left | Upper pixel (x, y) | In the viewer | Numerical extension |
|---:|---:|---:|---:|
| 0 | (30,301, 14,881) | 49,202,117 | **17,231,168,453** |
| 2,310 | (27,991, 12,571) | 124,896,197 | 17,306,862,533 |
| 8,193 | (22,108, 6,688) | 317,670,341 | 17,499,636,677 |

The complete extension removed **6,289** distinct entries from the [4,798,529 eligible Proth positions](principal_onenorm.md), a **0.1311%** reduction. **4,792,240** remain eligible. The six-prime pattern identified one exclusion. Using every new prime in range found the other 6,288. The [octic grid](grid_octic.md) is a separate family with 5,504,563 survivors.

## What repeats on the diagonal

From the center (16,383, 16,383) each up-left step adds 32,768. For \(0\le t<5461\), take \(2+3t\) steps. Both mirrored coordinates in the viewer gave \(n_t=1+32768(2+3t)\). Its progression sieve, FLINT and the [primitive circle sweep](grid_octic_circle.md) agreed on every position. The two halves repeat the same values.

Compare the first 2,730 positions with all shifts of 1 to 2,731 positions, each three diagonal pixels apart. **2,310 pixels** won with **115** prime pairs. The median was 64. For example \(t=11\) gives 1,146,881 and its shifted partner 76,840,961. The [previous band scan](grid_run_projection.md) also found the number 2,310, using a horizontal translation.

The replay then fixed the two shifts and used six disjoint numerical continuations of 5,461 labels each, all beyond the image. The combined 2,310-pixel score again ranked first among the 2,731 shifts. A shift of 1,155 came second with 556. The scan measures repeatable pair density, with closely competing spacings.

| Block | 2,310 pixels | 8,193 pixels | Median over all shifts |
|---|---:|---:|---:|
| Original diagonal | 115 | 51 | 64 |
| 1 | 107 | 52 | 55 |
| 2 | 98 | 50 | 56 |
| 3 | 88 | 51 | 54 |
| 4 | 98 | 44 | 49 |
| 5 | 76 | 45 | 53 |
| 6 | 91 | 47 | 52 |
| Six continuations combined | **558** | 289 | **311** |

For a shift of h positions, the value changes by \(98304h\). For each \(p=5,7,11\), the two positions avoid a single forbidden residue modulo p when \(p\mid h\), and two residues otherwise. Multiples of \(5\cdot7\cdot11=385\) preserve all three exclusions. Against shifts coprime to 385 the three-prime wheel predicts a multiplier of
\[
   \frac43\cdot\frac65\cdot\frac{10}{9}=\frac{16}{9}.
\]
Across the six continuations the seven such shifts averaged **524.57** pairs, compared with **297.52** for the 1,702 coprime shifts. The wheel predicts 528.92 from this baseline. Filtering for this family of shifts is a practical way to find dense overlays.

## Where the 8,193-pixel shift came from

Among all 5,461 numbers, the circle sweep found 5,735 positive representations \(x^2+y^2=n_t\) with x odd. Before the coprimality check, odd counts picked 939 positions. After the check, 5,275 pairs gave the correct 829 prime flags. The primitive multiplicities were 0, 1, 2, 4, 8 and 16 with counts 3,062, 829, 1,077, 423, 65 and 5.

There were 159 pairs with \(128\mid y\) on 155 labels. Since \(x^2=1\bmod 16384\), x is \(\pm1\bmod8192\). Also \(x<23170\) and neither coordinate is divisible by three, because \(n_t=2\bmod3\). This leaves exactly the following three curves, omitting parameters divisible by three.

| x | y | t | Range | Pairs |
|---:|---:|---|---|---:|
| 8,191 | \(128d\) | \((4091+d^2)/6\) | odd \(1\le d\le169\) | 57 |
| 1 | \(256r\) | \((2r^2-2)/3\) | \(1\le r\le90\) | 60 |
| 16,385 | \(256r\) | \((8191+2r^2)/3\) | \(1\le r\le63\) | 42 |

The last two curves differ by exactly 2,731 labels, or 8,193 diagonal pixels. Among 42 paired coordinates, five earlier values and seven later values were prime with **zero** double hits. Across all 2,730 starts the same shift gave **51** double hits. The first was 6,258,689 and 274,726,913. At the prize exponent, two distinct labels cannot share an even coordinate y here. Their odd coordinates would agree up to sign modulo \(2^{m-1}\), larger than the sum of the two coordinates. The [high-valuation calculation](principal_orbit_tail.md) also locates the exceptional square-multiplier labels outside the selection.

## Applying the spacing to new divisors

Use \(\Delta=8193\cdot32768=268468224\) and \(L=64\Delta\). The translation \(q=n+L\) takes the visible values \(6385117<n\le536838145\) onto the entire interval
\[
        17188351453 < q \le 17718804481 .
\]
The replay runs the HTML's row sieve with its small-prime table extended to cover the numerical layers. It checks coordinates and physical diagonal boundaries. For each new prime q, the [eight-lane calculation](proth_eta_band34.cpp) finds the unique least residue \(k=-2^{-332192807}\bmod q\). Since \(q>3\cdot2^{26}\), only this one value could be \(2+3t\) for an original label. It rules out t if t is eligible.

For the six-window example take \(q=17231168453,\ t=28220470,\ k=84661412\). The exact check is
\[
  2^{332192807}\bmod q=9050151484,\qquad
  1+84661412\cdot9050151484=44465853q .
\]
Thus \(q\mid 1+84661412\cdot2^{332192807}\). This exclusion requires only small modular arithmetic.

There were 22,492,337 new primes, with sum 392,570,678,625,656,967. Of the 86,392 primes mapping into the original label range, 6,295 supplied divisors for eligible positions. Six positions had two divisors each. For comparison, the baseline below treats the residue as uniform modulo q and sums \(4798529/q\) over each group. Groups overlap. The six-prime example was selected after viewing the results.

| Condition on the extended prime | Primes tried | Modeled divisor matches | Actual matches |
|---|---:|---:|---:|
| All | 22,492,337 | 6,184.33 | 6,295 |
| Visible n prime | 3,109,834 | 855.39 | 879 |
| Visible n and its 2,310-pixel up-left partner prime | 592,644 | 163.38 | 154 |
| Visible n and its 8,193-pixel partner prime, using the opposite half of the numerical interval | 384,360 | 105.59 | 115 |
| Visible and extended starts and both up-left partners all prime | 1,069 | 0.30 | 1 |

The 2,310-pixel rule increased the supply of prime pairs, yet the observed 154 matches give only 0.94 times the modeled yield per screened group. The six-prime group alone missed 6,288 exclusions. The reduction in the search list comes from covering the whole new interval. The remaining candidates still need a primality decision. For this progression, a base-three [Proth certificate](proth_eta.md) gives a deterministic check.

## Verification and use

A separate segmented odd-only sieve with modular halving reproduced every divisor and the packed candidate mask. Python also verified primality of every recorded divisor and recomputed the positive modular power for each exclusion. The binary pair file contains consecutive little-endian unsigned 32-bit t and 64-bit q values, sorted by q. The updated mask is reconstructed in memory from the previous verified mask and these pairs, one bit per t with the low bit first.

~~~python
from grid_circle_overlay import remaining_mask

mask = remaining_mask()
assert int.from_bytes(mask, "little").bit_count() == 4_792_240
~~~

| Data | SHA-256 |
|---|---|
| Pairs | 436af72b816bd9d2c0ea6ea61ba38878b200738f27d50703b7ebb3c21c053989 |
| Packed eligible mask | 8e222702259ce1c5dfd178dfd34a5e632b573e977295b1c49c3e040cadaf331e |

Run in the research directory with Python 3.12, python-flint 0.9.0, NumPy 2.5.5, Node, clang++ and RTK. The picture uses Matplotlib 3.11.2.

~~~sh
python -B grid_circle_overlay.py
python -B grid_circle_overlay_view.py
python -B grid_circle_neighbors.py
python -B grid_circle_reciprocity.py
python -B grid_circle_sections.py
python -B grid_circle_score.py
python -B grid_circle_offset.py
~~~

To replay the macOS cross-check from Python, supply the earlier mask to the independent program.

~~~python
from subprocess import run
from tempfile import TemporaryDirectory
from grid_circle_overlay import PAIR_FILE, compile_native, norm_mask

with TemporaryDirectory() as folder:
    program = compile_native(folder, "grid_circle_verify")
    result = run([program], input=norm_mask(), stdout=-1, check=True)
    assert result.stdout == PAIR_FILE.read_bytes()
~~~
