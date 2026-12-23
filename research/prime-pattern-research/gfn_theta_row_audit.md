# Independent row census for the shift-44 board

## Protocol before running, December 21, 2026

Use the [original rectangle](gfn_rectangle.md#census-and-proof)
with ascending axes and \(N=(2^{44}xy)^{2^{22}}+1\).
Ask whether each surviving row and column fits 2,048 cells
at a cutoff \(2^b\) for b = 32, 36, 38, 39 and 40.
Any surviving count above 2,048 rejects that packing for
the given orientation. Report the number of overfull lines
and their total excess separately. Keep each strike's first
effect on the bitmap, and also count all matching pairs.

Use independent quadratic nonresidue tests and an exact
Proth certificate for the progression, binary64 fused
products and a right-axis counting sort. Reproduce the old
32-bit totals, including both axis ranges, and require 9,748
progression primes through 40 bits. Compare every checkpoint
with the independently written integer census by counts and
SHA-256 of the byte bitmap, x outermost, y innermost, 1 for
surviving and 0 for struck. Reject on any discrepancy.
Aim for under five M4 CPU seconds without GPU or cloud.

## Extension before the second run

The first run found overfull lines at 39 bits and none at
40. Record the exact progression prime and its ordinal at
which each orientation first fits, after the whole prime's
join. For every one of the 2,669,843 matches independently
lift the original base to two signed digits modulo q, retain
the quotient carry at each squaring and require residue −1
in the low digit. Check for \(q^2\mid N\) on all hits. Compare
with direct powering for every positive residue below \(17^2\)
at depth three and require positive and negative square controls.
Reject the square-free-strike hypothesis on any physical square.
Require both runs' counts and digests to coincide.

## Arithmetic independent of the integer join

The [census](gfn_theta_row_audit.cpp) generates x by odd
trial division over [409237,444557], and y by taking every
integer in [96509,104803] coprime to six. A prime factor q
must be one modulo \(2^{23}\) by the order of the base.
For each \(q=1+2^{23}k<2^{40}\) reject small divisors
through 97. Find a small odd prime p for which q is a
quadratic nonresidue modulo p, falling back to trial
division if none is found. For prime q, reciprocity and
\(q\equiv1\bmod4\) then give \(p^{(q-1)/2}=-1\bmod q\).
Conversely that equality forces the order of p at every
prime divisor of q to be divisible by \(2^{23}\).
Each divisor would exceed \(\sqrt q\), proving primality.
This certificate uses integer modular products.

For the join use a binary64 reciprocal \(w=\mathrm{RN}(1/q)\)
and signed integer operands a and b. Write
\[
 H=\mathrm{RN}(ab),\qquad
 K=\mathrm{nint}(\mathrm{RN}(Hw)),\qquad
 R=\mathrm{fma}(-K,q,H)+\mathrm{fma}(a,b,-H).
\]
Here RN rounds to nearest binary64, and nint rounds to
the nearest integer. For \(|a|\le q,\ |b|\le3q\) the three
relative rounding errors before nint are each at most
\(2^{-53}\), so the quotient error before nint is below
\(3q((1+2^{-53})^3-1)<.002\). Thus
\(|ab-Kq|<.502q\). Both FMA results are exact integers.
Indeed \(|ab-H|\le3q^2 2^{-53}<.001q\), and
\(|H-Kq|<.503q\), so each fits below \(2^{53}\) in
magnitude, as does their sum. The result is exactly
\(ab-Kq\). The code uses round-to-nearest, explicit fused
operations and no implicit contraction. All nonzero
intermediates are far from underflow.

Square the \(2^{44}x\bmod q\) and y lists 22 times. Form
prefix products of the y powers, invert the total with
an integer modular power and walk back to obtain every
negative reciprocal. Counting-sort these **right** keys by
their low 12 bits, retaining all indices. Compare full
residues inside the selected bin for every left key. Thus
each pair is counted exactly once per prime divisor,
including all multiplicities from coincident keys. Clearing
a live byte updates both line counts exactly once.

### Independent square replay

Start afresh for every matched pair from
\(B=2^{44}xy\), extracting its two unsigned base-q digits
with integer division. For each of 22 steps write the
current value as \(a+bq\bmod q^2\). Use the same K and R
construction for the low square \(a^2\), then replace
\[
 (a,b)\longmapsto (a^2-Kq,\ K+2R(a,b)).
\]
The represented value is the previous square modulo \(q^2\).
The low magnitude falls below \(.502q\), and
\(|K|\le q+1\) gives high magnitude below \(3q\), preserving
the input bounds. Every hit must finish at low digit −1,
and it is a square hit exactly when the high digit is zero
modulo q. All 288 positive inputs below \(17^2\) agreed
with direct eighth powers, giving 136 hits and 8 square
hits. The physical replay found **zero square hits in
2,669,843 matches**. At the 40-bit cutoff the
[negative Pell bound](gfn_theta_rectangle_square.md#consequence-for-the-ordinary-parity)
still applies, since \(2^{19}(40+2/\log 2)<92,274,688\).
Hence cells struck through this depth have ordinary parity
zero under that theorem.

## Exact census

Counts are cumulative. First counts distinct cells with at
least one hit. Each overflow entry gives the number of lines
above 2,048 followed by the sum of their excesses.

| Bits | Primes | Hits | First | Live | x range | x overflow | y range | y overflow |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 44 | 1,050,846 | 985,947 | 6,664,809 | 2,349–2,462 | 2,766 / 1,000,041 | 2,352–2,465 | 2,766 / 1,000,041 |
| 36 | 630 | 1,863,136 | 1,657,438 | 5,993,318 | 2,098–2,239 | 2,766 / 328,550 | 2,089–2,233 | 2,766 / 328,550 |
| 38 | 2,553 | 2,277,057 | 1,972,657 | 5,678,099 | 1,972–2,129 | 1,580 / 32,372 | 1,963–2,129 | 1,618 / 31,848 |
| 39 | 5,055 | 2,480,071 | 2,121,031 | 5,529,725 | 1,922–2,078 | 40 / 382 | 1,899–2,073 | 36 / 286 |
| 40 | 9,748 | 2,669,843 | 2,256,466 | 5,394,290 | 1,862–2,030 | 0 / 0 | 1,857–2,023 | 0 / 0 |

The first cutoff fitting every y column was
\(q=804123574273\), progression prime **7,246**, leaving
5,454,403 cells. All x rows first fit at \(q=821177614337\),
prime **7,394**, leaving 5,450,386 cells. These are exact
first transitions because a line can only shrink. At 40
bits either orientation fits the second eleven binary
decisions of the [row policy](gfn_theta_row.md). The census
alone supplies no parity oracle or primality labels.

The [driver](gfn_theta_row_audit.py) hashes the 7,650,756
bytes in ascending x then y order with 1 for live. All five
counts and digests agreed between the initial run and the
square replay. The [separate integer implementation](gfn_theta_row.cpp)
agreed on the checkpoint counts, square result and final
survivor digest. The intermediate hashes below also support
subsequent cross-checks.

~~~text
32  e163b8d7f6f0af120a8b64e98a25bc98233645fa9023844f74e2c7055636e297
36  f588d2efa1938d50489491dd8a677e7c4b80b77c0250c6978256b68440a5d937
38  c9fa8ab0a08f9edf48e6981dbf38f4d604a22e892acb939f2e25e9611d6c7336
39  0159542bcbd88c868f524490838dec1613e16a79cf7296590d6576be646e53cc
40  e79661e453c32062a12ce30e2a1f81df9a59efa87fafb02c3284ba8812b00226
~~~

The first M4 run took 1.09 user + .12 system seconds, 1.69
elapsed and 104,448,000 bytes peak RSS. The final version
including direct lifts took 1.29 user + .10 system seconds,
1.65 elapsed and 105,562,112 bytes peak RSS. Both include
compilation, bitmap transfer and hashing. No GPU or cloud.
These are full population counts with no sampling interval.
The cost of a physical parity evaluation, density uncertainty,
proof and independent replay enter the separate campaign model.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_audit.py
~~~
