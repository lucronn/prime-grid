# Five 32-bit sums for each grouped inverse seed

The [complete screen](gfn_complete_screen.md) needs the Montgomery value
\(RP^{-2^{23}}\bmod q\) for each group product \(P\). This variant
changes the grouping and the initial representative. It uses five unsigned
weighted sums per group. The [independent reference](gfn_five_sums.py)
checks the exact arithmetic and worst-case bounds with Python integers and
rational numbers.

## Inputs and construction

Use \(R=2^{87}\), \(q=1+2^{24}k\), \(2^{72}<q<2^{84}\).
This covers all 73–84 bit bands, including the upper band beyond the
campaign cutoff. The small-prime mask makes \(q\) coprime to every
shared prime. Composite survivors are allowed. Reconstruct the two
[shift-four axes](gfn_shift_four.py) using a largest-prime-factor sieve.
Sort their 254 common odd primes. Group \(i\) takes indices
\(i,i+8,i+16,\ldots\) for \(0\le i<8\), using zero-based indexing.
The last two groups have 31 members each. An optional unit padding
slot contributes zero to all sums.

For each group let \(P=\prod p\) and define

\[
 g_p = (q(P/p))^{-1}\bmod p,\qquad
 d_p=\operatorname{round}(2^{99}/p),\qquad
 e_p=d_p-2^{99}/p .
\]

Each \(g_p\) lies in \([1,p-1]\). The odd denominators preclude
rounding ties. Precompute the group bias

\[
 B=\left\lceil-\sum_p\min(e_p,(p-1)e_p)\right\rceil .
\]

Form \(H'=\lceil(\sum_p g_p d_p+B)/4096\rceil\), keep
\(H=H'\bmod R\) and take \(X=qH\bmod R\). The last step needs only
the low 63 bits of \(kH\), shifted left by 24 and added to \(H\)
modulo \(R\).

## Integer bounds

Split each reciprocal into unsigned widths \(18,18,18,18,27\) at bit
offsets \(0,18,36,54,72\). In each column accumulate the products
of the corresponding coefficients \(c_{jp}\) with \(g_p\). Add
\(B+4095\) in column zero. Carry the high bits of each of the first
four totals into the next column by shifting right 18. Keep the low
27 bits of the last total. Discarding the bottom 12 bits of the packed
99-bit result gives \(H\), since overflow above bit 98 is a multiple
of \(4096R\).

For a bound valid simultaneously over every possible input, start with
\(U_{-1}=2^{18}(B+4095)\) and iterate
\(U_j=\lfloor U_{j-1}/2^{18}\rfloor+\sum_p(p-1)c_{jp}\).
All summands are nonnegative. Thus every partial sum including carries
fits in 32 unsigned bits whenever \(\max_j U_j<2^{32}\).
The script computes these integer maxima and proves the error bound
below by rational comparison. The displayed error limits round upward.

| Group | Bits of P | B | Maximum column bound | Error limit |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 285 | 4095 | 4,253,618,320 | 2.473340 |
| 1 | 286 | 2872 | 4,262,238,195 | 2.228730 |
| 2 | 288 | 3894 | 4,269,741,337 | 2.366372 |
| 3 | 289 | 3404 | 4,272,068,726 | 2.689301 |
| 4 | 290 | 2236 | 4,275,103,525 | 2.441279 |
| 5 | 291 | 2479 | 4,276,519,263 | 2.407907 |
| 6 | 281 | 2653 | 4,144,126,570 | 2.362707 |
| 7 | 282 | 3789 | 4,145,537,207 | 2.350627 |

## Correctness of the first square

Let \(C=\sum_p g_p/p\). Modulo each \(p\), the integer \(qPC\)
is 1 because only the term indexed by \(p\) survives. Thus
\(qC=N+1/P\) for an integer \(N\). The bias covers the most
negative error and rounding upward adds less than one unit, so

\[
 0\le H'-RC < 1+\frac{B+\sum_p\max(e_p,(p-1)e_p)}{4096}
 <2.689301 .
\]

Consequently \(qH'-RN=R/P+q(H'-RC)\) is an integer in
\((0,2.69q)\), since \(P\ge2^{280}\) and \(q>2^{72}\).
This interval lies below \(R\), so the integer is exactly \(X\).
Multiplying by \(P\) gives \(PX\equiv R\pmod q\).

The first square has \(X^2/(qR)<2.69^2/8<1\).
For any square \(T<qR\), raw Montgomery reduction returns
\((T+mq)/R<2q\), where \(m=-Tq^{-1}\bmod R\) lies in \([0,R)\).
Every following square has \(T<4q^2<qR\). The
[diagonal square](gfn_diagonal_join.md#arithmetic) accepts inputs
below \(R\) throughout. One subtraction at the end of 23 squares
suffices to recover the canonical power.

## Controls and scope

Run with Python 3.12 and assertions enabled.

    uv run --offline --no-project --python 3.12 python -B gfn_five_sums.py

The first six positions are the first and last Euler passes of the
three [frozen windows](gfn_complete_screen.md), in ascending order.
The script adds two mask survivors in each full bit band using
Random(20261221543). It checks all 240 group inputs against the
unsliced sum, exact CRT and direct modular inversion, then checks all
240 outputs against direct modular powering. Among these inputs 181
were at least \(q\). Group 3 at \(k=65041361462335983\) gives
\(X=2204224407787820781217410\), about \(2.01997636q\).
This is the one counterexample to an initial \(X<2q\) assumption.

The SHA-256 controls each cover 48 integers, group first, endpoint
second, encoded in 12 unsigned little-endian bytes per value.

* Raw \(X\) before the first square
  080eafaf9192addcf0855f247146478829c8c57b8193f2aa9dceeb9279502da3
* Canonical output after 23 squares
  65d2859e7b66ce1e416d281e7d9160e775de1e61ce377319effcf053af29e953

The local reproduction used 0.10 CPU seconds, 0.23 seconds elapsed and
25,198,592 bytes peak RSS. Five columns require 1,270 coefficient
products per position across the 254 primes, down from 1,778 for seven
columns. The 28.57% reduction applies to this count alone. A complete
timing comparison must include table generation, digit lookups, carry
propagation, the changed product trees, key assembly, hashing and
verification. The campaign price receives no timing credit from this
arithmetic check.
