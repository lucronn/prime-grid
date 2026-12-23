# Shift-44 carry arithmetic for the rectangular GFN family

## Protocol · December 21, 2026

The [rectangle](gfn_rectangle.md) changes the odd
part D of the digit radix from 27 to 36 bits.
The projected saving against the mixed plan stays
above 5% at four units of screening cost only if
the whole primary premium stays below 4.74324%.
Test whether full arithmetic can keep five short
reciprocal divisions per coefficient. A sixth
division, a new transform field, or an unbounded
correction loop would fail this structural goal.
Timing on the target accelerator remains separate.

* Keep the six ordinary and six lazy fields, CRT
  offsets 0, 27, 53, 80, 106 and 133, multipliers
  1 and 3 and the original \(2^{24}B^2\) bias.
  Use a 64-bit running remainder and reciprocal
  \(\lfloor2^{64}/D\rfloor\), computed from
  UINT64_MAX because D is odd and exceeds one.
  Prove bounds on the interval between the
  minimum and maximum D from the census, including
  top-column lift, signed accumulators, packing,
  both division prefixes and lazy recentering.
  Reject on an invalid endpoint or intermediate.
* Generate scratch specializations of both
  existing carry headers and the [bridge](gfn_bridge.cuh).
  Run archived GMP ordinary, folded and lazy
  reference checks with 4,096 outputs, two halos
  and both multipliers at the smallest, middle
  (zero-based index 1,383 on each axis) and
  largest product. Retain boundary cases, random
  coefficients and parity. Require an actual
  crossing of half the lazy CRT product and
  recenterings in every lazy case. Exercise
  exact multiples, transitions on either side,
  and both correction branches for 26 and 27
  bits. Require an old shift or a corrupted bias
  to fail on a known control.
* Check field widening, parity, signed wrap,
  incoming carries and malformed inputs against
  Python integers on 517-digit rings at all three
  radices. Include explicit shift-44 boundaries.
  Reject any mismatch or missed malformed control.
  Compare the arithmetic to an independent
  derivation. Use one low-priority CPU thread and
  temporary host builds only. Give no device
  timing credit, no new prime labels and no
  adjustment to modeled discovery odds.

## Exact bounds and results

The [host driver](gfn_rectangle_carry.py) keeps
five short divisions. Each uses one 32-bit high
product for its estimate, a 64-bit remainder
update and at most one correction. For incoming
\(r<D\), chunk \(x<2^w\) and \(w=26,27\), put
\(M=r2^w+x\). Take the high 32 bits of
\[
 (r\mathbin{\gg}(32-w))\lfloor2^{64}/D\rfloor .
\]
This is a lower estimate of \(M/D\) rounded down.
Before the final floor the deficit is below
\(2^{32}/D+D2^w/2^{64}<.447741\). Both operands
fit in 32 bits, \(M<2^{63}\) and the provisional
remainder lies in \([0,2D)\). The separate agent
audit also checked the alternative 66-bit
reciprocal and both reciprocal choices gave
exact results in 792 edge cases each. The driver
exercised 126 quotient transitions, 72 requiring
correction and 54 requiring none.

For \(T=D^2(2^{25}+1)<2^{97}\) the bias is
\(T2^{87}+D2^{43}\). Compute its six words once
per radix in host integer arithmetic. Corrupting
the column at bit 80 by one changes the first
digit even for a zero coefficient. For digit
bound K the original [CRT lift](gfn_fused_scalar.md)
has the following outward checks over the full
interval. Wide lifts \(ac\) for \(a=1,3\).
Lazy lifts c with parity before scaling by a.
The signed column bounds include the actual field
weights, all possible lift indices 0 through 6,
bias words and propagated carries.

| Quantity | Wide | Lazy |
| --- | ---: | ---: |
| K | \(B+2^{24}\) | \(B/2+2^{24}+1\) |
| Maximum load relative to field product | .143932 | .983768 |
| Top-column error below | .000008 | .000588 |
| Maximum absolute column bound | 1,105,352,245,412,626,432 | 1,371,768,316,036,644,864 |
| Third digit magnitude at most | 12,582,912 | 3,145,728 |
| Signed high limb magnitude at most | 44,433 | 22,217 |

With \(R=3L(K/B)^2+1/2+1/(2B)\), the biased
integer Y satisfies \(0<Y<(R+2^{24})B^2\)
using strict outward bounds on K/B. We have
\(R<2^{24}\), \((R+2^{24})D<2^{62}\) and
\(R+2^{24}<2^{27}\). Therefore both starting
remainders \(Y\mathbin{\gg}150\) and
\(\lfloor Y/B\rfloor\mathbin{\gg}71\) are below D.
Feed chunks at 124, 97, 71 and 44, masking
each source column to remove its propagated
carry. For \(X=\lfloor Y/B\rfloor\), feed bits
44 through 70 of X for the last division.
Subtract \(2^{43}\) from each 44-bit low part
and \(\lfloor D/2\rfloor\) from each remainder
to center both digits. Subtract \(2^{24}\)
from the last quotient.

For lazy recentering, write the two-digit sum
as \(l+2^{44}h\) and compare
\(h+\lfloor(l+2^{43})/2^{44}\rfloor\) to
\(\pm\lfloor D/2\rfloor\). For odd D these
comparisons place the result in \([-B/2,B/2)\).
The signed third digit and previous unit correction
stay within the lazy bound. Keep h signed at
64 bits through recentering and packing. The
middle word uses 12 low bits and 20 from h.
The bridge radix above bit 31 is \(D2^{12}\).
Its signed carry range stays at most two since
\(2(B+2^{24})<3(B-1)\).

At D = 39,495,053,633, 42,987,886,961 and
46,590,907,271 all 18 ordinary, folded and lazy
GMP controls passed under the undefined-behavior
sanitizer. This covers **73,764 splits, 73,728
output digits and 442,368 field residues**.
There were 8,982 lazy half-product crossings
and 9,418 recenterings. The generated host
source SHA-256 was

~~~text
1e30d1981a1a9faf8c790bae989d1652529f3a51ac394214f8c168f68e877e4d
~~~

The [bridge reference](gfn_bridge.py) agreed on
1,551 widened digits, 192 comparisons and all
90 malformed inputs. Additional shift-44 edge
vectors and 12 signed-limit comparisons passed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rectangle_carry.py
~~~

One low-priority M4 run used 3.77 CPU and 4.33
wall seconds, peak RSS 259,440,640 bytes. Scratch
host emulation checks arithmetic only. A device
build needs consistent 36-bit identifiers in
receipts, trusted prefixes and both independent
validators, including their radix shifts. The
device cost of the wider products, register use
and barriers is unknown. Retain **124,636.58
projected T4-years** at 2% and four screening
units and the earlier 134,637.07 reference.
No new GPU run or target label. Next try a
product interval clipped to the valid radix
range so a 32-bit D can still supply enough
distinct candidates.
