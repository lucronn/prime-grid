# Direct carry for the packed doubled-exponent grid

## Protocol · December 21, 2026

The [order proof](gfn_doubled_order.md) packs
two digits of base \(B=256D\) into radix
\(R=B^2=2^{16}S,\ S=D^2\). This restores
the earlier transform length \(2^{22}\).
The remaining nominal primary margin is 2.01005%.
Test a direct reciprocal of the unsigned 64-bit
S against repeated division by B. Four successive
base-B divisions would need up to 14 one-word
quotient chunks. A direct split may need just
five. Compare the arithmetic without converting
the counts into an accelerator timing.

* Keep the six ordinary and lazy fields, two
  halos, parity lift, multipliers one and three
  and signed 32-bit stored digit highs of the
  [previous retile](gfn_clipped_carry.md).
  Try column starts 0, 16, 44, 72, 100, 128.
  Require at most five 28-bit quotient chunks,
  one correction each, with no loop, runtime
  division by S or wider-than-64-bit device
  product. Prove the lift, bias, reciprocal,
  packing, recentering and bridge bounds over
  the entire closed D interval. Require a
  counterexample for a wider unsafe divider,
  an omitted low-column bias and the previous
  comparison logic.
* Generate scratch ordinary and lazy headers.
  Use the [same GMP harness](gfn_rectangle_carry.md)
  for D = 3,256,033,660 and 3,536,515,882
  (live endpoints), 65,531 times 51,823
  (both decoding limits cross a low-word
  boundary) and 65,536 times 53,248 (zero
  low radix word). Include folded weights,
  both multipliers, 4,096 outputs and two halos
  each with undefined-behavior checks. On
  517-digit comparison rings require correct
  conversion of signed extremes and rejection
  of malformed limbs, parity and one-unit
  overflows. Test wrap and interior carries.
* Compare exact arithmetic with an independent
  implementation. Reject on any mismatch,
  signed overflow, unsupported crossing or
  unproved correction. Recheck the shift-48
  specialization after sharing any harness
  code. No new candidate labels, cloud or
  GPU runs. Leave all discovery prices conditional.

## Direct reciprocal

Let \(Y=ac+(R^2+R)/2+2^{24}R^2\) for input
coefficient c and multiplier a. In the ordinary
path ac is lifted directly. In the lazy path
use parity to lift c before scaling. The leading
quotient from Y is at most 105 bits. Dividing
by B twice per packed digit would require
intermediate quotient widths up to 144, 105,
65 and 25 bits, or 6 + 4 + 3 + 1 unsigned
28-bit chunks. The [driver](gfn_doubled_carry.py)
divides directly by S using a host-computed
constant \(m=\lfloor2^{95}/S\rfloor<2^{32}\).
For \(0\le r<S,\ x<2^w\) nonnegative, set
\[
 M=r2^w+x,\qquad
 q=\left\lfloor\frac{\lfloor r/2^{32}\rfloor m}{2^{63-w}}\right\rfloor .
\]
Before the last floor the estimate is below
or equal to \(M/S\) with error less than
\(2^{32+w}/S+S\,2^{w-95}\). For w = 28
this is below .193499 on the whole interval.
Even including the flooring error,
\[
 0\le M-qS<S+2^{60}+S^2/2^{67}<.797964\cdot2^{64}.
\]
Thus subtracting in unsigned 64-bit arithmetic
recovers the exact provisional remainder.
One compare, subtract and increment suffice.
Compute the estimate by a high-half product
and shift by three. The product qS modulo
\(2^{64}\) uses one widened 32-bit product
on the low half of S and a low product on
the high half. Counts for five steps are
five high, five wide and five low products,
or 20 product halves compared with ten in
the previous scheme. This omits the additional
shifts, wider subtractions, signed corrections
and any compiler fusion.

At both widths 28 and 29 the 126 quotient
boundaries included 72 corrections. The 29-bit
remainder bound is below .917925 of the word.
At 30 bits take \(D=68299\cdot51779=3536453921\),
r = 12,506,506,318,510,555,135, x = 1,073,741,823.
The unwrapped provisional remainder is
19,431,565,847,674,475,202. Wrapping makes
the correction disappear, giving quotient
1,073,741,821 instead of 1,073,741,822.

## Column and digit bounds

Retile the six CRT columns at 0, 16, 44,
72, 100 and 128. At the top use a 37-bit
shift to preserve the lift estimate at 165.
For field product Q the error of the truncated
lift argument is at most
\((7+\sum_i q_i/2^{37})/\lfloor Q/2^{165}\rfloor\)
by the [earlier argument](gfn_clipped_carry.md).
This accommodates the ordinary nearest lift
and the lazy nearest lift of the prescribed
parity. The bias is
\(2^{15}D^2+2^{31}D^4+2^{56}D^4\).
All six words count. Omitting the low one
would send c = 0 to first digit −32,768 at
the odd control D = 3,396,013,013.

| Whole-strip outward checks | Ordinary | Lazy |
| --- | ---: | ---: |
| CRT load below | .143938 | .983814 |
| Lift error below | .000005643 | .000460 |
| Maximum unscaled top | 1,035,571,215,869,149,184 | 12,625,867,347,853,312 |
| Absolute intermediate at most | 1,522,642,279,714,221 plus 1,521,119,637,434,670,000 | 2,384,769,913,022,024,132 |
| Third magnitude at most | 12,582,912 | 3,145,728 |
| Signed top word magnitude at most | 44,434 | 22,217 |

Use \(K=R+2^{24}\) or \(R/2+2^{24}+1\)
respectively. Then
\(A=3\cdot2^{22}(K/R)^2+1/2+1/(2R)<2^{24}\).
The bounds \(0<Y<(2^{24}+A)R^2<2^{184}\)
and \(X=\lfloor Y/R\rfloor<2^{105}\)
place both starting remainders below S.
Start at \(Y\gg128\) and feed four masked
chunks at 100, 72, 44 and 16. This returns
the four limbs of X. The last step starts at
\(X\gg44\) and consumes bits 16 through 43
of X. Subtract \(2^{24}\) from the quotient.

For either remainder r, let t be the low
16 bits of Y or X respectively. Split
\(R/2=A_h2^{48}+A_l\) with unsigned low
48 bits. A centered digit is represented by
\[
 h=(r\gg32)-A_h,\qquad
 l=((r\bmod2^{32})2^{16}+t)-A_l,\qquad
 d=h2^{48}+l .
\]
Both stored highs fit signed 32 bits. Widen
before summing. For the lazy combination of
the first digit and signed previous second
digit, the recentering correction is
\[
 [h+((l-A_l)\gg48)\ge A_h]-
 [h+((l+A_l)\gg48)<-A_h].
\]
Here h,l denote the combined pair and shifts
are arithmetic. Subtract the correction times
each limb of R, then add the two incoming
small terms. The low accumulator stays below
\(3\cdot2^{48}+2^{24}+1<2^{50}\) in magnitude.
The field encoder and ordinary folded path
keep their original weights.

The [bridge](gfn_bridge.cuh) originally assumed
a zero low radix word. At the odd control
\(R\bmod2^{32}=4281925632\). Comparing digits
\([R,-1,0,\ldots]\) to zero has a carry of
one. The old first low-word equation fails.
In the packed version subtract the next carry
times the low word of R and compare the upper
part to \(\lfloor R/2^{32}\rfloor\) times
that carry. Compute signed decode bounds from
the exact high and low words of K, including
borrow on the negative side. Both limits
cross a low-word boundary at the odd control.
The previous incoming-carry bound holds by
\(2(R+2^{24})<3(R-1)\) and \(8\mid R\).

## Host evidence

All 24 sanitized specializations matched the
GMP reference on 98,352 splits and 589,824
field residues. The lazy runs included 12,445
half-product crossings and 12,617 recenterings.
Among 392 signed boundary sums there were 44
negative, 292 zero and 56 positive corrections,
and 64 sums beyond signed 32 bits. The bridge
matched 2,068 digit conversions, 256 comparisons
and all 120 malformed inputs plus signed-limit
and bit-48 controls. An independent retile
using seed 266113 checked 2,304 splits, 11,520
quotient steps, 4,608 encodings and 372 bridge
cases. The earlier shift-48 regression reproduced
the complete host source digest and counts.

Generated host control SHA-256

~~~text
50c95b512fdb16fa54e607dc57a46be0657dd120d100a782a3cc7c7c734232bd
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_doubled_carry.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_clipped_carry.py
~~~

One column scan, one packed run and the older
regression used 8.67 CPU / 9.65 wall seconds
on a low-priority M4 thread, peak RSS 298,156,032
bytes. Independent checks used .060 and .026
CPU seconds. These are host arithmetic results.
The projected 110,665.14 years at a .5000875876
score still requires the old phase rates, new
position costs, supply, witness and fault
assumptions. No target-sized power or device
timing. Next examine whether redundant quotient
limbs can avoid intermediate corrections.
