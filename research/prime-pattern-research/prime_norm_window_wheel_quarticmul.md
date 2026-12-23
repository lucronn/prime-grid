# Full-width comparison of arithmetic in the quartic transforms

## Protocol · December 20, 2026

Use the complete weighted channel in the [split-radix test](prime_norm_window_wheel_quarticscale.md).
Keep the same two prime moduli, same center and input/output work.
Test a subtractive Montgomery product with one word per stored constant
and a competing three-fold product using the distance from \(2^{64}\).
Compare against compiled 128-bit remainder. Carry the Montgomery scale
into the existing input and output tables. Require no new hot pass.

* Check boundaries and random field operands, including near-word
  products. Direct convolution must agree at every position for small
  sizes and eight sites of a full-size sample. Compare every output of
  competing reducers at length 1,572,864. Record all timings after a
  common warm-up. Use identical seed groups in all six orders of the
  three implementations, with fresh seeds and reverse order for the
  second modulus. Keep an improvement only if both the pooled and median
  paired elapsed time improve on each field. Record process CPU time too.
* On the winning reducer compare scaled 10, scaled 7 and the shifted
  cyclic 7 with equal external work. Use identical inputs in all six
  orders on both fields. The cyclic channel evaluates at the opposite
  signed root. Check it against ordinary cyclic arithmetic independently
  and compare the two negative channels word for word. Use the same
  retention criterion. Check instrumented arithmetic separately.
* Time channel execution with the tables resident. Charge preparation
  separately. Report the effect of the compiler's remainder implementation
  and the scope of any hardware conclusion. One low-priority M4 thread
  at a time, no cloud, GPU, target search or new prime labels.

## Results

Subtractive Montgomery multiplication cut elapsed time for one
1,572,864-position weighted channel by **33.28% and 34.82%** versus
three folds on the two M4 field tests. It won all 12 pairs. The
shifted cyclic channel then saved **12.57% and 6.54%** against the
scaled negative channel with a ten-product center. These measurements
cover one projected root. The [complete square](prime_norm_window_wheel_quarticfull.md)
also needs the other channels and reconstruction.

### Arithmetic

Let \(W=2^{64}\), \(p=W-\delta\), \(0\le a,b<p\), \(T=ab\).
Precompute \(u=p^{-1}\bmod W\) by six replacements
\(u\gets u(2-pu)\) starting at one. Each squares the error \(1-pu\).
For \(m=(T\bmod W)u\bmod W\), the low words of \(T\) and \(mp\)
agree. Hence the high-word difference equals
\[
 (T-mp)/W\equiv abW^{-1}\pmod p.
\]
Both products lie in \([0,pW)\), so the difference is strictly
between \(-p\) and \(p\). A modular subtraction of the high words
gives a canonical result. Internal values and transform constants
carry one factor of \(W\). For ordinary external words, store each
input weight multiplied by \(W^2\bmod p\) and each output weight
unscaled. The two existing weight multiplications perform the
conversions. Deliberately encoding the output weights again failed
the small checks. [Field implementation](prime_norm_window_wheel_quarticchannel.hpp)

For the competing fold put \(F(z)=(z\bmod W)+\delta\lfloor z/W\rfloor\).
It preserves residues since \(W\equiv\delta\bmod p\). From
\(T<W^2\) and \(\delta<2^{40}\),
\[
 F(T)<W(1+\delta),\qquad F^2(T)<W+\delta^2,\qquad
 F^3(T)<W+2^{16}\delta<W+2^{56}<2p.
\]
Indeed the first two high words are at most \(\delta\) and
\(2^{16}\), respectively. Every intermediate fits 128 bits, and
one final conditional subtraction suffices. The compiled remainder
control references the wide-remainder helper `___umodti3`. Setup
and direct checks use remainder too. The timing measures the entire
weighted channel, and the symbol alone leaves the cost of individual
helper calls unresolved.

### Measurements

Each table entry sums six orders in seconds, shown as elapsed time
and process CPU time. The timer starts after input generation and
ends before direct checks and output transfer. Each field used all
six permutations, with reversed permutation order and fresh seeds
at \(v=239\). A pooled saving uses the ratio of time sums. The
paired median uses the six individual fractional savings.

| \(v\) | Remainder | Three folds | Montgomery | Fold to Montgomery, pooled / median elapsed saving |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2.317495 / 2.307181 | .565758 / .563608 | .377470 / .376130 | 33.28064% / 33.09175% |
| 239 | 2.353658 / 2.339668 | .592441 / .587657 | .386175 / .385145 | 34.81631% / 34.26468% |

Preparing both signs' plans took .139721, .042202 and .074824
elapsed seconds at \(v=1\) in the same column order, and .134399,
.035724 and .068938 seconds at \(v=239\). The channel timings
use resident tables.

| \(v\) | Scaled 10 | Scaled 7 | Shifted cyclic 7 | Scaled 10 to cyclic 7, pooled / median elapsed saving |
| ---: | ---: | ---: | ---: | ---: |
| 1 | .403265 / .399017 | .387740 / .385005 | .352555 / .349253 | 12.57485% / 10.04214% |
| 239 | .396455 / .394703 | .407343 / .403811 | .370516 / .366807 | 6.54291% / 8.71909% |

All three center comparisons used Montgomery arithmetic.
Scaled 7 took 2.74625% longer in aggregate at \(v=239\), failing
the two-field retention rule. Shifted cyclic 7 won all 12 pairs
against scaled 10. It evaluates the opposite signed root. The
[cyclic implementation](prime_norm_window_wheel_quarticcyclic.hpp)
packs indices \(2j,2j+3\) so the odd-times-odd term advances
three places and preserves the coordinate modulo three.

### Checks and reproduction

Each of six builds per mode passed 65,825 products and 6,132
direct small coefficients across both signs. For each field the
optimized replay checked eight full-length sites per sign by
direct weighted convolution. All full vectors matched across
reducers on like inputs, and both scaled centers matched word for
word. The cyclic result used its own sign in the direct oracle.
[C++ checks and timers](prime_norm_window_wheel_quarticmul.cpp) ·
[Paired driver](prime_norm_window_wheel_quarticmul.py)

Use Python 3.12 and Clang with one low-priority M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u prime_norm_window_wheel_quarticmul.py --sanitize
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u prime_norm_window_wheel_quarticmul.py
~~~

The undefined-behavior checks took 4.33 CPU and 5.51 elapsed
seconds with peak RSS 141,344,768 bytes. The optimized comparison
took 17.64 CPU and 18.87 elapsed seconds with peak per-process RSS
124,813,312 bytes. GPU throughput remains unmeasured.
