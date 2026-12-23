# A signed prime certificate and shorter modular reductions

On the [packed axis](grid_axis_packed.md) the same quarter-power
exponent works for all 8,388,608 labels. An individual label has
a known signed target. Two implementations trade the cost of
computing each step against the number of transform slots.

* At 24,310 bits a complete power using three block reductions took
  789.49 ms, versus 936.67 ms with GMP's modular power, a **1.19×**
  ratio. At 1,508 bits GMP won.
* At prize size, a separate implementation using a cyclic product
  can save **26.47% of the transform slots** relative to three
  full-length products. The time for that layout is unmeasured.

The [replay](grid_axis_shortproof.py) verifies both approaches at
reduced sizes. The alternate reductions apply to individual labels.
The count of actual primes in the large grid remains unknown.
The [seven-transform calculation](grid_axis_fused.md) combines the
last subtraction with an inverse transform and checks that correction
on a 101,008,904-digit label.

## The signed target

Use \(B=2^k,\ k=114371854,\ h=(Ft_j)^2,\ n=1+Bh=1+Y^2\),
\(Y=2^{k/2}Ft_j\). Let \(\sigma\) be the sign in \(\{-1,1\}\)
equal to Y modulo three, and \(E_*\) the
[least shared Euler exponent](grid_axis_mark.md#a-shorter-shared-jump).
Then
\[
            n\ \text{prime}\quad\Longleftrightarrow\quad
            3^{E_*/2}\equiv -\sigma Y\pmod n.
\]
The individual exponent \((n-1)/4\) works too.

For necessity let \(\pi=1+iY\) in the Gaussian integers, of prime
norm n. Both \(\pi\) and \(-3\) are primary since \(4\mid Y\).
Modulo \(\pi\) we have \(i=Y\). By quartic reciprocity the symbols
satisfy
\[
  (3/\pi)_4=(-3/\pi)_4=(\pi/(-3))_4.
\]
Indeed \((n-1)/4\) is even and the reciprocity sign is positive.
The last symbol is \(\pi^2\) modulo three, equal to
\(-i\sigma\) because \(Y^2=1\bmod3\). This identifies the Gaussian
unit, hence the predicted residue. The multiplier
\(2E_* /(n-1)\) is an odd square, preserving the fourth root.
Conversely squaring the congruence gives \(-1\bmod n\) at exponent
\(E_*\). Every prime divisor of n would then be one modulo B.
The [proper-divisor exclusion](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue)
forces primality.

This saves one further squaring for individual tests at the shared
exponent, leaving **340,589,451**. Since the targets vary by position,
forming the original prime-product gcd from this power still needs
a final square or equivalent work.

## Three cancellations on dense multipliers

Let \(R=B^3>3n\) and represent the current power by a signed
\(v\equiv R\,3^e\bmod n\), \(|v|<n\). On reading a bit b put
\(z=3^b v^2\). Apply three times
\[
 L(x)=\lfloor x/B\rfloor-h(x\bmod B)
     =\frac{x-n(x\bmod B)}{B}.
\]
The three low blocks give \(m\in[0,R)\) with \(m=z/n\bmod R\).
Thus \(v'=L^3(z)=(z-mn)/R\) is in \((-n,n)\) and represents
the next power. Floor division and nonnegative remainders apply
even to negative intermediates. Each multiplication by h has an
operand of just k bits. The [earlier trace reduction](grid_record_redc.md)
has a sparse multiplier and a different sign.

## Short low product and a cyclic correction

Write \(z=Bq+a,\ 0\le a<B\) and precompute
\(d=h-Bh^2\bmod B^2\). Since \(n^{-1}=1-Bd\bmod R\),
\[
 c=(q-d(z\bmod B^2))\bmod B^2,\qquad
 m=a+Bc,\qquad
 v'=(q-c-mh)/B^2 .
\]
The first product uses only \(2k\)-bit operands. For the second,
use a cyclic convolution modulo \(W=2^s-1\) where \(s\ge3k\).
Multiply \(q-c-mh\bmod W\) by \(2^{s-2k}\), a cyclic shift.
Its centered residue is exactly \(v'\), since \(W>2n\) and
\(|v'|<n\). This avoids forming the high digits of the full
\(5k\)-bit product \(mh\).

The layout uses balanced radix \(2^{20}\), the Goldilocks prime
\(2^{64}-2^{32}+1\), and roots obtained by powering seven.
At most 17,155,780 digits suffice for \(3k\) bits, including a
carry digit. Each coefficient has absolute value at most
\(17155780\cdot2^{38}\), below half the field size. The replay
checks this bound, primality of the field size and the exact order
of each root. The cyclic length gives \(s=356515840\).

| Convolution | Length |
|---|---:|
| Square of v | 35,651,584 |
| Low product with d | 25,165,824 |
| Cyclic product with h | 17,825,792 |
| Total | 78,643,200 |

Three full-width products use 106,954,752 slots under the same
padding. The three-cancellation alternative uses 89,128,960 slots
with one full square and three linear products of length 17,825,792.
The cyclic correction saves 11.76% against that alternative.

In the [external-memory model](grid_axis_gram.md#pricing-a-full-montgomery-implementation)
with four 8-byte transfers per slot at 320 decimal GB/s, the
cyclic layout needs **31.00 days per candidate** on the common
power, or above **712,400 device-years** for 8,388,094 candidates.
This model assumes all transforms at every step, separate materialized
arrays and one residue per position. Fused stages, other representations
or a method avoiding most positions require a different estimate.

## Checks and timings

The 784 reduced labels used the 16 multipliers and 49 values of k
from the [elliptic controls](grid_axis_elliptic.md). All exceeded
\(B^2\) and passed the direct exclusion
\(h\bmod B>\lfloor h/B\rfloor+1\). The signed target identified
the same 27 primes as FLINT, 14 with negative target and 13 positive.
For three labels at \(k=216\), including a prime, the digit transforms
reproduced all 1,602 exact integer updates. These used radix-two
lengths 128, 64, 64. The prize-size mixed radices were checked by
integer bounds and root orders.

For timing, form F from successive primes one modulo four up to a
bit budget \(k-k/64\) and take \(n=1+BF^2\). The exponent
\(25(n-1)/4\) works across multipliers one and five. The figures
measure the first position, include conversions, and report median
CPU milliseconds from three runs with rotated execution order.
GMP runs through gmpy2. The two Python loops read identical binary
digits and multiply by three on a one bit. Every result matched.

| Label bits | Exponent bits | GMP powmod | Square and remainder | Three cancellations |
|---:|---:|---:|---:|---:|
| 1,508 | 1,511 | 0.555 | 0.876 | 0.677 |
| 6,065 | 6,068 | 23.727 | 30.941 | 22.536 |
| 12,136 | 12,138 | 149.191 | 198.998 | 138.658 |
| 24,310 | 24,313 | 936.668 | 1,212.857 | 789.492 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_shortproof.py
~~~
