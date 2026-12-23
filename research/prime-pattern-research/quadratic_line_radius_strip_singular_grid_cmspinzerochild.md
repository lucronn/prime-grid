# A rounded sum for a single signed child parity

## Protocol · 2026-12-19

Use the [signed child differences](quadratic_line_radius_strip_singular_grid_cmspinimbalance.md)
on the actual chain of low log digits. Seek the final scalar
without retaining all the low binary digits of each difference.
Use the [primitive fraction](quadratic_line_radius_strip_singular_grid_cmspinmass.md)
to omit the first \(h=55496582\) levels. For later levels
predict that a single word with 52 fractional bits and two
integer bits suffices, including on subsequent queries below
that root. Charge every remaining digit of the target.
Test whether a producer allowed circular error \(2^{-56}\)
per normalized difference still suffices. Try to break
nearest rounding with 51 fractional bits on a nonnegative
histogram along the actual common zero run.

At \(K=5,\ldots,8\), then \(9,\ldots,12\), compute every
ordinary and primitive signed count directly from the even
spins. Independently check primitive counts by the signed
progression sieve. Use each actual one-bit prefix as initial
data at these small heights and decode every target from
\(m=K-3\) through \(K+1\). Scale the fractional precision
to the small height, checking every guard extraction against
signed nearest rounding, including negative differences,
empty bins and antipodal child choices. Test a shorter
mantissa and the wrong child orientation. Reject exact claims
on any discrepancy. Use small integer arithmetic to check
all production shift ranges, shared prefixes, endpoints,
time and memory budgets. Price the producer separately from
the final modular additions. No full-size power, sieve or GPU.

## Exact parity from one 54-bit accumulator

Let \(K=166490646\). The [scheduled roots and descendants](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
have signed logarithm depths
\[
             K-25\le m\le K+1,\qquad 5^y=z\bmod2^{m+2}.
\]
Use all \(K\) signs, with the primitive test on the whole word.
At level \(j\), \(n_j\) counts matches of the first \(j\) log
digits to the prescribed \(y\). Count each representation,
including multiple representations of one integer. The same
algorithm also works with ordinary, unweighted words.
Use the unsieved primitive count to answer genuine-prime
questions. On the scheduled positions its parity already
rejects every composite by the [prime-power formula](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md)
and the exclusion of proper powers. A trial sieve can still
be used to build the small terminal trie.

Define
\[
   \rho_j=2^{j-K}n_j,\qquad D_j=2n_j-n_{j-1},\qquad
   \Delta_j=\rho_j-\rho_{j-1}=2^{j-K-1}D_j .                   \tag{1}
\]
For a fixed parent the two possible increments are negatives.
Equivalently \(\Delta_j\) is the entire odd-frequency contribution
at the actual prescribed target. With \(\xi=\exp(2\pi i/2^j)\),
weight \(w\) equal to the primitive indicator or one, and uniform
signs, it is
\[
   \Delta_j=
    \sum_{\substack{0<k<2^j\\ k\ \mathrm{odd}}}
                \mathbb E\!\left[w\,\xi^{k(Y-y)}\right].
\]
This follows by subtracting the even frequencies in Fourier
inversion. The accuracy requirement below applies to this
**sum**, including its normalization.

Set \(h=55496582\). For each of the two final signs, the
[raw mass](quadratic_line_radius_strip_singular_grid_cmspinpanels.md)
at this depth differs from its normalized mean one by less than
\(2^{(3h-(K-1))/2}<2^{-449}\). The
[conditional primitive fraction](quadratic_line_radius_strip_singular_grid_cmspinmass.md)
differs from \(C\) by less than \(2^{-80}\). Multiply the
two estimates for each final sign and average. With
\[
 C_0=0.946687053508148402271621531801285752667
\]
from that product enclosure, we have \(|\rho_h-C_0|<2^{-79}\).
For ordinary words use \(C_0=1\) and the stronger raw error.
This eliminates the first \(h\) differences outright.

### What the producer needs to supply

Measure circular errors modulo four, i.e. by distance to the
nearest representative of the desired residue. For every
remaining level accept any estimate of \(\Delta_j\bmod4\)
with error at most \(2^{-56}\). Equivalently, for \(D_j\)
this is error at most \(2^{K-j-55}\) modulo \(2^{K+3-j}\).
Round each normalized estimate to the nearest multiple of
\(2^{-52}\) and retain the integer numerator modulo \(2^{54}\).
For the opposite branch negate this numerator. Ties can go
either way. With exact integer input a sufficient single
guard word and the corresponding increment are
\[
 G_j=\left\lfloor2^{j-K+52}D_j\right\rfloor\bmod2^{55},
 \qquad U_j=\left\lfloor(G_j+1)/2\right\rfloor\bmod2^{54}.       \tag{2}
\]
The signed floor matters even when the exponent is negative.
This requests a window of high bits from the modular residue
in the [exact child reconstruction](quadratic_line_radius_strip_singular_grid_cmspinimbalance.md).
Halving the modulus instead discards its highest bit. At
\(j\ge K-52\) the exact guard computation can simply use
\(D_j\bmod2^{K+3-j}\), at most 55 bits. The producer still
has to compute those bits.

### Consumption of the stream

Start the accumulator at \(A=\operatorname{round}(2^{52}C_0)\),
which is **4,263,499,461,415,770** for primitive words or
\(2^{52}\) for ordinary words. For each successive target
bit add \(U_j\), with its chosen sign, modulo \(2^{54}\).
At depth \(m\) return
~~~
b = 52 + m - K
answer = ((A + (1 << (b - 1))) >> b) & 1
~~~
All shifts have \(27\le b\le53\). The modular sum, negation
and final rounding fit in unsigned 64-bit arithmetic.

Indeed \(\rho_m=\rho_h+\sum_{h<j\le m}\Delta_j\).
Changing it by four changes \(2^{K-m}\rho_m\) by an
even integer throughout the requested range. Each rounded
increment has circular error at most
\(2^{-53}+2^{-56}=9\cdot2^{-56}\), and the same bound
includes the initial term. Thus the maximum distance of
the recovered count to its true value modulo two is
\[
 2^{K-m}(m-h+1)9\cdot2^{-56}
    \le (K+1-h+1)9\cdot2^{-31}
    <0.465171<1/2 .                                              \tag{3}
\]
Rounding returns the exact bit. This holds simultaneously
for every path whose increments satisfy the error requirement,
without independence, sign or cancellation assumptions on
the errors.

## A sharpness control on the zero run

Take \(m=K-25\) and a nonnegative histogram with total \(2^K\).
On the target path start \(\rho_j=1\) through \(j=K/3\).
For the next \(3\cdot2^{25}=100663296\) steps set
\(\Delta_j=3\cdot2^{-54}\). At the next step set it to
\(7\cdot2^{-29}\), then to zero thereafter. These pulses
end at level 156160179, inside the common zero run for
both production widths. The increments sum to \(2^{-25}\).
Every \(n_j=2^{K-j}\rho_j\) is integral, since the nonzero
updates finish with over 54 further binary places available,
and the final denominator divides \(2^{25}\).
Since \(\rho_j\le2\rho_{j-1}\), all sibling counts are
nonnegative, and each can be assigned to one descendant.

The final count \(2^{25}+1\) is odd. Rounding each increment
to 51 fractional bits rounds every small pulse to zero and
keeps the last one, giving \(2^{25}+7/16\), which rounds
to even. There are no ties. This rejects a uniform 51-bit
nearest-rounding guarantee for general histograms. Whether
these errors can align in the actual production spin counts
is a separate question.

## Reusing the common prefix and every root

The scheduled signed coordinates have the form
\[
  z_i=1+2^{K-W-1}(27+90v)+i2^{K-a-1},\qquad a=22,21,20 .
\]
The multiplier of \(2^{K-W-1}\) is odd, so \(v_2(Y)=K-W-3\)
by the order of five. Every start at the same width shares
\(K-W-3\) zero digits and the following one. The signed-log
depth of the lag-\(a\) root is \(K-a-3\). All descendants
of that root have the same accumulator up to this depth.
One can stream a shared prefix once, save its accumulator,
then save each reached root accumulator and resume from it
for a requested descendant. The path-specific part of such
a query has at most 26 further increments. No prefix needs
to be recalculated when the decoder adapts to an answer.

For the five lags \(22,22,21,20,20\), counting every root
and 26 extensions for **each** of 24 questions gives the
conservative upper bound
\[
 (K-W-2-h)+\sum_{a}(W-a-1)+24\cdot26=K-h+4W+512.              \tag{4}
\]
Here the sum runs over the five entries with multiplicity.
Further overlaps among their extensions are unnecessary.
Store one common accumulator, at most five root accumulators
and the current accumulator, 56 bytes at eight bytes each.
This excludes the input addresses, decoder and producer state.
For comparison a packed 54-bit array for the lag-22 root
alone uses \(\lceil54(K-25-h)/8\rceil\) bytes, about
749.21 MB. A single-depth implementation renormalized
specifically to \(m=K-25\) could use 28 bits per increment.
The 54-bit choice supports every deeper request as well.

| Cutoff | Shared increments | All increments at most | Bytes at 8 each | Seconds per increment available |
|---|---:|---:|---:|---:|
| TF40 | 108,240,526 | 122,008,720 | 976,069,760 | .15921–.16554 |
| TF42 | 109,813,390 | 115,717,264 | 925,738,112 | .16637–.17253 |

The last column pools the [24-answer budget](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
of 9.36804–9.74055 T4-days each for TF40 or 9.28450–9.62812
for TF42 over (4), rounding down. It includes the entire cost
of computing each increment. The shared work is paid before
the first answer. This requires a pooled time budget for
the whole search. At an idealized 320 GB/s, one read of
each eight-byte word costs .00306 or .00290 seconds in all,
rounded up. This traffic excludes construction of the words.

The annual model still includes a minute for setup, the
serialized terminal sieve of 1.54662 or 5.95391 M4-days,
54.67960–63.61973 or 52.97054–61.21726 T4-days for proof
and independent replay, and 75 reserve days. The projected
floors .50100608 and .50059821 depend on the same unverified
5% adverse genuine-prime moments and .002 acquisition error
budget. Certified rounding as above consumes none of that
error budget. A probabilistic producer would have to bound
failure for the full adaptive stream.

## Checks and remaining cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinzerochild.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinzerochild.py)
compared full signed histograms of primitive words against
an independent progression sieve. At each small height the
two one-digit parent counts are supplied directly. Choose
the smallest \(p\ge3\) for which
\[
       \max(0,K-p-1)+[K-1>p]<2^{p-3}.
\]
The left side counts potentially rounded terms on the path,
since later increments are exact at that precision. This
gives the half-unit test with exact input for every depth
from \(K-3\) through \(K+1\). The ordinary and primitive
passes checked 32,608 parent increments including 9,807
negative ones and recovered all 63,240 requested parities.
One fewer fractional bit changed 16 answers. Reversing the
final orientation changed 18,122. The integer endpoint checks
included all 27 possible production shifts and both worst
error directions. Cost **.12 M4 CPU seconds**, .14 wall,
22,052,864 bytes peak RSS.

The reduction removes the early levels and the need to
compute or retain the bottom bits of long signed differences.
The remaining task is to obtain (2) or the circular estimate
of (1) at the stated rate. At the final level the increment
still requires the signed difference modulo four. No method
for producing that stream within budget has been established.
