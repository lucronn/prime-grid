# Reconstructing the signed coefficient inside the carry step

## Protocol · December 20, 2026

The [three-field test](prime_norm_window_wheel_quartictriple.md)
leaves 262 microseconds per square before losing
the projected advantage on the 12-release queue.
Test the prime-researcher agent's proposal to absorb
the three CRT weights into the existing inverse
interpolation. A rounded sum then decides the
multiple of the product. Verify the range of this
rounding uniformly. Reconstruct with three 64-bit
limbs, shifts and six short fixed products. Consume
the result inside the same carry step. Exercise
the 79–81-bit radix split, top corrections, both
carry signs and scales 1, 3 and 6. Do not materialize
a full coefficient buffer.

Use the actual three-field catalog on every signed
multiplier. Compare independent Python integers,
ordinary CRT and a bounded C++20 implementation.
Include endpoint coefficients, a rank-rounding
failure outside the proven margin, signed cancellation,
nonzero top corrections, incoming carry extremes,
and a deterministic pseudorandom sample with seed
20261220381. Check a reduced transform that moves
the inverse CRT factors into interpolation before
the lift. Use undefined-behavior instrumentation on
the bounded implementation, including all shifts.

Compare the conversion arithmetic with a two-field
weighted control charging exact parity disambiguation,
the same count of field words, and signed input
conversion on both paths. Use an alternating-order
small M4 pilot with in-cache inputs, at least nine
paired passes. Require exact agreement before pricing.
Report a slower result even when the field count
model is favorable. Treat timing as a CPU proxy
on just the specified operations. Do not add a CPU
timing to a T4 projection. Report the incremental
rate the complete GPU implementation must meet.
No GPU, cloud or production powers.

## Result

The weighted lift and radix split matched all 39,432
integer fixtures in the instrumented and optimized
builds. The triple took longer on all 12 paired M4
passes. At equal residue count the median paired
difference was **+3.483 ms** when linearly scaled
to a whole square's site count. This measures a
serial in-cache arithmetic loop on the M4. No T4
speedup is credited. The observed order merits a
direct comparison of reconstruction overhead before
using a transform-only price.

### Absorb the scale and recover the quotient

Let \(Q=\prod p_i,\ Q_i=Q/p_i\). Scale the inverse
Vandermonde in field \(i\) by the constant
\(Q_i^{-1}\bmod p_i\). Each resulting residue
\(c_i\in[0,p_i)\) represents \(x/Q_i\bmod p_i\)
for the uncorrected coefficient \(x\). By reduction
modulo each field
\[
 Y=\sum_i c_iQ_i=x+\ell Q,\qquad
 Y/Q=\sum_i c_i/p_i.
\]
Write \(R=2^{64}, S=\sum c_i\). For three fields
\[
 0\le Y/Q-S/R <\sum_i(1-p_i/R)<.000017 .
\]
The upper bound uses \(\kappa_i<12000\) and
\(p_i=R-1-2^{33}\kappa_i\). On the proven
\(|x|\le2^{189}\) interval the sum of this
error and \(|x|/Q\) is below one half. Compute
\(\ell=\lfloor(S+2^{63})/R\rfloor\) using only
the carry of the word sum. This fails at
\(-\lfloor Q/2\rfloor\) on all 159 actual triples,
where the unguarded rounded quotient is one too
small. The margin is essential.

The agent's complementary sums are
\[
 T=\sum_i(\kappa_j+\kappa_k)c_i,\qquad
 U=\sum_i\kappa_j\kappa_k c_i,\qquad
 \{i,j,k\}=\{0,1,2\}.
\]
Precompute the two complementary constants per
field. Expanding \(p_jp_k\) gives
\[
 x=S(R-1)^2-2^{33}T(R-1)+2^{66}U-\ell Q .
\]
These are six 64-by-at-most-32-bit products.
In the C++ implementation the constant pair
sums and products are expressed inline. \(S,T,U\)
need at most 66, 81 and 93 unsigned bits.
The shifts of \(T\) in each radix-\(R\) column
are at most 114 bits. Accumulate each column
in signed 128 bits, subtract the corresponding
limb of the selected \(\ell Q\bmod R^3\),
propagate its arithmetic high part and interpret
the final three words as two's complement. The
signed value is exact since \(|x|<2^{189}\).
The [bounded implementation](prime_norm_window_wheel_quarticweighted.cpp)
contains no per-output modular division.

For the two-field control the range is \(|x|<Q\)
and the true parity is an input. Here
\(Y=S(R-1)-2^{33}(\kappa_1 c_0+\kappa_0 c_1)\).
The rank belongs to \(\{0,1,2\}\), with parity
\(S-x\bmod2\). For even rank compare \(Y\)
against \(Q\) to distinguish zero from two.
In both variants split \(x=2^w u+l\) with
\(0\le l<2^w\). Add the top correction to \(l\)
before scaling, add the incoming carry, divide
with balanced rounding and add the resulting
local carry to the scaled \(u\). This handles
scale six without forming a signed 193-bit
temporary. The emitted digit is immediately
converted back to each field using the short
reduction in the [three-field derivation](prime_norm_window_wheel_quartictriple.md).

### Independent checks

The [driver](prime_norm_window_wheel_quarticweighted.py)
generated randomized and extreme inputs over all
159 pairs and 159 triples with both incoming signs,
top corrections through \(2^{91}-1\), incoming
magnitudes through \(2^{113}-1\), and exact ties.
The oracle used unrestricted integer products and
direct division with remainder. Both builds matched
all ten output words per case. The triple ranks
zero through three occurred 2,883, 7,795, 7,751
and 15 times. The pair ranks occurred 8,180, 7,594
and 5,214 times. Moving the scales into inverse
interpolation matched 2,544 direct coefficients
on reduced transforms. At 15,582 triple sites the
ordinary unscaled residue vector differed from
the required weighted vector.

### Paired cost

The benchmark uses the last multiplier's hot
fixtures with 192 input field words each, 96
two-field or 64 three-field sites. Each timed
batch repeats the same scale-one arithmetic
1,025 through 1,036 times after one warm-up.
A checksum consumes both outgoing carry words
and every converted digit residue. Multiply
per-batch times by 65,536 to compare equal
12,582,912-word production volumes.

| Passes | Pair median ms | Triple median ms | Median paired delta ms |
|---|---:|---:|---:|
| All 12 | 32.130 | 35.973 | +3.483 |
| Triple first | 33.786 | 37.094 | +3.828 |
| Pair first | 32.130 | 35.478 | +3.379 |

Paired deltas ranged from +2.415 to +22.500 ms.
These runs supply the top term, incoming carry
and pair parity directly. They omit actual
interpolation time, the second feedback scan,
recoding, global buffer traffic and cross-lane
synchronization. They do not measure a full
square. The initial compiler run required an
explicit template count at the two evaluation
calls. Both corrected builds passed.

Relative to the 12-release six-bit square, if a
fraction \(f\) of the non-table time scales with
the reduction in direct additions, the allowable
increment per square is at most
\(14.7456+5429.50224 f/21\) microseconds to break
even on the square. At half this gives about
144 microseconds. To beat 130,114.11 years on
the .8 ns calendar, subtract about 11.26 more
microseconds from this allowance. The 262
microseconds at \(f=1\) would require handling
the extra work for 4,194,304 output sites in that
budget, about 16 billion sites per second across
the device. Actual GPU cost remains unmeasured.
Keep the three-field ideal as a sensitivity only.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O1 -fsanitize=undefined -fno-sanitize-recover=all prime_norm_window_wheel_quarticweighted.cpp -o /tmp/prime_norm_window_wheel_quarticweighted-ub
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O3 prime_norm_window_wheel_quarticweighted.cpp -o /tmp/prime_norm_window_wheel_quarticweighted
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticweighted.py
~~~

The failed build, two corrected builds and replay
used 2.12 CPU and 2.27 wall seconds on one M4
thread, peak RSS 121,651,200 bytes. No GPU,
cloud or qualifying prime.
