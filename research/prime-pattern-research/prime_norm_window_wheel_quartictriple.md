# Deterministic quartic squares with three 64-bit fields

## Protocol · December 20, 2026

The [two-field bound](prime_norm_window_wheel_quarticfresh.md)
suggests changing the number of fields. Move from
two fields with \(3\cdot2^{19}\) inner sites to
three with \(2^{20}\). The spectral word count
stays fixed. Direct radix additions drop from
\(2\cdot96\cdot21\) to \(3\cdot64\cdot20\).
Test whether deterministic signed reconstruction
works without diagonal parity on the very same
159 multipliers, widths, labels and schedules.

Require three certified split primes for each
multiplier among the first 512 certified fields
at order \(2^{33}\), trying at most 12,000
consecutive indices. Verify the endpoint twists,
native coefficient bound, deterministic top
correction, both carry stages and base-six proof
compatibility on the entire exponent panel. Require
a strict margin for centering the last Garner
digit with no separate parity. Compare the
prime-researcher agent's specialized three-product
assembly and short input reduction against ordinary
integer CRT, including limits and deliberately
wrong lifts. Exercise a reduced four-site transform
at physical digit widths on every signed row and
both high signs, with nonzero top trits and scales
one, three and six. Seed 20261220380.

Use the established 9M-normalized price as a
sensitivity. Account for spectral and digit bytes,
additional field setup, table removal, signed
corrections, CPU overlap and the original full
108-unit independent replay. Price the frozen
uniform, 19-release and 12-release queues at
.8 and 1 ns per phase. Include a 100 microsecond
per-square surcharge and a separate intermediate
materialization at 320 GB/s. Solve for the maximum
extra time that retains a saving against the prior
best .8 ns calendar. Require an ideal equal-odds
saving of at least 1% and a concrete reconstruction
algorithm before investigating more fields. This
is a feasibility study. No T4, cloud or primality
runs at target size.

## Result

Three 64-bit fields cover all 159 multipliers
deterministically at \(n=2^{20}\), across the
entire exponent panel. The worst ratio of a
native coefficient bound to the field product
is .123554. The 12-release model at .8 ns gives
123,842 years if the primary square costs
5.170955 ms. This is a transform-only projection.
An extra 262 microseconds per square consumes
the advantage over the 130,114-year reference.
A separate write and read of the intermediate
coefficients would cost 629 microseconds at the
assumed bandwidth, failing the comparison.

### Fields and exact arithmetic

Use the same \(X=2^a,\ N=X^4+tX^3+vX^2+1\)
and [native rows](prime_norm_window_wheel_quarticrows.md).
Keep the earlier eligible widths, including the
sieve history, even though the new arithmetic
would cover the whole rectangular grid. The
[field generator](prime_norm_window_wheel_quarticprice.py)
obtained three split primes for each of the 159
multipliers among 187 certified moduli of form
\[
 p_i=2^{64}-1-2^{33}\kappa_i.
\]
The exact-order test supplies the same primality
certificate as before. The largest used offset
was 3,596. Minimum product \(Q\) exceeded
\(.99999597\cdot2^{192}\). All 7,632 endpoint
twists passed, including both high signs.

Over \(83{,}048{,}202\le a<83{,}048{,}202+2^{20}\),
each radix has 79 through 81 bits. The largest
envelope is \(H=1{,}469{,}970\cdot2^{159}\).
The two possible inner carry matrices have absolute
entry sums at most \(3|v|+7\), checked on every
native row at both signs. Thus the unadjusted
coefficients satisfy
\[
 |c|\le(3\cdot239+7)H<2^{189}<Q/2-p_0p_1.
\]
This bound uses no random recoding. The post-lift
top correction has magnitude at most
\(2(1+2\cdot239)2^{80}+239^2+239+1<2^{91}\).
The two carry passes admit bounds \(2^{113},2^{42}\),
since
\[
 6(2^{189}+2^{91})+2^{113}+2^{81}<2^{192},
 \qquad 239\cdot2^{113}+2^{42}+2^{81}<2^{121}.
\]
The three-limb signed range covers ordinary and
base-three steps even before normalization. For a
base-six control split at the radix before scaling
or retain an additional sign limb. The independent
proof remains the original 108-unit base-six run.
The balanced sum, sparse feedback, opposite-sign
division tie and unique terminal representative
follow the [same argument](prime_norm_window_wheel_quarticprice.md).

### Conversion without a separate parity stream

The prime-researcher agent supplied the following
identities. For \(d=l+2^{64}u\) with unsigned \(l\)
and signed \(|u|\le2^{16}\), reduce
\(l+u+2^{33}\kappa_i u\) by one carry-aware correction.
Even at the 12,000-index search limit the signed
adjustment has magnitude below \(2^{63}\). The
unsigned low word must retain its carry on addition.

From residues \(r_i\) compute
\[
 A=(r_1-r_0)p_0^{-1}\bmod p_1,\quad
 B=\big((r_2-r_0)p_0^{-1}\bmod p_2-A\big)p_1^{-1}
       \bmod p_2 .
\]
Reduce the inner product before the last multiply.
Take \(0\le A<p_1\) and center \(B\) about zero.
The exact result is \(r_0+p_0 A+p_0p_1 B\):
the lower part is in \([0,p_0p_1)\), so the strict
coefficient margin puts the true quotient in
\((-p_2/2,p_2/2)\). The extra margin matters.
At \(-\lfloor Q/2\rfloor\) this prescription adds
\(Q\) for every tested triple.

With \(U=\kappa_0 A,\ V=(\kappa_0+\kappa_1)B,\)
\(W=4\kappa_0\kappa_1 B\), reconstruct
\[
 r_0-A+B+2^{33}(V-U)+2^{64}(A-2B+W)
 -2^{97}V+2^{128}B .
\]
This follows by expanding \(p_0p_1\). It needs
three fixed small-by-wide products in addition
to the three modular multiplications. Accumulation
can use unsigned limbs modulo \(2^{192}\), with
the final signed interpretation justified by the
coefficient bound.

The [replay](prime_norm_window_wheel_quartictriple.py)
checked 2,385 signed CRT values plus 159 deliberate
out-of-margin failures. All 636 miniature field
squares at physical digit sizes agreed with direct
integer convolution and a second CRT implementation.
All 10,176 resulting coefficients exceeded the old
two-field range in magnitude. The replay verified
1,908 scaled square endpoints and 1,272 signed
divisions, including nonzero top trits. Python
integers test the identities and bounds. Fixed
machine-word implementation is the next check.

### Conditional price

Spectral storage in both layouts is 100,663,296
bytes before scratch. Four \(2^{20}\)-length
blocks of three 32-bit digit planes use 50,331,648
bytes, the same as four \(3\cdot2^{19}\)-length
blocks of one 64-bit digit each. The new layout
has no 4.5 MiB threshold read. The model charges
another 1,000 seconds of field setup, removes the
single shared table creation and upload, and keeps
all primary corrections, 75-day reserve, handoffs,
TF17 supply, deep publication and 108-unit replay.
The scores remove only the earlier carry debit.
They are .500021621 on uniform TF57, .500000108
on the 19-release queue and .500000080 on the
12-release queue.

Scale the non-table part of the 5.444248 ms square
by \(3840/4032\) for the direct estimate. The flat
control only removes the read. The separate pass
moves \(2\cdot4\cdot2^{20}\cdot24\) bytes. All
entries are projected years with one T4 and one
concurrent M4 thread.

| Releases and ns | Prior | Direct | +100 µs | Separate pass | Flat |
|---|---:|---:|---:|---:|---:|
| Uniform .8 | 133,710 | 127,310 | 129,611 | 142,320 | 133,353 |
| Uniform 1 | 134,919 | 129,074 | 131,213 | 142,957 | 134,603 |
| 19 at .8 | 130,134 | 129,926 | 129,955 | 138,636 | 130,054 |
| 19 at 1 | 151,832 | 151,754 | 151,782 | 151,933 | 151,827 |
| 12 at .8 | 130,384 | 123,842 | 126,236 | 138,902 | 130,031 |
| 12 at 1 | 130,390 | 129,355 | 129,479 | 138,908 | 130,061 |

At .8 ns the 12-release ideal saves 5.0172%
or 1.05282× against its identical slots and
4.8204% against the [five-bit reference](prime_norm_window_wheel_quarticfresh.md).
At 1 ns the best direct calendar switches to
uniform TF57. The largest extra time to reach
130,114.11 years on the 12-release queue is
262.03 microseconds at .8 ns or 261.75 at 1 ns.
The original pricing pilot gave a negative square
time for the 19-release 1 ns crossover. The revised
test flags CPU publication alone exceeding that
budget. The ideal result passes the 1% gate, with
the actual cost of digit conversion, CRT, carrying
and transform arithmetic still open.

## Reproduction

Use the [six-panel histogram](prime_norm_window_wheel_quarticdense.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quartictriple.py
~~~

Two runs used 4.85 CPU and 4.94 wall seconds on
one Apple M4 thread, peak RSS 42,500,096 bytes.
No GPU, cloud or qualifying prime.
